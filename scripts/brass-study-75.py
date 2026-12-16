"""7.5 measured correlated fluctuations added AFTER temporal regularization."""
from pathlib import Path
import json, tempfile, subprocess, os
import numpy as np
from scipy.ndimage import gaussian_filter1d
from brass_metrics_72 import download, active, features, compare, wav, RATE
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-75';OUT.mkdir(parents=True,exist_ok=True)
M=json.loads((ROOT/'experiments/trumpet-model.json').read_text(encoding='utf-8'))
P=json.loads((ROOT/'experiments/brass-74/results.json').read_text(encoding='utf-8'))
TRAIN=set(P['train']);VALID=set(P['validation']);TEST=set(P['test'])
assert not TRAIN&VALID and not TRAIN&TEST and not VALID&TEST
records=[r for r in M['records'] if r['note'] in TRAIN]
model=dict(M,records=records)
H=10;HOP=120
def smooth(x,sigma):
    return gaussian_filter1d(x,sigma,axis=0,mode='nearest')
def trajectory(x,f0):
    """5 ms observations of local harmonic phasors; 8-period Hann window.
    Residual relative to 50 ms Gaussian trend, not a physical lip model."""
    x=active(x);L=int(np.clip(round(8*RATE/f0),192,1024));L+=L%2
    centers=np.arange(max(L//2,int(.20*len(x))),min(len(x)-L//2,int(.80*len(x))),HOP)
    assert len(centers)>=8,(len(x),f0)
    t=np.arange(-L//2,L//2);win=np.hanning(L)
    basis=np.exp(-2j*np.pi*np.outer(t/RATE,f0*np.arange(1,H+1)))*win[:,None]*2/win.sum()
    blocks=x[centers[:,None]+t[None,:]]
    z=blocks@basis
    amp=np.abs(z);energy=np.sqrt(np.sum(amp**2,axis=1))
    floor=max(1e-9,np.median(energy)*.008)
    loge=np.log(np.maximum(energy,floor))
    loga=np.log(np.maximum(amp,floor))-loge[:,None]
    common=loge-smooth(loge,10)
    delta=loga-smooth(loga,10)
    conf=np.clip(amp/(floor*4),0,1)
    delta*=conf
    fund=np.unwrap(np.angle(z[:,0]*np.exp(-2j*np.pi*f0*centers/RATE)))
    df=np.gradient(smooth(fund,1.5),HOP/RATE)/(2*np.pi)
    cents=1200*np.log2(np.maximum(.8,1+df/f0))
    cents=cents-smooth(cents,10)
    relative=np.angle(z*np.exp(-1j*np.angle(z[:,0,None])*np.arange(1,H+1)))
    # Circular high-pass phase; no unwrapping of unreliable weak partials.
    trend=np.angle(smooth(np.cos(relative)*conf,10)+1j*smooth(np.sin(relative)*conf,10))
    ph=np.angle(np.exp(1j*(relative-trend)))*conf
    ph[:,0]=0
    a=np.column_stack([np.clip(cents,-20,20),np.clip(common,-.35,.35),np.clip(delta,-.65,.65),np.clip(ph,-.6,.6)])
    assert a.shape[1]==22 and np.isfinite(a).all()
    return a
def dynamic(a):
    # Joint temporal statistics; preserve energy, partial covariance, lag and phase.
    z=a.copy();z[:,0]/=12;z[:,1:12]/=.2;z[:,12:]/=.35
    std=np.std(z,axis=0)
    z-=z.mean(axis=0)
    cov=z.T@z/max(1,len(z)-1)
    lag=(z[:-2]*z[2:]).mean(axis=0)
    return std,cov,lag
def distance(a,b):
    sa,ca,la=a;sb,cb,lb=b
    return float(.5*np.mean(abs(sa-sb))+.3*np.mean(abs(ca-cb))+.2*np.mean(abs(la-lb)))
# Construct known correlated amplitude modulation for regression test.
t=np.arange(2*RATE)/RATE
x=(1+.13*np.sin(2*np.pi*13*t))*np.sin(2*np.pi*440*t)+(.4+.09*np.sin(2*np.pi*13*t))*np.sin(2*np.pi*880*t)
z=trajectory(x,440);assert np.std(z[:,1])>.025
assert distance(dynamic(z),dynamic(z))==0
print('Temporal feature synthetic regression passed',flush=True)
profiles=[]
for r in records:
    a=trajectory(download(r),r['f0'])
    profiles.append(dict(note=r['note'],layer=r['layer'],f0=r['f0'],rows=a.tolist()))
    print('Training trajectory',r['note'],r['layer'],len(a),flush=True)
targets=[]
for i,r in enumerate(M['records']):
    if r['note'] not in VALID|TEST:continue
    x=active(download(r))
    p=min((p for p in profiles if p['layer']==r['layer']),key=lambda p:abs(np.log(p['f0']/r['f0'])))
    assert p['note'] in TRAIN
    targets.append(dict(id=f'clip{i:02}',note=r['note'],layer=r['layer'],f0=r['f0'],seconds=float(np.clip(len(x)/RATE,.3,5)),split='validation' if r['note'] in VALID else 'test',ref=x,feat=features(x,r['f0']),dyn=dynamic(trajectory(x,r['f0'])),profile=p))
def render(config,split,work,amount=0.,pitch=1.,phase=1.,legacy=False):
    ts=[t for t in targets if t['split']==split]
    args=[]
    for t in ts:
        row={k:v for k,v in t.items() if k not in ('ref','feat','dyn','profile')}
        if amount:row['micro']=dict(rows=t['profile']['rows'],amount=amount,pitch=pitch,phase=phase)
        args.append(row)
    p=work/'input.json';p.write_text(json.dumps(dict(model=model,targets=args,config=config,folder=work.as_posix()),allow_nan=False),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts'/('render-brass-74.mjs' if legacy else 'render-brass-75.mjs')),str(p)],check=True)
    audio={};rows=[]
    for t in ts:
        x=np.fromfile(work/(t['id']+'.f32'),dtype='<f4').astype(float)
        assert len(x)==round(t['seconds']*RATE) and np.isfinite(x).all() and np.std(x)>1e-6
        old,parts=compare(features(x,t['f0']),t['feat'])
        dyn=distance(dynamic(trajectory(x,t['f0'])),t['dyn'])
        rows.append(dict(id=t['id'],legacy=old,dynamic=dyn,**parts))
        audio[t['id']]=x
    return dict(legacy=float(np.mean([r['legacy'] for r in rows])),dynamic=float(np.mean([r['dynamic'] for r in rows])),details=rows),audio
def save(o):
    (OUT/'results.json').write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
with tempfile.TemporaryDirectory() as d:
    work=Path(d)
    base=P['configs']['balanced'];prior=P['configs']['prior']
    _,x0=render(base,'validation',work,legacy=True)
    val0,x1=render(base,'validation',work)
    for k in x0:assert np.array_equal(x0[k],x1[k]),k
    print('7.4 exact baseline passed',flush=True)
    history=[]
    # Small controlled ablation, not hundreds of tuning trials on 4 recordings.
    for clarity_scale in [1.,.65]:
        c=dict(base,clarity=base['clarity']*clarity_scale)
        for strength in [0.,.35,.7,1.]:
            for ph,pi in ([(1.,1.)] if strength==0 else [(0.,0.),(.5,.5),(1.,1.)]):
                v,_=render(c,'validation',work,strength,pi,ph)
                row=dict(clarity_scale=clarity_scale,strength=strength,pitch=pi,phase=ph,stats=v)
                # Relative errors, with no claim of perceptual calibration.
                row['objective']=.55*v['legacy']/max(val0['legacy'],1e-9)+.45*v['dynamic']/max(val0['dynamic'],1e-9)
                history.append(row)
                print('Ablation',len(history),row['objective'],flush=True)
    candidates=[r for r in history if r['strength']>0]
    best=min(candidates,key=lambda r:r['objective'])
    # Expose a predetermined moderate variant, plus the validation-selected variant.
    variants={'prior':(prior,0,1,1),'base':(base,0,1,1),'moderate':(base,.35,.5,.5),'selected':(dict(base,clarity=base['clarity']*best['clarity_scale']),best['strength'],best['pitch'],best['phase'])}
    final={};sounds={}
    for k,(c,a,p,h) in variants.items():final[k],sounds[k]=render(c,'test',work,a,p,h)
    clips=[]
    for t in targets:
        if t['split']!='test':continue
        ident=t['id'];items={'recording':t['ref'],**{k:v[ident] for k,v in sounds.items()}}
        norm={k:x/max(np.sqrt(np.mean(x*x)),1e-8) for k,x in items.items()}
        gain=min(.12,.95/max(np.max(abs(x)) for x in norm.values()))
        for k,x in norm.items():wav(OUT/f'{ident}-{k}.wav',x*gain)
        clips.append({k:v for k,v in t.items() if k not in ('ref','feat','dyn','profile')}|{'source_note':t['profile']['note']})
    result=dict(status='complete',source=M['source'],license=M['license'],train=sorted(TRAIN),validation=sorted(VALID),test=sorted(TEST),selected=best,final=final,history=history,clips=clips)
    save(result)
    (OUT/'trajectories.json').write_text(json.dumps(profiles,allow_nan=False,separators=(',',':')),encoding='utf-8')
    print('Final scores',json.dumps({k:{j:v[j] for j in ('legacy','dynamic')} for k,v in final.items()}),flush=True)
    labels={'recording':'実演録音','prior':'7.2','base':'7.4 A（基準）','moderate':'7.5 A：控えめな連動変動','selected':'7.5 B：検証データによる選択'}
    rows=''.join(f'<tr><td>{labels[k]}</td><td>{v["legacy"]:.4f}</td><td>{v["dynamic"]:.4f}</td></tr>' for k,v in final.items())
    audio=''.join(f'<section><h2>{t["f0"]:.1f} Hz・強弱層 {t["layer"]}</h2><p>変動元：{t["source_note"]}（学習用録音のラベル）</p>'+''.join(f'<p>{label}<br><audio controls preload="none" src="{t["id"]}-{k}.wav"></audio></p>' for k,label in labels.items())+'</section>' for t in clips)
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 7.5</title><style>body{{font:16px system-ui;max-width:850px;margin:auto;padding:18px;background:#f4f6fa;color:#182b40}}section{{background:white;padding:14px;border-radius:10px;margin:14px 0}}audio{{width:100%}}table{{border-collapse:collapse;width:100%}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}</style><h1>7.5 倍音の連動変動</h1><p>学習用の録音から5 ms間隔で分析した共通振幅・倍音振幅・相対位相・ピッチ変動を、平滑化後の合成に付加。評価用録音を合成に使っていませんが、既往の評価セットを再利用しています。変動の誤差は自然さを保証しません。各組RMS統一。</p><table><tr><th>方式</th><th>従来誤差</th><th>変動誤差</th></tr>{rows}</table>{audio}<p>VSCO 2 CE (CC0)。<a href="results.json">全試験結果</a> · <a href="../brass-74/">7.4</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
