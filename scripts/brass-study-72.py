"""Adaptive, held-note evaluation. VSCO CC0; no professional quality labels."""
from pathlib import Path
import hashlib, json, math, subprocess, tempfile, urllib.request, wave, os, html
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-72'
OUT.mkdir(parents=True,exist_ok=True)
RATE=24000
M=json.loads((ROOT/'experiments/trumpet-model.json').read_text(encoding='utf-8'))
TRAIN={'C3','A#3','D4','C5'}
VALID={'D#3','F4'}
TEST={'G3','A4'}
BASE=dict(clarity=0.,attack=.7,brilliance=.35,tilt=0.,air=0.,phase=0.,noise=1.,pitch=1.,onset=0.,harmonicAttack=0.,steep=0.,resolution=64)
# Each proposal starts from the current best, accepted only on validation.
MOVES=[
 ('attack',0.0,'Retain recording onset instead of compressing it'),
 ('attack',1.0,'Maximize onset compression'),
 ('brilliance',0.0,'Avoid extra strong-layer mixing'),
 ('brilliance',0.75,'Test strong-layer emphasis'),
 ('clarity',0.45,'Regularize steady spectral variation'),
 ('clarity',0.85,'Test stronger stability'),
 ('resolution',192,'Reanalyze training recordings on finer temporal grid'),
 ('resolution',320,'Test higher time resolution with short analysis windows'),
 ('phase',0.65,'Regularize relative harmonic phases'),
 ('pitch',0.55,'Reduce measured pitch fluctuations'),
 ('noise',0.55,'Reduce broadband residual'),
 ('noise',1.45,'Restore breath and residual energy'),
 ('tilt',0.65,'Increase upper harmonic balance'),
 ('tilt',-0.65,'Reduce excessive upper harmonic balance'),
 ('air',0.25,'Test localized presence around 3.5 kHz'),
 ('air',-0.25,'Test reducing presence'),
 ('onset',0.55,'Emphasize early envelope without changing duration'),
 ('harmonicAttack',0.8,'Emphasize early higher harmonics'),
 ('steep',0.16,'Weak nonlinear waveform-shape experiment'),
 ('adaptive',0,'Refine the most successful continuous parameter locally')]
def download(r):
    req=urllib.request.Request(r['url'],headers={'User-Agent':'HarmonicLab/7.2'})
    with urllib.request.urlopen(req,timeout=60) as f: raw=f.read(8_000_001)
    assert 44<len(raw)<=8_000_000 and raw[:4]==b'RIFF'
    assert hashlib.sha256(raw).hexdigest()==r['sha256'],r['note']
    x=np.frombuffer(subprocess.check_output(['ffmpeg','-v','error','-i','pipe:0','-ac','1','-ar',str(RATE),'-f','f32le','pipe:1'],input=raw),dtype='<f4').astype(float)
    assert np.isfinite(x).all()
    return x
def active(x):
    # 5 ms RMS windows, trim at 3.5% of 95th-percentile level; keep 10 ms pre-roll.
    n=120; z=np.pad(x,(0,(-len(x))%n)).reshape(-1,n)
    e=np.sqrt(np.mean(z*z,axis=1)); p=np.quantile(e,.95)
    idx=np.flatnonzero(e>p*.035)
    assert len(idx)>5
    return x[max(0,idx[0]*n-240):min(len(x),(idx[-1]+1)*n+240)]
def rebuild(r,x,count):
    f0=r['f0']; y=active(x); peak=max(r['peak'],1e-8)
    # Four to eight periods near onset; longer windows in sustained region.
    rows=[]
    for i,t in enumerate(np.linspace(0,len(y)-1,count)):
        sec=t/RATE
        cycles=5 if sec<.13 else 12
        L=int(np.clip(round(cycles*RATE/f0),160,2048))
        if count==192:L=max(L,384)
        j=int(t)-L//2
        a=np.zeros(L); l=max(0,j);h=min(len(y),j+L)
        if h>l:a[l-j:h-j]=y[l:h]
        win=np.hanning(L); tt=np.arange(L)/RATE
        ds=np.arange(max(2,int(RATE/f0*.96)),max(3,int(RATE/f0*1.04)+1))
        d=max(ds,key=lambda d: np.dot(a[:-d],a[d:])/(np.linalg.norm(a[:-d])*np.linalg.norm(a[d:])+1e-10))
        f=RATE/d
        if np.sqrt(np.mean(a*a))<.05*peak:f=f0
        hs=np.arange(1,33); z=2*(np.exp(-2j*np.pi*np.outer(hs*f,tt))@(a*win))/win.sum()
        z[hs*f>=RATE*.47]=0
        amp=np.abs(z);ph=np.angle(np.exp(1j*(np.angle(z)-hs*np.angle(z[0]))))
        rms=np.sqrt(np.mean(a*a));res=np.sqrt(max(0,rms*rms-np.sum(amp*amp)/2))
        rows.append([float(f/f0),float(rms/peak),(amp/peak).tolist(),ph.tolist(),float(res/peak)])
    return dict(r,frames=rows,duration=len(y)/RATE)
def features(x,f0):
    x=active(x); rms=np.sqrt(np.mean(x*x));x=x/max(rms,1e-9)
    # Preserve relative attack timing in seconds, plus sustained spectral shape.
    n=120; z=np.pad(x,(0,(-len(x))%n)).reshape(-1,n); e=np.sqrt(np.mean(z*z,axis=1))
    level=max(np.quantile(e,.85),1e-9)
    def crossing(th):
        a=np.flatnonzero(e>=th*level);return int(a[0])*.005 if len(a) else len(e)*.005
    onset=max(.005,crossing(.9)-crossing(.1))
    env=np.interp(np.arange(0,.25,.005),np.arange(len(e))*.005,e/level,right=0)
    L=1024; win=np.hanning(L)
    def spec(center):
        start=int(center*RATE)-L//2
        a=np.zeros(L);lo=max(0,start);hi=min(len(x),start+L)
        if hi>lo:a[lo-start:hi-start]=x[lo:hi]
        p=np.abs(np.fft.rfft(a*win,4096))**2;freq=np.fft.rfftfreq(4096,1/RATE); total=max(p.sum(),1e-12)
        # Bands follow each harmonic, with explicit nonharmonic energy.
        hs=np.arange(1,min(17,int(RATE*.45/f0))+1)
        harmonic=np.array([p[np.abs(freq-h*f0)<max(35,h*f0*.012)].sum() for h in hs])
        hlog=10*np.log10(np.maximum(harmonic/total,1e-7))
        return np.r_[hlog, np.dot(p,freq)/total/1000,max(0,1-harmonic.sum()/total)]
    times=[.025,.05,.10,.20,.35]
    spectra=np.array([spec(min(t,len(x)/RATE*.7)) for t in times])
    steady=np.array([spec(len(x)/RATE*t) for t in [.35,.45,.55,.65]])
    return onset,env,spectra,steady
def compare(a,b):
    onset=abs(np.log(a[0]/b[0]))
    envelope=float(np.sqrt(np.mean((a[1]-b[1])**2)))
    spectral=float(np.sqrt(np.mean((a[2][:,:-2]-b[2][:,:-2])**2)))/15
    centroid=float(np.mean(abs(a[2][:,-2]-b[2][:,-2])))/3
    residual=float(np.mean(abs(a[2][:,-1]-b[2][:,-1])))
    stability=float(np.mean(abs(np.std(a[3][:,:-2],axis=0)-np.std(b[3][:,:-2],axis=0))))/10
    components=dict(onset=onset,envelope=envelope,spectrum=spectral,centroid=centroid,residual=residual,stability=stability)
    return .2*onset+.25*envelope+.30*spectral+.1*centroid+.075*residual+.075*stability,components
def wav(path,x):
    # Same RMS for A/B/reference, with shared gain chosen below.
    with wave.open(str(path),'wb') as w:
        w.setparams((1,2,RATE,0,'NONE','not compressed'));w.writeframes(np.round(np.clip(x,-.99,.99)*32767).astype('<i2').tobytes())
raw={}
for i,r in enumerate(M['records']):
    raw[(r['note'],r['layer'])]=download(r)
    print('Recording',i+1,r['note'],r['layer'],flush=True)
models={64:dict(M,records=[r for r in M['records'] if r['note'] in TRAIN])}
targets=[]
for i,r in enumerate(M['records']):
    if r['note'] in VALID|TEST:
        x=active(raw[(r['note'],r['layer'])])
        seconds=float(np.clip(len(x)/RATE,.3,5))
        targets.append(dict(id=f'clip{i:02}',note=r['note'],layer=r['layer'],f0=r['f0'],seconds=seconds,split='validation' if r['note'] in VALID else 'test',ref=x,feat=features(x,r['f0'])))
def model(c):
    n=c['resolution']
    if n not in models:
        models[n]=dict(M,records=[rebuild(r,raw[(r['note'],r['layer'])],n) for r in models[64]['records']])
    return models[n]
def evaluate(c,split,work):
    ts=[t for t in targets if t['split']==split]
    arg=dict(model=model(c),targets=[{k:v for k,v in t.items() if k not in ('ref','feat')} for t in ts],config=c,folder=work.as_posix())
    p=work/'input.json';p.write_text(json.dumps(arg,allow_nan=False),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-72.mjs'),str(p)],check=True)
    results=[];audio={}
    for t in ts:
        x=np.fromfile(work/(t['id']+'.f32'),dtype='<f4').astype(float)
        assert np.isfinite(x).all() and np.max(abs(x))<=.851 and np.std(x)>1e-6
        score,parts=compare(features(x,t['f0']),t['feat'])
        results.append(dict(id=t['id'],score=score,**parts));audio[t['id']]=x
    return float(np.mean([r['score'] for r in results])),results,audio
def save(o):
    (OUT/'results.json').write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
with tempfile.TemporaryDirectory() as d:
    work=Path(d)
    baseline,_,_=evaluate(BASE,'validation',work)
    best=BASE.copy();best_score=baseline;history=[];gains={}
    for i,(key,value,why) in enumerate(MOVES,1):
        proposal=best.copy()
        if key=='adaptive':
            key=max((k for k in gains if k!='resolution'),key=lambda k:gains[k],default='attack')
            value=(best[key]+BASE[key])*.5
            if abs(value-best[key])<1e-8:value=.2 if key=='attack' else best[key]+.1
            why='Refine '+key+' toward baseline using previous results'
        proposal[key]=value
        score,parts,_=evaluate(proposal,'validation',work)
        accepted=score<best_score-1e-5
        improvement=best_score-score
        if accepted:best=proposal;best_score=score;gains[key]=max(gains.get(key,0),improvement)
        history.append(dict(iteration=i,hypothesis=why,parameter=key,value=value,score=score,accepted=accepted,best_score=best_score,config=proposal,details=parts))
        save(dict(status='in_progress',baseline_validation=baseline,history=history,best=best))
        print(f'{i:02}/20 {key}={value}: {score:.5f} {"accept" if accepted else "reject"}',flush=True)
    old_test,old_parts,old_audio=evaluate(BASE,'test',work)
    new_test,new_parts,new_audio=evaluate(best,'test',work)
    improved=new_test<old_test
    clips=[]
    for t in targets:
        if t['split']!='test':continue
        ident=t['id'];items=[t['ref'],old_audio[ident],new_audio[ident]]
        norm=[x/max(np.sqrt(np.mean(x*x)),1e-8) for x in items]
        gain=min(.12,.95/max(np.max(abs(x)) for x in norm))
        for name,x in zip(['recording','baseline','candidate'],norm):wav(OUT/f'{ident}-{name}.wav',x*gain)
        clips.append(dict(id=ident,note=t['note'],f0=t['f0'],layer=t['layer']))
    result=dict(status='complete',source=M['source'],license=M['license'],train=sorted(TRAIN),validation=sorted(VALID),test=sorted(TEST),baseline_validation=baseline,best_validation=best_score,baseline_test=old_test,candidate_test=new_test,improved_on_test=improved,best=best,history=history,test_baseline_details=old_parts,test_candidate_details=new_parts,clips=clips)
    save(result)
    rows=''.join(f"<tr><td>{h['iteration']}</td><td>{html.escape(h['hypothesis'])}</td><td>{h['score']:.4f}</td><td>{'採用' if h['accepted'] else '不採用'}</td></tr>" for h in history)
    audio=''.join(f"<section><h2>{t['f0']:.1f} Hz / 層{t['layer']}</h2>"+''.join(f'<p>{label}<br><audio controls preload="none" src="{t["id"]}-{name}.wav"></audio></p>' for name,label in [('recording','実演録音'),('baseline','7.1 基準'),('candidate','改良候補')])+'</section>' for t in clips)
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 7.2 比較実験</title><style>body{{font:16px system-ui;max-width:850px;margin:auto;padding:18px;background:#f4f6fa;color:#182b40}}section{{background:white;padding:14px;border-radius:10px;margin:14px 0}}audio{{width:100%}}table{{border-collapse:collapse;width:100%}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}</style><h1>7.2 金管音色・20回の比較実験</h1><p>音高を分離した独立テスト。低い誤差が録音への近さを示すだけで、プロらしさの保証ではありません。VSCO 2 CE (CC0)。音量は各組でRMSを一致。</p><p>独立テスト: 7.1 {old_test:.4f} → 候補 {new_test:.4f}（{'改善' if improved else '改善せず：採用保留'}）</p>{audio}<h2>試行記録</h2><table><tr><th>回</th><th>仮説</th><th>検証誤差</th><th>判断</th></tr>{rows}</table><p><a href="results.json">詳細データ</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
    print('Independent test:',old_test,new_test,flush=True)
