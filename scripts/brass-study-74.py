"""7.4 multivariate TPE, comparison against 7.2 and fixed held-out pitch groups."""
from pathlib import Path
import json, tempfile, subprocess, html, math, os
import numpy as np
import optuna
from brass_metrics_72 import download, active, features, compare, wav, RATE
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-74'
OUT.mkdir(parents=True,exist_ok=True)
M=json.loads((ROOT/'experiments/trumpet-model.json').read_text(encoding='utf-8'))
PREV=json.loads((ROOT/'experiments/brass-72/results.json').read_text(encoding='utf-8'))
TRAIN=set(PREV['train']);VALID=set(PREV['validation']);TEST=set(PREV['test'])
assert not TRAIN&VALID and not TRAIN&TEST and not VALID&TEST
records=[r for r in M['records'] if r['note'] in TRAIN]
model=dict(M,records=records)
# Bounds are experimental design choices, not psychoacoustic thresholds.
BOUNDS={
 'clarity':(0,1),'attack':(0,1),'brilliance':(0,1),'tilt':(-1.4,.8),'air':(-.65,.65),
 'phase':(0,.9),'noise':(.15,1.6),'pitch':(.5,1.25),'onset':(-.45,.45),
 'harmonicAttack':(-.65,.65),'steep':(-.15,.2),
 'registerTilt':(-.45,.45),'velocityTilt':(-.45,.45),'body':(-.45,.45),
 'presence':(-.45,.45),'brass':(-.45,.45),'onsetLow':(-.4,.4),'onsetHigh':(-.5,.5),
 'phaseCurve':(-.4,.4),'noiseAttack':(-.5,.5),'noiseColor':(-.5,.65)
}
BASE={k:float(PREV['best'].get(k,0)) for k in BOUNDS}
assert all(lo<=BASE[k]<=hi for k,(lo,hi) in BOUNDS.items())
assert PREV['best']['resolution']==64
N=int(os.environ.get('BRASS_TRIALS','320'))
assert 2<=N<=2000
targets=[]
for i,r in enumerate(M['records']):
    if r['note'] not in VALID|TEST:continue
    x=active(download(r))
    sec=float(np.clip(len(x)/RATE,.3,5))
    targets.append(dict(id=f'clip{i:02}',note=r['note'],layer=r['layer'],f0=r['f0'],seconds=sec,split='validation' if r['note'] in VALID else 'test',ref=x,feat=features(x,r['f0'])))
def extra(x,f0):
    x=active(x);x=x/max(np.sqrt(np.mean(x*x)),1e-9)
    # Long-term spectral envelope, sustained harmonic-to-noise ratio proxy,
    # and temporal crest factor; deliberately distinct from 7.2's attack score.
    n=1024;win=np.hanning(n);freq=np.fft.rfftfreq(n,1/RATE)
    ps=[]
    for t in [.25,.35,.45,.55,.65,.75]:
        j=int(t*len(x))-n//2
        a=np.zeros(n);lo=max(0,j);hi=min(len(x),j+n)
        if hi>lo:a[lo-j:hi-j]=x[lo:hi]
        ps.append(abs(np.fft.rfft(a*win))**2)
    p=np.mean(ps,axis=0);total=max(p.sum(),1e-10)
    edges=[0,500,1000,2000,3500,5500,8000,12001]
    bands=np.array([10*np.log10(max(p[(freq>=a)&(freq<b)].sum()/total,1e-7)) for a,b in zip(edges,edges[1:])])
    distance=abs(freq/f0-np.round(freq/f0))*f0
    harmonic=float(p[(distance<max(35,.025*f0))&(freq>f0*.5)].sum()/total)
    crests=[]
    for j in range(0,len(x)-240,240):
        a=x[j:j+240];r=np.sqrt(np.mean(a*a))
        if r>.25:crests.append(float(np.max(abs(a))/r))
    return bands,harmonic,float(np.median(crests)) if crests else 0.
for t in targets:t['extra']=extra(t['ref'],t['f0'])
def evaluate(config,split,work,legacy=False):
    ts=[t for t in targets if t['split']==split]
    arg=dict(model=model,targets=[{k:v for k,v in t.items() if k not in ('ref','feat','extra')} for t in ts],config=config,folder=work.as_posix())
    p=work/'input.json';p.write_text(json.dumps(arg,allow_nan=False),encoding='utf-8')
    script='render-brass-72.mjs' if legacy else 'render-brass-74.mjs'
    subprocess.run(['node',str(ROOT/'scripts'/script),str(p)],check=True)
    results=[];audio={}
    for t in ts:
        x=np.fromfile(work/(t['id']+'.f32'),dtype='<f4').astype(float)
        assert len(x)==round(t['seconds']*RATE) and np.isfinite(x).all() and np.max(abs(x))<=.851 and np.std(x)>1e-6
        score,parts=compare(features(x,t['f0']),t['feat'])
        e=extra(x,t['f0']);ref=t['extra']
        bands=float(np.mean(abs(e[0]-ref[0])))/15
        harmonic=abs(e[1]-ref[1]);crest=abs(e[2]-ref[2])/3
        composite=.65*score+.20*bands+.10*harmonic+.05*crest
        results.append(dict(id=t['id'],score=score,composite=composite,bands=bands,harmonic=harmonic,crest=crest,**parts));audio[t['id']]=x
    a=np.array([r['composite'] for r in results])
    # Worst-condition penalty prevents an improvement confined to one note.
    return dict(objective=float(.8*a.mean()+.2*a.max()),legacy=float(np.mean([r['score'] for r in results])),details=results),audio
def save(o):
    (OUT/'results.json').write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
with tempfile.TemporaryDirectory() as d:
    work=Path(d)
    old,old_audio=evaluate(PREV['best'],'validation',work,legacy=True)
    base,base_audio=evaluate(BASE,'validation',work)
    # Exact 7.2-compatible starting point (small FP differences permitted).
    for k in old_audio:assert np.max(abs(old_audio[k]-base_audio[k]))<2e-6,k
    assert abs(old['legacy']-base['legacy'])<1e-5
    print('7.2 baseline compatibility passed',base,flush=True)
    sampler=optuna.samplers.TPESampler(seed=742026,multivariate=True,n_startup_trials=40)
    study=optuna.create_study(direction='minimize',sampler=sampler)
    study.enqueue_trial(BASE)
    history=[]
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    def objective(trial):
        c={k:trial.suggest_float(k,lo,hi) for k,(lo,hi) in BOUNDS.items()}
        stats,_=evaluate(c,'validation',work)
        trial.set_user_attr('legacy',stats['legacy'])
        history.append(dict(trial=trial.number,config=c,**stats))
        if len(history)%10==0 or len(history)==1:
            best=min(history,key=lambda v:v['objective'])
            save(dict(status='in_progress',planned_trials=N,completed_trials=len(history),base=base,best_validation=best,history=history))
            print(f'{len(history)}/{N}: best={best["objective"]:.6f}, legacy={best["legacy"]:.6f}',flush=True)
        return stats['objective']
    study.optimize(objective,n_trials=N)
    assert len(history)==N
    best=min(history,key=lambda v:v['objective'])
    alt=min(history,key=lambda v:v['legacy'])
    # Both candidates fixed on validation before any test score is computed.
    configs={'prior':BASE,'balanced':best['config'],'legacybest':alt['config']}
    final={};sounds={}
    for k,c in configs.items():final[k],sounds[k]=evaluate(c,'test',work)
    clips=[]
    for t in targets:
        if t['split']!='test':continue
        ident=t['id'];items={'recording':t['ref'],**{k:v[ident] for k,v in sounds.items()}}
        norm={k:x/max(np.sqrt(np.mean(x*x)),1e-8) for k,x in items.items()}
        gain=min(.12,.95/max(np.max(abs(x)) for x in norm.values()))
        for k,x in norm.items():wav(OUT/f'{ident}-{k}.wav',x*gain)
        clips.append({k:v for k,v in t.items() if k not in ('ref','feat','extra')})
    result=dict(status='complete',planned_trials=N,completed_trials=len(history),source=M['source'],license=M['license'],train=sorted(TRAIN),validation=sorted(VALID),test=sorted(TEST),base=base,best_validation=best,legacy_validation=alt,final=final,configs=configs,clips=clips,history=history)
    save(result)
    print('Final reused held-out scores:',json.dumps(final),flush=True)
    labels={'recording':'実演録音','prior':'7.2 最適化（基準）','balanced':'7.4 A：複合指標最適化','legacybest':'7.4 B：従来指標最適化'}
    rows=''.join(f'<tr><td>{labels[k]}</td><td>{v["objective"]:.4f}</td><td>{v["legacy"]:.4f}</td></tr>' for k,v in final.items())
    audio=''.join(f'<section><h2>{t["f0"]:.1f} Hz・強弱層 {t["layer"]}</h2>'+''.join(f'<p>{label}<br><audio controls preload="none" src="{t["id"]}-{k}.wav"></audio></p>' for k,label in labels.items())+'</section>' for t in clips)
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 7.4</title><style>body{{font:16px system-ui;max-width:850px;margin:auto;padding:18px;background:#f4f6fa;color:#182b40}}section{{background:white;padding:14px;border-radius:10px;margin:14px 0}}audio{{width:100%}}table{{border-collapse:collapse;width:100%}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}</style><h1>7.4 多変量最適化</h1><p>{N}試行・21変数。評価用音高は今回の探索から除外していますが、過去の開発でも評価した録音です。プロ音色の品質を保証する指標ではありません。各組RMS統一。</p><table><tr><th>方式</th><th>複合誤差</th><th>従来誤差</th></tr>{rows}</table>{audio}<p>VSCO 2 CE (CC0)。<a href="results.json">全試行記録</a> · <a href="../brass-72/">7.2</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
