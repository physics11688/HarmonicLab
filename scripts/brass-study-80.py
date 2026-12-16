"""8.0 feasibility: spatial elastic lattice and moving-wall reduced flow."""
from pathlib import Path
import json, subprocess, tempfile, wave, shutil, html
import numpy as np
from scipy.signal import resample_poly, find_peaks, correlate
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-80';OUT.mkdir(parents=True,exist_ok=True)
RATE=96000
def run(cases,work):
    inp=work/'input.json'
    inp.write_text(json.dumps(dict(cases=cases,folder=work.as_posix())),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-80.mjs'),str(inp)],check=True)
    return json.loads((work/'stats.json').read_text(encoding='utf-8'))
def read(work,id,key):
    x=np.fromfile(work/f'{id}-{key}.f32',dtype='<f4').astype(float)
    assert np.isfinite(x).all() and len(x)>0
    return x
def rms(x):return float(np.sqrt(np.mean(x*x)))
def fundamental(x,rate):
    # Wide pitch search; avoid forcing the measured f0 into a 392 Hz neighborhood.
    z=x-x.mean()
    ac=correlate(z,z,mode='full',method='fft')[len(z)-1:]
    e=np.r_[0,np.cumsum(z*z)]
    lags=np.arange(int(rate/1600),min(len(z)//3,int(rate/100)))
    a=ac[lags]/np.sqrt(np.maximum(e[len(z)-lags]*(e[-1]-e[lags]),1e-20))
    pk,_=find_peaks(a)
    if not len(pk):return None,None
    good=pk[a[pk]>=max(.65,.94*a[pk].max())]
    if not len(good):return None,None
    k=int(good[0]);d=.5*(a[k-1]-a[k+1])/(a[k-1]-2*a[k]+a[k+1]+1e-20)
    return float(rate/(lags[k]+np.clip(d,-.5,.5))),float(a[k])
def metrics(x,rate):
    y=x[int(.24*rate):int(.42*rate)]
    hz,corr=fundamental(y,rate)
    t=np.arange(len(y))/rate;n=2**int(np.ceil(np.log2(len(y)*2)))
    spec=abs(np.fft.rfft((y-y.mean())*np.hanning(len(y)),n))**2
    f=np.fft.rfftfreq(n,1/rate);mask=f<=12000
    energy=max(spec[mask].sum(),1e-20)
    centroid=float(np.dot(f[mask],spec[mask])/energy)
    h=[]
    if hz:
        for k in range(1,25):
            if k*hz+25>12000:break
            h.append(float(10*np.log10(max(spec[abs(f-k*hz)<=max(20,k*hz*.004)].sum()/energy,1e-10))))
    blocks=x[:len(x)//(rate//100)*(rate//100)].reshape(-1,rate//100)
    env=np.sqrt(np.mean(blocks**2,axis=1));level=float(np.median(env[24:42]))
    a=np.flatnonzero(env>=level*.1);b=np.flatnonzero(env>=level*.9)
    attack=float((b[0]-a[0])*10) if len(a) and len(b) else None
    # Check stability in two halves; report, do not tune or correct.
    first,_=fundamental(y[:len(y)//2],rate);last,_=fundamental(y[len(y)//2:],rate)
    drift=float(1200*np.log2(last/first)) if first and last else None
    return dict(hz=hz,correlation=corr,centroid=centroid,harmonics_db=h,sustain_rms=rms(y),attack_ms=attack,drift_cents=drift,high_band_fraction=float(spec[(f>=2000)&mask].sum()/energy))
def wav(path,x,gain):
    y=resample_poly(x,1,2)*gain
    with wave.open(str(path),'wb') as w:
        w.setparams((1,2,48000,0,'NONE','not compressed'));w.writeframes(np.round(np.clip(y,-.98,.98)*32767).astype('<i2').tobytes())

cases=[]
def add(id,**kw):
    cases.append(dict(id=id,config=dict(rate=RATE,seconds=.5,**kw)))
for e in [18000,30000,60000]:
    for f in [250,400]:
        for s in [0,.06]:
            add(f'e{e}-f{f}-s{int(s*100)}',E=e,foundation=f,stretch=s)
add('low-pressure',pressure=4500)
add('high-pressure',pressure=11000)
add('short-channel',length=.002)
add('long-channel',length=.005)
add('symmetric',asymmetry=1)
add('no-feedback',feedback=False)
with tempfile.TemporaryDirectory() as d:
    work=Path(d)
    stats=run(cases,work);assert len(stats)==len(cases)
    rows=[];samples={}
    for c,s in zip(cases,stats):
        row=dict(s);ident=c['id']
        if 'error' in s:row['status']='unstable';rows.append(row);continue
        x=read(work,ident,'x');p=read(work,ident,'pressure')
        a=metrics(x,RATE)
        # Need sustained periodic acoustic pressure, not merely a transient.
        valid=a['hz'] is not None and a['sustain_rms']>1 and a['correlation']>.8 and rms(p[int(.24*RATE):int(.42*RATE)])>10
        row.update(status='periodic' if valid else 'no-sustained-tone',metrics=a)
        u=read(work,ident,'apFlow');v=read(work,ident,'swept');sl=slice(int(.24*RATE),int(.42*RATE))
        row['flow']=dict(aperture_ac_rms=rms(u[sl]-u[sl].mean()),swept_ac_rms=rms(v[sl]-v[sl].mean()),mean_aperture=float(u[sl].mean()))
        if valid:samples[ident]=x
        rows.append(row)
    # No fabricated replacement tone when a new model fails.
    candidates=[r for r in rows if r['status']=='periodic' and r['id']!='no-feedback']
    candidates.sort(key=lambda r:abs(r['metrics']['hz']-392))
    selected=candidates[:3]
    for r in selected:
        ident=r['id'];c=r['config']
        more=[dict(id=ident+'-fine-time',config=dict(c,rate=192000)),dict(id=ident+'-fine-space',config=dict(c,nx=5,nz=9)),dict(id=ident+'-motion',config=dict(c,frames=True))]
        checks=run(more,work)
        r['checks']=[]
        for a in checks:
            if 'error' not in a:
                xx=read(work,a['id'],'x');a['metrics']=metrics(xx,a['config']['rate'])
                if a['id'].endswith('-motion'):shutil.copyfile(work/(a['id']+'-frames.json'),OUT/(ident+'-motion.json'))
                elif a['metrics']['hz'] and a['metrics']['correlation']>.8:samples[a['id']]=xx
            r['checks'].append(a)
    # Listen to genuine simulated periodic cases, normalized only for playback.
    if samples:
        norm={k:x/max(rms(x),1e-10) for k,x in samples.items()}
        gain=min(.12,.94/max(np.max(abs(x)) for x in norm.values()))
        for k,x in norm.items():
            rate=192000 if k.endswith('-fine-time') else RATE
            y=resample_poly(x,1,rate//48000)*gain
            with wave.open(str(OUT/f'{k}.wav'),'wb') as w:
                w.setparams((1,2,48000,0,'NONE','not compressed'));w.writeframes(np.round(np.clip(y,-.98,.98)*32767).astype('<i2').tobytes())
    result=dict(status='complete',cases=rows,clips=list(samples),selected=[r['id'] for r in selected],limitations='3-D spring lattice, projected strip flow with moving-wall continuity; not 3-D fluid CFD, FEM, calibrated soft tissue or measured geometry; approximate face traction and near-closure regularization; synthetic bore.')
    (OUT/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    def section(r):
        ident=r['id'];a=r.get('metrics',{});hz=a.get('hz');f='なし' if hz is None else f'{hz:.1f} Hz'
        audio=f'<audio controls preload="none" src="{ident}.wav"></audio>' if ident in samples else ''
        extra=''.join(f'<p>{html.escape(c["id"])}：{html.escape(c.get("error",str(c.get("metrics",{}).get("hz"))))}</p>'+ (f'<audio controls preload="none" src="{c["id"]}.wav"></audio>' if c['id'] in samples else '') for c in r.get('checks',[]))
        motion=f'<a href="{ident}-motion.json">3D節点時系列</a>' if (OUT/(ident+'-motion.json')).exists() else ''
        return f'<section><b>{ident}</b><p>{r["status"]} / {f} / {html.escape(r.get("error",""))}</p>{audio}{extra}{motion}</section>'
    sections=''.join(section(r) for r in rows)
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 8.0</title><style>body{{font:16px system-ui;max-width:900px;margin:auto;padding:16px;background:#f4f6fa;color:#182b40}}section{{background:white;padding:12px;margin:10px 0;border-radius:8px}}audio{{width:100%}}</style><h1>8.0 立体唇モデルの成立性</h1><p>上唇・下唇の独立した3D弾性格子、口角境界変位、有限長流路、壁運動による流量と前後運動による掃引流量。空気は幅方向に分割した非定常縮約モデルであり、完全な3D CFDではありません。人体形状・材料は未校正。</p><p>周期発振 {len(candidates)}/{len(rows)-1} 条件（帰還なし対照を除く）。不成立も掲載。音程補正なし。時間・空間刻み比較は候補3件まで。</p><p><a href="../brass-79/q14.wav">旧7.9基準音（別モデル）</a></p>{sections}<p><a href="results.json">全診断結果</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
    print('8.0 result',len(candidates),'periodic cases;',len(samples),'clips',flush=True)
