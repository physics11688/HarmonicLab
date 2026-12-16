"""8.4 medial contraction, central aperture and sealed sides."""
from pathlib import Path
import json, subprocess, tempfile, wave, shutil, html, sys
import numpy as np
from scipy.signal import resample_poly, find_peaks, correlate
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-84'
RATE=96000
def run(cases,work):
    inp=work/'input.json'
    inp.write_text(json.dumps(dict(cases=cases,folder=work.as_posix())),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-84.mjs'),str(inp)],check=True)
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


# Three successful 8.2 configurations are retained without changing material or geometry.
BASES={'short':dict(length=.002),'soft':dict(peripheral=2,central=.25),'lowloss':dict(supportDamping=.03,apertureCells=6)}
cases=[]
for name,base in BASES.items():
    for mix in [0,.1,.25,.5,.75,1.]:
        cases.append(dict(id=f'{name}-m{int(mix*100)}',config=dict(rate=RATE,seconds=.5,activeMix=mix,**base)))
    for mix in [0,.25]:
        for damp in [.5,1.5]:
            cases.append(dict(id=f'{name}-m{int(mix*100)}-loss{int(damp*100)}',config=dict(rate=RATE,seconds=.5,activeMix=mix,globalDamping=35*damp,**base)))
assert len(cases)==30

def coherence(x,rate,hz):
    # Relative harmonic phase removes the common fundamental phase (time-origin dependent).
    # This describes periodicity and phase stability, not a validated perceptual quality metric.
    if not hz or hz<=0:return None
    y=x[int(.24*rate):int(.42*rate)]
    period=rate/hz
    # Fit frequency across the sustained region, then use 8-period windows.
    from scipy.optimize import minimize_scalar
    t=np.arange(len(y))/rate;w=np.hanning(len(y))
    opt=minimize_scalar(lambda f:-abs(np.dot(y*w,np.exp(-2j*np.pi*f*t)))**2,bounds=(hz*.995,hz*1.005),method='bounded')
    f=float(opt.x)
    n=int(round(8*rate/f));hop=max(1,n//2)
    hs=np.arange(1,min(24,int(12000/f))+1)
    tt=np.arange(n)/rate;win=np.hanning(n);basis=np.exp(-2j*np.pi*hs[:,None]*f*tt)
    Z=np.asarray([basis@(y[k:k+n]*win) for k in range(0,len(y)-n+1,hop)])
    if len(Z)<2:return None
    power=np.mean(abs(Z)**2,axis=0);weights=power/max(power.sum(),1e-30)
    phi=np.angle(Z)-hs[None,:]*np.angle(Z[:,0,None])
    lock=abs(np.mean(np.exp(1j*phi),axis=0))
    relative=(abs(Z)/np.maximum(abs(Z[:,0,None]),1e-20))
    env=np.mean(relative,axis=0)
    # Spectral residual outside harmonic bands. This includes leakage and subharmonics.
    spec=abs(np.fft.rfft(y*w))**2;freq=np.fft.rfftfreq(len(y),1/rate)
    band=(freq>=80)&(freq<=12000);harm=np.zeros(len(freq),bool)
    for k in hs:harm|=abs(freq-k*f)<=max(25,k*f*.003)
    residual=float(spec[band&~harm].sum()/max(spec[band].sum(),1e-30))
    # Period-aligned correlation using interpolation and the refined fundamental period.
    grid=np.arange(len(y)-int(np.ceil(rate/f)));a=y[grid];b=np.interp(grid+rate/f,np.arange(len(y)),y)
    cycle=float(np.dot(a,b)/max(np.linalg.norm(a)*np.linalg.norm(b),1e-30))
    return dict(fitted_hz=f,phase_lock_weighted=float(np.dot(weights,lock)),phase_lock=lock.tolist(),relative_harmonic_amplitude=env.tolist(),harmonic_amplitude_cv=(np.std(relative,axis=0)/np.maximum(env,1e-20)).tolist(),nonharmonic_energy_fraction=residual,cycle_correlation=cycle,windows=len(Z))

def attack_harmonics(x,rate,hz):
    if not hz:return []
    n=int(.025*rate);hop=int(.005*rate);hs=np.arange(1,min(24,int(12000/hz))+1)
    basis=np.exp(-2j*np.pi*hs[:,None]*hz*np.arange(n)[None,:]/rate);w=np.hanning(n)
    return [dict(t_ms=1000*(i+n/2)/rate,amplitudes=(2*abs(basis@(x[i:i+n]*w))/w.sum()).tolist()) for i in range(0,min(int(.20*rate),len(x)-n),hop)]

def evaluate(c,s,work):
    row=dict(s)
    if 'error' in s:row['status']='unstable';return row,None
    d=s['diagnostics'];assert d['maxSealFlow']==0 and d['maxSideGap']<1e-12
    ident=c['id'];rate=c['config']['rate'];x=read(work,ident,'x');p=read(work,ident,'pressure')
    a=metrics(x,rate);sl=slice(int(.24*rate),int(.42*rate));u=read(work,ident,'apFlow');v=read(work,ident,'swept')
    valid=a['hz'] is not None and a['sustain_rms']>1 and a['correlation']>.8 and rms(p[sl]-p[sl].mean())>10
    row.update(status='periodic' if valid else 'no-sustained-tone',metrics=a,flow=dict(aperture_ac_rms=rms(u[sl]-u[sl].mean()),swept_ac_rms=rms(v[sl]-v[sl].mean()),mean_aperture=float(u[sl].mean())),volume_check='within-10-percent-rms' if d['volumeRmsError']<=.10 else 'excess-deformation')
    row['work_diagnostics']=dict(fluid_J=d['workFluid'],support_and_global_loss_J=d['workSupportLoss'],contact_loss_J=d['workContactLoss'],bore_J=d['workBore'],mean_kinetic_J=d['meanKinetic'],mean_elastic_J=d['meanElastic'],window_seconds=d['workWindow'])
    # These are separate work terms, not a proven closed energy budget. Tied contact and flow approximations may introduce residuals.
    if valid:
        row['coherence']=coherence(x,rate,a['hz'])
        row['attack_harmonics']=attack_harmonics(x,rate,a['hz'])
    return row,x if valid else None
def write_wav(path,x,rate):
    y=resample_poly(x,1,rate//48000);g=min(.06/max(rms(y),1e-10),.94/max(np.max(abs(y)),1e-10))
    with wave.open(str(path),'wb') as w:
        w.setparams((1,2,48000,0,'NONE','not compressed'));w.writeframes(np.round(y*g*32767).astype('<i2').tobytes())
def shard(k):
    dest=OUT/f'shard-{k}';dest.mkdir(parents=True,exist_ok=True)
    subset=cases[k::3];rows=[];clips=[]
    with tempfile.TemporaryDirectory() as d:
        work=Path(d);stats=run(subset,work);assert len(stats)==len(subset)
        for c,s in zip(subset,stats):
            r,x=evaluate(c,s,work);rows.append(r)
            if x is not None and c['id']!='no-feedback':write_wav(dest/(c['id']+'.wav'),x,RATE);clips.append(c['id'])
        valid=[r for r in rows if not r.get('error') and r['id']!='no-feedback']
        valid.sort(key=lambda r:(r['status']!='periodic',-r['metrics']['sustain_rms']))
        if valid:
            r=valid[0];ident=r['id'];base=r['config']
            more=[dict(id=ident+'-fine-time',config=dict(base,rate=192000)),dict(id=ident+'-motion',config=dict(base,frames=True))]
            checks=run(more,work);r['checks']=[]
            for c,s in zip(more,checks):
                a,x=evaluate(c,s,work);r['checks'].append(a)
                if c['id'].endswith('-motion') and not s.get('error'):
                    shutil.copyfile(work/(c['id']+'-frames.json'),dest/(c['id']+'.json'))
                elif x is not None:write_wav(dest/(c['id']+'.wav'),x,192000);clips.append(c['id'])
    (dest/'result.json').write_text(json.dumps(dict(rows=rows,clips=clips),indent=2,allow_nan=False),encoding='utf-8')
def aggregate():
    rows=[];clips=[]
    for k in range(3):
        dest=OUT/f'shard-{k}';j=json.loads((dest/'result.json').read_text(encoding='utf-8'));rows+=j['rows'];clips+=j['clips']
        for p in dest.iterdir():
            if p.name!='result.json':shutil.copyfile(p,OUT/p.name)
        shutil.rmtree(dest)
    order={c['id']:i for i,c in enumerate(cases)}
    rows.sort(key=lambda r:order[r['id']])
    assert len(rows)==30 and len({r['id'] for r in rows})==30
    result=dict(status='complete',cases=rows,clips=clips,limitations='Continuation from 8.2 to spatially varying ramped active strain. Reduced hydraulic flow retained, not dynamic 3D CFD. Relative harmonic phase stability and nonharmonic energy are diagnostic measures, not validated listener ratings. No pitch correction or audio blending.')
    (OUT/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    def section(r):
        id=r['id'];a=r.get('metrics',{});d=r.get('diagnostics',{});hz=a.get('hz');f='なし' if hz is None else f'{hz:.1f} Hz'
        audio=f'<audio controls preload="none" src="{id}.wav"></audio>' if id in clips else ''
        extra=''.join(f'<p>{html.escape(c["id"])}: {html.escape(c.get("error",c.get("status","")))}</p>'+ (f'<audio controls preload="none" src="{c["id"]}.wav"></audio>' if c['id'] in clips else '')+(f'<a href="{c["id"]}.json">3D節点時系列</a>' if (OUT/(c['id']+'.json')).exists() else '') for c in r.get('checks',[]))
        diag='' if not d else f'<p>中央幅 {d["apertureWidth"]*1000:.2f} mm / 平均開口面積 {d["meanArea"]*1e6:.2f} mm² / 体積RMS相対誤差 {100*d["volumeRmsError"]:.1f}% / 脇の流量 {d["maxSealFlow"]:.1g}</p>'
        work=r.get('work_diagnostics',{})
        en='' if not work else f'<p>流体→組織の仕事 {work["fluid_J"]*1000:.4g} mJ / 支持・減衰損失 {work["support_and_global_loss_J"]*1000:.4g} mJ / 平均運動エネルギー {work["mean_kinetic_J"]*1000:.4g} mJ</p>'
        co=r.get('coherence') or {}
        coh='' if not co else f'<p>倍音相対位相安定度 {co["phase_lock_weighted"]:.4f} / 非調和成分 {100*co["nonharmonic_energy_fraction"]:.2f}% / 周期相関 {co["cycle_correlation"]:.4f}</p>'
        return f'<section><b>{id}</b><p>{r["status"]} / {f} / {html.escape(r.get("error",""))}</p>{diag}{en}{coh}{audio}{extra}</section>'
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 8.4</title><style>body{{font:16px system-ui;max-width:900px;margin:auto;padding:16px;background:#f4f6fa;color:#182b40}}section{{background:white;padding:12px;margin:10px 0;border-radius:8px}}audio{{width:100%}}</style><h1>8.4 音のまとまりと能動ひずみの段階的統合</h1><p>8.2の成功条件3種類を保持し、能動ひずみの混合率を0から100%まで変える30条件。混合するのは物理モデルであり、音源ではない。倍音の相対位相、周期相関、非調和成分、発音時の倍音成長を記録。聴感評価との対応は未検証。</p><p><a href="../brass-82/">8.2基準音源</a></p><p>音源 {len(clips)} 本（時間刻み比較を含む）。<a href="../brass-79/q14.wav">旧基準音</a></p>{''.join(section(r) for r in rows)}<p><a href="results.json">全結果</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
    print('8.4 periodic',sum(r['status']=='periodic' for r in rows),'clips',len(clips))
if __name__=='__main__':
    if sys.argv[1]=='aggregate':aggregate()
    else:shard(int(sys.argv[1]))