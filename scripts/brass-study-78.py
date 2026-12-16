"""7.8 lip-mass/damping factorial experiment; same bore as 7.7 preferred sounds."""
from pathlib import Path
import json, subprocess, tempfile, wave
import numpy as np
from scipy.signal import resample_poly, find_peaks, correlate
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-78';OUT.mkdir(parents=True,exist_ok=True)
P=json.loads((ROOT/'experiments/brass-77/results.json').read_text(encoding='utf-8'))
BASE=P['base']['config'];RATE=96000
MASSES=[100,85,70,55,40];QS=[8,12,16,20]
def run(cases,work):
    inp=work/'input.json'
    inp.write_text(json.dumps(dict(cases=cases,folder=work.as_posix())),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-77.mjs'),str(inp)],check=True)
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
with tempfile.TemporaryDirectory() as d:
    work=Path(d)
    cases=[dict(id=f'm{m}-q{q}',config=dict(BASE,mu=BASE['mu']*m/100,Ql=q,rate=RATE)) for m in MASSES for q in QS]
    stats=run(cases,work);assert len(stats)==20
    results=[];samples={}
    for case,s in zip(cases,stats):
        ident=case['id'];m,q=map(int,ident[1:].replace('-q',' ').split())
        row=dict(id=ident,mass_percent=m,Q=q,config=case['config'])
        if 'error' in s:
            row.update(status='unstable',error=s['error']);results.append(row);continue
        x=read(work,ident,'audio');p=read(work,ident,'pressure')
        a=metrics(x,RATE)
        valid=a['hz'] is not None and a['sustain_rms']>1 and a['correlation']>.8
        row.update(status='periodic' if valid else 'nonperiodic',metrics=a,max_pressure=float(np.max(abs(p))),peak_aperture_mm=float(np.max(read(work,ident,'aperture'))*1000))
        # Compare physical source pressure at double integration rate; radiation proxy
        # has a sample-rate-dependent filter in 7.6, so do not use its amplitude as convergence evidence.
        if valid:
            ident2=ident+'-192k'
            hi=run([dict(id=ident2,config=dict(case['config'],rate=192000))],work)[0]
            if 'error' in hi:row['refinement_error']=hi['error']
            else:
                ph=read(work,ident2,'pressure')
                h1,c1=fundamental(p[int(.24*RATE):int(.42*RATE)],RATE)
                h2,c2=fundamental(ph[int(.24*192000):int(.42*192000)],192000)
                r1=rms(p[int(.24*RATE):int(.42*RATE)])
                r2=rms(ph[int(.24*192000):int(.42*192000)])
                row['refinement']=dict(frequency_96k=h1,frequency_192k=h2,pitch_difference_cents=float(1200*np.log2(h2/h1)) if h1 and h2 else None,pressure_rms_relative_difference=abs(r2-r1)/max(r2,1e-10))
            samples[ident]=x
        results.append(row)
        print(ident,row['status'],a['hz'],a['centroid'],flush=True)
    # Verify the three previously published conditions against original model diagnostics.
    for ident,previous in [('m100-q8','reference'),('m70-q8','mass-low'),('m100-q12','damping-high')]:
        row=next(r for r in results if r['id']==ident)
        assert row['status']=='periodic',ident
        old=next(c for c in P['clips'] if c['id']==previous)
        # Centroid computation differs here; confirm time-domain RMS against exact previous render.
        oldcase=next(c for c in P['cases'] if c['id']==previous)
        newcase=next(c for c in stats if c['id']==ident)
        assert abs(newcase['rms']-oldcase['rms'])<.01,(ident,newcase['rms'],oldcase['rms'])
    norm={k:x/max(rms(x),1e-10) for k,x in samples.items()}
    gain=min(.12,.94/max(np.max(abs(x)) for x in norm.values()))
    for ident,x in norm.items():wav(OUT/f'{ident}.wav',x,gain)
    result=dict(status='complete',base=BASE,masses=MASSES,Q_values=QS,results=results,clips=list(samples),notes='Fixed lip resonance frequency; reducing mu also reduces absolute stiffness and damping in this formulation. Synthetic bore, no pitch correction, RMS matched audio.')
    (OUT/'results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    labels={'m100-q8':'基準','m70-q8':'好評：質量70%','m100-q12':'好評：Q=12','m70-q12':'組み合わせ'}
    def cell(r):
        ident=r['id'];label=labels.get(ident,'')
        if ident not in samples:return f'<td><b>{ident}</b><p>安定発振未確認</p></td>'
        a=r['metrics'];h=a['hz'];ref=r.get('refinement',{})
        drift=ref.get('pitch_difference_cents')
        d='未確認' if drift is None else f'{drift:+.1f} cent'
        return f'<td><b>{label or ident}</b><p>{h:.1f} Hz / 重心 {a["centroid"]:.0f} Hz<br>刻み比較 {d}</p><audio controls preload="none" src="{ident}.wav"></audio><a href="{ident}.wav">WAV</a></td>'
    rows=''.join(f'<tr><th>{m}%</th>'+''.join(cell(next(r for r in results if r['mass_percent']==m and r['Q']==q)) for q in QS)+'</tr>' for m in MASSES)
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 7.8</title><style>body{{font:16px system-ui;max-width:1200px;margin:auto;padding:16px;background:#f4f6fa;color:#182b40}}table{{border-collapse:collapse;min-width:950px;width:100%}}td,th{{padding:10px;border:1px solid #ccd5df;background:white;text-align:left;vertical-align:top}}audio{{width:100%;min-width:160px}}.scroll{{overflow-x:auto}}</style><h1>7.8 唇の有効質量 × Q値</h1><p>392 Hz・9000 Paの7.7基準から質量5段階×Q値4段階を比較。合成時の音程補正なし。RMS統一。固定した固有振動数のため、有効質量に伴って剛性と絶対減衰係数も変化します。実測管形状・人体の奏法とは未対応です。</p><p>安定した周期性を確認した音源 {len(samples)}/20。各音は0.5秒。表は横スクロールできます。</p><div class="scroll"><table><tr><th>質量</th>{''.join(f'<th>Q={q}</th>' for q in QS)}</tr>{rows}</table></div><p><a href="results.json">倍音・発音・数値精度の全記録</a> · <a href="../brass-77/">7.7</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
    print('Completed',len(samples),'periodic clips',flush=True)
