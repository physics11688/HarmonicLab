"""7.9 controlled physical-source ablations around the listener's preferred region."""
from pathlib import Path
import json, subprocess, tempfile, wave, html
import numpy as np
from scipy.signal import resample_poly, find_peaks, correlate
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-79';OUT.mkdir(parents=True,exist_ok=True)
P=json.loads((ROOT/'experiments/brass-78/results.json').read_text(encoding='utf-8'))
REF=next(r['config'] for r in P['results'] if r['id']=='m70-q12')
BASE=dict(REF,Ql=14)
RATE=96000
def run(cases,work):
    inp=work/'input.json'
    inp.write_text(json.dumps(dict(cases=cases,folder=work.as_posix())),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-79.mjs'),str(inp)],check=True)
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
def add(id,label,group,**change):
    cases.append(dict(id=id,label=label,group=group,config=dict(BASE,**change)))
add('q12','7.8 好評：質量70%・Q12','基準',Ql=12)
add('q14','新基準：質量70%・Q14','基準')
add('q16','7.8 好評：質量70%・Q16','基準',Ql=16)
for pct in [90,95,105,110]:
    add('resonance-'+str(pct),f'唇の固有振動数 {pct}%','固有振動数',lip=BASE['lip']*pct/100)
for gap in [40,70,130,180]:
    add('gap-'+str(gap),f'初期開口 {gap} µm','初期開口',h0=gap*1e-6)
for width in [8,10,14,16]:
    add('width-'+str(width),f'有効開口幅 {width} mm','開口幅',width=width*.001)
for attack in [15,25,65,90]:
    add('attack-'+str(attack),f'口腔圧の立ち上がり {attack} ms','呼気圧立ち上がり',attack=attack*.001)
add('attack-smooth','滑らかな圧力立ち上がり 45 ms','呼気圧立ち上がり',smoothAttack=True)
for freq in [1200,2400]:
    for damping in [.25,.75]:
        add(f'contact-{freq}-{int(damping*100)}',f'弾性接触 {freq} Hz・減衰比 {damping}','接触力学',contactHz=freq,contactZeta=damping)
# Contact frequency is a penalty-model parameter, not lip playing resonance.
add('combo-narrow','組合せ：狭い開口＋短い立ち上がり','組合せ',h0=.00007,width=.010,attack=.025)
add('combo-resonance','組合せ：固有振動数95%＋短い立ち上がり','組合せ',lip=BASE['lip']*.95,attack=.025)
add('combo-contact','組合せ：弾性接触＋短い立ち上がり','組合せ',contactHz=2400,contactZeta=.75,attack=.025)
assert len(cases)==27
with tempfile.TemporaryDirectory() as d:
    work=Path(d)
    stats=run(cases,work);assert len(stats)==len(cases)
    # Exact compatibility of old and new engines at zero compliant-contact setting.
    oldinput=work/'old.json'
    oldinput.write_text(json.dumps(dict(cases=[dict(id='old-q12',config=REF)],folder=work.as_posix())),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-77.mjs'),str(oldinput)],check=True)
    assert np.array_equal(read(work,'q12','audio'),read(work,'old-q12','audio'))
    print('7.8 exact waveform compatibility passed',flush=True)
    rows=[];samples={}
    # Only stable periodic variants are eligible for a listening comparison.
    for c,s in zip(cases,stats):
        ident=c['id'];r=dict(c)
        if 'error' in s:r.update(status='unstable',error=s['error']);rows.append(r);continue
        x=read(work,ident,'audio');p=read(work,ident,'pressure')
        a=metrics(x,RATE)
        valid=a['hz'] is not None and a['sustain_rms']>1 and a['correlation']>.8
        r.update(status='periodic' if valid else 'nonperiodic',metrics=a,contact_fraction=s['contactFraction'],virtual_overlap_mm=s['maxOverlap']*1000,max_pressure=float(np.max(abs(p))))
        if valid:
            hiid=ident+'-192k'
            hi=run([dict(id=hiid,config=dict(c['config'],rate=192000))],work)[0]
            if 'error' in hi:r['refinement_error']=hi['error']
            else:
                ph=read(work,hiid,'pressure');u=p[int(.24*RATE):int(.42*RATE)];v=ph[int(.24*192000):int(.42*192000)]
                h1,_=fundamental(u,RATE);h2,_=fundamental(v,192000)
                r['refinement']=dict(pitch_difference_cents=float(1200*np.log2(h2/h1)) if h1 and h2 else None,pressure_rms_relative_difference=abs(rms(v)-rms(u))/max(rms(v),1e-10),contact_fraction_192k=hi['contactFraction'])
            samples[ident]=x
        rows.append(r)
        print(ident,r['status'],a['hz'],a['centroid'],'contact fraction',s['contactFraction'],flush=True)
    assert all(k in samples for k in ['q12','q14','q16'])
    norm={k:x/max(rms(x),1e-10) for k,x in samples.items()}
    gain=min(.12,.94/max(np.max(abs(x)) for x in norm.values()))
    for k,x in norm.items():wav(OUT/f'{k}.wav',x,gain)
    result=dict(status='complete',base=BASE,results=rows,clips=list(samples),notes='Same synthetic bore as 7.8. Contact is a unilateral spring-dashpot penalty approximation. No claim of physiological calibration. 96k/192k convergence of pressure, not sample-rate-dependent radiation amplitude. No pitch correction.')
    (OUT/'results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    def section(r):
        label=html.escape(r['label']);ident=r['id']
        if ident not in samples:return f'<section><b>{label}</b><p>周期発振未確認</p></section>'
        a=r['metrics'];ref=r.get('refinement',{});d=ref.get('pressure_rms_relative_difference')
        convergence='未確認' if d is None else f'{100*d:.2f}%'
        return f'<section><b>{label}</b><p>{a["hz"]:.1f} Hz・重心 {a["centroid"]:.0f} Hz・2 kHz以上 {100*a["high_band_fraction"]:.2f}%<br>接触 {100*r["contact_fraction"]:.1f}%・圧力RMS刻み差 {convergence}</p><audio controls preload="none" src="{ident}.wav"></audio><a href="{ident}.wav">WAV</a></section>'
    groups=''.join(f'<h2>{group}</h2><div class="grid">'+''.join(section(r) for r in rows if r['group']==group)+'</div>' for group in dict.fromkeys(r['group'] for r in rows))
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 7.9</title><style>body{{font:16px system-ui;max-width:1100px;margin:auto;padding:16px;background:#f4f6fa;color:#182b40}}.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(270px,1fr));gap:10px}}section{{background:white;padding:12px;border-radius:9px}}audio{{width:100%}}p{{font-size:14px}}</style><h1>7.9 唇の物理パラメータ比較</h1><p>質量70%・Q14を新基準とした27条件。各音0.5秒、RMS統一、音程補正なし。管と放射は従来の仮定値。接触モデルは仮の片側ばね・ダンパで人体の実測値ではありません。接触が0%の場合、その条件で接触モデルは作動していません。周期発振 {len(samples)}/27。</p>{groups}<p><a href="results.json">全結果</a> · <a href="../brass-78/">7.8</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
    print('Complete',len(samples),'of',len(cases),flush=True)
