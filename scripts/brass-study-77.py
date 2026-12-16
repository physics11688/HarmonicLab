"""7.7 physical-model ablations, using idealized 1-D bore; no recording fitting."""
from pathlib import Path
import json, subprocess, tempfile
import numpy as np
from scipy.signal import find_peaks, peak_widths, resample_poly
from scipy.optimize import nnls
from scipy.fft import next_fast_len
import wave
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-77';OUT.mkdir(parents=True,exist_ok=True)
P=json.loads((ROOT/'experiments/brass-76/results.json').read_text(encoding='utf-8'))
BASE=next(c['config'] for c in P['choices'] if c['id']=='392-9000')
RATE=96000; C=343.; RHO=1.2; BETA=1.2; NU=1.5e-5; PR=.71; GAMMA=1.4
# Generic axisymmetric test horn; not measured, not copied from private solver.
L=1.4; R0=.00585; RB=.060
def radius(x):
    x=np.asarray(x)
    # Idealized mouthpiece cup, throat transition, cylindrical bore, flaring bell.
    return np.interp(x,[0,.018,.032,.05,1.02,1.12,1.20,1.27,1.33,1.37,1.4],
                     [.008,.008,.0027,R0,R0,.007,.010,.017,.029,.045,RB])
def transfer(freq,segments=280):
    # e^(i omega t) convention: complex wavenumber k = omega/c - i alpha.
    f=np.asarray(freq,dtype=float); w=2*np.pi*f; dx=L/segments
    # Passive first-order approximation to unflanged radiation, matching low-ka end correction.
    zc=RHO*C/(np.pi*RB**2); s=1j*w*.6133*RB/C
    zrad=zc*s/(1+s)
    p=zrad.copy();u=np.ones_like(p)
    for a in radius((np.arange(segments)+.5)*dx)[::-1]:
        z=RHO*C/(np.pi*a*a)
        alpha=(1+(GAMMA-1)/np.sqrt(PR))*np.sqrt(NU*w/2)/(a*C)
        # Approximate boundary layer correction; not full thermoviscous propagation.
        k=w/C+alpha-1j*alpha
        co=np.cos(k*dx);si=1j*np.sin(k*dx)
        p,u=co*p+z*si*u,si*p/z+co*u
    return p/u,1/u
def modal_basis(f,peaks,q):
    w=2*np.pi*f[:,None];wn=2*np.pi*peaks[None,:];a=wn/q[None,:]
    return 1j*a*w/(wn**2-w**2+1j*a*w)
def modes_from_shape():
    f=np.arange(20.,8501.,2.);z,h=transfer(f)
    assert np.isfinite(z).all() and z.real.min()>-1e-4
    # Fit positive resistances; centers and widths estimated from impedance maxima.
    mag=np.abs(z);ix,_=find_peaks(mag,prominence=max(mag)*.003,distance=24)
    widths=peak_widths(mag,ix,rel_height=.5)[0]*2
    assert len(ix)>=6
    peaks=f[ix];q=np.clip(peaks/np.maximum(widths,2),3,180)
    A=modal_basis(f,peaks,q)
    weight=1/np.maximum(mag,np.quantile(mag,.6))
    coef,_=nnls(np.vstack([(A*weight[:,None]).real,(A*weight[:,None]).imag]),np.r_[(z*weight).real,(z*weight).imag],maxiter=20*len(ix))
    fit=A@coef
    err=float(np.linalg.norm((fit-z)*weight)/np.linalg.norm(z*weight))
    modes=[dict(frequency=float(a),Q=float(b),resistance=float(c),radiation=1.) for a,b,c in zip(peaks,q,coef) if c>100]
    assert len(modes)>=4
    z2,_=transfer(f,560)
    griderr=float(np.linalg.norm(z-z2)/np.linalg.norm(z2))
    # Compact data for checking how accurately the geometry was fit.
    (OUT/'impedance.json').write_text(json.dumps(dict(frequency=f[::2].tolist(),real=z.real[::2].tolist(),imag=z.imag[::2].tolist(),fit_real=fit.real[::2].tolist(),fit_imag=fit.imag[::2].tolist(),modes=modes,relative_weighted_error=err,grid_relative_error=griderr,geometry={'x_m':np.linspace(0,L,141).tolist(),'radius_m':radius(np.linspace(0,L,141)).tolist()}),allow_nan=False),encoding='utf-8')
    print('Geometry mode fit',len(modes),'relative error',err,'grid error',griderr,flush=True)
    return modes,err,griderr
def run(cases,work):
    inp=work/'input.json';inp.write_text(json.dumps(dict(cases=cases,folder=work.as_posix())),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-77.mjs'),str(inp)],check=True)
    return json.loads((work/'stats.json').read_text(encoding='utf-8'))
def load(work,ident,key):
    x=np.fromfile(work/f'{ident}-{key}.f32',dtype='<f4').astype(float)
    assert np.isfinite(x).all() and len(x)>0
    return x
def filtered_radiation(flow):
    # Linear transfer from inlet flow to bell volume velocity; compact monopole approximation.
    n=next_fast_len(len(flow)*3)
    f=np.fft.rfftfreq(n,1/RATE);_,h=transfer(f)
    band=np.exp(-(f/6500)**6)
    H=1j*2*np.pi*f*RHO/(4*np.pi)*h*band
    return np.fft.irfft(np.fft.rfft(flow,n)*H,n)[:len(flow)]
def forward_wave(p,u):
    # Decompose only approximately at inlet; mean flow is removed, pressure in Pa.
    zc=RHO*C/(np.pi*radius(0.)**2)
    a=.5*(p+zc*u);a-=np.mean(a)
    return a
def propagate(a,nonlinear=True,dx=.01):
    # Retarded-time, outward-only weakly nonlinear wave, no reflections.
    # Conservative Rusanov flux for d p/dx + d[-beta p^2/(2 rho c^3)]/d tau=0.
    # Apply area scaling using p~S^(-1/2), plus approximate frequency-dependent loss.
    p=a.copy();f=np.fft.rfftfreq(len(p),1/RATE);w=2*np.pi*f
    steps=0
    for x in np.arange(0,L-1e-10,dx):
        h=min(dx,L-x);r=float(radius(x+.5*h))
        scale=float(radius(x)/radius(x+h));p*=scale
        alpha=(1+(GAMMA-1)/np.sqrt(PR))*np.sqrt(NU*w/2)/(r*C)
        if nonlinear:
            k=BETA/(RHO*C**3);sub=max(1,int(np.ceil(k*np.max(abs(p))*RATE*h/.65)))
            ds=h/sub;steps+=sub
            for j in range(sub):
                nxt=np.r_[p[1:],0.];prev=np.r_[0.,p[:-1]]
                # Flux differences; zero padding at ends, no circular advection.
                fr=-.25*k*(p*p+nxt*nxt)-.5*k*np.maximum(abs(p),abs(nxt))*(nxt-p)
                fl=-.25*k*(prev*prev+p*p)-.5*k*np.maximum(abs(prev),abs(p))*(p-prev)
                p-=ds*RATE*(fr-fl)
        p=np.fft.irfft(np.fft.rfft(p)*np.exp(-alpha*h),len(p))
    # A compact-source radiation proxy, not the same as the linear reflected bore.
    out=np.gradient(p)*RATE;out=np.fft.irfft(np.fft.rfft(out)*np.exp(-(f/6500)**6),len(p))
    assert np.isfinite(out).all()
    return out,steps
def analysis(x):
    y=x[int(.24*RATE):int(.42*RATE)];y=y-y.mean()
    rms=float(np.sqrt(np.mean(y*y)));n=32768
    p=np.abs(np.fft.rfft(y*np.hanning(len(y)),n))**2;f=np.fft.rfftfreq(n,1/RATE)
    total=max(p.sum(),1e-20)
    base=f[np.argmax(np.where((f>320)&(f<470),p,0))]
    bands=[float(10*np.log10(max(p[(f>=h*base-25)&(f<=h*base+25)].sum()/total,1e-10))) for h in range(1,17)]
    return dict(rms=rms,spectral_centroid=float(np.dot(f,p)/total),harmonics_db=bands,peak_frequency=float(base))
def wav(path,x,gain):
    y=resample_poly(x,1,2)*gain
    with wave.open(str(path),'wb') as w:
        w.setparams((1,2,RATE//2,0,'NONE','not compressed'))
        w.writeframes(np.round(np.clip(y,-.98,.98)*32767).astype('<i2').tobytes())
modes,fit_error,grid_error=modes_from_shape()
# Regression: passive impedance and linear propagation of zero.
assert np.max(abs(filtered_radiation(np.zeros(2048))))==0
z,steps=propagate(np.zeros(2048),True,.02);assert np.max(abs(z))==0
with tempfile.TemporaryDirectory() as d:
    work=Path(d)
    base=dict(BASE,rate=RATE)
    cases=[dict(id='reference',config=base)]
    for name,change in [('pressure-low',dict(pressure=6500)),('pressure-high',dict(pressure=11000)),('mass-low',dict(mu=base['mu']*.7)),('mass-high',dict(mu=base['mu']*1.35)),('gap-small',dict(h0=.000055)),('gap-large',dict(h0=.00016)),('damping-low',dict(Ql=5)),('damping-high',dict(Ql=12))]:
        cases.append(dict(id=name,config=dict(base,**change)))
    # Shape-based feedback: tune lip parameters, not impedance to the target.
    for lf in [275,300,325,350,375,400,425]:
        for mu in [1.1,2.5,4.0]:
            ident=f'geometry-{lf}-{mu}'
            cases.append(dict(id=ident,config=dict(base,lip=lf/base['f0'],mu=mu,modes=modes)))
    stats=run(cases,work)
    print('Physical cases',len(stats),'valid',sum('error' not in s for s in stats),flush=True)
    ref=next(s for s in stats if s['id']=='reference')
    assert 'error' not in ref and abs(ref['hz']-392.546836997901)<.01
    clips=[];samples={};diagnostics={}
    def add(ident,label,x,origin):
        if np.std(x)<1e-10:return
        a=analysis(x);samples[ident]=x
        clips.append(dict(id=ident,label=label,origin=origin,**a))
    x=load(work,'reference','audio');add('reference','7.6 基準：392 Hz / 9000 Pa',x,'reference')
    for s in stats:
        ident=s['id']
        if ident=='reference' or ident.startswith('geometry-') or 'error'in s:continue
        if s['rms']<1 or s['corr']<.65:continue
        add(ident,'唇・呼気パラメータ変更：'+ident,load(work,ident,'audio'),ident)
    valid=[s for s in stats if s['id'].startswith('geometry-') and 'error' not in s and s['rms']>1 and s['corr']>.65]
    # A failed geometry oscillator is a diagnostic, not a reason to mislabel its sound.
    valid.sort(key=lambda s:abs(s['cents']))
    if valid:
        best=valid[0];ident=best['id']
        p=load(work,ident,'pressure');u=load(work,ident,'flow')
        add('geometry-proxy','形状由来の共鳴：従来の放射近似',load(work,ident,'audio'),ident)
        add('geometry-radiation','形状由来の共鳴＋線形ベル伝達',filtered_radiation(u),ident)
        source=forward_wave(p,u);label='形状由来の発振'
    else:
        best=None
        p=load(work,'reference','pressure');u=load(work,'reference','flow')
        source=forward_wave(p,u);label='7.6の発振（形状由来の発振は未成立）'
    a,_=propagate(source,False);b,n=propagate(source,True);b2,n2=propagate(source,True,.005)
    convergence=float(np.linalg.norm(b-b2)/max(np.linalg.norm(b2),1e-10))
    add('forward-linear','進行波：線形（'+label+'）',a,best['id'] if best else 'reference')
    add('forward-nonlinear','進行波：非線形（'+label+'）',b,best['id'] if best else 'reference')
    # Gain-match listening clips; retain native RMS/pressure in diagnostics.
    norm={k:x/max(np.sqrt(np.mean(x*x)),1e-10) for k,x in samples.items()}
    g=min(.12,.94/max(np.max(abs(x)) for x in norm.values()))
    for k,x in norm.items():wav(OUT/f'{k}.wav',x,g)
    result=dict(status='complete',base=ref,geometry_choice=best,geometry_stable_count=len(valid),fit_error=fit_error,grid_error=grid_error,nonlinear_grid_error=convergence,nonlinear_steps=n,clips=clips,cases=stats)
    (OUT/'results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print('7.7 summary',json.dumps({k:v for k,v in result.items() if k not in ('cases','clips')}),flush=True)
    print('Audio spectral centroids',[(c['id'],round(c['spectral_centroid'])) for c in clips],flush=True)
    sections=''.join(f'<section><h2>{c["label"]}</h2><p>スペクトル重心 {c["spectral_centroid"]:.0f} Hz / 基音付近のピーク {c["peak_frequency"]:.1f} Hz</p><audio controls preload="none" src="{c["id"]}.wav"></audio></section>' for c in clips)
    note=('形状由来の安定発振：'+str(len(valid))+'条件。' if valid else '形状由来の安定発振は未成立。進行波比較には7.6の発振を使用。')
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 7.7</title><style>body{{font:16px system-ui;max-width:850px;margin:auto;padding:18px;background:#f4f6fa;color:#182b40}}section{{background:white;padding:14px;border-radius:10px;margin:14px 0}}audio{{width:100%}}</style><h1>7.7 金管音の物理要因を切り分ける</h1><p>7.6の392 Hz・9000 Paを基準に、唇の条件、理想化した管形状、放射、進行波の非線形伝搬を比較。各音のRMSを統一しています。</p><p>{note} インピーダンス近似誤差 {fit_error:.3f}、空間刻み比較 {grid_error:.3f}、非線形進行波刻み比較 {convergence:.3f}。実測形状・実測放射ではなく、進行波の非線形性は唇への帰還を含みません。</p>{sections}<p><a href="results.json">全計算結果</a> · <a href="impedance.json">形状・インピーダンス・モード</a> · <a href="../brass-76/">7.6</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
