"""Independent NESS brass reference, pinned upstream, same approximate geometry as OpenWInD."""
from pathlib import Path
import sys, json, subprocess, tempfile, shutil, math
import numpy as np
from scipy.signal import correlate,find_peaks,resample_poly
from scipy.io import wavfile
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments/ness-01'
FS=48000
def stats(x,fs):
    y=x[int(.24*fs):int(.42*fs)];y=y-y.mean()
    rms=float(np.sqrt(np.mean(y*y)))
    if rms<1e-15:return dict(status='silent',rms=rms)
    ac=correlate(y,y,mode='full',method='fft')[len(y)-1:]
    e=np.r_[0,np.cumsum(y*y)]
    lags=np.arange(fs//1600,min(len(y)//3,fs//100))
    a=ac[lags]/np.sqrt(np.maximum(e[len(y)-lags]*(e[-1]-e[lags]),1e-30))
    pk,_=find_peaks(a)
    good=pk[a[pk]>=max(.8,.95*a[pk].max())] if len(pk) else []
    hz=float(fs/lags[good[0]]) if len(good) else None
    s=abs(np.fft.rfft(y*np.hanning(len(y))))**2
    f=np.fft.rfftfreq(len(y),1/fs);band=f<=12000
    den=max(s[band].sum(),1e-30)
    return dict(status='periodic' if hz else 'nonperiodic',rms=rms,hz=hz,correlation=float(a[good[0]]) if len(good) else None,centroid=float(np.dot(f[band],s[band])/den),high_band_fraction=float(s[(f>=2000)&band].sum()/den))
def instrument(fs,geometry):
    common=f'FS={fs}; temperature=20; vpos=[600,630,660]; vdl=[20,20,20]; vbl=[130.7,57.5,199.8];\n'
    if geometry=='ness-example':
        return common+'custominstrument=1; xmeg=10; x0eg=[80,200,545]; Leg=1400; rmeg=20; r0eg=[4,9,3;9,12,1;12,12,1]; rbeg=130; fbeg=6;\n'
    x=np.unique(np.r_[0,.035,1.05,np.linspace(1.05,1.4,36)])
    r=np.where(x<.035,.0085+(.00585-.0085)*x/.035,.00585+.05415*np.clip((x-1.05)/.35,0,1)**2.6)
    return common+'custominstrument=0;\nbore=['+';\n'.join(f'{a*1000:.8f},{b*2000:.8f}' for a,b in zip(x,r))+'];\n'
def score(f,p,ramp):
    return f'''maxout=0.95; T=0.5;
Sr=[0,1.46e-5]; mu=[0,5.37e-5]; sigma=[0,10]; H=[0,0.00029]; w=[0,0.01];
lip_frequency=[0,{f}];
pressure=[0,0;{ramp},{p};0.44,{p};0.5,0];
vibamp=[0,0]; vibfreq=[0,0]; tremamp=[0,0]; tremfreq=[0,0]; noiseamp=[0,0];
valveopening=[0,1,1,1]; valvevibfreq=[0,0,0,0]; valvevibamp=[0,0,0,0];
'''
def run(exe,case):
    with tempfile.TemporaryDirectory() as d:
        d=Path(d);(d/'instrument.txt').write_text(instrument(case['fs'],case['geometry']))
        (d/'score.txt').write_text(score(case['lip_hz'],case['pressure_pa'],case['ramp_s']))
        cmd=[str(exe),'-i','instrument.txt','-s','score.txt','-o','tone','-r','-max_threads','2']
        res=subprocess.run(cmd,cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=90)
        if res.returncode:raise RuntimeError(res.stdout[-2000:])
        raw=sorted(d.glob('tone*.f64'))
        if not raw:raise RuntimeError('No raw output; '+res.stdout[-1000:])
        x=np.fromfile(raw[0],dtype='<f8')
        if len(x)<.49*case['fs'] or not np.isfinite(x).all():raise RuntimeError('Invalid raw signal')
        m=stats(x,case['fs'])
        if m['status']=='periodic':
            g=math.gcd(FS,case['fs']);a=resample_poly(x,FS//g,case['fs']//g)
            a=a*min(.06/max(np.sqrt(np.mean(a*a)),1e-30),.94/max(np.max(abs(a)),1e-30))
            wavfile.write(OUT/(case['id']+'.wav'),FS,np.round(a*32767).astype('<i2'))
        return dict(case,metrics=m)
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    exe=Path(sys.argv[1]).resolve()
    cases=[]
    for geom in ['ness-example','idealized']:
        for f in [300,400,550,700]:
            for pressure in [3000,6000,9000]:
                cases.append(dict(id=f'{geom}-f{f}-p{pressure}',geometry=geom,lip_hz=f,pressure_pa=pressure,ramp_s=.06,fs=FS))
    rows=[]
    for c in cases:
        try:r=run(exe,c)
        except (RuntimeError,subprocess.TimeoutExpired) as err:r=dict(c,error=str(err),metrics={'status':'failed'})
        rows.append(r);print(c['id'],r['metrics'],flush=True)
    best=[r for r in rows if r['metrics']['status']=='periodic']
    for r in sorted(best,key=lambda r:r['metrics']['correlation'],reverse=True)[:3]:
        c={k:v for k,v in r.items() if k!='metrics'}
        c.update(id=c['id']+'-fine',fs=96000)
        try:rows.append(run(exe,c))
        except (RuntimeError,subprocess.TimeoutExpired) as err:rows.append(dict(c,error=str(err),metrics={'status':'failed'}))
    assert len(best)>0,'No periodic NESS outputs; inspect job log'
    (OUT/'results.json').write_text(json.dumps(dict(upstream='Edinburgh-Acoustics-and-Audio-Group/ness@14c7b47e4cb32eda09bc75ad938cff90d5ff245b',cases=rows,limitations='Independent NESS reduced lip model; idealized bore differs from OpenWInD due to valve sections and solver assumptions. RMS normalization for listening only. No claim of 3D tissue or real instrument equivalence.'),indent=2,allow_nan=False))
    sections=''.join(f'<section><h2>{r["id"]}</h2><p>{r["metrics"]["status"]} / {r["metrics"].get("hz")} Hz</p>'+ (f'<audio controls preload="none" src="{r["id"]}.wav"></audio>' if (OUT/(r['id']+'.wav')).exists() else '')+'</section>' for r in rows)
    (OUT/'index.html').write_text('<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>NESS 01</title><style>body{font:16px system-ui;max-width:850px;margin:auto;padding:16px}audio{width:100%}</style><h1>NESS 独立物理音源</h1><p>実測管体ではない。唇の縮約モデルを用いた比較。<a href="../brass-82/">HarmonicLab 8.2</a></p>'+sections+'<p><a href="results.json">計算結果</a></p></html>',encoding='utf-8')
if __name__=='__main__':main()
