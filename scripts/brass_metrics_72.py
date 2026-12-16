"""Shared evaluation functions, unchanged from brass-study-72.py."""
import hashlib, urllib.request, subprocess, wave
import numpy as np
RATE=24000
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
