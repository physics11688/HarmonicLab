"""Real trumpet reference benchmark; no raw recordings committed.
ChoraleBricks DOI 10.5281/zenodo.15463260, Balke, Berndt & Müller (2025).
"""
from pathlib import Path, PurePosixPath
import sys, json, re, io, zipfile, tempfile, importlib.util, math
import requests, numpy as np, soundfile as sf
from scipy.signal import resample_poly, correlate, find_peaks
from remotezip import RemoteZip
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments/reference-01'
URL='https://zenodo.org/records/15463260/files/01_AudioAndAnnotations.zip?download=1'
spec=importlib.util.spec_from_file_location('pulse02',ROOT/'scripts/pulsetable-study-02.py')
p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
import torch
FS=48000
N=FS//2
def pitch(x):
    x=x-x.mean()
    ac=correlate(x,x,method='fft')[len(x)-1:]
    e=np.r_[0,np.cumsum(x*x)]
    lag=np.arange(FS//1100,FS//160)
    a=ac[lag]/np.sqrt(np.maximum(e[len(x)-lag]*(e[-1]-e[lag]),1e-15))
    pk,_=find_peaks(a)
    if len(pk)==0:return None,0
    good=pk[a[pk]>=max(.9,.97*a[pk].max())]
    if not len(good):return None,float(a[pk].max())
    k=int(good[0]);d=.5*(a[k-1]-a[k+1])/(a[k-1]-2*a[k]+a[k+1]+1e-15)
    return float(FS/(lag[k]+np.clip(d,-.5,.5))),float(a[k])
def select(x,sr):
    g=math.gcd(sr,FS);x=resample_poly(x,FS//g,sr//g)
    threshold=max(.002,np.sqrt(np.mean(x*x))*.4)
    good=[]
    for start in range(0,len(x)-N,N):
        y=x[start:start+N]
        if np.sqrt(np.mean(y*y))<threshold:continue
        f,c=pitch(y[int(.24*FS):int(.42*FS)])
        f1,c1=pitch(y[int(.08*FS):int(.23*FS)])
        if not f or not f1 or abs(1200*np.log2(f/f1))>35:continue
        if c<.92 or c1<.9:continue
        # Normalization only for comparisons. Original dynamics not retained across notes.
        y=y*.06/max(np.sqrt(np.mean(y*y)),1e-12)
        if np.max(abs(y))>.98:continue
        good.append((start/FS,f,c,y.astype('f4')))
    # keep pitch diversity; avoid adjacent repetition
    chosen=[]
    for row in sorted(good,key=lambda r:-r[2]):
        if any(abs(1200*np.log2(row[1]/r[1]))<60 for r in chosen):continue
        chosen.append(row)
        if len(chosen)>=8:break
    return chosen
def collect(z):
    names=[n for n in z.namelist() if n.lower().endswith(('.wav','.flac')) and re.search(r'(?:^|[_/.-])tp(?:[_/.-]|$)',n.lower()) and 'tracks_normalized/' in n.lower()]
    if not names:names=[n for n in z.namelist() if n.lower().endswith(('.wav','.flac')) and re.search(r'(?:^|[_/.-])tp(?:[_/.-]|$)',n.lower())]
    assert names,'No verified trumpet track names; inspect archive layout'
    groups={}
    for n in sorted(names):
        path=PurePosixPath(n);parts=path.parts
        song=parts[parts.index('tracks_normalized')-1] if 'tracks_normalized' in parts else str(path.parent)
        groups.setdefault(song,[]).append(n)
    assert len(groups)>=3,'Need at least three separate song groups'
    selected=[]
    for song,tracks in groups.items():
        rows=[]
        for n in tracks:
            x,sr=sf.read(io.BytesIO(z.read(n)),dtype='float32',always_2d=True)
            for t,f,c,y in select(x.mean(axis=1),sr):rows.append(dict(song=song,track=n,offset_s=t,hz=f,correlation=c,audio=y))
        selected.extend(sorted(rows,key=lambda r:-r['correlation'])[:8])
    return selected
def get_data():
    try:
        with RemoteZip(URL,timeout=90) as z:return collect(z)
    except Exception as e:
        print('Range archive failed; using full official archive:',repr(e),flush=True)
        with tempfile.TemporaryDirectory() as td:
            fn=Path(td)/'data.zip'
            with requests.get(URL,stream=True,timeout=(30,180)) as r:
                r.raise_for_status()
                size=0
                with fn.open('wb') as o:
                    for b in r.iter_content(1024*1024):
                        size+=len(b)
                        if size>1600000000:raise ValueError('Archive exceeds size cap')
                        o.write(b)
            with zipfile.ZipFile(fn) as z:return collect(z)
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    rows=get_data()
    groups=sorted({r['song'] for r in rows})
    assert len(groups)>=3
    held=set(groups[::4])
    train=[r for r in rows if r['song'] not in held][:48];test=[r for r in rows if r['song'] in held][:16]
    assert len(train)>=8 and len(test)>=4,(len(train),len(test))
    rows=train+test;nt=len(train)
    x=torch.tensor(np.stack([r['audio'] for r in rows]));x=x[:,:x.shape[-1]//p.HOP*p.HOP]
    fs=np.array([r['hz'] for r in rows],dtype='f4')
    feat=[p.features(a,f) for a,f in zip(x.numpy(),fs)]
    ctl=torch.tensor(np.stack([a for a,g in feat]));gain=torch.tensor(np.stack([g for a,g in feat]))
    f0=torch.tensor(fs[:,None]).expand(-1,x.shape[1]//p.HOP).contiguous()
    result=dict(dataset=URL,doi='10.5281/zenodo.15463260',citation='Balke, Berndt, Müller (2025), doi:10.5334/tismir.252',train_songs=sorted(set(r['song'] for r in train)),held_out_songs=sorted(held),notes=[{k:v for k,v in r.items() if k!='audio'} for r in rows],models={})
    # Keep a held-out song split. Fixed pitch, source-derived controls, not autonomous performance.
    for mode in ('wave','pulse'):
        m=p.Synth(mode);opt=torch.optim.Adam(m.parameters(),lr=.008)
        rng=np.random.default_rng(20);hist=[]
        for step in range(360):
            idx=np.sort(rng.choice(nt,min(8,nt),replace=False))
            xx=x[idx];ff=f0[idx];b=p.harmonic_basis(ff)
            opt.zero_grad();y=m(ff,ctl[idx],gain[idx])
            sp=p.loss(y,xx);am,ph=p.harmonic_loss(y,xx,b)
            l=sp+.6*am+.12*ph
            assert torch.isfinite(l);l.backward();torch.nn.utils.clip_grad_norm_(m.parameters(),5.);opt.step()
            if step%60==0 or step==359:hist.append(float(l.detach()));print(mode,step,hist[-1],flush=True)
        m.eval()
        with torch.no_grad():y=m(f0[nt:],ctl[nt:],gain[nt:]).numpy()
        stats=[p.diagnostics(b,a) for a,b in zip(x[nt:].numpy(),y)]
        result['models'][mode]=dict(loss=hist,held_out=stats,parameters=sum(v.numel() for v in m.parameters()))
        torch.save(m.state_dict(),OUT/(mode+'-real-state.pt'))
        # Do not redistribute third-party recordings or identifiable phrases.
        # Synthetic fixed-pitch demonstration: independent, constant controls from training medians.
        f=torch.full((1,375),349.23);c=ctl[:nt].reshape(-1,ctl.shape[-1]).median(0).values[None,None,:].repeat(1,375,1)
        c[:,:,2]=349.23/400
        env=torch.ones_like(f)*.06;env[:,:30]*=torch.linspace(0,1,30);env[:,-30:]*=torch.linspace(1,0,30)
        with torch.no_grad():a=m(f,c,env).numpy()[0]
        p.wav(OUT/(mode+'-real-trained-demo.wav'),a)
    # physical reference distributions, not paired recording validation
    physical=json.loads((ROOT/'experiments/brass-82/results.json').read_text(encoding='utf-8'))
    result['physical']=[dict(id=r['id'],hz=r['metrics']['hz'],centroid=r['metrics']['centroid'],high_band=r['metrics']['high_band_fraction']) for r in physical['cases'] if r['status']=='periodic']
    (OUT/'real-results.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
if __name__=='__main__':main()
