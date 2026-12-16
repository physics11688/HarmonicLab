"""Independent libdamp pulse/wave-table resynthesis benchmark of HarmonicLab 8.2.
No pretrained checkpoint, no recorded third-party audio, no modification to physical engine.
"""
from pathlib import Path
import json, time, wave, importlib
import numpy as np
import torch
from torch import nn
from scipy.ndimage import gaussian_filter1d
from libdamp.generators.weighted_table_osc import WeightedTableOsc
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'experiments'/'brass-82'
OUT=ROOT/'experiments'/'pulsetable-02'
FS=48000
HOP=128
L=256
M=12
TRAIN=['length-2','periph2-center25','damp3-a6','c12-f400','c32-f400','c32-f750','periph8-center25','periph8-center55','periph8-center100','damp3-a2','damp20-a6','no-contraction']
TEST=['periph4-center25','damp10-a6','length-6','no-kinetic-head']
IDS=TRAIN+TEST
NT=len(TRAIN)
# Related configurations in the held-out split are not independent instrument recordings.

torch.manual_seed(7)
torch.set_num_threads(2)
# Cache only exact repeated phase-pointer inputs with no gradient required.
# Same upstream implementation and output, no approximation.
module=importlib.import_module('libdamp.generators.weighted_table_osc')
original=module.incremental_mod
cache=[]
def cached(mod,inc=None):
    if mod.requires_grad or (inc is not None and inc.requires_grad):return original(mod,inc)
    for m,i,o in cache:
        if torch.equal(m,mod) and ((i is None and inc is None) or (i is not None and inc is not None and torch.equal(i,inc))):return o
    o=original(mod,inc)
    if len(cache)>=8:cache.pop(0)
    cache.append((mod.clone(),None if inc is None else inc.clone(),o))
    return o
module.incremental_mod=cached

def load(id):
    with wave.open(str(SRC/(id+'.wav')),'rb') as w:
        assert w.getframerate()==FS and w.getnchannels()==1 and w.getsampwidth()==2
        return np.frombuffer(w.readframes(w.getnframes()),dtype='<i2').astype(np.float32)/32768

def features(x,f):
    frames=len(x)//HOP
    pad=np.pad(x,(512,512));w=np.hanning(1024);freq=np.fft.rfftfreq(1024,1/FS)
    gain=[];bright=[]
    for i in range(frames):
        y=pad[i*HOP:i*HOP+1024];s=abs(np.fft.rfft(y*w))**2
        gain.append(np.sqrt(np.sum((y*w)**2)/np.sum(w*w)))
        bright.append(np.dot(freq,s)/max(s.sum(),1e-15))
    gain=gaussian_filter1d(np.asarray(gain),1)
    bright=gaussian_filter1d(np.asarray(bright),1)
    # Include harmonic-normalized centroid, high band fraction and envelope slope.
    high=[]
    for i in range(frames):
        y=pad[i*HOP:i*HOP+1024];s=abs(np.fft.rfft(y*w))**2
        high.append(s[freq>=2000].sum()/max(s.sum(),1e-15))
    high=gaussian_filter1d(np.array(high),1)
    controls=np.stack([np.log1p(gain*30),np.clip(bright/3000,0,3),np.full(frames,f/400),np.clip(bright/f/8,0,3),np.sqrt(high),np.clip(np.gradient(np.log(gain+1e-4)),-1,1)],axis=-1)
    return controls.astype('f4'),gain.astype('f4')
def load_all():
    meta=json.loads((SRC/'results.json').read_text(encoding='utf-8'))
    notes={r['id']:r for r in meta['cases']}
    x=np.stack([load(id) for id in IDS]);n=x.shape[-1]//HOP*HOP;x=x[:,:n]
    f=np.array([notes[id]['metrics']['hz'] for id in IDS],dtype='f4')
    assert all(notes[id]['status']=='periodic' for id in IDS) and np.isfinite(f).all()
    feats=[features(y,hz) for y,hz in zip(x,f)]
    ctl=torch.tensor(np.stack([c for c,g in feats]));gain=torch.tensor(np.stack([g for c,g in feats]))
    f0=torch.tensor(f[:,None]).expand(-1,n//HOP).contiguous()
    return torch.tensor(x),f0,ctl,gain
class Synth(nn.Module):
    def __init__(self,mode):
        super().__init__()
        t=torch.arange(L)/L
        table=torch.stack([sum(torch.sin(2*torch.pi*k*t)/(k**(1.3+.2*j)) for k in range(1,33)) for j in range(M)])
        if mode=='pulse':table*=torch.hann_window(L,periodic=False)
        table=table/(table.square().mean(-1,keepdim=True).sqrt()+1e-8)
        self.osc=WeightedTableOsc(HOP,table,FS,mode=mode,learnable_table=True,interp_f0='const',interp_w='center_linear')
        self.selector=nn.Sequential(nn.Linear(6,48),nn.SiLU(),nn.Linear(48,48),nn.SiLU(),nn.Linear(48,M))
        self.mode=mode
    def forward(self,f0,ctl,gain):
        weights=self.selector(ctl).softmax(-1)
        self.osc.clear();self.osc.update(f0,weights)
        z=self.osc.generate()
        env=nn.functional.interpolate(gain[:,None],size=z.shape[-1],mode='linear',align_corners=False).squeeze(1)
        return z*env
def spectra(x,n):
    w=torch.hann_window(n,device=x.device)
    return torch.stft(x,n_fft=n,hop_length=n//4,window=w,return_complex=True).abs()
def loss(y,x,target=None):
    total=0.
    for n in (256,512,1024):
        a=spectra(y,n);b=target[n] if target is not None else spectra(x,n)
        total+=torch.mean(abs(a-b))/(torch.mean(b)+1e-7)+torch.mean(abs(torch.log1p(a*10)-torch.log1p(b*10)))
    return total/3

def harmonic_basis(f0,n=4096):
    # Phase-invariant relative phase z_k * conj(z_1)^k; no absolute time alignment.
    # Analyze stable region only. F0 is supplied by physical reference, not estimated from output.
    start=int(.26*FS);t=torch.arange(n,dtype=torch.float32)/FS
    h=torch.arange(1,33,dtype=torch.float32)
    f=f0[:,0]
    valid=(f[:,None]*h[None,:]<min(12000,FS/2))
    basis=torch.exp(-2j*torch.pi*f[:,None,None]*h[None,:,None]*t[None,None,:])*torch.hann_window(n)
    return start,basis,valid,h
def harmonics(x,b):
    start,basis,valid,h=b
    z=torch.einsum('bkn,bn->bk',basis,x[:,start:start+basis.shape[-1]].to(torch.complex64))
    a=z.abs()
    p=z/(a+1e-6)
    # angle difference independent of waveform's common phase origin
    phi=torch.angle(p)-h[None,:]*torch.angle(p[:,0,None])
    return a,torch.polar(torch.ones_like(phi),phi)
def harmonic_loss(y,x,b,ref=None):
    ay,py=harmonics(y,b);ax,px=ref if ref is not None else harmonics(x,b)
    valid=b[2];h=b[3]
    ny=ay/(ay[:,0,None]+1e-4);nx=ax/(ax[:,0,None]+1e-4)
    # emphasize measured weak harmonics without fitting numerical noise
    weights=(.25+torch.sqrt(nx.clamp(0,4)))*valid
    amp=(weights*(torch.log1p(30*ny)-torch.log1p(30*nx)).abs()).sum()/weights.sum().clamp_min(1)
    pw=nx.clamp(0,4).sqrt()*valid*(nx>.008)*(h[None,:]>1)
    phase=(pw*(1-(py*px.conj()).real)).sum()/pw.sum().clamp_min(1)
    return amp,phase
def wav(path,x):
    with wave.open(str(path),'wb') as w:
        w.setparams((1,2,FS,0,'NONE','not compressed'))
        w.writeframes(np.round(np.clip(x,-.999,.999)*32767).astype('<i2').tobytes())
def diagnostics(y,x):
    def values(a):
        s=np.abs(np.fft.rfft(a[int(.24*FS):int(.42*FS)]*np.hanning(int(.42*FS)-int(.24*FS))))**2
        f=np.fft.rfftfreq(int(.42*FS)-int(.24*FS),1/FS)
        return dict(rms=float(np.sqrt(np.mean(a*a))),centroid_hz=float(np.dot(f,s)/max(s.sum(),1e-20)),high_band_fraction=float(s[f>=2000].sum()/max(s.sum(),1e-20)))
    return dict(reference=values(x),synth=values(y),multires_spectral_loss=float(loss(torch.tensor(y[None]),torch.tensor(x[None]))))
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    x,f0,c,g=load_all()
    assert x.shape[0]==16
    # Upstream oscillator test, including zero-weight silence.
    osc=WeightedTableOsc(32,torch.ones(2,64),16000.,mode='pulse')
    osc.update(torch.full((1,2),200.),torch.zeros(1,2,2));assert torch.equal(osc.generate(),torch.zeros(1,64))
    data=dict(source='HarmonicLab 8.2',upstream='groupmm/libdamp@41b93a6fac2cef870d2d727c2b3afea700c0bdd5',train=TRAIN,held_out=TEST,models={})
    for id,a in zip(IDS,x.numpy()):wav(OUT/(id+'-reference.wav'),a)
    for mode in ('pulse','wave'):
        model=Synth(mode);opt=torch.optim.Adam(model.parameters(),lr=.015)
        targets={n:spectra(x[:NT],n).detach() for n in (256,512,1024)}
        hb=harmonic_basis(f0[:NT]);ref=harmonics(x[:NT],hb)
        history=[];started=time.perf_counter()
        for step in range(360):
            opt.zero_grad();y=model(f0[:NT],c[:NT],g[:NT])
            spec=loss(y,x[:NT],targets)
            amp,phase=harmonic_loss(y,x[:NT],hb,ref)
            l=spec+.6*amp+min(.18,.18*step/120)*phase
            assert torch.isfinite(l)
            l.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),5.)
            opt.step()
            if step%30==0 or step==359:
                history.append(dict(step=step,total=float(l.detach()),spectral=float(spec.detach()),harmonic=float(amp.detach()),relative_phase=float(phase.detach())))
                print(mode,history[-1],flush=True)
        model.eval()
        with torch.no_grad():y=model(f0,c,g).numpy()
        assert y.shape==x.shape and np.isfinite(y).all()
        for id,a,b in zip(IDS,x.numpy(),y):wav(OUT/(id+'-'+mode+'.wav'),b)
        torch.save(model.state_dict(),OUT/(mode+'-state.pt'))
        notes={}
        for k,(id,a,b) in enumerate(zip(IDS,x.numpy(),y)):
            row=diagnostics(b,a)
            with torch.no_grad():
                amp,phase=harmonic_loss(torch.tensor(b[None]),torch.tensor(a[None]),harmonic_basis(f0[k:k+1]))
            row.update(relative_harmonic_error=float(amp),relative_phase_error=float(phase))
            notes[id]=row
        data['models'][mode]=dict(seconds=time.perf_counter()-started,parameters=sum(p.numel() for p in model.parameters()),training_loss=history,notes=notes)
    # Compare the common holdout and training examples against the saved 01 experiment.
    old=json.loads((ROOT/'experiments'/'pulsetable-01'/'results.json').read_text(encoding='utf-8'))
    data['comparison_01']={m:{id:dict(old=old['models'][m]['notes'][id],new=data['models'][m]['notes'][id]) for id in old['models'][m]['notes']} for m in data['models']}
    (OUT/'results.json').write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8')
    sections=''.join(f'<section><h2>{id} '+('（未学習音源）' if id in TEST else '（学習音源）')+'</h2>'+''.join(f'<p>{label}<audio controls preload="none" src="{id}-{mode}.wav"></audio></p>' for mode,label in [('reference','8.2原音'),('pulse','パルステーブル'),('wave','ウェーブテーブル')])+'</section>' for id in IDS)
    (OUT/'index.html').write_text('<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab Pulse 02</title><style>body{font:16px system-ui;max-width:800px;margin:auto;padding:16px}section{border-bottom:1px solid #aaa;padding:8px}audio{width:100%}</style><h1>パルステーブル比較 02</h1><p>公式libdampの合成器を利用。8.2の物理音12本で学習し、別条件4本で検証。倍音振幅と相対位相の誤差を追加。音量・明るさ・音高の制御情報は原音から抽出する再合成実験であり、自律演奏モデルではない。学習済み公式モデルではない。</p>'+sections+'<p><a href="results.json">定量結果</a></p></html>',encoding='utf-8')
if __name__=='__main__':main()