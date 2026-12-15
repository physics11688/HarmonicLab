from pathlib import Path
import json, urllib.request, urllib.parse, subprocess, hashlib, re
import numpy as np
root=Path(__file__).resolve().parents[1]
out=root/'experiments'/'trumpet-model.json'
base='https://raw.githubusercontent.com/sgossner/VSCO-2-CE/master/Brass/Trumpet/sus/'
rate=24000
records=[]
for note in ['C3','D#3','G3','A#3','D4','F4','A4','C5']:
 for layer in [1,3]:
    name=f'Sum_SHTrumpet_sus_{note}_v{layer}_rr1.wav'
    url=base+urllib.parse.quote(name)
    with urllib.request.urlopen(url,timeout=40) as f: raw=f.read(8_000_001)
    assert 44<len(raw)<=8_000_000 and raw[:4]==b'RIFF' and raw[8:12]==b'WAVE'
    x=np.frombuffer(subprocess.check_output(['ffmpeg','-v','error','-i','pipe:0','-ac','1','-ar',str(rate),'-f','f32le','pipe:1'],input=raw),dtype='<f4').astype(float)
    assert np.isfinite(x).all() and len(x)>rate*.3
    # Actual pitch is measured, not inferred from file labels.
    length=2048; hop=240; win=np.hanning(length)
    frames=np.array([x[i:i+length] for i in range(0,len(x)-length,hop)])
    rms=np.sqrt(np.mean(frames**2,axis=1)); peak=rms.max()
    active=np.flatnonzero(rms>peak*.035)
    assert len(active)>5
    mid=frames[np.argmax(rms)]
    mid=mid-mid.mean()
    ac=np.correlate(mid,mid,'full')[length-1:]
    lo,hi=rate//1200,rate//75
    peaks=[j for j in range(lo,hi) if ac[j]>ac[j-1] and ac[j]>=ac[j+1]]
    assert peaks
    best=max(ac[j] for j in peaks)
    lag=next(j for j in peaks if ac[j]>=best*.91)
    lag+=.5*(ac[lag-1]-ac[lag+1])/(ac[lag-1]-2*ac[lag]+ac[lag+1])
    f0=rate/lag
    # Source labels use C3 near 261.6 Hz in these recordings; check absolute pitch as well as note class.
    semis={'C':0,'D':2,'D#':3,'F':5,'G':7,'A':9,'A#':10}
    midi=69+12*np.log2(f0/440)
    assert abs(midi-(12*(int(note[-1])+2)+semis[note[:-1]]))<.85,(name,f0)
    first,last=int(active[0]),int(active[-1])
    # Include measured attack/release; normalized time grid, 64 frames.
    rows=[]
    for k in np.linspace(max(0,first-2),min(len(frames)-1,last+2),64):
      j=int(round(k)); y=frames[j]
      # Estimate local period near measured f0 via normalized autocorrelation.
      z=y-y.mean(); ds=np.arange(max(2,int(rate/f0*.91)),int(rate/f0*1.09)+1)
      scores=np.array([np.dot(z[:-d],z[d:])/(np.linalg.norm(z[:-d])*np.linalg.norm(z[d:])+1e-12) for d in ds])
      i=int(np.argmax(scores)); d=float(ds[i])
      if 0<i<len(ds)-1:
        a,b,c=scores[i-1:i+2];den=a-2*b+c
        if abs(den)>1e-9:d+=np.clip(.5*(a-c)/den,-.5,.5)
      f=rate/d if scores[i]>.65 and rms[j]>.08*peak else f0
      t=np.arange(length)/rate
      a=np.zeros(32); phases=np.zeros(32)
      for h in range(1,33):
        if h*f>=rate*.48:break
        v=2*np.dot(y*win,np.exp(-2j*np.pi*h*f*t))/win.sum()
        a[h-1]=abs(v);phases[h-1]=np.angle(v)
      # Phase relative to fundamental, so frames can be interpolated circularly.
      phases=np.angle(np.exp(1j*(phases-np.arange(1,33)*phases[0])))
      residual=np.sqrt(max(0,rms[j]**2-np.sum(a*a)/2))
      rows.append([round(float(f/f0),5),round(float(rms[j]/peak),5),[round(float(v/peak),5) for v in a],[round(float(v),4) for v in phases],round(float(residual/peak),5)])
    records.append(dict(note=note,layer=layer,f0=round(float(f0),4),peak=round(float(peak),6),duration=round((last-first+4)*hop/rate,4),frames=rows,url=url,sha256=hashlib.sha256(raw).hexdigest()))
    print(name,round(f0,2),'Hz', 'RMS',round(peak,4))
assert len(records)==16
# Layer labels are source velocity indices, not calibrated acoustic SPL.
for note in set(r['note'] for r in records):
 a,b=[r for r in records if r['note']==note]
 assert abs(12*np.log2(a['f0']/b['f0']))<.5,(note,a['f0'],b['f0'])
model={'version':1,'rate':rate,'harmonics':32,'license':'CC0-1.0','source':'Versilian Studios VSCO 2 CE','records':records}
out.write_text(json.dumps(model,separators=(',',':'),allow_nan=False))
print('Model bytes:',out.stat().st_size)