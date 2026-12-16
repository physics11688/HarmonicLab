"""Independent OpenWInD impedance reference; synthetic profile, not a measured trumpet."""
from pathlib import Path
import json
import numpy as np
from scipy.signal import find_peaks,peak_widths
from openwind import ImpedanceComputation
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments/reference-01'
OUT.mkdir(parents=True,exist_ok=True)
f=np.arange(50.,5001.,2.)
# Test the idealized geometry used in TrumpetForge-style bore, not an actual measured instrument.
x=np.unique(np.r_[0,.035,1.05,np.linspace(1.05,1.4,36)])
r=np.where(x<.035,.0085+(.00585-.0085)*x/.035,.00585+.05415*np.clip((x-1.05)/.35,0,1)**2.6)
geom=[[float(a),float(b)] for a,b in zip(x,r)]
res=ImpedanceComputation(f,geom,temperature=20)
z=np.asarray(res.impedance).reshape(-1)
assert len(z)==len(f) and np.isfinite(z).all()
amp=np.abs(z)
pk,_=find_peaks(amp,prominence=amp.max()*.004,distance=20)
assert len(pk)>=3
w=peak_widths(amp,pk,rel_height=.5)[0]*2
modes=[dict(frequency_hz=float(f[i]),magnitude=float(amp[i]),width_hz=float(a),approx_q=float(f[i]/a)) for i,a in zip(pk,w) if a>0]
# Current 8.2 synthetic modal frequencies, for comparison only.
old=[348.88*(i+1)*(1+.001*i) for i in range(12)]
np.savetxt(OUT/'openwind-impedance.csv',np.c_[f,z.real,z.imag],delimiter=',',header='frequency_hz,real,imag',comments='')
fig,ax=plt.subplots(figsize=(10,4));ax.plot(f,20*np.log10(np.maximum(amp,1e-15)/amp.max()),label='OpenWInD idealized bore')
for i,q in enumerate(old):ax.axvline(q,alpha=.24,color='gray',label='8.2 synthetic modes' if i==0 else None)
ax.set(xlabel='Frequency (Hz)',ylabel='Relative impedance magnitude (dB)',ylim=(-65,3));ax.legend();fig.tight_layout();fig.savefig(OUT/'openwind-impedance.png',dpi=150)
(OUT/'bore-results.json').write_text(json.dumps(dict(geometry_m=geom,temperature_C=20,openwind='0.12.4',modes=modes,synthetic_82_modes_hz=old,limitations='Idealized axisymmetric geometry; no measured profile, no nonlinear coupling. Peak-width Q approximate; no modal fit performed.'),indent=2),encoding='utf-8')
