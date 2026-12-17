"""8.6 spatial acoustic field and coupled lip model; linear 1D acoustic approximation."""
from pathlib import Path
import sys,json,subprocess,tempfile,importlib.util,shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'experiments/brass-86'
spec=importlib.util.spec_from_file_location('b82',ROOT/'scripts/brass-study-82.py')
b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
def ladder(f,dx,scale,rate):
    n=int(np.ceil(1.4/dx));dx=1.4/n
    def rad(x):return np.where(x<.035,.0085+(.00585-.0085)*x/.035,.00585+.05415*np.clip((x-1.05)/.35,0,1)**2.6)
    rho=1.2;c=343.2
    a=np.pi*rad((np.arange(n)+.5)*dx)**2;ae=np.pi*rad((np.arange(n)+1)*dx)**2
    C=a*dx/(rho*c*c);M=rho*dx/ae;M[-1]*=.5
    R=scale*M*np.sqrt(2*1.5e-5*2*np.pi*350)/np.sqrt(ae/np.pi)
    G=scale*C*.4*np.sqrt(2*1.5e-5*2*np.pi*350/.71)/np.sqrt(a/np.pi)
    zc=rho*c/ae[-1];rr=1.5*zc;lr=zc*.6133*np.sqrt(ae[-1]/np.pi)/c
    s=2j*rate*np.tan(np.pi*f/rate) # midpoint discrete frequency response
    Z=rr*s*lr/(rr+s*lr)
    for i in range(n-1,-1,-1):Z=1/(s*C[i]+G[i]+1/(Z+R[i]+s*M[i]))
    return Z
def prepare():
    OUT.mkdir(parents=True,exist_ok=True)
    a=np.loadtxt(ROOT/'experiments/reference-01/openwind-impedance.csv',delimiter=',',skiprows=1);f=a[:,0];z=a[:,1]+1j*a[:,2]
    result=[]
    for dx,rate in [(.005,96000),(.0025,192000)]:
        for scale in [.5,1,2]:
            pred=ladder(f,dx,scale,rate);w=1/np.maximum(abs(z),1e6)
            err=float(np.linalg.norm(w*(pred-z))/np.linalg.norm(w*z))
            pk,_=find_peaks(abs(pred),prominence=abs(pred).max()*.002,distance=10)
            result.append(dict(dx=dx,rate=rate,lossScale=scale,weighted_complex_error=err,median_phase_error_deg=float(np.median(abs(np.angle(pred/z,deg=True)))),peaks_hz=f[pk].tolist()))
    best=min([r for r in result if r['rate']==96000],key=lambda r:r['weighted_complex_error'])
    pred=ladder(f,.005,best['lossScale'],96000)
    fig,ax=plt.subplots(2,1,figsize=(10,6),sharex=True)
    ax[0].plot(f,20*np.log10(abs(z)),label='OpenWInD');ax[0].plot(f,20*np.log10(abs(pred)),label='distributed ladder');ax[0].legend();ax[0].set_ylabel('Magnitude (dB re 1 Pa s/m³)')
    ax[1].plot(f,np.angle(z,deg=True));ax[1].plot(f,np.angle(pred,deg=True));ax[1].set(xlabel='Frequency (Hz)',ylabel='Phase (deg)')
    fig.tight_layout();fig.savefig(OUT/'impedance-comparison.png');plt.close(fig)
    (OUT/'impedance-results.json').write_text(json.dumps(dict(candidates=result,selected=best),indent=2))
def field(id,work,f):
    j=json.loads((work/(id+'-probes.json')).read_text());rate=j['rate'];g=j['geometry'];x=np.array([a['x'] for a in g]);A=np.array([a['area'] for a in g]);zc=1.2*343.2/A
    P=np.array([r['p'] for r in j['samples']]);U=np.array([r['u'] for r in j['samples']])
    out=[]
    for lo,hi in [(.02,.08),(.08,.14),(.14,.20),(.24,.30),(.30,.36),(.36,.42)]:
        p=P[int(lo*rate):int(hi*rate)];u=U[int(lo*rate):int(hi*rate)];w=np.hanning(len(p));v=np.exp(-2j*np.pi*f*np.arange(len(p))/rate)*w*2/w.sum()
        ph=v@(p-p.mean(0));uh=v@(u-u.mean(0))
        fw=(ph+zc*uh)/2;bw=(ph-zc*uh)/2
        out.append(dict(t0=lo,t1=hi,pressure_amplitude=abs(ph).tolist(),flow_amplitude=abs(uh).tolist(),pressure_phase_deg=np.angle(ph,deg=True).tolist(),forward_amplitude=abs(fw).tolist(),backward_amplitude=abs(bw).tolist(),local_backward_forward_ratio=(abs(bw)/np.maximum(abs(fw),1e-12)).tolist(),acoustic_power_W=(.5*(ph*uh.conj()).real).tolist()))
    fig,ax=plt.subplots(2,1,figsize=(9,6),sharex=True)
    for r in out:ax[0].plot(x,r['pressure_amplitude'],label=f"{r['t0']*1000:.0f}–{r['t1']*1000:.0f} ms")
    ax[0].legend(fontsize=8);ax[0].set_ylabel('Fundamental pressure (Pa)')
    ax[1].plot(x,out[-1]['forward_amplitude'],label='forward approx');ax[1].plot(x,out[-1]['backward_amplitude'],label='backward approx');ax[1].legend();ax[1].set(xlabel='Distance along bore (m)',ylabel='Local amplitude (Pa)')
    fig.tight_layout();fig.savefig(OUT/(id+'-field.png'));plt.close(fig)
    return dict(x_m=x.tolist(),windows=out)
def shard(k):
    scale=json.loads((OUT/'impedance-results.json').read_text())['selected']['lossScale']
    dest=OUT/f'shard-{k}';dest.mkdir(parents=True,exist_ok=True)
    cases=[]
    for name,t in [('short-lip',{'length':.002}),('soft-center',{'peripheral':2,'central':.25})]:
        for p in [3000,6000,9000]:
            for term in ['radiation','matched']:
                cfg=dict(t,rate=96000,seconds=.5,pressure=p,distributed=dict(dx=.005,lossScale=scale,anechoic=term=='matched'))
                cases.append(dict(id=f'{name}-{term}-{p}',config=cfg))
        cases.append(dict(id=f'{name}-radiation-9000-fine',config=dict(t,rate=192000,seconds=.5,pressure=9000,distributed=dict(dx=.0025,lossScale=scale))))
    rows=[]
    with tempfile.TemporaryDirectory() as td:
        work=Path(td);cs=cases[k::2];inp=work/'in.json';inp.write_text(json.dumps(dict(cases=cs,folder=work.as_posix())))
        subprocess.run(['node',str(ROOT/'scripts/render-brass-86.mjs'),str(inp)],check=True)
        for c,s in zip(cs,json.loads((work/'stats.json').read_text())):
            id=c['id'];rate=c['config']['rate'];row=dict(c,simulation_ms=s['simulation_ms'])
            if 'error' in s:row.update(status='unstable',error=s['error'])
            else:
                sl=slice(int(.24*rate),int(.42*rate));p=b.read(work,id,'appliedPressure');u=b.read(work,id,'boreFlow');g=b.read(work,id,'gapHistory');rad=b.read(work,id,'radiated')
                m=b.metrics(u,rate);f=m['hz']
                ac=lambda v:v[sl]-v[sl].mean()
                periodic=f is not None and m['correlation']>.8 and b.rms(ac(u))>1e-6 and b.rms(ac(g))>1e-8
                row.update(status='periodic' if periodic else 'no-sustained-tone',flow_hz=f,correlation=m['correlation'],drift_cents=m['drift_cents'],pressure_ac_rms=b.rms(ac(p)),flow_ac_rms=b.rms(ac(u)),gap_ac_rms=b.rms(ac(g)),radiation_proxy_rms=b.rms(ac(rad)),energy=s['diagnostics']['boreEnergy'])
                e=row['energy'];assert abs(e['residual'])<1e-7*max(abs(e['work']),1e-12)
                if periodic:
                    for key,signal in [('radiated',rad),('pressure',p),('flow',u)]:
                        if b.rms(signal-signal.mean())>1e-12:b.write_wav(dest/(id+'-'+key+'.wav'),signal-signal.mean(),rate)
                    row['field']=field(id,work,f)
                    shutil.move(OUT/(id+'-field.png'),dest/(id+'-field.png'))
            rows.append(row)
    (dest/'rows.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
def aggregate():
    rows=[]
    for k in range(2):
        d=OUT/f'shard-{k}';rows+=json.loads((d/'rows.json').read_text())
        for p in d.iterdir():
            if p.name!='rows.json':shutil.copyfile(p,OUT/p.name)
        shutil.rmtree(d)
    assert len(rows)==14
    (OUT/'results.json').write_text(json.dumps(dict(cases=rows,limitations='Linear 1D cell-centered acoustic ladder; constant-frequency viscothermal loss, approximate parallel R-L radiation, monopole radiation proxy, explicit lip feedback lag; local wave decomposition approximate in tapered bore. No nonlinear wave steepening or 3D radiation. Matched termination is a reflection-reduction control, not reflection-free entire bore.'),indent=2,allow_nan=False))
    sections=''.join(f'<section><h2>{r["id"]}</h2><p>{r["status"]} / {r.get("flow_hz")} Hz / {r.get("pressure_ac_rms")} Pa</p>'+''.join(f'<p>{label}<audio controls preload="none" src="{r["id"]}-{key}.wav"></audio></p>' for key,label in [('radiated','放射音近似'),('pressure','入口圧力'),('flow','流量')] if (OUT/(r['id']+'-'+key+'.wav')).exists())+(f'<img loading="lazy" src="{r["id"]}-field.png">' if (OUT/(r['id']+'-field.png')).exists() else '')+'</section>' for r in rows)
    (OUT/'index.html').write_text('<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><style>body{font:16px system-ui;max-width:900px;margin:auto;padding:16px}audio,img{width:100%}</style><h1>8.6 管内音場・反射・放射</h1><p>線形一次元音響。放射音は単極子近似、音量正規化。局所進行波・反射波の分離は近似。</p><img src="impedance-comparison.png">'+sections+'<a href="results.json">全結果</a> / <a href="impedance-results.json">インピーダンス</a></html>',encoding='utf-8')
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='aggregate':aggregate()
    else:shard(int(sys.argv[1]))
