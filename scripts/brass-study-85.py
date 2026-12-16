"""8.5: compare same lip with different passive acoustic loads, no audio enhancement."""
from pathlib import Path
import sys,json,subprocess,tempfile,importlib.util,shutil
import numpy as np
from scipy.optimize import nnls
from scipy.signal import find_peaks,peak_widths
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'experiments/brass-85'
spec=importlib.util.spec_from_file_location('baseline',ROOT/'scripts/brass-study-82.py')
b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
def fit(f,z):
    # Fit the complex data, not just magnitude. Nonnegative modal strengths guarantee positive real impedance.
    # Candidates span local peak center/width; broad auxiliary modes cover smooth background.
    pk,_=find_peaks(abs(z),prominence=abs(z).max()*.002,distance=12)
    widths=peak_widths(abs(z),pk,rel_height=.5)[0]*(f[1]-f[0])
    candidates=[]
    for i,ww in zip(pk,widths):
        for offset in [-2,0,2]:
            for factor in [.65,1.,1.6]:
                candidates.append((max(10,f[i]+offset),max(2,ww*factor)*2*np.pi))
    for ff in [20,100,250,500,1000,2000,3500,5000,6500,9000,15000]:
        candidates.append((ff,2*np.pi*ff*.8))
    s=2j*np.pi*f
    # Columns parameterized by peak impedance (scaled to 1e7 Pa*s/m3).
    A=np.column_stack([np.ones_like(s)]+[d*s/(s*s+d*s+(2*np.pi*ff)**2) for ff,d in candidates])
    w=1/np.maximum(abs(z)/1e7,.1)
    C=A*w[:,None];target=z/1e7*w
    sol,_=nnls(np.vstack([C.real,C.imag]),np.r_[target.real,target.imag],maxiter=20*A.shape[1])
    pred=A@sol*1e7
    modes=[dict(f=float(ff),d=float(d),K=float(d*a*1e7)) for (ff,d),a in zip(candidates,sol[1:]) if a>1e-8]
    err=float(np.linalg.norm((pred-z)*w)/np.linalg.norm(z*w))
    return dict(R=float(sol[0]*1e7),modes=modes,weighted_complex_error=err,relative_l2=float(np.linalg.norm(pred-z)/np.linalg.norm(z)),phase_error_deg=float(np.median(abs(np.angle(pred/z,deg=True)))),min_real=float(pred.real.min())),pred
def prepare():
    from openwind import ImpedanceComputation
    OUT.mkdir(parents=True,exist_ok=True)
    a=np.loadtxt(ROOT/'experiments/reference-01/openwind-impedance.csv',delimiter=',',skiprows=1);f=a[:,0];z=a[:,1]+1j*a[:,2]
    # Short assumed cup/shank proxy, not measured mouthpiece. Full geometry exactly from Reference 01.
    short=np.asarray(ImpedanceComputation(f,[[0.,.0085],[.035,.00585],[.085,.00585]],temperature=20).impedance).reshape(-1)
    fits={}
    for name,y in [('full',z),('short',short)]:
        assert np.isfinite(y).all()
        q,est=fit(f,y);fits[name]=q
        np.savetxt(OUT/(name+'-fit.csv'),np.c_[f,y.real,y.imag,est.real,est.imag],delimiter=',',header='frequency_hz,reference_real,reference_imag,fit_real,fit_imag',comments='')
        print(name,q['weighted_complex_error'],q['phase_error_deg'],len(q['modes']),flush=True)
    (OUT/'fits.json').write_text(json.dumps(fits,indent=2,allow_nan=False))
def rms(x):return float(np.sqrt(np.mean(x*x)))
def measure(c,work):
    rate=c['config']['rate'];id=c['id'];sl=slice(int(.24*rate),int(.42*rate))
    v={k:b.read(work,id,k) for k in ['pressure','appliedPressure','boreFlow','apFlow','gapHistory','borePower']}
    p=v['appliedPressure'][sl];u=v['boreFlow'][sl];gap=v['gapHistory'][sl]
    def ac(a):return a-a.mean()
    m=b.metrics(v['boreFlow'],rate)
    # Do not call an oscillation sustained based on near-zero absolute signal.
    # Flow and gap must oscillate, with pressure feedback reported separately.
    f=m['hz'];periodic=f is not None and m['correlation']>.8 and rms(ac(u))>1e-6 and rms(ac(gap))>1e-8
    phase=None;zr=None;zi=None
    if periodic:
        w=np.hanning(len(u));k=np.exp(-2j*np.pi*f*np.arange(len(u))/rate)
        P=np.dot(ac(p)*w,k);U=np.dot(ac(u)*w,k);G=np.dot(ac(gap)*w,k)
        if abs(P)>1e-8 and abs(G)>1e-12:phase=float(np.angle(P/G,deg=True))
        if abs(U)>1e-9:
            z=P/U;zr=float(z.real);zi=float(z.imag)
    blocks=v['appliedPressure'][:len(v['appliedPressure'])//(rate//100)*(rate//100)].reshape(-1,rate//100)
    env=np.sqrt(np.mean((blocks-blocks.mean(axis=1,keepdims=True))**2,axis=1))
    return dict(status='periodic' if periodic else 'no-sustained-tone',flow_hz=f,correlation=m['correlation'],drift_cents=m['drift_cents'],flow_ac_rms=rms(ac(u)),pressure_ac_rms=rms(ac(p)),gap_ac_rms=rms(ac(gap)),mean_gap_area_m2=float(gap.mean()),pressure_gap_phase_deg=phase,operating_Z_real=zr,operating_Z_imag=zi,ac_power_W=float(np.mean(ac(p)*ac(u))),mean_power_W=float(np.mean(p*u)),pressure_envelope_10ms=env.tolist())
def shard(k):
    fits=json.loads((OUT/'fits.json').read_text());dest=OUT/f'shard-{k}';dest.mkdir(parents=True,exist_ok=True)
    cases=[]
    for tissue,t in [('short-lip',{'length':.002}),('soft-center',{'peripheral':2,'central':.25})]:
        for load in ['off','legacy','short','full']:
            for p in [3000,6000,9000]:
                cfg=dict(t,rate=96000,seconds=.5,pressure=p)
                if load=='off':cfg['feedback']=False
                if load in fits:cfg['boreFit']=fits[load]
                cases.append(dict(id=f'{tissue}-{load}-{p}',load=load,tissue=tissue,pressure=p,config=cfg))
    rows=[]
    def run(cs,work):
        inp=work/'in.json';inp.write_text(json.dumps(dict(cases=cs,folder=work.as_posix())))
        subprocess.run(['node',str(ROOT/'scripts/render-brass-85.mjs'),str(inp)],check=True)
        for c,s in zip(cs,json.loads((work/'stats.json').read_text())):
            row={k:v for k,v in c.items() if k!='config'};row['rate']=c['config']['rate']
            if 'error' in s:row.update(status='unstable',error=s['error'])
            else:
                row.update(measure(c,work));row['diagnostics']=s['diagnostics']
                if row['status']=='periodic':
                    # Pressure and flow proxies, NOT radiation or calibrated perceived loudness.
                    for key in ['pressure','boreFlow']:
                        signal=b.read(work,c['id'],key);signal=signal-signal.mean()
                        b.write_wav(dest/(c['id']+'-'+key+'.wav'),signal,c['config']['rate'])
            rows.append(row)
    with tempfile.TemporaryDirectory() as td:
        work=Path(td);cs=cases[k::2];run(cs,work)
        # Same physical condition with twice the sample rate; no parameter retuning.
        fine=[dict(c,id=c['id']+'-fine',config=dict(c['config'],rate=192000)) for c in cs if c['pressure']==9000 and c['load'] in ('legacy','full')]
        if fine:run(fine,work)
    (dest/'rows.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
def aggregate():
    rows=[]
    for k in range(2):
        d=OUT/f'shard-{k}';rows+=json.loads((d/'rows.json').read_text())
        for p in d.glob('*.wav'):shutil.copyfile(p,OUT/p.name)
        shutil.rmtree(d)
    assert len(rows)==28
    (OUT/'results.json').write_text(json.dumps(dict(cases=rows,limitations='Passive fitted input impedance, not measured bore. Explicit one-step delayed coupling, reduced strip fluid, no oral acoustics, no spatial standing-wave map. Off uses zero downstream pressure as control, not complete free buzzing model. Short geometry assumed. WAVs pressure/flow proxies, not radiated sound.'),indent=2,allow_nan=False))
    sections=''.join(f'<section><h2>{r["id"]}</h2><p>{r["status"]} / {r.get("flow_hz")} Hz / pressure AC RMS {r.get("pressure_ac_rms")} Pa</p>'+''.join(f'<p>{label}<audio controls preload="none" src="{r["id"]}-{key}.wav"></audio></p>' for key,label in [('pressure','管内圧力（参考）'),('boreFlow','流量（参考）')] if (OUT/(r['id']+'-'+key+'.wav')).exists())+'</section>' for r in rows)
    (OUT/'index.html').write_text('<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><style>body{font:16px system-ui;max-width:850px;margin:auto;padding:16px}audio{width:100%}</style><h1>8.5 音響負荷と唇の相互作用</h1><p>圧力・流量の参考音であり放射音ではない。短管は仮定形状、offは圧力を0とした対照条件。</p>'+sections+'<a href="results.json">全結果</a> / <a href="fits.json">インピーダンス近似</a></html>',encoding='utf-8')
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='aggregate':aggregate()
    else:shard(int(sys.argv[1]))
