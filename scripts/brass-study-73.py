"""7.3 waveform-preserving experiments, no target audio used for synthesis."""
from pathlib import Path
from fractions import Fraction
import json, tempfile, subprocess, html, math
import numpy as np
from scipy import signal
from brass_metrics_72 import download, active, features, compare, wav, RATE
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-73'
OUT.mkdir(parents=True,exist_ok=True)
M=json.loads((ROOT/'experiments/trumpet-model.json').read_text(encoding='utf-8'))
PREV=json.loads((ROOT/'experiments/brass-72/results.json').read_text(encoding='utf-8'))
TRAIN=set(PREV['train']); VALID=set(PREV['validation']); TEST=set(PREV['test'])
assert not TRAIN&VALID and not TRAIN&TEST and not VALID&TEST
METHODS=['waveform','hybrid','residual']
LABEL={'recording':'実演録音（評価用）','baseline':'7.1 倍音合成','prior':'7.2 最適化','waveform':'7.3 A：実録音波形・時間伸縮','hybrid':'7.3 B：実録音発音＋倍音合成','residual':'7.3 C：発音＋実録音残差','edited':'倍音編集例（第2倍音 +6 dB）'}
def rms(x):return float(np.sqrt(np.mean(x*x)+1e-15))
def fade(x):
    x=x.copy();k=min(96,len(x)//2);w=np.linspace(0,1,k)
    x[:k]*=w;x[-k:]*=w[::-1];return x
def pitchshift(x,src,dst):
    ratio=Fraction(float(src/dst)).limit_denominator(512)
    return signal.resample_poly(x,ratio.numerator,ratio.denominator)
def stretch(x,n,f0):
    # WSOLA-inspired: fixed onset/release, similarity search in sustained body.
    L=max(192,int(round(6*RATE/f0)));L+=L%2;H=L//2
    if len(x)<2*L or n<2*L:return signal.resample(x,n)
    atk=min(int(.15*RATE),len(x)//4,n//4)
    rel=min(int(.10*RATE),len(x)//5,n//5)
    xp=np.array([0,atk,n-rel,n]);fp=np.array([0,atk,len(x)-rel,len(x)])
    out=np.zeros(n+L);weights=np.zeros(n+L)
    win=np.hanning(L+2)[1:-1];radius=max(8,int(RATE/f0*1.15))
    previous=0
    for i in range(0,n,H):
        center=int(round(np.interp(i,xp,fp)))
        nominal=min(max(0,center),len(x)-L)
        if i==0:j=0
        else:
            lo=max(0,nominal-radius,previous-H)
            hi=min(len(x)-L,nominal+radius)
            if lo>hi:lo=hi=nominal
            target=out[i:i+H]/np.maximum(weights[i:i+H],1e-9)
            if rms(target)<1e-7:j=nominal
            else:
                seg=x[lo:hi+H]
                corr=signal.correlate(seg,target,mode='valid',method='auto')
                energy=np.convolve(seg*seg,np.ones(H),mode='valid')
                score=corr/np.sqrt(energy*np.dot(target,target)+1e-15)
                score-=.025*np.abs(np.arange(lo,hi+1)-nominal)/max(radius,1)
                j=lo+int(np.argmax(score))
        out[i:i+L]+=x[j:j+L]*win;weights[i:i+L]+=win;previous=j
    return fade((out/np.maximum(weights,1e-9))[:n])
def harmonic_parts(x,f0,gain=None):
    # Phase-preserving spectral edit; complementary residual by subtraction.
    L=1024;overlap=768
    f,t,z=signal.stft(x,RATE,nperseg=L,noverlap=overlap,boundary='zeros',padded=True)
    h=np.round(f/f0).astype(int)
    valid=(h>=1)&(h<=32)&(f<RATE*.47)
    width=np.maximum(34,h*f0*.018)
    mask=np.exp(-.5*((f-h*f0)/width)**2)*valid
    if gain is not None:mask=mask*np.where(h==gain[0],10**(gain[1]/20)-1,0)
    _,p=signal.istft(z*mask[:,None],RATE,nperseg=L,noverlap=overlap,boundary=True)
    p=np.pad(p,(0,max(0,len(x)-len(p))))[:len(x)]
    return p if gain is None else x+p
def align(a,b,start,end,f0):
    # A single phase adjustment at the handoff, no target recording access.
    r=max(1,int(RATE/f0));s=max(r,start);e=min(len(a)-r,end)
    if e<=s:return b
    ref=a[s:e];best=0;score=-2
    for d in range(-r,r+1):
        z=b[s+d:e+d];q=float(np.dot(ref,z)/(np.linalg.norm(ref)*np.linalg.norm(z)+1e-12))
        if q>score:best=d;score=q
    return np.interp(np.arange(len(b))+best,np.arange(len(b)),b,left=0,right=0)
def hybridize(a,b,f0):
    # Match sustain RMS, align phase, keep 90 ms of source onset, fade over 50 ms.
    n=len(a);start=min(int(.09*RATE),n//5);end=min(int(.14*RATE),n//3)
    q=slice(max(end,n//4),max(end+1,3*n//4))
    b=b*rms(a[q])/max(rms(b[q]),1e-8)
    b=align(a,b,start,end,f0)
    w=np.clip((np.arange(n)-start)/max(end-start,1),0,1)
    w=.5-.5*np.cos(np.pi*w)
    return fade((1-w)*a+w*b)
def synthesize(source,src_f0,f0,n,prior):
    a=stretch(pitchshift(source,src_f0,f0),n,f0)
    b=hybridize(a,prior,f0)
    # Remove the model's noise estimate; use transposed recording's residual.
    a_h=harmonic_parts(a,f0);p_h=harmonic_parts(prior,f0)
    a_r=a-a_h
    periodic=p_h*rms(a_h)/max(rms(p_h),1e-8)
    c=hybridize(a,periodic+a_r,f0)
    return {'waveform':a,'hybrid':b,'residual':c}
def save_json(o):
    (OUT/'results.json').write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def render_previous(records,targets,c,folder):
    p=folder/'input.json'
    args={'model':dict(M,records=records),'targets':[dict(id=t['id'],f0=t['f0'],layer=t['layer'],seconds=t['n']/RATE) for t in targets],'config':c,'folder':folder.as_posix()}
    p.write_text(json.dumps(args,allow_nan=False),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-72.mjs'),str(p)],check=True)
    return {t['id']:np.fromfile(folder/(t['id']+'.f32'),dtype='<f4').astype(float) for t in targets}
# Tests on synthetic signal before any network or model evaluation.
z=np.arange(RATE)/RATE
x=.3*np.sin(2*np.pi*440*z)+.1*np.sin(2*np.pi*880*z)
y=stretch(pitchshift(x,440,550),RATE,550)
assert len(y)==RATE and np.isfinite(y).all()
p=np.abs(np.fft.rfft(y[3000:18000]*np.hanning(15000)));freq=np.fft.rfftfreq(15000,1/RATE)
assert abs(freq[np.argmax(p)]-550)<8
assert np.array_equal(harmonic_parts(x,440,(2,0)),x)
assert rms(harmonic_parts(x,440,(2,6)))>rms(x)
print('Synthetic pitch, length and harmonic edit tests passed',flush=True)
records=[r for r in M['records'] if r['note'] in TRAIN]
sources={(r['note'],r['layer']):active(download(r)) for r in records}
targets=[]
for i,r in enumerate(M['records']):
    if r['note'] in VALID|TEST:
        ref=active(download(r))
        n=int(np.clip(len(ref),.3*RATE,5*RATE))
        targets.append(dict(id=f'clip{i:02}',f0=r['f0'],layer=r['layer'],note=r['note'],split='validation' if r['note'] in VALID else 'test',n=n,ref=ref))
base=dict(clarity=0.,attack=.7,brilliance=.35,tilt=0.,air=0.,phase=0.,noise=1.,pitch=1.,onset=0.,harmonicAttack=0.,steep=0.,resolution=64)
assert PREV['best']['resolution']==64
with tempfile.TemporaryDirectory() as d:
    folder=Path(d)
    baseline=render_previous(records,targets,base,folder)
    prior=render_previous(records,targets,PREV['best'],folder)
    stats=[];sounds={}
    for t in targets:
        ident=t['id'];f0=t['f0'];n=t['n']
        # Nearest training pitch, same velocity layer; never use held-out recording as input.
        src=min((r for r in records if r['layer']==t['layer']),key=lambda r:abs(np.log(r['f0']/f0)))
        assert src['note'] in TRAIN
        samples=synthesize(sources[(src['note'],src['layer'])],src['f0'],f0,n,prior[ident])
        samples.update(baseline=baseline[ident],prior=prior[ident])
        ref=features(t['ref'],f0)
        for key,x in samples.items():
            assert len(x)==n and np.isfinite(x).all() and rms(x)>1e-6,(ident,key)
            score,parts=compare(features(x,f0),ref)
            stats.append(dict(id=ident,split=t['split'],method=key,score=score,**parts))
        sounds[ident]=dict(recording=t['ref'],**samples)
        t['source_note']=src['note']
        print(ident,t['split'],'source',src['note'],flush=True)
    summary={split:{k:float(np.mean([r['score'] for r in stats if r['split']==split and r['method']==k])) for k in ['baseline','prior']+METHODS} for split in ['validation','test']}
    selected=min(METHODS,key=lambda k:summary['validation'][k])
    clips=[]
    for t in targets:
        if t['split']!='test':continue
        ident=t['id'];audio=sounds[ident]
        audio['edited']=harmonic_parts(audio['waveform'],t['f0'],(2,6))
        norm={k:x/rms(x) for k,x in audio.items()}
        gain=min(.12,.95/max(np.max(abs(x)) for x in norm.values()))
        for k,x in norm.items():wav(OUT/f'{ident}-{k}.wav',x*gain)
        clips.append({k:v for k,v in t.items() if k!='ref'})
    result=dict(status='complete',train=sorted(TRAIN),validation=sorted(VALID),test=sorted(TEST),source=M['source'],license=M['license'],selection=selected,summary=summary,details=stats,clips=clips)
    save_json(result)
    print('7.3 validation-selected:',selected,flush=True)
    print('Scores:',json.dumps(summary),flush=True)
    audio=''.join(f'<section><h2>{t["f0"]:.1f} Hz・強弱層 {t["layer"]}</h2><p>合成元：学習用 {html.escape(t["source_note"])}（録音ファイルのラベル）</p>'+''.join(f'<p>{LABEL[k]}<br><audio controls preload="none" src="{t["id"]}-{k}.wav"></audio></p>' for k in LABEL)+'</section>' for t in clips)
    rows=''.join(f'<tr><td>{LABEL[k]}</td><td>{summary["validation"][k]:.4f}</td><td>{summary["test"][k]:.4f}</td></tr>' for k in ['baseline','prior']+METHODS)
    page=f"""<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HarmonicLab 7.3 波形比較</title><style>body{{font:16px system-ui;max-width:850px;margin:auto;padding:18px;background:#f4f6fa;color:#182b40}}section{{background:white;padding:14px;border-radius:10px;margin:14px 0}}audio{{width:100%}}table{{border-collapse:collapse;width:100%}}td,th{{padding:8px;border-bottom:1px solid #ddd;text-align:left}}</style><h1>7.3 金管音色：合成方式を比較</h1><p>評価用録音は合成に使用していません。各音高・強弱の7音源はRMSを統一。比較誤差は音楽的品質を保証しません。</p><p>検証データで選ばれた方式：{LABEL[selected]}。他の方式も耳で比較してください。</p><table><tr><th>方式</th><th>検証誤差</th><th>独立評価誤差</th></tr>{rows}</table>{audio}<p>VSCO 2 CE (CC0)。<a href="results.json">詳細結果</a> · <a href="../brass-72/">7.2</a> · <a href="../../">本体</a></p></html>"""
    (OUT/'index.html').write_text(page,encoding='utf-8')
