"""8.3 active-strain FEM + static 3D CFD + one offline traction-feedback iteration."""
from pathlib import Path
import json, subprocess, tempfile, shutil, sys
import numpy as np
from aperture_cfd_83 import snapshot,verify
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'experiments'/'brass-83'
CONFIGS=[dict(contraction=.12,centerActivation=.35,fiberAngle=.35),dict(contraction=.22,centerActivation=.35,fiberAngle=.35),dict(contraction=.32,centerActivation=.2,fiberAngle=.55)]
def solid(cfg,d):
    d.mkdir(parents=True,exist_ok=True)
    inp=d/'input.json';inp.write_text(json.dumps(dict(config=cfg,folder=d.as_posix())),encoding='utf-8')
    subprocess.run(['node',str(ROOT/'scripts/render-brass-83.mjs'),str(inp)],check=True)
    j=json.loads((d/'solid.json').read_text(encoding='utf-8'))
    a=np.fromfile(d/'x.f32',dtype='<f4').astype(float)
    y=a[int(.24*cfg['rate']):int(.42*cfg['rate'])]
    j['sustain_rms']=float(np.sqrt(np.mean(y*y)))
    return j
def run(k):
    dest=OUT/f'shard-{k}';dest.mkdir(parents=True,exist_ok=True)
    cfg=dict(rate=96000,seconds=.5,pre=.12,frames=True,frameRate=100,foundation=550,**CONFIGS[k])
    result=dict(case=k,config=cfg,cfd_verification=verify())
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        try:
            a=solid(cfg,root/'reduced')
            frame=min(a['frames'],key=lambda f:abs(f['t']-.25))
            result['reduced_solid']={x:y for x,y in a.items() if x!='frames' and x!='reference'}
            (dest/'reduced-motion.json').write_text(json.dumps(a,allow_nan=False),encoding='utf-8')
            result['snapshot_time']=frame['t'];result['cfd']=[]
            coeff=None
            for res in [(12,20,24),(18,30,36)]:
                try:
                    s,co,p,v,m=snapshot(frame,a['nx'],a['nz'],res,9000.)
                    assert s['mass_relative_residual']<1e-8
                    result['cfd'].append(s)
                    coeff=co
                    np.savez_compressed(dest/('cfd-'+'x'.join(map(str,res))+'.npz'),pressure_Pa=p,velocity_m_s=v,fluid_mask=m,cell_size_mm=np.asarray(s['cell_size_mm']))
                except (ValueError,AssertionError) as err:
                    result['cfd'].append(dict(resolution=list(res),error=str(err)))
            if coeff is not None:
                result['pressure_coefficients']=coeff
                try:
                    b=solid(dict(cfg,cfdPressure=coeff),root/'feedback')
                    result['offline_feedback_solid']={x:y for x,y in b.items() if x!='frames' and x!='reference'}
                    (dest/'feedback-motion.json').write_text(json.dumps(b,allow_nan=False),encoding='utf-8')
                except subprocess.CalledProcessError as err:result['offline_feedback_error']=str(err)
        except subprocess.CalledProcessError as err:result['solid_error']=str(err)
    (dest/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
def aggregate():
    rows=[]
    for k in range(3):
        d=OUT/f'shard-{k}';j=json.loads((d/'result.json').read_text(encoding='utf-8'));rows.append(j)
        for p in d.iterdir():
            if p.name!='result.json':shutil.copyfile(p,OUT/f'case{k}-{p.name}')
        shutil.rmtree(d)
    assert [r['case'] for r in rows]==[0,1,2]
    (OUT/'results.json').write_text(json.dumps(dict(cases=rows,limitations='Prescribed ramped active strain with spatially varying fiber directions, fixed voxel snapshot CFD, one offline pressure-traction feedback iteration; not full moving-wall FSI or physiological validation. No audio published.'),indent=2,allow_nan=False),encoding='utf-8')
    print('8.3 cases',len(rows),'successful CFD grids',sum('steps' in s for r in rows for s in r.get('cfd',[])))
if __name__=='__main__':
    if sys.argv[1]=='aggregate':aggregate()
    else:run(int(sys.argv[1]))
