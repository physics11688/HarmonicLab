import {readFileSync,writeFileSync} from 'node:fs';
import {render as base} from '../experiments/trumpet-engine-71.mjs';
const {model,targets,config,folder}=JSON.parse(readFileSync(process.argv[2],'utf8'));
const rate=24000;
for(const t of targets){
 const c=config;
 const model2={...model,records:model.records.map(r=>{
  const N=r.frames.length;
  const frames=r.frames.map((f,i)=>{
   const z=f.slice(),time=i/(N-1),gate=Math.min(1,time*12,(1-time)*12);
   z[2]=f[2].map((a,h)=>a*Math.exp(c.tilt*Math.log2(h+1)/6+c.air*Math.exp(-(((h+1)*r.f0-3500)**2)/5000000)));
   z[3]=f[3].map((p,h)=>{
    const near=r.frames.slice(Math.max(0,i-2),Math.min(N,i+3));
    const re=near.reduce((s,v)=>s+Math.cos(v[3][h])*v[2][h],0),im=near.reduce((s,v)=>s+Math.sin(v[3][h])*v[2][h],0);
    return p+gate*c.phase*Math.atan2(Math.sin(Math.atan2(im,re)-p),Math.cos(Math.atan2(im,re)-p))
   });
   z[4]=f[4]*c.noise;z[0]=1+(f[0]-1)*c.pitch;
   if(c.onset){const gain=Math.exp(c.onset*Math.exp(-time*r.duration/.09));z[2]=z[2].map(v=>v*gain);z[4]*=gain}
   if(c.harmonicAttack){z[2]=z[2].map((v,h)=>v*Math.exp(c.harmonicAttack*Math.log2(h+1)/5*Math.exp(-time*r.duration/.06)))}
   return z;
  });return {...r,frames};
 })};
 let x=base(model2,t.f0,t.layer===1?0:1,t.seconds,rate,32,c.clarity,c.attack,c.brilliance);
 // A weak differentiating nonlinearity, not a physical bore/shock-wave solver.
 if(c.steep){let prev=0;for(let i=0;i<x.length;i++){const y=x[i],d=y-prev;prev=y;x[i]=y+c.steep*(y*d-.2*d*d)}}
 let peak=0;for(const v of x){if(!Number.isFinite(v))throw Error('nonfinite');peak=Math.max(peak,Math.abs(v))}if(peak>0.85)for(let i=0;i<x.length;i++)x[i]*=.85/peak;
 writeFileSync(folder+'/'+t.id+'.f32',Buffer.from(x.buffer,x.byteOffset,x.byteLength));
}
