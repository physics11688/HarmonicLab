import {readFileSync,writeFileSync} from 'node:fs';
import {render as base} from '../experiments/trumpet-engine-75.mjs';
const {model,targets,config,folder}=JSON.parse(readFileSync(process.argv[2],'utf8'));
const rate=24000;
for(const t of targets){
 const c=config,reg=Math.max(-1,Math.min(1,Math.log2(t.f0/520))),vel=t.layer===1?-1:1;
 const model2={...model,records:model.records.map(r=>{
  const N=r.frames.length;
  const frames=r.frames.map((f,i)=>{
   const z=f.slice(),time=i/(N-1),gate=Math.min(1,time*12,(1-time)*12);
   z[2]=f[2].map((a,h)=>{
    const hz=(h+1)*r.f0, logh=Math.log2(h+1)/6;
    const band=(fc,w)=>Math.exp(-((Math.log2(Math.max(1,hz)/fc)/w)**2)*.5);
    const early=Math.exp(-time*r.duration/.075);
    return a*Math.exp((c.tilt+c.registerTilt*reg+c.velocityTilt*vel)*logh+c.air*Math.exp(-(((h+1)*r.f0-3500)**2)/5000000)+c.body*band(900,.85)+c.presence*band(2400,.75)+c.brass*band(6000,.8)+early*(c.onsetLow*band(900,1)+c.onsetHigh*band(4000,1)));
   });
   z[3]=f[3].map((p,h)=>{
    let d=0;
    if(c.phase){const near=r.frames.slice(Math.max(0,i-2),Math.min(N,i+3));
     const re=near.reduce((s,v)=>s+Math.cos(v[3][h])*v[2][h],0),im=near.reduce((s,v)=>s+Math.sin(v[3][h])*v[2][h],0);
     d=gate*c.phase*Math.atan2(Math.sin(Math.atan2(im,re)-p),Math.cos(Math.atan2(im,re)-p));
    }
    return p+d+c.phaseCurve*Math.sin(Math.PI*h/31)*gate;
   });
   z[4]=f[4]*c.noise*Math.exp(c.noiseAttack*Math.exp(-time*r.duration/.08));z[0]=1+(f[0]-1)*c.pitch;
   if(c.onset){const gain=Math.exp(c.onset*Math.exp(-time*r.duration/.09));z[2]=z[2].map(v=>v*gain);z[4]*=gain}
   if(c.harmonicAttack){z[2]=z[2].map((v,h)=>v*Math.exp(c.harmonicAttack*Math.log2(h+1)/5*Math.exp(-time*r.duration/.06)))}
   return z;
  });return {...r,frames};
 })};
 let x=base(model2,t.f0,t.layer===1?0:1,t.seconds,rate,32,c.clarity,c.attack,c.brilliance,c.noiseColor,t.micro??null);
 if(c.steep){let prev=0;for(let i=0;i<x.length;i++){const y=x[i],d=y-prev;prev=y;x[i]=y+c.steep*(y*d-.2*d*d)}}
 let peak=0;for(const v of x){if(!Number.isFinite(v))throw Error('nonfinite');peak=Math.max(peak,Math.abs(v))}if(peak>0.85)for(let i=0;i<x.length;i++)x[i]*=.85/peak;
 writeFileSync(folder+'/'+t.id+'.f32',Buffer.from(x.buffer,x.byteOffset,x.byteLength));
}