// Experimental temporal regularization: not a trained quality classifier.
export function stabilizedModel(model,amount){
 if(amount===0)return model;
 const records=model.records.map(r=>{
 const rows=r.frames, N=rows.length, frames=rows.map((row,i)=>{
 const t=i/(N-1),gate=Math.min(1,Math.max(0,(t-.12)/.12),Math.max(0,(.88-t)/.12)),mix=amount*gate;
 if(!mix)return row;
 const neighbors=rows.slice(Math.max(0,i-3),Math.min(N,i+4));
 const avg=(fn)=>neighbors.reduce((s,v)=>s+fn(v),0)/neighbors.length;
 const amps=row[2].map((v,h)=>{
 // Smooth harmonic-to-envelope ratio rather than the attack/decay itself.
 const target=avg(z=>z[2][h]/Math.max(.035,z[1]))*row[1];
 const a=mix*(.35+.65*h/31);
 return Math.max(0,v*(1-a)+target*a);
 });
 const phases=row[3].map((v,h)=>{
 const a=avg(z=>Math.cos(z[3][h])*z[2][h]),b=avg(z=>Math.sin(z[3][h])*z[2][h]);
 if(Math.hypot(a,b)<1e-7)return v;
 const delta=Math.atan2(Math.sin(Math.atan2(b,a)-v),Math.cos(Math.atan2(b,a)-v));
 return v+mix*.7*delta;
 });
 // Preserve measured slow pitch contour while attenuating rapid jitter.
 return [row[0]*(1-mix*.8)+avg(z=>z[0])*mix*.8,row[1],amps,phases,row[4]];
 });
 return {...r,frames};
 });
 return {...model,records};
}

// 7.1: time-map the measured onset independently of the held portion.
export function attackMap(record,seconds,amount){
 const rows=record.frames,n=rows.length-1;
 if(!amount||n<4)return t=>t;
 const ref=rows.map(r=>r[1]).sort((a,b)=>a-b)[Math.floor(n*.7)];
 let j=rows.findIndex(r=>r[1]>=.8*ref);
 if(j<1||j>n*.65||!(ref>1e-6))return t=>t;
 const u=j/n, native=Number.isFinite(record.duration)&&record.duration>0?record.duration:seconds;
 const natural=Math.max(.018,Math.min(.085,u*native*.65));
 const target=u*(1-amount)+Math.min(u,natural/seconds)*amount;
 return t=>t<=target?u*t/target:u+(1-u)*(t-target)/(1-target);
}

// Independent spectral interpolation model. No upstream synthesis code copied.
export function render(model,hz,velocity,seconds,rate=44100,count=32,clarity=0,attack=0,brilliance=0,noiseColor=0,micro=null){
 if(!Number.isFinite(hz)||hz<=0||!Number.isFinite(velocity)||velocity<0||velocity>1||!Number.isFinite(seconds)||seconds<.2||seconds>5||!Number.isInteger(rate)||rate<22050||rate>96000||!Number.isInteger(count)||count<1||count>32)throw Error("Invalid synthesis settings");
 if(!Number.isFinite(clarity)||clarity<0||clarity>1)throw Error("Invalid stability amount");
 if(![attack,brilliance].every(v=>Number.isFinite(v)&&v>=0&&v<=1))throw Error('Invalid articulation');
 if(clarity>0)model=stabilizedModel(model,clarity);
 const layers=[1,3].map(layer=>model.records.filter(r=>r.layer===layer).sort((a,b)=>a.f0-b.f0));
 const picks=layers.map(list=>{let j=list.findIndex(r=>r.f0>=hz);if(j<0)j=list.length-1;const b=list[j],a=list[Math.max(0,j-1)],t=a===b?0:Math.max(0,Math.min(1,Math.log(hz/a.f0)/Math.log(b.f0/a.f0)));return [a,b,t]});
 const weights=[(1-velocity)*(1-picks[0][2]),(1-velocity)*picks[0][2],velocity*(1-picks[1][2]),velocity*picks[1][2]], rec=[picks[0][0],picks[0][1],picks[1][0],picks[1][1]];
 const n=Math.round(rate*seconds),x=new Float32Array(n),step=128, H=Math.min(count,Math.floor(rate*.47/hz)), absolute=Math.max(...model.records.map(r=>r.peak),1e-6);
 const maps=rec.map(r=>attackMap(r,seconds,attack));
 let phase=0,seed=1234567,noiseLP=0,noiseSlow=0,peak=0;
 function features(t){let a=new Float64Array(H),hi=new Float64Array(H),pr=new Float64Array(H),pi=new Float64Array(H),f=0,res=0;for(let k=0;k<4;k++){let r=rec[k],u=maps[k](t)*(r.frames.length-1),j=Math.floor(u),q=u-j,A=r.frames[j],B=r.frames[Math.min(j+1,r.frames.length-1)],w=weights[k],gain=r.peak/absolute;f+=w*(A[0]*(1-q)+B[0]*q);res+=w*gain*(A[4]*(1-q)+B[4]*q);for(let h=0;h<H;h++){let aa=A[2][h]*(1-q),bb=B[2][h]*q;a[h]+=w*gain*(aa+bb);if(brilliance&&k>=2)hi[h]+=(k===2?1-picks[1][2]:picks[1][2])*gain*(aa+bb);pr[h]+=w*(aa*Math.cos(A[3][h])+bb*Math.cos(B[3][h]));pi[h]+=w*(aa*Math.sin(A[3][h])+bb*Math.sin(B[3][h]));}}if(brilliance){let ea=0,eh=0;for(let h=0;h<H;h++){ea+=a[h]**2;eh+=hi[h]**2}
 if(ea>1e-12&&eh>1e-12){const g=Math.sqrt(ea/eh),mix=brilliance*(.20+.80*Math.exp(-t*seconds/.11));let e=0;for(let h=0;h<H;h++){a[h]=(1-mix)*a[h]+mix*g*hi[h];e+=a[h]**2}const z=Math.sqrt(ea/Math.max(e,1e-12));for(let h=0;h<H;h++)a[h]*=z;}}
 if(micro&&micro.amount>0){
  const u=Math.max(0,Math.min(1,(t-.16)/.68)),j=u*(micro.rows.length-1),k=Math.floor(j),q=j-k;
  const r=micro.rows[k],s=micro.rows[Math.min(k+1,micro.rows.length-1)],v=i=>r[i]*(1-q)+s[i]*q;
  const gate=Math.max(0,Math.min(1,(t-.10)/.10,(.94-t)/.10))*micro.amount;
  f*=Math.pow(2,gate*v(0)*micro.pitch/1200);
  const common=gate*v(1);
  for(let h=0;h<H;h++){
   const amp=h<10?v(2+h):v(11);
   a[h]*=Math.exp(gate*amp+common);
   if(h<10){const d=gate*micro.phase*v(12+h),re=pr[h],im=pi[h];pr[h]=re*Math.cos(d)-im*Math.sin(d);pi[h]=re*Math.sin(d)+im*Math.cos(d);}
  }
  res*=Math.exp(common);
 }
 return {a,pr,pi,f,res}}
 let A=features(0),B=features(Math.min(1,step/(n-1)));
 for(let i=0;i<n;i++){if(i&&i%step===0){A=B;B=features(Math.min(1,(i+step)/(n-1)))}const q=(i%step)/step;phase=(phase+2*Math.PI*hz*(A.f*(1-q)+B.f*q)/rate)%(2*Math.PI);let y=0;for(let h=0;h<H;h++){let amp=A.a[h]*(1-q)+B.a[h]*q,phi=Math.atan2(A.pi[h]*(1-q)+B.pi[h]*q,A.pr[h]*(1-q)+B.pr[h]*q);y+=amp*Math.cos((h+1)*phase+phi)}seed=(Math.imul(seed,1664525)+1013904223)>>>0;const noise=seed/4294967296*2-1;noiseLP+=.18*(noise-noiseLP);noiseSlow+=.035*(noise-noiseSlow);const colored=noiseColor>=0?(noise-noiseLP)*(1-noiseColor)+(noiseLP-noiseSlow)*noiseColor*2.1:(noise-noiseLP)*(1+noiseColor)+(noise-noiseSlow)*(-noiseColor);y+=colored*(.35-.12*clarity)*(A.res*(1-q)+B.res*q);const fade=Math.min(1,i/(rate*(.012-.008*attack)),(n-1-i)/(rate*.025));x[i]=y*fade;peak=Math.max(peak,Math.abs(x[i]))}
 const scale=Math.min(.55,.85/Math.max(peak,1e-9));for(let i=0;i<n;i++)x[i]*=scale;x[0]=0;x[n-1]=0;return x;
}