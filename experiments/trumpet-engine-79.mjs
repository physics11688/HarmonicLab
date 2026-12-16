// 7.6: SI-valued outward-striking lip oscillator coupled to a modal impedance.
// The default bore and radiation weights are synthetic; not measured trumpet data.
export function renderPhysical(o={}){
 const rate=o.rate??96000,dt=1/rate,T=o.seconds??.5,n=Math.round(T*rate),f0=o.f0??440,lip=o.lip??.8,Ql=o.Ql??8,mu=o.mu??2,h0=o.h0??.0001,width=o.width??.012,P=o.pressure??6000,rho=1.2,R=o.R??1.5e7;
 if(![rate,T,f0,lip,Ql,mu,h0,width,P,R].every(Number.isFinite)||rate<48000||T<.3||T>5||f0<100||f0>1500||lip<=0||Ql<=0||mu<=0||h0<0||width<=0||P<0||R<=0)throw Error('Invalid physical controls');
 const w=2*Math.PI*f0*lip,d=w/Ql,spring=w*w;
 const contact=o.contactHz??0,contactZeta=o.contactZeta??.5;
 if(!Number.isFinite(contact)||contact<0||contact>4000||!Number.isFinite(contactZeta)||contactZeta<0||contactZeta>2)throw Error('Invalid contact parameters');
 const wc=2*Math.PI*contact,kc=wc*wc,dc=2*contactZeta*wc;
 let h=h0+1e-7,v=0,p=0,u=0,rad=0,prev=0,contactSamples=0,maxOverlap=0;
 const defaults=Array.from({length:12},(_,i)=>{const f=f0*(i+1)*(1+(o.inharm??.001)*i);return {frequency:f,Q:(o.Qb??35)*(1+.02*i),resistance:R/(1+.35*i),radiation:Math.min(1,(f/1800)**1.5)/(1+(f/10000)**2)*(i%2?-1:1)}});
 // Optional measured/fitted positive-real modal impedance: R in Pa s/m^3.
 const m=(o.modes??defaults).map(a=>{if(!(a.frequency>0&&a.frequency<.4*rate&&a.Q>0&&a.resistance>0&&Number.isFinite(a.radiation)))throw Error('Invalid impedance mode');const w=2*Math.PI*a.frequency,g=w/a.Q,damp=Math.exp(-g*dt/2);return {p:0,q:0,cos:Math.cos(w*dt),sin:Math.sin(w*dt),damp,g:g*a.resistance,weight:a.radiation}});
 const x=new Float32Array(n),pressure=new Float32Array(n),aperture=new Float32Array(n),flow=new Float32Array(n);let peak=0,maxp=0;
 for(let i=0;i<n;i++){
  const t=i*dt,ramp=Math.min(1,t/(o.attack??.045)),rise=o.smoothAttack?ramp*ramp*(3-2*ramp):ramp,env=Math.min(1,rise,(T-t)/.06),mouth=P*Math.max(0,env),feedback=o.feedback===false?0:p;
  // mu: lip mass per area [kg/m²]. Inelastic contact at zero aperture.
  const force=(mouth-feedback)/mu-spring*(h-h0);
  if(contact){
   // Unilateral compliant contact; dashpot acts only during compression.
   // Signed h is a virtual overlap, not a negative physical opening.
   const restoring=h<0?-kc*h:0,damping=h<0&&v<0?dc:0;
   v=(v+dt*(force+restoring))/(1+dt*(d+damping));h+=dt*v;
   if(h<0){contactSamples++;maxOverlap=Math.max(maxOverlap,-h)}
  }else{
   v=(v+dt*force)/(1+dt*d);h+=dt*v;if(h<0){contactSamples++;h=0;if(v<0)v=0}
  }
  if(h>.005||h<-.002||!Number.isFinite(h))throw Error('unstable aperture');
  // Quasi-steady Bernoulli valve; known approximation for pulsating flow.
  const dp=mouth-feedback;u=width*Math.max(0,h)*Math.sign(dp)*Math.sqrt(2*Math.abs(dp)/rho);
  p=0;rad=0;
  // Z_m(s)=R_m*a_m*s/(s²+a_m*s+w_m²); split dissipative/rotational update.
  for(const a of m){const z=a.p*a.damp+a.g*u*dt*.5,q=a.q;a.p=(z*a.cos+q*a.sin)*a.damp+a.g*u*dt*.5;a.q=q*a.cos-z*a.sin;p+=a.p;rad+=a.weight*a.p}
  // Uncalibrated radiation proxy, not a solved bell transfer function.
  const y=rad-prev;prev+=.015*y;x[i]=y;pressure[i]=p;aperture[i]=Math.max(0,h);flow[i]=u;peak=Math.max(peak,Math.abs(y));maxp=Math.max(maxp,Math.abs(p));
 }
 return {x,pressure,aperture,flow,peak,maxp,rate,contactFraction:contactSamples/n,maxOverlap};
}
export function analyzePhysical(a,target){
 const rate=a.rate,x=a.x.slice(Math.floor(.24*rate),Math.floor(.42*rate)),mean=x.reduce((s,v)=>s+v,0)/x.length,z=Array.from(x,v=>v-mean);
 const rms=Math.sqrt(z.reduce((s,v)=>s+v*v,0)/z.length);
 const lo=Math.floor(rate/(target*1.25)),hi=Math.ceil(rate/(target*.8)),vals=[];
 for(let k=lo-1;k<=hi+1;k++){let s=0,p=0,q=0;for(let j=k;j<z.length;j+=2){s+=z[j]*z[j-k];p+=z[j]**2;q+=z[j-k]**2}vals.push(s/Math.sqrt(p*q+1e-20))}
 let j=1;for(let k=2;k<vals.length-1;k++)if(vals[k]>vals[j])j=k;
 const d=.5*(vals[j-1]-vals[j+1])/(vals[j-1]-2*vals[j]+vals[j+1]||1),hz=rate/(lo-1+j+Math.max(-.5,Math.min(.5,d)));
 return {rms,hz,corr:vals[j],cents:1200*Math.log2(hz/target)};
}