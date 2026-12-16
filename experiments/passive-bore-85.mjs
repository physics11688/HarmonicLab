// Positive-real impedance: R + sum K*s/(s*s+d*s+w*w), K,d,w positive.
// Implicit midpoint integration of each passive resonator, input held per step.
// Internal energy identity exact up to rounding; coupling to the lip is still explicitly lagged.
export class PassiveBore{
 constructor(fit,rate){
  this.dt=1/rate;this.h=this.dt/2;this.R=fit.R;
  if(!Number.isFinite(this.R)||this.R<0)throw Error('negative resistance');
  this.m=fit.modes.map(({f,d,K})=>{if(!(f>0&&d>0&&K>0))throw Error('nonpassive mode');const w=2*Math.PI*f;return {w,d,K,p:0,q:0,inv:1/(1+this.h*d+(this.h*w)**2)}});
  this.work=0;this.loss=0;
 }
 step(U){
  let p=this.R*U,diss=this.R*U*U;
  for(const a of this.m){
   const v=(a.p-this.h*a.w*a.q+this.h*a.K*U)*a.inv;
   a.p=2*v-a.p;a.q+=this.dt*a.w*v;p+=v;diss+=a.d*v*v/a.K;
  }
  this.work+=this.dt*p*U;this.loss+=this.dt*diss;return p;
 }
 energy(){const stored=this.m.reduce((s,a)=>s+(a.p*a.p+a.q*a.q)/(2*a.K),0);return {stored,work:this.work,loss:this.loss,residual:this.work-this.loss-stored}}
}
