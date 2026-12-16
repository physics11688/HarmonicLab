// Passive acoustic finite-volume ladder: pressure cells, volume-flow edges.
// Implicit midpoint, tridiagonal elimination. Cell-centered inlet port.
// Boundary: parallel radiation resistance and inertance (low-ka approximation).
export class DistributedBore{
 constructor(o,rate){
  this.rate=rate;this.dt=1/rate;this.h=this.dt/2;this.rho=1.2;this.c=343.2;
  this.L=o.length??1.4;this.n=Math.ceil(this.L/(o.dx??.005));this.dx=this.L/this.n;
  const n=this.n,h=this.h,rho=this.rho,c=this.c,dx=this.dx;
  const radius=x=>o.radius??(x<.035?.0085+(.00585-.0085)*x/.035:.00585+.05415*Math.max(0,Math.min(1,(x-1.05)/.35))**2.6);
  this.area=Float64Array.from({length:n},(_,i)=>Math.PI*radius((i+.5)*dx)**2);
  this.edgeArea=Float64Array.from({length:n},(_,i)=>Math.PI*radius((i+1)*dx)**2);
  this.C=Float64Array.from(this.area,a=>a*dx/(rho*c*c));
  this.M=Float64Array.from(this.edgeArea,(a,i)=>rho*dx*(i===n-1?.5:1)/a);
  // Approximate frequency-independent viscothermal damping around 350 Hz.
  // Exact broadband thermoviscous loss is not modeled here.
  const ref=2*Math.PI*(o.lossHz??350),nu=1.5e-5,pr=.71,gamma=1.4,scale=o.lossScale??1;
  this.R=Float64Array.from(this.M,(m,i)=>scale*m*Math.sqrt(2*nu*ref)/Math.sqrt(this.edgeArea[i]/Math.PI));
  this.G=Float64Array.from(this.C,(v,i)=>scale*v*(gamma-1)*Math.sqrt(2*nu*ref/pr)/Math.sqrt(this.area[i]/Math.PI));
  const rb=radius(this.L),Zc=rho*c/(Math.PI*rb*rb);
  this.Rrad=Zc*(o.radiationR??1.5);this.Lrad=Zc*.6133*rb/c;
  this.anechoic=!!o.anechoic;if(this.anechoic)this.Rrad=Zc;
  this.reff=this.anechoic?this.Rrad:this.Rrad/(1+h*this.Rrad/this.Lrad);
  this.p=new Float64Array(n);this.u=new Float64Array(n);this.pm=new Float64Array(n);this.um=new Float64Array(n);this.a=new Float64Array(n);
  this.b=new Float64Array(n);this.inv=new Float64Array(n);this.cp=new Float64Array(n);this.lower=new Float64Array(n);this.di=new Float64Array(n);
  for(let i=0;i<n;i++){
   this.inv[i]=1/(1+h/this.M[i]*(this.R[i]+(i===n-1?this.reff:0)));
   this.b[i]=this.inv[i]*h/this.M[i];
  }
  for(let i=0;i<n;i++){
   const l=i?this.b[i-1]:0,r=this.b[i];
   const lo=-h*l/this.C[i],up=i<n-1?-h*r/this.C[i]:0;
   const d=1+h*(this.G[i]+l+r)/this.C[i];
   this.lower[i]=lo;this.di[i]=1/(d-(i?lo*this.cp[i-1]:0));this.cp[i]=up*this.di[i];
  }
  this.q=0;this.bellFlow=0;this.radiated=0;this.work=0;this.loss=0;this.radiationLoss=0;this.lastIn=0;this.lastPort=0;
  this.probeIndex=Array.from({length:33},(_,i)=>Math.round(i*(n-1)/32));
  this.probeGeometry=this.probeIndex.map(i=>({x:(i+.5)*dx,area:this.area[i]}));
 }
 step(U){
  const n=this.n,h=this.h,last=n-1;
  for(let i=0;i<n;i++)this.a[i]=this.inv[i]*(this.u[i]+(i===last&&!this.anechoic?h/this.M[i]*this.reff*this.q:0));
  for(let i=0;i<n;i++){
   const rhs=this.p[i]+h/this.C[i]*((i?this.a[i-1]:U)-this.a[i]);
   this.pm[i]=(rhs-(i?this.lower[i]*this.pm[i-1]:0))*this.di[i];
  }
  for(let i=n-2;i>=0;i--)this.pm[i]-=this.cp[i]*this.pm[i+1];
  let diss=0;
  for(let i=0;i<n;i++){
   const m=this.a[i]+this.b[i]*(this.pm[i]-(i<last?this.pm[i+1]:0));this.um[i]=m;
   this.u[i]=2*m-this.u[i];this.p[i]=2*this.pm[i]-this.p[i];
   diss+=this.R[i]*m*m+this.G[i]*this.pm[i]*this.pm[i];
  }
  const ub=this.um[last],pr=this.reff*(ub-(this.anechoic?0:this.q));
  if(!this.anechoic)this.q+=this.dt*pr/this.Lrad;
  this.radiated=this.rho/(4*Math.PI)*(ub-this.bellFlow)/this.dt; // far-field monopole proxy at 1 m
  this.bellFlow=ub;this.lastIn=U;this.lastPort=this.pm[0];
  const radloss=pr*pr/this.Rrad;
  this.work+=this.dt*this.lastPort*U;this.loss+=this.dt*(diss+radloss);this.radiationLoss+=this.dt*radloss;
  return this.lastPort;
 }
 probe(){
  const p=[],u=[];
  for(const i of this.probeIndex){p.push(this.pm[i]);u.push(.5*((i?this.um[i-1]:this.lastIn)+this.um[i]));}
  return {p,u};
 }
 energy(){
  let stored=this.anechoic?0:.5*this.Lrad*this.q*this.q;
  for(let i=0;i<this.n;i++)stored+=.5*(this.C[i]*this.p[i]**2+this.M[i]*this.u[i]**2);
  return {stored,work:this.work,loss:this.loss,radiationLoss:this.radiationLoss,residual:this.work-this.loss-stored,cells:this.n,dx:this.dx};
 }
}
