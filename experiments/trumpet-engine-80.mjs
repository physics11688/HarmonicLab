// 8.0: 3-D deformable two-lip lattice + moving-wall strip hydraulics.
// Experimental reduced FSI, not continuum FEM or full 3-D Navier-Stokes.
export function simulate(o={}){
 const rate=o.rate??96000,dt=1/rate,T=o.seconds??.5,N=Math.round(T*rate);
 const nz=o.nz??7,nx=o.nx??4,ny=2, W=o.width??.012,L=o.length??.003,H=.003;
 const dx=L/(nx-1),dz=W/(nz-1),rho=1.2,eta=1.8e-5,E=o.E??30000,foundation=o.foundation??320,stretch=o.stretch??.04,P=o.pressure??9000;
 const nodes=2*nx*nz*ny,idx=(l,i,j,k)=>((l*nx+i)*nz+j)*ny+k;
 const r=new Float64Array(nodes*3),r0=new Float64Array(r.length),v=new Float64Array(r.length),F=new Float64Array(r.length),mass=new Float64Array(nodes),fixed=new Uint8Array(nodes);
 const scale=o.asymmetry??1.2,edges=[];
 for(let l=0;l<2;l++)for(let i=0;i<nx;i++)for(let j=0;j<nz;j++)for(let k=0;k<ny;k++){
  const a=idx(l,i,j,k),b=3*a,sign=l===0?1:-1,z=(j/(nz-1)-.5)*W,t=i/(nx-1),lens=Math.max(.015,Math.sqrt(Math.max(0,1-(2*z/W)**2)));
  const gap=(.00016+.00060*(2*t-1)**2)*lens;
  r0[b]=i*dx;r0[b+1]=sign*(gap/2+k*H);r0[b+2]=z;
  mass[a]=1050*dx*dz*H*.5*(i===0||i===nx-1?.5:1)*(j===0||j===nz-1?.5:1)*(l===0?scale:1/scale);
  fixed[a]=(j===0||j===nz-1)?1:0;
 }
 r.set(r0);
 // Prescribed lateral boundary displacement models the effect of corner tension,
 // not explicit muscle fibers or active muscle control.
 for(let a=0;a<nodes;a++)if(fixed[a])r[3*a+2]*=1+stretch;
 for(let l=0;l<2;l++)for(let i=0;i<nx;i++)for(let j=0;j<nz;j++)for(let k=0;k<ny;k++){
  const a=idx(l,i,j,k);
  for(let di=0;di<=1;di++)for(let dj=-1;dj<=1;dj++)for(let dk=-1;dk<=1;dk++){
   if(di===0&&(dj<0||dj===0&&dk<=0))continue;
   const ii=i+di,jj=j+dj,kk=k+dk;if(ii>=nx||jj<0||jj>=nz||kk<0||kk>=ny)continue;
   const b=idx(l,ii,jj,kk),u=3*a,w=3*b;
   const len=Math.hypot(r0[w]-r0[u],r0[w+1]-r0[u+1],r0[w+2]-r0[u+2]);
   const anis=di===0&&dj!==0&&dk===0?1.6:1;
   const ks=E*dx*dz*H/(len*len)*anis/(Math.abs(di)+Math.abs(dj)+Math.abs(dk)===1?1:3);
   edges.push([u,w,len,ks,.10*Math.sqrt(ks*(mass[a]+mass[b])*.5)]);
  }
 }
 const strips=nz-1,cells=nx-1,ns=strips*cells,oldQ=new Float64Array(ns),q=new Float64Array(ns);
 const M=new Float64Array(cells),R=new Float64Array(cells),offset=new Float64Array(cells),wall=new Float64Array(cells),area=new Float64Array(cells);
 const gapHistory=new Float32Array(N),x=new Float32Array(N),pressure=new Float32Array(N),apFlow=new Float32Array(N),swept=new Float32Array(N),frames=[];
 const modes=Array.from({length:12},(_,i)=>{const f=348.88*(i+1)*(1+.001*i),w=2*Math.PI*f,g=w/(35*(1+.02*i)),d=Math.exp(-g*dt/2);return {p:0,q:0,cos:Math.cos(w*dt),sin:Math.sin(w*dt),d,g:g*35e6/(1+.35*i),weight:Math.min(1,(f/1800)**1.5)/(1+(f/10000)**2)*(i%2?-1:1)}});
 let p=0,prev=0,maxContinuity=0,contacts=0,maxDisplacement=0,maxVelocity=0,peakPressure=0,minGap=1,regularized=0,elasticEnergy=0;
 const alpha=1-Math.pow(1-.015,96000/rate),omega=2*Math.PI*foundation;
 function face(l,i,j){return [3*idx(l,i,j,0),3*idx(l,i+1,j,0),3*idx(l,i,j+1,0),3*idx(l,i+1,j+1,0)]}
 const faces=Array.from({length:ns},(_,s)=>[face(0,Math.floor(s/strips),s%strips),face(1,Math.floor(s/strips),s%strips)]);
 // Precomputed face lists, with deformed gap and local slope pressure loading.
 function avg(a,k,A){return (A[a[0]+k]+A[a[1]+k]+A[a[2]+k]+A[a[3]+k])*.25}
 function load(a,sign,pr){
  const sx=(r[a[1]+1]+r[a[3]+1]-r[a[0]+1]-r[a[2]+1])/(2*dx);
  const sz=(r[a[2]+1]+r[a[3]+1]-r[a[0]+1]-r[a[1]+1])/(2*dz);
  const fy=sign*pr*dx*dz*.25;
  for(const b of a){F[b]-=fy*sx;F[b+1]+=fy;F[b+2]-=fy*sz}
 }
 for(let it=0;it<N;it++){
  const t=it*dt,env=Math.max(0,Math.min(1,t/.060,(T-t)/.06)),pm=P*env,pb=o.feedback===false?0:p;
  F.fill(0);elasticEnergy=0;
  // Nonlinear central springs in a spatial lattice, with axial and diagonal links.
  for(const [a,b,l,k,d] of edges){
   const X=r[b]-r[a],Y=r[b+1]-r[a+1],Z=r[b+2]-r[a+2],n=Math.sqrt(X*X+Y*Y+Z*Z);
   if(n<l*.08||!Number.isFinite(n))throw Error('collapsed lattice edge');
   const speed=((v[b]-v[a])*X+(v[b+1]-v[a+1])*Y+(v[b+2]-v[a+2])*Z)/n;
   const s=(k*(n-l)+d*speed)/n;
   F[a]+=s*X;F[a+1]+=s*Y;F[a+2]+=s*Z;F[b]-=s*X;F[b+1]-=s*Y;F[b+2]-=s*Z;
   elasticEnergy+=.5*k*(n-l)**2;
  }
  // Passive attachment of outer tissue to the surrounding embouchure.
  for(let a=0;a<nodes;a++)if(!fixed[a]&&a%ny===1){
   const b=3*a,m=mass[a];
   for(let k=0;k<3;k++)F[b+k]-=m*(omega*omega*(r[b+k]-r0[b+k])+omega/4*v[b+k]);
  }
  // Node-pair nonpenetration penalty. Normal along gap axis; not full surface contact.
  for(let i=0;i<nx;i++)for(let j=1;j<nz-1;j++){
   const a=3*idx(0,i,j,0),b=3*idx(1,i,j,0),h=r[a+1]-r[b+1];minGap=Math.min(minGap,h);
   if(h<0){
    contacts++;
    const m=Math.min(mass[a/3],mass[b/3]),wc=2*Math.PI*3500;
    const f=m*(wc*wc*(-h)+wc*Math.max(0,v[b+1]-v[a+1]));
    F[a+1]+=f;F[b+1]-=f;
   }
  }
  let U=0,Us=0,Aout=0;
  // Moving-wall continuity: each axial cell has q_in-q_out=dV/dt.
  // Use incompressible strip flow, inertance, slit viscosity and a lumped exit loss.
  // A 15 um numerical floor regularizes near closure; leakage is tracked.
  for(let j=0;j<strips;j++){
   let tail=0,minA=Infinity,co=0,constant=0;
   for(let i=cells-1;i>=0;i--){
    const k=i*strips+j,[a,b]=faces[k],h=avg(a,1,r)-avg(b,1,r),hd=avg(a,1,v)-avg(b,1,v);
    const he=Math.max(.000015,h);if(h<.000015)regularized++;
    const A=dz*he;area[i]=A;minA=Math.min(minA,A);
    wall[i]=dx*dz*hd;offset[i]=tail+.5*wall[i];tail+=wall[i];
    M[i]=rho*dx/A;R[i]=12*eta*dx/(dz*he**3);
    co+=M[i]/dt+R[i];
    constant+=(M[i]/dt+R[i])*offset[i]-M[i]*oldQ[k]/dt;
   }
   // Solve monotone quadratic for exit flow; signed, permits reversal.
   const D=pm-pb-constant,B=rho/(2*minA*minA),qe=Math.sign(D)*2*Math.abs(D)/(co+Math.sqrt(co*co+4*B*Math.abs(D)));
   let pin=pm;
   for(let i=0;i<cells;i++){
    const k=i*strips+j,qi=qe+offset[i],drop=M[i]*(qi-oldQ[k])/dt+R[i]*qi;
    const pr=pin-.5*drop;
    load(faces[k][0],1,pr);load(faces[k][1],-1,pr);
    pin-=drop;q[k]=qi;
    if(i>0)maxContinuity=Math.max(maxContinuity,Math.abs((q[(i-1)*strips+j]-qi)-.5*(wall[i-1]+wall[i])));
   }
   U+=qe;Aout+=area[cells-1];
  }
  oldQ.set(q);
  // Pressure forces and swept flow on rear/front projected tissue faces.
  for(let l=0;l<2;l++)for(let j=0;j<nz;j++)for(let k=0;k<ny;k++){
   const a=3*idx(l,0,j,k),b=3*idx(l,nx-1,j,k);
   const A=dz*H*.5*(j===0||j===nz-1?.5:1);
   F[a]+=pm*A;F[b]-=pb*A;Us+=A*v[b];
  }
  // Bore feedback; same synthetic modal impedance as 7.x, not measured bore.
  let rad=0;p=0;
  for(const a of modes){const z=a.p*a.d+a.g*(U+Us)*dt*.5,qq=a.q;a.p=(z*a.cos+qq*a.sin)*a.d+a.g*(U+Us)*dt*.5;a.q=qq*a.cos-z*a.sin;p+=a.p;rad+=a.weight*a.p}
  const y=rad-prev;prev+=alpha*y;x[it]=y;pressure[it]=p;apFlow[it]=U;swept[it]=Us;gapHistory[it]=Aout;
  peakPressure=Math.max(peakPressure,Math.abs(p));
  for(let a=0;a<nodes;a++)if(!fixed[a]){
   const b=3*a;
   for(let k=0;k<3;k++){v[b+k]=(v[b+k]+dt*F[b+k]/mass[a])/(1+dt*120);r[b+k]+=dt*v[b+k];maxVelocity=Math.max(maxVelocity,Math.abs(v[b+k]));maxDisplacement=Math.max(maxDisplacement,Math.abs(r[b+k]-r0[b+k]))}
  }
  if(!Number.isFinite(maxDisplacement)||!Number.isFinite(p)||maxDisplacement>.012||peakPressure>150000||maxVelocity>80)throw Error('unstable coupled lattice');
  if(o.frames&&it%Math.round(rate/1000)===0)frames.push({t,positions:Array.from(r,v=>v*1000)});
 }
 return {x,pressure,apFlow,swept,gapHistory,rate,frames,reference:Array.from(r0,v=>v*1000),nodes,edges:edges.length,nx,nz,diagnostics:{maxContinuity,contacts,maxDisplacement,maxVelocity,peakPressure,minGap,regularizedFraction:regularized/(N*ns),elasticEnergy}};
}
