// 8.4: controlled continuation from the 8.2 equilibrium to 8.3 active strain.
// Geometry and constitutive parameters blended; audio is never blended.
export function simulate(o={}){
 const rate=o.rate??96000,dt=1/rate,T=o.seconds??.5,N=Math.round(T*rate);
 const nz=o.nz??13,nx=o.nx??4,ny=2,W=o.width??.018,L=o.length??.004,H=.003;
 const contraction=o.contraction??.22,apertureCells=o.apertureCells??4,bulk=o.bulk??600000,pre=o.pre??.08,preN=Math.round(pre*rate);
 if(nz%2!==1||apertureCells%2!==0||apertureCells<2||apertureCells>=nz-1||contraction<0||contraction>=.45||bulk<0)throw Error('invalid geometry');
 const lo=(nz-1-apertureCells)/2,hi=lo+apertureCells,seal=j=>j<=lo||j>=hi,span=1-contraction;
 const dx=L/(nx-1),dz=W/(nz-1),rho=1.2,eta=1.8e-5,E=o.E??30000,foundation=o.foundation??550,P=o.pressure??9000;
 const nodes=2*nx*nz*ny,idx=(l,i,j,k)=>((l*nx+i)*nz+j)*ny+k;
 const r=new Float64Array(nodes*3),r0=new Float64Array(r.length),anchor=new Float64Array(r.length),v=new Float64Array(r.length),F=new Float64Array(r.length),mass=new Float64Array(nodes),fixed=new Uint8Array(nodes);
 const scale=o.asymmetry??1.2,edges=[];const peripheral=o.peripheral??4,central=o.central??.55;
 for(let l=0;l<2;l++)for(let i=0;i<nx;i++)for(let j=0;j<nz;j++)for(let k=0;k<ny;k++){
  const a=idx(l,i,j,k),b=3*a,sign=l===0?1:-1,z=(j/(nz-1)-.5)*W,t=i/(nx-1),lens=seal(j)?0:Math.sqrt(Math.max(0,1-((j-(nz-1)/2)/(apertureCells/2))**2));
  const gap=((o.gap??.00018)+.00025*(1-t)**2)*lens;
  r0[b]=i*dx;r0[b+1]=sign*(gap/2+k*H);r0[b+2]=z;
  mass[a]=1050*dx*dz*H*.5*(i===0||i===nx-1?.5:1)*(j===0||j===nz-1?.5:1)*(l===0?scale:1/scale);
  fixed[a]=(j===0||j===nz-1)?1:0;
 }
 // Prescribed volume-preserving medial contraction, not explicit muscle dynamics.
 for(let a=0;a<nodes;a++){const b=3*a;anchor[b]=r0[b];anchor[b+1]=r0[b+1]/span;anchor[b+2]=r0[b+2]*span}
 const mix=o.activeMix??0;if(mix<0||mix>1)throw Error('invalid activeMix');r.set(anchor);for(let i=0;i<r.length;i++)r[i]+=(r0[i]-r[i])*mix;anchor.set(r);
 const tets=[];
 function tet(a,b,c,d){
  const X=r0[b]-r0[a],Y=r0[b+1]-r0[a+1],Z=r0[b+2]-r0[a+2],u=r0[c]-r0[a],v=r0[c+1]-r0[a+1],w=r0[c+2]-r0[a+2],p=r0[d]-r0[a],q=r0[d+1]-r0[a+1],s=r0[d+2]-r0[a+2];
  const V=(X*(v*s-w*q)+Y*(w*p-u*s)+Z*(u*q-v*p))/6;
  if(Math.abs(V)<1e-15)throw Error('degenerate reference tet');
  const bx=(v*s-w*q)/(6*V),by=(w*p-u*s)/(6*V),bz=(u*q-v*p)/(6*V),cx=(q*Z-s*Y)/(6*V),cy=(s*X-p*Z)/(6*V),cz=(p*Y-q*X)/(6*V),ex=(Y*w-Z*v)/(6*V),ey=(Z*u-X*w)/(6*V),ez=(X*v-Y*u)/(6*V);
  const zmid=Math.abs((r0[a+2]+r0[b+2]+r0[c+2]+r0[d+2])*.25),yfrac=Math.max(0,Math.min(1,zmid/(W*apertureCells/(2*(nz-1)))));
  const mu=E/3*(central+(peripheral-central)*yfrac*yfrac);
  const xc=(r0[a]+r0[b]+r0[c]+r0[d])*.25/L,zc=(r0[a+2]+r0[b+2]+r0[c+2]+r0[d+2])/(2*W);
  const activationWeight=(o.centerActivation??.35)+(1-(o.centerActivation??.35))*Math.min(1,Math.abs(zc)*2.6)**2;
  const theta=(o.fiberAngle??.35)*Math.sign(zc)*(2*xc-1);
  tets.push([a,b,c,d,V,bx,by,bz,cx,cy,cz,ex,ey,ez,mu,activationWeight,Math.sin(theta),Math.cos(theta)]);
 }
 for(let l=0;l<2;l++)for(let i=0;i<nx-1;i++)for(let j=0;j<nz-1;j++){
  const a=3*idx(l,i,j,0),b=3*idx(l,i+1,j,0),c=3*idx(l,i,j+1,0),d=3*idx(l,i+1,j+1,0),e=3*idx(l,i,j,1),f=3*idx(l,i+1,j,1),g=3*idx(l,i,j+1,1),h=3*idx(l,i+1,j+1,1);
  tet(a,b,d,h);tet(a,d,c,h);tet(a,c,g,h);tet(a,g,e,h);tet(a,e,f,h);tet(a,f,b,h);
 }
 let maxVolumeError=0,volumeErrorSum=0,volumeSamples=0,minVolumeRatio=Infinity;
 // Compressible neo-Hookean tetrahedral FEM with volume-preserving active strain
 // Fa = diag(1,1/span,span); Fe=F Fa^-1. Constant active contraction after preparation.
 // W = mu/2 (tr(Fe^T Fe)-3) - mu log J + bulk/2 (log J)^2.
 function volumes(activation){
  let sum=0;
  for(const [a,b,c,d,V,bx,by,bz,cx,cy,cz,ex,ey,ez,mu,aw,st,ct] of tets){
   const X=r[b]-r[a],Y=r[b+1]-r[a+1],Z=r[b+2]-r[a+2],u=r[c]-r[a],v=r[c+1]-r[a+1],w=r[c+2]-r[a+2],p=r[d]-r[a],q=r[d+1]-r[a+1],s=r[d+2]-r[a+2];
   // Fa contracts along the curved x-z fiber, expands in y, and has determinant one.
   const lam=1-contraction*((1-mix)+mix*activation*aw),inv=1/lam-1,angle=Math.atan2(st,ct)*mix,ss=Math.sin(angle),cc=Math.cos(angle),gxx=1+inv*ss*ss,gxz=inv*ss*cc,gzz=1+inv*cc*cc;
   const ax=X*bx+u*cx+p*ex,ay=X*by+u*cy+p*ey,az=X*bz+u*cz+p*ez,dx=Y*bx+v*cx+q*ex,dy=Y*by+v*cy+q*ey,dz=Y*bz+v*cz+q*ez,hx=Z*bx+w*cx+s*ex,hy=Z*by+w*cy+s*ey,hz=Z*bz+w*cz+s*ez;
   const A=ax*gxx+az*gxz,B=ay*lam,C=ax*gxz+az*gzz,D=dx*gxx+dz*gxz,Ee=dy*lam,G=dx*gxz+dz*gzz,H=hx*gxx+hz*gxz,I=hy*lam,K=hx*gxz+hz*gzz;
   const c0=Ee*K-G*I,c1=G*H-D*K,c2=D*I-Ee*H,c3=C*I-B*K,c4=A*K-C*H,c5=B*H-A*I,c6=B*G-C*Ee,c7=C*D-A*G,c8=A*Ee-B*D;
   const J=A*c0+B*c1+C*c2,err=J-1;
   if(!Number.isFinite(J)||J<=.1||J>=5)throw Error('tetrahedron collapse or inversion');
   minVolumeRatio=Math.min(minVolumeRatio,J);maxVolumeError=Math.max(maxVolumeError,Math.abs(err));sum+=err*err;
   const log=Math.log(J),f=(bulk*log-mu)/J,vol=Math.abs(V);
   const t0=mu*A+f*c0,t1=mu*B+f*c1,t2=mu*C+f*c2,t3=mu*D+f*c3,t4=mu*Ee+f*c4,t5=mu*G+f*c5,t6=mu*H+f*c6,t7=mu*I+f*c7,t8=mu*K+f*c8;
   const p0=t0*gxx+t2*gxz,p1=t1*lam,p2=t0*gxz+t2*gzz,p3=t3*gxx+t5*gxz,p4=t4*lam,p5=t3*gxz+t5*gzz,p6=t6*gxx+t8*gxz,p7=t7*lam,p8=t6*gxz+t8*gzz;
   function force(n,gx,gy,gz){const fx=-vol*(p0*gx+p1*gy+p2*gz),fy=-vol*(p3*gx+p4*gy+p5*gz),fz=-vol*(p6*gx+p7*gy+p8*gz);F[n]+=fx;F[n+1]+=fy;F[n+2]+=fz;F[a]-=fx;F[a+1]-=fy;F[a+2]-=fz}
   force(b,bx,by,bz);force(c,cx,cy,cz);force(d,ex,ey,ez);
   elasticEnergy+=vol*(mu/2*(A*A+B*B+C*C+D*D+Ee*Ee+G*G+H*H+I*I+K*K-3)-mu*log+bulk/2*log*log);
  }
  volumeErrorSum+=sum/tets.length;volumeSamples++;
 }
 // Tied lateral contact: imposed ideal seal, not predicted frictional contact.
 function sealPairs(){
  for(let i=0;i<nx;i++)for(let j=0;j<nz;j++)if(seal(j)){
   const a=3*idx(0,i,j,0),b=3*idx(1,i,j,0);
   for(let k=0;k<3;k++){const m=mass[a/3],n=mass[b/3],z=(m*r[a+k]+n*r[b+k])/(m+n),w=(m*v[a+k]+n*v[b+k])/(m+n);r[a+k]=r[b+k]=z;v[a+k]=v[b+k]=w}
  }
 }
 sealPairs();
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
 let workFluid=0,workSupportLoss=0,workContactLoss=0,workBore=0,workWindow=0,windowKinetic=0,windowElastic=0,kineticStart=0,kineticEnd=0,dissipation=0,contactDiss=0,fluidPower=0,closedStrips=0,maxSideGap=0,peakArea=0,meanArea=0,areaCount=0,maxSealFlow=0;let p=0,prev=0,maxContinuity=0,contacts=0,maxDisplacement=0,maxVelocity=0,peakPressure=0,minGap=1,regularized=0,elasticEnergy=0;
 const alpha=1-Math.pow(1-.015,96000/rate),omega=2*Math.PI*foundation;
 function face(l,i,j){return [3*idx(l,i,j,0),3*idx(l,i+1,j,0),3*idx(l,i,j+1,0),3*idx(l,i+1,j+1,0)]}
 const faces=Array.from({length:ns},(_,s)=>[face(0,Math.floor(s/strips),s%strips),face(1,Math.floor(s/strips),s%strips)]);
 // Precomputed face lists, with deformed gap and local slope pressure loading.
 function avg(a,k,A){return (A[a[0]+k]+A[a[1]+k]+A[a[2]+k]+A[a[3]+k])*.25}
 function load(a,sign,pr){
  const sx=(r[a[1]+1]+r[a[3]+1]-r[a[0]+1]-r[a[2]+1])/(2*dx);
  const sz=(r[a[2]+1]+r[a[3]+1]-r[a[0]+1]-r[a[1]+1])/(2*dz*span);
  const fy=sign*pr*dx*dz*span*.25;
  for(const b of a){F[b]-=fy*sx;F[b+1]+=fy;F[b+2]-=fy*sz;fluidPower+=fy*(-sx*v[b]+v[b+1]-sz*v[b+2])}
 }
 for(let step=0;step<N+preN;step++){
  const it=step-preN,t=it*dt,env=Math.max(0,Math.min(1,t/.060,(T-t)/.06)),pm=P*env,pb=o.feedback===false?0:p;
  F.fill(0);elasticEnergy=0;dissipation=0;contactDiss=0;fluidPower=0;
  // Elastic forces from the continuum tetrahedral energy.
  const phase=preN?Math.min(1,step/(.65*preN)):1,activation=phase*phase*(3-2*phase);
  for(let a=0;a<nodes;a++){const b=3*a,z=Math.abs(r0[b+2])/(W/2),local=1-contraction*((1-mix)+mix*activation*(.35+.65*Math.min(1,z*1.5)**2));
   anchor[b]=r0[b];anchor[b+1]=r0[b+1]/local;anchor[b+2]=r0[b+2]*local;
   if(fixed[a])for(let k=0;k<3;k++){v[b+k]=(anchor[b+k]-r[b+k])/dt;r[b+k]=anchor[b+k]}
  }
  volumes(activation);
  // Passive attachment to contracted reference.
  for(let a=0;a<nodes;a++)if(!fixed[a]&&a%ny===1){
   const b=3*a,m=mass[a],z=Math.abs(r0[b+2])/(W/2),s=(o.centralSupport??.25)+(1-(o.centralSupport??.25))*Math.min(1,z*2.5)**2;
   for(let k=0;k<3;k++){const kf=m*omega*omega*s*(k===0?2:1),df=m*omega*(o.supportDamping??.10)*s;F[b+k]-=kf*(r[b+k]-anchor[b+k])+df*v[b+k];elasticEnergy+=.5*kf*(r[b+k]-anchor[b+k])**2;dissipation+=df*v[b+k]**2}
  }
  // Node-pair nonpenetration penalty. Normal along gap axis; not full surface contact.
  for(let i=0;i<nx;i++)for(let j=1;j<nz-1;j++){
   const a=3*idx(0,i,j,0),b=3*idx(1,i,j,0),h=r[a+1]-r[b+1];if(seal(j)){maxSideGap=Math.max(maxSideGap,Math.abs(h));continue}minGap=Math.min(minGap,h);
   if(h<0){
    contacts++;
    const m=Math.min(mass[a/3],mass[b/3]),wc=2*Math.PI*3500;
    const f=m*(wc*wc*(-h)+wc*Math.max(0,v[b+1]-v[a+1]));
    F[a+1]+=f;F[b+1]-=f;contactDiss+=m*wc*Math.max(0,v[b+1]-v[a+1])**2;elasticEnergy+=.5*m*wc*wc*h*h;
   }
  }
  let U=0,Us=0,Aout=0;
  // Moving-wall continuity: each axial cell has q_in-q_out=dV/dt.
  // Use incompressible strip flow, inertance, slit viscosity and a lumped exit loss.
  // Closed lateral strips have no connected flow path. No leakage floor.
  for(let j=0;j<strips;j++){
   if(j<lo||j>=hi){for(let i=0;i<cells;i++){const k=i*strips+j;q[k]=oldQ[k]=0;maxSealFlow=Math.max(maxSealFlow,Math.abs(q[k]))}continue}
   let shut=false;
   for(let i=0;i<cells;i++){const [a,b]=faces[i*strips+j];if(avg(a,1,r)-avg(b,1,r)<=.000005)shut=true}
   if(shut){closedStrips++;for(let i=0;i<cells;i++){const k=i*strips+j;q[k]=oldQ[k]=0}continue}
   let tail=0,minA=Infinity,co=0,constant=0;
   for(let i=cells-1;i>=0;i--){
    const k=i*strips+j,[a,b]=faces[k],h=avg(a,1,r)-avg(b,1,r),hd=avg(a,1,v)-avg(b,1,v);
    const he=h,bw=dz*span;
    const A=bw*he;area[i]=A;minA=Math.min(minA,A);
    wall[i]=dx*bw*hd;offset[i]=tail+.5*wall[i];tail+=wall[i];
    M[i]=rho*dx/A;R[i]=12*eta*dx/(bw*he**3);
    co+=M[i]/dt+R[i];
    constant+=(M[i]/dt+R[i])*offset[i]-M[i]*oldQ[k]/dt;
   }
   // Solve monotone quadratic for exit flow; signed, permits reversal.
   const D=pm-pb-constant,B=rho/(2*minA*minA),qe=Math.sign(D)*2*Math.abs(D)/(co+Math.sqrt(co*co+4*B*Math.abs(D)));
   let pin=pm;
   for(let i=0;i<cells;i++){
    const k=i*strips+j,qi=qe+offset[i],drop=M[i]*(qi-oldQ[k])/dt+R[i]*qi;
    // Local static pressure from total head minus kinetic head; exit loss remains lumped.
    const reduced=pin-.5*drop-(o.kineticHead===false?0:.5*rho*(qi/area[i])**2);
    // Offline CFD pressure coefficients, separate upper/lower tractions, not transient CFD feedback.
    const cf=o.cfdPressure?.[k],pr=cf?pb+(pm-pb)*cf[0]:reduced,prLower=cf?pb+(pm-pb)*cf[1]:reduced;
    load(faces[k][0],1,pr);load(faces[k][1],-1,prLower);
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
   F[a]+=pm*A;F[b]-=pb*A;Us+=A*v[b];fluidPower+=A*(pm*v[a]-pb*v[b]);
  }
  // Bore feedback; same synthetic modal impedance as 7.x, not measured bore.
  let rad=0;p=0;
  for(const a of modes){const z=a.p*a.d+a.g*(U+Us)*dt*.5,qq=a.q;a.p=(z*a.cos+qq*a.sin)*a.d+a.g*(U+Us)*dt*.5;a.q=qq*a.cos-z*a.sin;p+=a.p;rad+=a.weight*a.p}
  const y=rad-prev;prev+=alpha*y;if(it>=0){x[it]=y;pressure[it]=p;apFlow[it]=U;swept[it]=Us;gapHistory[it]=Aout;peakArea=Math.max(peakArea,Aout);if(t>=.24&&t<.42){meanArea+=Aout;areaCount++}}
  peakPressure=Math.max(peakPressure,Math.abs(p));
  if(t>=.24&&t<.42){let ke=0;for(let a=0;a<nodes;a++)if(!fixed[a]){const b=3*a,sq=v[b]**2+v[b+1]**2+v[b+2]**2;ke+=.5*mass[a]*sq;dissipation+=(o.globalDamping??35)*mass[a]*sq}if(workWindow===0)kineticStart=ke;kineticEnd=ke;workFluid+=dt*fluidPower;workSupportLoss+=dt*dissipation;workContactLoss+=dt*contactDiss;workBore+=dt*pb*(U+Us);workWindow+=dt;windowKinetic+=dt*ke;windowElastic+=dt*elasticEnergy}
  for(let a=0;a<nodes;a++)if(!fixed[a]){
   const b=3*a;
   for(let k=0;k<3;k++){v[b+k]=(v[b+k]+dt*F[b+k]/mass[a])/(1+dt*(it<0?500:(o.globalDamping??35)));r[b+k]+=dt*v[b+k];maxVelocity=Math.max(maxVelocity,Math.abs(v[b+k]));maxDisplacement=Math.max(maxDisplacement,Math.abs(r[b+k]-r0[b+k]))}
  }
  sealPairs();
  if(!Number.isFinite(maxDisplacement)||!Number.isFinite(p)||maxDisplacement>.012||peakPressure>150000||maxVelocity>80)throw Error('unstable coupled lattice');
  if(o.frames&&it>=0&&it%Math.round(rate/(o.frameRate??1000))===0)frames.push({t,positions:Array.from(r,v=>v*1000)});
 }
 return {x,pressure,apFlow,swept,gapHistory,rate,frames,reference:Array.from(r0,v=>v*1000),nodes,edges:edges.length,nx,nz,diagnostics:{maxContinuity,contacts,maxDisplacement,maxVelocity,peakPressure,minGap,regularizedFraction:regularized/(N*ns),elasticEnergy,peakArea,meanArea:meanArea/Math.max(1,areaCount),maxSideGap,maxSealFlow,closedStrips,maxVolumeError,volumeRmsError:Math.sqrt(volumeErrorSum/volumeSamples),minVolumeRatio,apertureWidth:apertureCells*dz*span,contractedWidth:W*span,referenceThickness:H,preparedThickness:H/span,activeStrain:true,activeMix:mix,centerActivation:o.centerActivation??.35,fiberAngle:o.fiberAngle??.35,cfdTraction:!!o.cfdPressure,tetrahedra:tets.length,workFluid,workSupportLoss,workContactLoss,workBore,workWindow,meanKinetic:windowKinetic/Math.max(dt,workWindow),meanElastic:windowElastic/Math.max(dt,workWindow),kineticStart,kineticEnd}};
}