"""3-D Cartesian finite-volume isothermal compressible viscous flow.
Fixed stair-step geometry; Rusanov flux and explicit viscous diffusion.
Not a moving-wall solver. SI units, pressure relative to reference density.
"""
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree
RHO=1.2
C=343.
ETA=1.8e-5

def geometry(frame,nx,nz,res):
    r=np.asarray(frame['positions'],dtype=float).reshape(2,nx,nz,2,3)*1e-3
    a,b=r[0,:,:,0,:],r[1,:,:,0,:]
    sx=max(a[0,:,0].max(),b[0,:,0].max())
    ex=min(a[-1,:,0].min(),b[-1,:,0].min())
    sz=max(a[:,:,2].min(),b[:,:,2].min())
    ez=min(a[:,:,2].max(),b[:,:,2].max())
    sy=min(a[:,:,1].min(),b[:,:,1].min())-.00012
    ey=max(a[:,:,1].max(),b[:,:,1].max())+.00012
    if min(ex-sx,ey-sy,ez-sz)<=0:raise ValueError('invalid snapshot domain')
    bounds=np.array([[sx,ex],[sy,ey],[sz,ez]])
    h=(bounds[:,1]-bounds[:,0])/np.array(res)
    coords=[bounds[i,0]+(np.arange(n)+.5)*h[i] for i,n in enumerate(res)]
    X,Y,Z=np.meshgrid(*coords,indexing='ij')
    def interp(p):return LinearNDInterpolator(p[:,:,[0,2]].reshape(-1,2),p[:,:,1].ravel())(X[:,0,:],Z[:,0,:])
    top,bot=interp(a),interp(b)
    mask=(Y<top[:,None,:])&(Y>bot[:,None,:])
    return r,coords,h,mask

def solve(mask,h,pressure=9000,duration=.00012,initial=None):
    """Conservative density/momentum flux on active fluid voxels.
    Reservoir densities at x ends, extrapolated velocity; no-slip solid faces.
    Constant dynamic viscosity, no thermal equation or bulk viscosity.
    """
    shape=mask.shape
    U=np.zeros(shape+(4,),dtype=np.float64);U[...,0]=RHO
    if initial is not None:U[...,1:]=RHO*initial
    U[~mask,1:]=0
    t=0.;steps=0;net=0.;vin=float(np.prod(h));m0=float(U[...,0][mask].sum()*vin)
    peak=0.;mean_q=0.;last_q=0.;mass_max=0.
    if not mask.any():raise ValueError('no fluid voxel')
    while t<duration:
        vel=U[...,1:]/U[...,0,None]
        maxv=float(np.max(np.abs(vel[mask])))
        dt=min(duration-t,.30/np.sum((C+maxv)/h),.15*float(np.min(U[...,0][mask]))/(ETA*np.sum(1/h**2)))
        if dt<=0 or not np.isfinite(dt):raise ValueError('invalid CFD timestep')
        delta=np.zeros_like(U);outflow=0.;inflow=0.
        for ax in range(3):
            A=np.moveaxis(U,ax,0);M=np.moveaxis(mask,ax,0)
            L=np.concatenate((A[:1],A),axis=0);R=np.concatenate((A,A[-1:]),axis=0)
            ml=np.concatenate((np.zeros_like(M[:1]),M),axis=0)
            mr=np.concatenate((M,np.zeros_like(M[-1:])),axis=0)
            if ax==0:
                ml[0]=M[0];mr[-1]=M[-1]
                # Smooth pressure ramp reduces start-up acoustic shock.
                pin=pressure*min(1.,t/max(duration*.1,1e-9))
                L[0,...,0]=RHO+pin/C**2
                L[0,...,1:]=L[0,...,0,None]*A[0,...,1:]/A[0,...,0,None]
                R[-1,...,0]=RHO
                R[-1,...,1:]=RHO*A[-1,...,1:]/A[-1,...,0,None]
            vL=L[...,1:]/L[...,0,None];vR=R[...,1:]/R[...,0,None]
            pL=C*C*(L[...,0]-RHO);pR=C*C*(R[...,0]-RHO)
            unL=vL[...,ax];unR=vR[...,ax]
            FL=L*unL[...,None];FR=R*unR[...,None]
            FL[...,ax+1]+=pL;FR[...,ax+1]+=pR
            alpha=C+np.maximum(abs(unL),abs(unR))
            F=.5*(FL+FR-alpha[...,None]*(R-L))
            F[...,1:]-=ETA*(vR-vL)/h[ax]
            both=ml&mr;wall=ml^mr
            F[~both]=0
            # Exact zero mass flux on closed voxel faces; pressure plus wall shear.
            F[...,ax+1][wall]=np.where(ml,pL,pR)[wall]
            F[...,1:][wall]+=np.where(ml[...,None],2*ETA*vL/h[ax],-2*ETA*vR/h[ax])[wall]
            d=np.moveaxis(-(F[1:]-F[:-1])/h[ax],0,ax)
            delta+=d
            if ax==0:
                area=vin/h[0]
                inflow=float(F[0,...,0].sum()*area)
                outflow=float(F[-1,...,0].sum()*area)
                last_q=float((F[-1,...,0]/RHO).sum()*area)
        U[mask]+=dt*delta[mask]
        net+=dt*(inflow-outflow);t+=dt;steps+=1;mean_q+=last_q*dt
        if np.min(U[...,0][mask])<=.4*RHO or not np.isfinite(U[mask]).all():raise ValueError('unstable CFD density')
        peak=max(peak,maxv)
        mass_max=max(mass_max,abs(float(U[...,0][mask].sum()*vin)-m0-net))
        if steps>100000:raise ValueError('CFD step limit')
    p=C*C*(U[...,0]-RHO);v=U[...,1:]/U[...,0,None]
    return p,v,dict(steps=steps,seconds=t,fluid_cells=int(mask.sum()),max_speed_m_s=peak,exit_flow_m3_s=last_q,mean_exit_flow_m3_s=mean_q/t,mass_residual_kg=mass_max,mass_relative_residual=mass_max/max(m0,1e-30),min_pressure_Pa=float(p[mask].min()),max_pressure_Pa=float(p[mask].max()))

def snapshot(frame,nx,nz,res,pressure):
    r,coords,h,mask=geometry(frame,nx,nz,res)
    p,v,stats=solve(mask,h,pressure)
    xyz=np.stack(np.meshgrid(*coords,indexing='ij'),axis=-1)
    tree=cKDTree(xyz[mask]);values=p[mask]
    coefficients=[]
    for i in range(nx-1):
        for j in range(nz-1):
            pair=[]
            for l in range(2):
                face=r[l,i:i+2,j:j+2,0,:].mean(axis=(0,1))
                dist,k=tree.query(face)
                pair.append(float(values[k]/pressure) if dist<=2.5*np.linalg.norm(h) else None)
            coefficients.append(pair if all(x is not None for x in pair) else None)
    stats['resolution']=list(res);stats['cell_size_mm']=(h*1000).tolist()
    return stats,coefficients,p,v,mask

def verify():
    m=np.ones((6,8,6),dtype=bool);m[:,0,:]=False;m[:,-1,:]=False
    h=np.array([.0004,.00008,.0003])
    p,v,s=solve(m,h,0.,.000003)
    assert np.max(abs(p[m]))<1e-8 and np.max(abs(v[m]))<1e-10
    p,v,s=solve(m,h,300.,.00002)
    assert s['mass_relative_residual']<1e-9 and np.isfinite(v[m]).all()
    return s
