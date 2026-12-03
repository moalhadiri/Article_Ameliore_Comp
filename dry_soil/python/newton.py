"""Newton's method with the exact Jacobian, for the same residual as the L-scheme fixed point."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
from lmod import *

EPSG=1e-8
f0=lambda u: kh(u)*g1(u)            # a0 (horizontal diffusion)
f3=lambda u: kh(u)*gz(u)**2*g2(u)    # a3 (vertical diffusion)
f2=lambda u: kh(u)*dg1(u)            # a2 / (dx+dy)
f4=lambda u: kh(u)*gz(u)**2*dg2(u)   # a4 / dz
f5=lambda u: g2(u)*ellp(u)           # a5 / dz
def dnum(f,u):
    d=1e-6*np.maximum(1.0,np.abs(u)); return (f(u+d)-f(u-d))/(2*d)

def residual(fem,u,up,k):
    Rp=fem.rgd(a0(fem,u),a0(fem,u),a3(fem,u)); nux=a2(fem,u); nuz=a4(fem,u)
    D=fem.div(nux,nux,nuz)
    return fem.rhs(theta_vg(u))-fem.rhs(theta_vg(up))+k*(Rp@u+D@u-fem.rhs(a5(fem,u)))

def jacobian(fem,u,k):
    t=fem.t; G=fem.G; vol=fem.vol; nt=len(t)
    dx,dy,dz=fem.grad(u)
    F0=f0(u);F3=f3(u);F2=f2(u);F4=f4(u);F5=f5(u)
    d0,d3,d2,d4,d5=[dnum(f,u)[t]/4 for f in (f0,f3,f2,f4,f5)]   # nt x 4 : d(mean)/du_j
    m2=F2[t].mean(1); m4=F4[t].mean(1); m5=F5[t].mean(1)
    sxy=dx+dy; loc=np.zeros((nt,4,4)); Q=np.zeros((nt,4,4))
    U=u[t]
    W=lambda i,j: vol/10 if i==j else vol/20
    Hxy=[sum(W(i,j)*(G[j][:,0]+G[j][:,1])*U[:,j] for j in range(4)) for i in range(4)]
    Hz =[sum(W(i,j)*G[j][:,2]*U[:,j] for j in range(4)) for i in range(4)]
    for i in range(4):
        hi=G[i][:,0]*dx+G[i][:,1]*dy; vi=G[i][:,2]*dz
        for l in range(4):
            c=vol*(d0[:,l]*hi+d3[:,l]*vi)                                   # d(Rp)/du . u
            c+=(d2[:,l]*(sxy+EPSG)+m2*(G[l][:,0]+G[l][:,1]))*Hxy[i]          # d(D)/du . u
            c+=(d4[:,l]*(dz+EPSG)+m4*G[l][:,2])*Hz[i]
            c-=vol/4*(d5[:,l]*(dz+EPSG)+m5*G[l][:,2])                       # -d(rhs of a5)/du . u
            loc[:,i,l]=k*c; Q[:,i,l]=vol/16
    Rp=fem.rgd(a0(fem,u),a0(fem,u),a3(fem,u))
    D=fem.div(a2(fem,u),a2(fem,u),a4(fem,u))
    J=fem._asm(loc)+k*(Rp+D)+fem._asm(Q)@sp.diags(dtheta_vg(u))
    return J.tocsr()

def newton_step(fem,Mmass,up,k,ibcd,inodes,psiD,eps1=1e-5,itmax=100,lam=1.0):
    u=up.copy(); u[ibcd]=psiD; u1=u.copy(); hist=[]; res=[]
    for it in range(1,itmax+1):
        F=residual(fem,u,up,k)[inodes]; J=jacobian(fem,u,k)[inodes][:,inodes].tocsc()
        res.append(np.linalg.norm(F))
        P=spla.spilu(J,drop_tol=1e-4,fill_factor=10); Pop=spla.LinearOperator(J.shape,P.solve)
        dl,info=spla.gmres(J,-F,M=Pop,rtol=1e-10,atol=0.0,restart=200,maxiter=20)
        if info!=0 or np.linalg.norm(-F-J@dl)>1e-8*np.linalg.norm(F): dl=spla.spsolve(J,-F)
        u=u.copy(); u[inodes]+=lam*dl
        du=u-u1; err=np.sqrt((du@(Mmass@du))/max(u1@(Mmass@u1),1e-12)); hist.append(err); u1=u
        if not np.all(np.isfinite(u)): return u,hist,res,False
        if err<=eps1: return u,hist,res,True
    return u,hist,res,False
