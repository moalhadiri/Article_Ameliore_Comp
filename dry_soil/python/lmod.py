"""Python version of the MATLAB code in ../matlab: mesh, P1 assembly, constitutive laws,
L-scheme and modified L-scheme (solveSolSec.m)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, time
# ---- parameters (parametre.m)
Theta_r,Theta_s,alpha,n,Ks=0.0,1.26,0.0262,2.088,0.0095; m=1-1/n
T_SL,e_SL,T_AE,e_AE,T_LM,e_LM,T_MS,e_MS,Kr,K0=0.191,0.32,0.37,0.42,1.15,1.221,1.195,1.276,1.039,1.134
er=0.32; E1=np.e
def Se_all(u): return (1+(alpha*np.abs(u))**n)**(-m)
def e(u):
    T=Se_all(u); eb=np.zeros_like(T)
    mSL=T<=T_SL; mAE=(T>T_SL)&(T<=T_AE); mLM=(T>T_AE)&(T<=T_LM); mMS=(T>T_LM)&(T<=T_MS); mab=T>T_MS
    eb[mSL]=e_SL
    Vn=(T[mAE]-T_SL)/(T_AE-T_SL); eb[mAE]=e_SL+Kr*((T_AE-T_SL)/(E1-1))*(np.exp(Vn)-1-Vn)
    eb[mLM]=e_AE+Kr*(T[mLM]-T_AE)
    Vm=(T[mMS]-T_MS)/(T_LM-T_MS); term=(T[mMS]-T_LM)/(T_LM-T_MS)
    eb[mMS]=e_LM+((T_LM-T_MS)/(E1-1))*((Kr-K0)*(np.exp(Vm)-E1)-term*(Kr-K0*E1))
    eb[mab]=e_MS+K0*(T[mab]-T_MS)
    return eb
def ep(u):
    T=Se_all(u); a=np.abs(u); s=np.sign(u); X=(alpha*a)**n
    dT=-m*n*alpha**n*a**(n-1)*s*(1+X)**(-m-1)
    eb=np.zeros_like(T)
    mSL=T<=T_SL; mAE=(T>T_SL)&(T<=T_AE); mLM=(T>T_AE)&(T<=T_LM); mMS=(T>T_LM)&(T<=T_MS); mab=T>T_MS
    eb[mSL]=1e-8
    Vn=(T[mAE]-T_SL)/(T_AE-T_SL); dVn=dT[mAE]/(T_AE-T_SL)
    eb[mAE]=Kr*((T_AE-T_SL)/(E1-1))*(dVn*np.exp(Vn)-dVn)
    eb[mLM]=Kr*dT[mLM]
    Vm=(T[mMS]-T_MS)/(T_LM-T_MS); dVm=dT[mMS]/(T_LM-T_MS)
    eb[mMS]=((T_LM-T_MS)/(E1-1))*((Kr-K0)*(dVm*np.exp(Vm))-dVm*(Kr-K0*E1))
    eb[mab]=K0*dT[mab]
    return eb
we=lambda u:1+e(u); wep=ep
g1=we; dg1=wep
gz=lambda u:(1+er)/we(u)
dgz=lambda u:-((1+er)*wep(u))/(we(u)+1e-8)**2
g2=lambda u:g1(u)*gz(u)
dg2=lambda u:dg1(u)*gz(u)+g1(u)*dgz(u)
def _Se_kh(u):
    Se=np.ones_like(u); I=u<0; Se[I]=(1+(alpha*np.abs(u[I]))**n)**(-m)
    Se=np.clip(Se,0,1); Se=np.clip(Se,1e-8,1-1e-8); return Se,I
def kh(u):
    Se,I=_Se_kh(u); K=Ks*Se**0.5*(1-(1-Se**(1/m))**m)**2; K[u>=0]=Ks; return K
def khp(u):
    Se,I=_Se_kh(u); d=np.zeros_like(u); a=np.abs(u[I]); X=(alpha*a)**n
    d[I]=m*n*alpha**n*a**(n-1)*(1+X)**(-m-1)
    Sp=Se**(1/m); om=1-Sp; r=om**m; s=1-r
    br=0.5*Se**(-0.5)*s**2+2*Se**0.5*s*om**(m-1)*Se**(1/m-1)
    return Ks*d*br
ellp=lambda u:khp(u)*gz(u)*gz(u)+2*kh(u)*dgz(u)*gz(u)
def theta_vg(u):
    th=np.full_like(u,Theta_s); k=u<0; th[k]=Theta_r+(Theta_s-Theta_r)*(1+(alpha*np.abs(u[k]))**n)**(-m); return th
def dtheta_vg(u):
    d=np.zeros_like(u); k=u<=0; v=-alpha*u[k]
    d[k]=-(alpha*m*n*v**(n-1)*(Theta_r-Theta_s))/(v**n+1)**(m+1); return d
# ---- uniform mesh (kpde3dumsh.m), 0-based indices
def umsh(nx):
    np_=nx**3; h=1/(nx-1); g=np.arange(nx)*h
    X,Y,Z=np.meshgrid(g,g,g,indexing='ij'); p=np.c_[X.ravel('F'),Y.ravel('F'),Z.ravel('F')]
    ijk=np.arange(np_).reshape((nx,nx,nx),order='F')
    b1=ijk[:,0,:].ravel('F'); b2=ijk[nx-1,:,:].ravel('F'); b3=ijk[:,nx-1,:].ravel('F')
    b4=ijk[0,:,:].ravel('F'); b5=ijk[:,:,0].ravel('F'); b6=ijk[:,:,nx-1].ravel('F')
    ip=np.arange(np_); U=lambda *a: np.unique(np.concatenate(a)); S=lambda b: np.setdiff1d(ip,b)
    ip1=S(U(b2,b3,b6)); ip2=S(U(b3,b4,b6)); ip3=S(U(b3,b4,b5)); ip4=S(U(b2,b3,b5))
    ip5=S(U(b1,b2,b6)); ip6=S(U(b1,b4,b6)); ip7=S(U(b1,b4,b5)); ip8=S(U(b1,b2,b5))
    t=np.vstack([np.c_[ip1,ip2,ip6,ip7],np.c_[ip1,ip6,ip5,ip7],np.c_[ip1,ip2,ip7,ip3],
                 np.c_[ip1,ip4,ip3,ip7],np.c_[ip1,ip5,ip8,ip7],np.c_[ip1,ip4,ip7,ip8]])
    return p,t,dict(x=(b4,b2),y=(b1,b3),z=(b5,b6))
class FEM:
    def __init__(s,p,t):
        s.p,s.t,s.np=p,t,len(p); P=[p[t[:,i]] for i in range(4)]
        J=np.stack([P[1]-P[0],P[2]-P[0],P[3]-P[0]],axis=1)   # rows: J1,J2,J3
        det=np.linalg.det(J); s.vol=np.abs(det)/6
        Ci=np.linalg.inv(J)   # columns of inv = gradients of phi2..4
        G=[None]*4; G[1]=Ci[:,:,0]; G[2]=Ci[:,:,1]; G[3]=Ci[:,:,2]; G[0]=-G[1]-G[2]-G[3]
        s.G=G
        s.I=np.repeat(t,4,axis=1).ravel(); s.Jx=np.tile(t,(1,4)).ravel()
    def el(s,a): a=np.asarray(a,float); return a if (a.size==1 or len(a)==len(s.t)) else a[s.t].mean(1)
    def _asm(s,loc): return sp.csr_matrix((loc.ravel(),(s.I,s.Jx)),shape=(s.np,s.np))
    def mass(s,alfa):
        c=s.el(alfa)*s.vol/20*np.ones(len(s.t)); loc=np.empty((len(s.t),4,4))
        for i in range(4):
            for j in range(4): loc[:,i,j]=c*(2 if i==j else 1)
        return s._asm(loc)
    def rgd(s,c1,c2,c3):
        c1,c2,c3=[s.el(c)*np.ones(len(s.t)) for c in (c1,c2,c3)]; G=s.G; loc=np.empty((len(s.t),4,4))
        for i in range(4):
            for j in range(4): loc[:,i,j]=s.vol*(c1*G[i][:,0]*G[j][:,0]+c2*G[i][:,1]*G[j][:,1]+c3*G[i][:,2]*G[j][:,2])
        return s._asm(loc)
    def div(s,c1,c2,c3):
        c1,c2,c3=[s.el(c)*np.ones(len(s.t)) for c in (c1,c2,c3)]; G=s.G; loc=np.empty((len(s.t),4,4))
        for i in range(4):
            for j in range(4):
                w=s.vol/10 if i==j else s.vol/20
                loc[:,i,j]=w*(c1*G[j][:,0]+c2*G[j][:,1]+c3*G[j][:,2])
        return s._asm(loc)
    def rhs(s,f):
        ff=s.el(f)*np.ones(len(s.t))*s.vol/4
        return np.bincount(s.t.ravel(),weights=np.repeat(ff,4),minlength=s.np)
    def grad(s,u):
        U=u[s.t]; return [sum(U[:,i]*s.G[i][:,k] for i in range(4)) for k in range(3)]
def elavg(fem,g): return g[fem.t].mean(1)
def a0(fem,u): return elavg(fem,kh(u)*g1(u))
def a2(fem,u):
    dx,dy,_=fem.grad(u); return elavg(fem,kh(u)*dg1(u))*(dx+dy+1e-8)
def a3(fem,u): return elavg(fem,kh(u)*gz(u)**2*g2(u))
def a4(fem,u):
    _,_,dz=fem.grad(u); return elavg(fem,kh(u)*gz(u)**2*dg2(u))*(dz+1e-8)
def a5(fem,u):
    _,_,dz=fem.grad(u); return elavg(fem,g2(u)*ellp(u))*(dz+1e-8)
def solve_step(fem,Mmass,up,k,ibcd,inodes,psiD,mode,par,eps1=1e-5,itmax=1000):
    """One time step (solveSolSec.m). mode 'L': L = par (L = 0 is Picard);
    mode 'MS': L = max(theta' + M*tau, 2*M*tau) (M = 0 is modified Picard)."""
    ubcd=np.zeros_like(up); ubcd[ibcd]=psiD
    u=up.copy(); u[ibcd]=psiD; u1=up.copy(); hist=[]; Lmin=Lmax=None
    bvg0=fem.rhs(theta_vg(up))
    for it in range(1,itmax+1):
        Ln=par*np.ones_like(u) if mode=='L' else np.maximum(dtheta_vg(u)+par*k,2*par*k)
        ML=fem.mass(Ln); Rp=fem.rgd(a0(fem,u),a0(fem,u),a3(fem,u))
        nux=a2(fem,u); nuz=a4(fem,u); D=fem.div(nux,nux,nuz)
        b1=fem.rhs(a5(fem,u)); bvg1=fem.rhs(theta_vg(u))
        b=k*b1+ML@u+bvg0-bvg1; A=(ML+k*(Rp+D)).tocsr()
        b=b-A@ubcd
        Ai=A[inodes][:,inodes]; bi=b[inodes]
        Ai=Ai.tocsc()
        if (it-1)%3==0:   # rebuild the ILU every 3 iterations (reuseEvery = 3)
            P=spla.spilu(Ai,drop_tol=1e-4,fill_factor=10); Pop=spla.LinearOperator(Ai.shape,P.solve)
        ui,info=spla.gmres(Ai,bi,x0=u[inodes],M=Pop,rtol=1e-10,atol=0.0,restart=200,maxiter=20)
        if info!=0 or np.linalg.norm(bi-Ai@ui)>1e-8*np.linalg.norm(bi):
            ui=spla.spsolve(Ai,bi)
        u=u.copy(); u[inodes]=ui
        du=u-u1; err=np.sqrt((du@(Mmass@du))/max(u1@(Mmass@u1),1e-12)); hist.append(err)
        u1=u
        if err<=eps1: return u,hist,True
    return u,hist,False
