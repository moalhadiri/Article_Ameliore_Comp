import sys, json, numpy as np, scipy.sparse.linalg as spla, time; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from newton import *
from run_cmp import init
RT=float(sys.argv[1]) if len(sys.argv)>1 else 1e-6
def step_fp(fem,up,k,ib,inn,mode,par,itmax):
    ubcd=np.zeros_like(up); ubcd[ib]=-100; u=up.copy(); u[ib]=-100
    F0=np.linalg.norm(residual(fem,u,up,k)[inn]); bvg0=fem.rhs(theta_vg(up))
    for it in range(1,itmax+1):
        Ln=par*np.ones_like(u) if mode=='L' else np.maximum(dtheta_vg(u)+par*k,2*par*k)
        ML=fem.mass(Ln); Rp=fem.rgd(a0(fem,u),a0(fem,u),a3(fem,u)); nux=a2(fem,u); nuz=a4(fem,u); D=fem.div(nux,nux,nuz)
        b=k*fem.rhs(a5(fem,u))+ML@u+bvg0-fem.rhs(theta_vg(u)); A=(ML+k*(Rp+D)).tocsr(); b=b-A@ubcd
        Ai=A[inn][:,inn].tocsc(); bi=b[inn]
        if (it-1)%3==0: P=spla.spilu(Ai,drop_tol=1e-4,fill_factor=10); Pop=spla.LinearOperator(Ai.shape,P.solve)
        ui,info=spla.gmres(Ai,bi,x0=u[inn],M=Pop,rtol=1e-12,atol=0.0,restart=200,maxiter=20)
        if info!=0 or np.linalg.norm(bi-Ai@ui)>1e-10*np.linalg.norm(bi): ui=spla.spsolve(Ai,bi)
        u=u.copy(); u[inn]=ui
        R=np.linalg.norm(residual(fem,u,up,k)[inn])/F0
        if not np.isfinite(R): return u,it,False
        if R<=RT: return u,it,True
    return u,itmax,False
def step_N(fem,up,k,ib,inn,itmax=100):
    u=up.copy(); u[ib]=-100; F0=np.linalg.norm(residual(fem,u,up,k)[inn])
    for it in range(1,itmax+1):
        F=residual(fem,u,up,k)[inn]; J=jacobian(fem,u,k)[inn][:,inn].tocsc()
        dl=spla.spsolve(J,-F); u=u.copy(); u[inn]+=dl
        R=np.linalg.norm(residual(fem,u,up,k)[inn])/F0
        if R<=RT: return u,it,True
    return u,itmax,False
nx=17; tau=0.02; p,t,b=umsh(nx); fem=FEM(p,t); out=[]
for m,par in [('N',0),('MS',0.0),('MS',0.01),('L',0.009),('L',0.013512),('L',0.0)]:
    up,ib=init(p,b); inn=np.setdiff1d(np.arange(len(p)),ib); its=[]; ok=True; c0=time.process_time()
    for n in range(25):
        if m=='N': u,it,c=step_N(fem,up,tau,ib,inn)
        else: u,it,c=step_fp(fem,up,tau,ib,inn,m,par,200 if (m=='L' and par==0) else 2000)
        its.append(it)
        if not c: ok=False; break
        up=u
    r=dict(m=m,par=par,ok=ok,avg=float(np.mean(its)),cpu=time.process_time()-c0,RT=RT); out.append(r)
    print(m,par,'ok',ok,'it/step %.2f'%r['avg'],'cpu %.1f'%r['cpu'],flush=True); json.dump(out,open(f'resstop_{RT:g}.json','w'))
