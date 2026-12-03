import sys, json, numpy as np; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from newton import *
from run_cmp import init
out=[]
nx=17; tau=0.02
p,t,b=umsh(nx); fem=FEM(p,t); M=fem.mass(1.0)
for m,par in [('N',0),('MS',0.0),('L',0.009),('L',0.013512),('MS',0.01)]:
    up,ib=init(p,b); inn=np.setdiff1d(np.arange(len(p)),ib); R=[]
    for n in range(round(0.5/tau)):
        u0=up.copy(); u0[ib]=-100
        F0=np.linalg.norm(residual(fem,u0,up,tau)[inn])
        if m=='N': u,h,r,c=newton_step(fem,M,up,tau,ib,inn,-100)
        else: u,h,c=solve_step(fem,M,up,tau,ib,inn,-100,m,par)
        R.append(np.linalg.norm(residual(fem,u,up,tau)[inn])/F0); up=u
    out.append(dict(m=m,par=par,Rmax=float(max(R)),Rmed=float(np.median(R))))
    print(m,par,'max %.2e  median %.2e'%(max(R),np.median(R)),flush=True)
    json.dump(out,open('residus.json','w'))
