import numpy as np, sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from newton import *
p,t,b=umsh(5); fem=FEM(p,t)
rng=np.random.default_rng(0); u=-50+rng.normal(0,3,len(p))
def fdjac(fun):
    F0=fun(u); J=np.zeros((len(F0),len(u)))
    for j in range(len(u)):
        d=1e-5*max(1,abs(u[j])); e=np.zeros_like(u); e[j]=d
        J[:,j]=(fun(u+e)-fun(u-e))/(2*d)
    return J
parts={
 'theta':lambda v: fem.rhs(theta_vg(v)),
 'Rp':lambda v: fem.rgd(a0(fem,v),a0(fem,v),a3(fem,v))@v,
 'D':lambda v: fem.div(a2(fem,v),a2(fem,v),a4(fem,v))@v,
 'a5':lambda v: fem.rhs(a5(fem,v)),
}
for k,f in parts.items():
    Jf=fdjac(f); print(k, np.abs(Jf).max())
# check the analytical pieces of the Jacobian one by one
t_=fem.t;G=fem.G;vol=fem.vol;dx,dy,dz=fem.grad(u);sxy=dx+dy
d0,d3,d2,d4,d5=[dnum(f,u)[t_]/4 for f in (f0,f3,f2,f4,f5)]
m2=f2(u)[t_].mean(1);m4=f4(u)[t_].mean(1);m5=f5(u)[t_].mean(1)
def asm(fn):
    loc=np.zeros((len(t_),4,4))
    for i in range(4):
        for j in range(4): loc[:,i,j]=fn(i,j)
    return fem._asm(loc).toarray()
Jrp=asm(lambda i,j: vol*(d0[:,j]*(G[i][:,0]*dx+G[i][:,1]*dy)+d3[:,j]*G[i][:,2]*dz))+fem.rgd(a0(fem,u),a0(fem,u),a3(fem,u)).toarray()
JD=asm(lambda i,j: vol/4*(d2[:,j]*(sxy+EPSG)*sxy+m2*(G[j][:,0]+G[j][:,1])*(2*sxy+EPSG)+d4[:,j]*(dz+EPSG)*dz+m4*G[j][:,2]*(2*dz+EPSG)))
J5=asm(lambda i,j: vol/4*(d5[:,j]*(dz+EPSG)+m5*G[j][:,2]))
Jth=(asm(lambda i,j: vol/16+0*vol))@np.diag(dtheta_vg(u))
for k,Ja in zip(parts,[Jth,Jrp,JD,J5]):
    Jf=fdjac(parts[k]); print(k,'relerr',np.abs(Ja-Jf).max()/max(np.abs(Jf).max(),1e-300))
