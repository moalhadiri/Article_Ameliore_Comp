import numpy as np, sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from newton import *
p,t,b=umsh(5); fem=FEM(p,t)
r2=((p-0.5)**2).sum(1); S=np.zeros_like(r2); i=r2<=0.1; S[i]=(1-np.exp(r2[i]-0.1))/(1-np.exp(-0.1))
up=-100+99*S
rng=np.random.default_rng(0); u=up+rng.normal(0,3,len(up))
k=0.02; J=jacobian(fem,u,k).toarray(); F0=residual(fem,u,up,k)
Jfd=np.zeros_like(J)
for j in range(len(u)):
    d=1e-5*max(1,abs(u[j])); e=np.zeros_like(u); e[j]=d
    Jfd[:,j]=(residual(fem,u+e,up,k)-residual(fem,u-e,up,k))/(2*d)
print('rel err Jacobian:',np.abs(J-Jfd).max()/np.abs(Jfd).max())
