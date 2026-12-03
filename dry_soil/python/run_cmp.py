import numpy as np, sys, time, json
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from newton import *
def init(p,b):
    r2=((p-0.5)**2).sum(1); S=np.zeros_like(r2); i=r2<=0.1; S[i]=(1-np.exp(r2[i]-0.1))/(1-np.exp(-0.1))
    u0=-100+99*S; ib=np.unique(np.concatenate([np.concatenate(v) for v in b.values()])); u0[ib]=-100; return u0,ib
def run(nx,tau,meth,par,T=0.5,itmax=1000):
    p,t,b=umsh(nx); fem=FEM(p,t); M=fem.mass(1.0); up,ib=init(p,b); inn=np.setdiff1d(np.arange(len(p)),ib)
    its=[];c0=time.process_time();ok=True;hists=[]
    for n in range(round(T/tau)):
        if meth=='N': u,h,r,c=newton_step(fem,M,up,tau,ib,inn,-100,itmax=100)
        else: u,h,c=solve_step(fem,M,up,tau,ib,inn,-100,meth,par,itmax=itmax)
        its.append(len(h)); hists.append(h)
        if not c or not np.all(np.isfinite(u)): ok=False; break
        up=u
    return dict(nx=nx,tau=tau,m=meth,par=par,ok=ok,its=its,tot=sum(its),avg=float(np.mean(its)),cpu=time.process_time()-c0,umin=float(up.min()),umax=float(up.max()),h1=hists[0])
if __name__=="__main__":
  nxs=[int(a) for a in sys.argv[1].split(',')]; tau=float(sys.argv[2])
  out=[]
  for nx in nxs:
      for m,par in [('L',0.009),('MS',0.01),('L',0.0),('MS',0.0),('N',0)]:
          r=run(nx,tau,m,par); out.append(r)
          print(f"nx={nx} tau={tau} {m}{par}: ok={r['ok']} avg={r['avg']:.2f} tot={r['tot']} cpu={r['cpu']:.1f} u=[{r['umin']:.3f},{r['umax']:.3f}] step1={['%.1e'%x for x in r['h1'][:8]]}",flush=True)
  json.dump(out,open(f'res_{sys.argv[1]}_{tau}.json','w'))
