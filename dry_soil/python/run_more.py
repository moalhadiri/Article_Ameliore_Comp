import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from run_cmp import run
out=[]
def go(nx,tau,m,par,T=0.5,itmax=1000):
    r=run(nx,tau,m,par,T=T,itmax=itmax); r.pop('h1'); out.append(r)
    print(nx,tau,m,par,r['ok'],round(r['avg'],2),round(r['cpu'],1),'T',T,flush=True); json.dump(out,open('more_results.json','w'))
for nx in [5,9,17]: go(nx,0.02,'L',0.013512)
for tau in [0.1,0.05,0.025,0.0125]: go(17,tau,'L',0.013512)
for nx in [9,17]:
    for tau in [0.5,1,2,5,10,20]:
        go(nx,tau,'L',0.0,T=tau,itmax=300); go(nx,tau,'MS',0.01,T=tau,itmax=300)
