import sys, json, os; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from run_cmp import run
job=sys.argv[1]; out=[]; fn=f'h32_{job}.json'
def go(nx,tau,m,par,T=0.5,itmax=1000):
    r=run(nx,tau,m,par,T=T,itmax=itmax); r.pop('h1'); out.append(r)
    print(nx,tau,m,par,r['ok'],round(r['avg'],2),round(r['cpu'],1),'T',T,flush=True); json.dump(out,open(fn,'w'))
if job=='spatial':
    go(33,0.02,'N',0); go(33,0.02,'MS',0.0); go(33,0.02,'L',0.0,itmax=200)
else:
    for tau in [20,10,5,2,1,0.5]:
        go(33,tau,'MS',0.01,T=tau,itmax=300); go(33,tau,'L',0.0,T=tau,itmax=300)
