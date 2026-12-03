import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from run_cmp import run
out=[]
for tau in [0.5,1]:
    for m,par in [('MS',0.01),('L',0.0)]:
        r=run(33,tau,m,par,T=tau,itmax=300); r.pop('h1'); out.append(r)
        print(33,tau,m,par,r['ok'],round(r['avg'],2),round(r['cpu'],1),flush=True); json.dump(out,open('h32_seuil_b.json','w'))
