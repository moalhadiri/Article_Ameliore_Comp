import sys, json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from run_cmp import run
out=[]
meths=[('L',0.009),('MS',0.01),('MS',0.0),('N',0),('L',0.0)]
for nx in [5,9,17]:
    for m,par in meths:
        r=run(nx,0.02,m,par,itmax=(200 if (m=='L' and par==0) else 1000)); r.pop('h1'); out.append(r); print(nx,0.02,m,par,r['ok'],round(r['avg'],2),round(r['cpu'],1),flush=True)
        json.dump(out,open('local_results.json','w'))
for tau in [0.1,0.05,0.025,0.0125]:
    for m,par in meths:
        r=run(17,tau,m,par,itmax=(200 if (m=='L' and par==0) else 1000)); r.pop('h1'); out.append(r); print(17,tau,m,par,r['ok'],round(r['avg'],2),round(r['cpu'],1),flush=True)
        json.dump(out,open('local_results.json','w'))
