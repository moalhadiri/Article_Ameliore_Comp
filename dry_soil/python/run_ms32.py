import sys,json; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from run_cmp import run
r=run(33,0.02,'MS',0.01); r.pop('h1'); json.dump([r],open('h32_ms.json','w')); print(33,0.02,'MS',0.01,r['ok'],round(r['avg'],2),round(r['cpu'],1),flush=True)
