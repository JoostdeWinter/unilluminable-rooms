"""Exact finite enumeration of parity-blocked polyominoes up to a cell budget."""
from collections import defaultdict,Counter
from pathlib import Path
import time,json,sys
CAP=int(sys.argv[1]) if len(sys.argv)>1 else 20
LIMIT=float(sys.argv[2]) if len(sys.argv)>2 else 120
start=time.time();last=start;seen=set();closedseen=set();todo=[];solutions=[];best=100;calls=0;optimal_shapes={}

def vertices(cells):
 d=defaultdict(int)
 for x,y in cells:
  for k,p in enumerate(((x,y),(x+1,y),(x+1,y+1),(x,y+1))):d[p]|=1<<k
 return d

def canon(cells):
 # Transform cell centers by the eight square symmetries, keeping source zero.
 choices=[]
 for swap in (False,True):
  for sx in (-1,1):
   for sy in (-1,1):
    v=[(sx*(2*(y if swap else x)+1),sy*(2*(x if swap else y)+1)) for x,y in cells]
    choices.append(tuple(sorted(((x-1)//2,(y-1)//2) for x,y in v)))
 return min(choices)

def close(cells):
 global calls,best
 calls+=1
 if len(cells)>CAP:return
 key=tuple(sorted(cells))
 if key in closedseen:return
 closedseen.add(key)
 inc=vertices(cells);forced=[];sources=[]
 for p,m in inc.items():
  k=m.bit_count();odd=p[0]%2 or p[1]%2
  if odd and k==4:return
  if not odd and k==4:sources.append(p)
  if (odd and k==2) or (not odd and m in (5,10)):
   x,y=p;missing=[q for q in ((x,y),(x-1,y),(x-1,y-1),(x,y-1)) if q not in cells]
   forced.append(missing)
 if forced:
  for q in forced[0]:close(cells|{q})
  return
 key=canon(cells)
 if key in seen:return
 seen.add(key);todo.append(frozenset(key))
 if len(sources)>=2:
  n=sum(m.bit_count() in (1,3) for m in inc.values());v=len(inc);edges=4*len(cells)-sum((x+1,y) in cells for x,y in cells)-sum((x,y+1) in cells for x,y in cells)
  holes=1-(v-edges+len(cells))
  if holes==0 and n<=34:
   ck=canon(cells);shapes=[]
   for swap in (False,True):
    for sx in (-1,1):
     for sy in (-1,1):
      cc=[(sx*(2*(y if swap else x)+1),sy*(2*(x if swap else y)+1)) for x,y in cells]
      xmin=min(x for x,y in cc);ymin=min(y for x,y in cc)
      shapes.append(tuple(sorted(((x-xmin)//2,(y-ymin)//2) for x,y in cc)))
   shape=min(shapes)
   optimal_shapes.setdefault(shape,{'cells':sorted(cells),'corners':n,'sources':sources})
  if holes==0 and n<best:
   best=n;solutions.append({'cells':sorted(cells),'corners':n,'sources':sources});print('BEST',n,'cells',len(cells),'states',len(seen),flush=True)
close(frozenset(((-1,-1),(-1,0),(0,-1),(0,0))))
i=0
while i<len(todo):
 if time.time()-start>LIMIT:break
 cells=todo[i];i+=1
 fringe={(x+dx,y+dy) for x,y in cells for dx,dy in ((1,0),(-1,0),(0,1),(0,-1))}-{*cells}
 for q in sorted(fringe):close(cells|{q})
 if time.time()-last>10:
  print('states',len(seen),'processed',i,'closure',len(closedseen),'seconds',round(time.time()-start,1),flush=True);last=time.time()
report={'cell_budget':CAP,'complete':i==len(todo),'processed_states':i,'stable_states':len(seen),'closure_states':len(closedseen),'seconds':time.time()-start,'best_corners':best,'improvements':solutions,'optimal_shape_count':len(optimal_shapes),'optimal_shapes':list(optimal_shapes.values())}
Path(__file__).with_name(f'enumeration_cap{CAP}.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items() if k not in ('improvements','optimal_shapes')},flush=True)
