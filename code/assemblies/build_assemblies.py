#!/usr/bin/env python3
"""Construct exact module assemblies by finite binary local-wedge search."""
from itertools import product
from collections import defaultdict,Counter
from pathlib import Path
import math,json
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import lil_matrix

def cross(a,b,c): return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def tris(c):
 x,y=c
 aa=[(x-1,y),(x+1,y)] if x%2 else [(x,y-1),(x,y+1)]
 bb=[(x,y-1),(x,y+1)] if x%2 else [(x-1,y),(x+1,y)]
 out=[]
 for a,b in product(aa,bb):
  t=(a,b,c)
  if cross(*t)<0:t=(b,a,c)
  out.append(t)
 return out
def cnear(s):
 x,y=s
 return [(x-1,y),(x+1,y),(x,y-1),(x,y+1)]
def ccw_order(v,ts):
 return sorted(ts,key=lambda t:math.atan2(sum(a[1] for a in t)/3-v[1],sum(a[0] for a in t)/3-v[0]))
def key(t):return tuple(sorted(t))
def solve(sources,connectors,name):
 cs=set(connectors)|{c for s in sources for c in cnear(s)}
 triangles=[t for c in sorted(cs) for t in tris(c)]
 tid={key(t):i for i,t in enumerate(triangles)}
 nt=len(triangles); rows=[]; bounds=[]; nvar=nt
 vs={v for t in triangles for v in t if v[0]%2==v[1]%2}
 for c in sorted(cs):
  rows.append({tid[key(t)]:1 for t in tris(c)});bounds.append(3)
 for v in sorted(vs):
  full=ccw_order(v,[t for c in cnear(v) for t in tris(c) if v in t])
  available={i for i,t in enumerate(full) if key(t) in tid}
  masks={frozenset()}
  lengths=[8] if v in sources else ([1,2,3,4,5,6,7] if v[0]%2==0 else [1,2,3,5,6,7])
  for length in lengths:
   for start in range(8):
    mask=frozenset((start+j)%8 for j in range(length))
    if mask<=available:masks.add(mask)
  if v in sources:masks={frozenset(range(8))} if len(available)==8 else set()
  if not masks:return None
  masks=sorted(masks,key=lambda m:tuple(sorted(m)))
  ids=list(range(nvar,nvar+len(masks)));nvar+=len(masks)
  rows.append({i:1 for i in ids});bounds.append(1)
  for j in available:
   row={tid[key(full[j])]:1}
   row.update({idx:-1 for idx,mask in zip(ids,masks) if j in mask})
   rows.append(row);bounds.append(0)
 mat=lil_matrix((len(rows),nvar))
 for i,row in enumerate(rows):
  for j,a in row.items():mat[i,j]=a
 res=milp(np.zeros(nvar),integrality=np.ones(nvar),bounds=Bounds(0,1),constraints=LinearConstraint(mat.tocsr(),bounds,bounds),options={'time_limit':20})
 if not res.success:return None
 selected=[t for i,t in enumerate(triangles) if res.x[i]>.5]
 edges={}
 for t in selected:
  for a,b in zip(t,t[1:]+t[:1]):
   if (b,a) in edges:del edges[(b,a)]
   else:edges[(a,b)]=True
 nxt={a:b for a,b in edges}; assert len(nxt)==len(edges)
 loops=[]
 while nxt:
  start=next(iter(nxt));q=start;loop=[]
  while True:
   loop.append(q);q=nxt.pop(q)
   if q==start:break
  loops.append(loop)
 simpleloops=[[v for i,v in enumerate(lp) if cross(lp[i-1],v,lp[(i+1)%len(lp)])] for lp in loops]
 area2=lambda lp:sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(lp,lp[1:]+lp[:1]))
 # Require a connected region with exactly one outer boundary.
 if sum(area2(lp)>0 for lp in simpleloops)!=1:return None
 h=len(loops)-1; n=len(sources); c=len(connectors)
 f=sum(len(a)-len(b) for a,b in zip(loops,simpleloops))
 S=sum(map(len,simpleloops))
 if f!=c or h!=c-n+1 or S!=12*n:return None
 data={'name':name,'sources':sorted(sources),'connector_C_points':connectors,'source_C_points':{str(s):cnear(s) for s in sorted(sources)},'triangles':selected,'boundary_loops':simpleloops,'boundary_loops_with_flat_marks':loops,'n_sources':n,'n_connectors':c,'n_holes':h,'corners':S,'flat_A_points':f,'triangle_count':len(selected),'area':len(selected)/2,'signature':dict(Counter('A' if x%2==y%2==0 else 'B' if x%2==y%2==1 else 'C' for lp in simpleloops for x,y in lp))}
 assert len(selected)==12*n+3*c
 return data

def run(name,sources,edges):
 opts=[]
 for a,b in edges:
  mid=((a[0]+b[0])//2,(a[1]+b[1])//2)
  opts.append([(mid[0],mid[1]-1),(mid[0],mid[1]+1)] if a[1]==b[1] else [(mid[0]-1,mid[1]),(mid[0]+1,mid[1])])
 for connectors in product(*opts):
  data=solve(set(sources),list(connectors),name)
  if data:
   path=Path(__file__).parent/f'{name}.json';path.write_text(json.dumps(data,indent=2)+'\n')
   print(name,{k:data[k] for k in ['n_sources','n_connectors','n_holes','corners','flat_A_points','triangle_count','signature']},flush=True)
   print(path.name,flush=True)
   return data
 print('No assembly found:',name,flush=True)

if __name__=='__main__':
 center=(0,0);leaves=[(-4,0),(4,0),(0,4)]
 run('degree3_tree',[center]+leaves,[(center,s) for s in leaves])
 square=[(0,0),(4,0),(4,4),(0,4)]
 run('closed_snake',square,list(zip(square,square[1:]+square[:1])))
