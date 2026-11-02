#!/usr/bin/env python3
"""Exact checks of the branching tree and the closed snake of Section 6; optional plot."""
from pathlib import Path
import importlib.util,json
from collections import Counter
BASE=Path(__file__).parent
path=BASE/'bent_snakes.py'
spec=importlib.util.spec_from_file_location('exact_geometry',path)
g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
def signed_area2(lp):return sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(lp,lp[1:]+lp[:1]))
def audit(data):
 loops=[[tuple(v) for v in lp] for lp in data['boundary_loops']]
 sources={tuple(v) for v in data['sources']}
 allverts={v for lp in loops for v in lp}
 edges=[(k,i,a,b) for k,lp in enumerate(loops) for i,(a,b) in enumerate(zip(lp,lp[1:]+lp[:1]))]
 assert len(allverts)==sum(map(len,loops))
 for lp in loops:
  assert len(lp)>=3
  assert all(g.orient(lp[i-1],v,lp[(i+1)%len(lp)]) for i,v in enumerate(lp))
  assert all(g.edge_admissible(a,b) for a,b in zip(lp,lp[1:]+lp[:1]))
 for e,(k,i,a,b) in enumerate(edges):
  for l,j,c,d in edges[e+1:]:
   if k==l and ((i-j)%len(loops[k]) in (1,len(loops[k])-1)):continue
   assert not g.segments_intersect(a,b,c,d)
 outers=[lp for lp in loops if signed_area2(lp)>0]
 holes=[lp for lp in loops if signed_area2(lp)<0]
 assert len(outers)==1
 outer=outers[0]
 for hole in holes:assert all(g.location(v,outer)=='inside' for v in hole)
 interior=set();boundary=set()
 for x in range(min(v[0] for v in allverts),max(v[0] for v in allverts)+1):
  for y in range(min(v[1] for v in allverts),max(v[1] for v in allverts)+1):
   q=(x,y);ol=g.location(q,outer);hl=[g.location(q,lp) for lp in holes]
   if ol=='boundary' or 'boundary' in hl:boundary.add(q)
   elif ol=='inside' and 'inside' not in hl:interior.add(q)
 assert interior==sources
 assert all(g.ptype(q)=='A' for q in boundary-allverts)
 n=len(sources);c=data['n_connectors'];h=len(holes);S=len(allverts);f=len(boundary-allverts)
 T=sum(signed_area2(lp) for lp in loops)
 assert S==12*n and T==12*n+3*c and f==c and h==c-n+1
 assert T==2*n+S+f-2+2*h
 triangles=[[tuple(v) for v in t] for t in data['triangles']]
 assert len({tuple(sorted(t)) for t in triangles})==len(triangles)==T
 assert all(abs(g.orient(*t))==1 for t in triangles)
 ccounts=Counter(next(v for v in t if g.ptype(v)=='C') for t in triangles)
 assert all(k==3 for k in ccounts.values())
 sourcecs={q for x,y in sources for q in [(x-1,y),(x+1,y),(x,y-1),(x,y+1)]}
 assert len(sourcecs)==4*n
 assert set(ccounts)==sourcecs|{tuple(v) for v in data['connector_C_points']}
 assert not sourcecs&{tuple(v) for v in data['connector_C_points']}
 # Verify the module attachment pattern that proves Euler characteristic n-c.
 labels={}
 for i,(x,y) in enumerate(sorted(sources)):
  for q in [(x-1,y),(x+1,y),(x,y-1),(x,y+1)]:labels[q]=f'S{i}'
 for i,q in enumerate(data['connector_C_points']):labels[tuple(q)]=f'E{i}'
 modules={lab:[] for lab in labels.values()}
 for t in triangles:modules[labels[next(v for v in t if g.ptype(v)=='C')]].append(t)
 mverts={lab:{v for t in ts for v in t} for lab,ts in modules.items()}
 medges={lab:{tuple(sorted((a,b))) for t in ts for a,b in zip(t,t[1:]+t[:1])} for lab,ts in modules.items()}
 incidence={};allowed_pairs={};triple_points=[]
 for elab in sorted(l for l in modules if l.startswith('E')):
  neighbors=[s for s in modules if s.startswith('S') and medges[s]&medges[elab]]
  assert len(neighbors)==2
  s1,s2=neighbors;intersection=mverts[s1]&mverts[s2]&mverts[elab]
  assert len(intersection)==1
  q=next(iter(intersection));triple_points.append(q);incidence[elab]=neighbors
  allowed_pairs[frozenset((s1,s2))]={q}
  for s in neighbors:
   edge=medges[s]&medges[elab];assert len(edge)==1
   allowed_pairs[frozenset((s,elab))]=set(next(iter(edge)))
 for i,a in enumerate(modules):
  for b in list(modules)[i+1:]:
   assert mverts[a]&mverts[b]==allowed_pairs.get(frozenset((a,b)),set())
 assert len(set(triple_points))==c and set(triple_points)==boundary-allverts
 # Each source is its full 8-triangle star plus four wings; every module is a disk.
 for lab,ts in modules.items():
  assert len(ts)==(12 if lab.startswith('S') else 3)
  ev={tuple(sorted((a,b))) for t in ts for a,b in zip(t,t[1:]+t[:1])}
  assert len(mverts[lab])-len(ev)+len(ts)==1
 # Independently cancel triangle edges and compare with the full marked boundaries.
 tileedges=set()
 for t in triangles:
  if g.orient(*t)<0:t=[t[0],t[2],t[1]]
  for a,b in zip(t,t[1:]+t[:1]):
   if (b,a) in tileedges:tileedges.remove((b,a))
   else:tileedges.add((a,b))
 marked=[[tuple(v) for v in lp] for lp in data['boundary_loops_with_flat_marks']]
 assert tileedges=={(a,b) for lp in marked for a,b in zip(lp,lp[1:]+lp[:1])}
 return {'passed':True,'n_sources':n,'connectors':c,'holes':h,'corners':S,'loop_corner_counts':[len(lp) for lp in sorted(loops,key=signed_area2,reverse=True)],'triangles':T,'flat_A_points':sorted(boundary-allverts),'exact_interior_lattice_points':sorted(interior),'source_connector_incidence':incidence,'module_Euler_characteristic':n-c,'module_attachment_pattern_verified':True}

datas=[json.loads((BASE/f'{s}.json').read_text()) for s in ['degree3_tree','closed_snake']]
results={d['name']:audit(d) for d in datas}
(BASE/'assembly_certificates.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))

# The exact checks above need only the standard library; --no-plots skips the plot.
import sys
if "--no-plots" in sys.argv:
 raise SystemExit(0)

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
fig,axes=plt.subplots(1,2,figsize=(12,6),layout='constrained')
for ax,d in zip(axes,datas):
 connectors={tuple(c) for c in d['connector_C_points']}
 for t in d['triangles']:
  c=next(tuple(v) for v in t if g.ptype(v)=='C')
  ax.add_patch(Polygon(t,closed=True,facecolor='#f4ba5a' if c in connectors else '#dce7ed',edgecolor='#a0acb2',linewidth=.6))
 for lp in d['boundary_loops']:
  pts=lp+[lp[0]]
  ax.plot([v[0] for v in pts],[v[1] for v in pts],color='#263442',linewidth=1.8)
 for i,(x,y) in enumerate(d['sources'],1):
  ax.scatter([x],[y],s=110,marker='*',color='#a51d35',zorder=5)
  ax.annotate(str(i),(x,y),xytext=(6,6),textcoords='offset points',fontsize=10,color='#7b1527')
 flats=results[d['name']]['flat_A_points']
 ax.scatter([v[0] for v in flats],[v[1] for v in flats],s=25,facecolor='white',edgecolor='#885c22',zorder=6)
 ax.set_aspect('equal');ax.autoscale_view();ax.margins(.12);ax.axis('off')
 title='Branching tree' if d['name']=='degree3_tree' else 'Closed snake'
 ax.set_title(f"{title}: 4 sources, 48 sides\n{d['n_connectors']} connectors · {d['n_holes']} hole{'s' if d['n_holes']!=1 else ''}",fontsize=13)
fig.suptitle('Source modules in blue, connectors in gold',fontsize=14)
fig.savefig(BASE/'tree_and_closed_snake.png',dpi=180,facecolor='white')
fig.savefig(BASE/'tree_and_closed_snake.svg',facecolor='white')
print('tree_and_closed_snake.png')
