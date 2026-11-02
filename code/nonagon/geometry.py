"""Exact geometry in axial coordinates: (u,v) -> (u+v/2,sqrt(3)*v/2)."""
from fractions import Fraction as F
from collections import Counter,defaultdict

C=[(3,0),(0,3),(-3,3),(-3,0),(0,-3),(3,-3)]
B=[(2,2),(-2,4),(-4,2),(-2,-2),(2,-4),(4,-2)]
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def sub(a,b):return(a[0]-b[0],a[1]-b[1])
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def orient(a,b,c):return cross(sub(b,a),sub(c,a))
def dot(a,b):return 2*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]+2*a[1]*b[1]
def ref(p,a,b):
 d=sub(b,a);q=F(dot(sub(p,a),d),dot(d,d))
 return tuple(2*(a[i]+q*d[i])-p[i] for i in (0,1))
def on(a,b,p):return orient(a,b,p)==0 and dot(sub(p,a),sub(p,b))<=0
def loc(poly,p):
 wind=0
 for a,b in zip(poly,poly[1:]+poly[:1]):
  if on(a,b,p):return 0
  if a[1]<=p[1]<b[1] and orient(a,b,p)>0:wind+=1
  if b[1]<=p[1]<a[1] and orient(a,b,p)<0:wind-=1
 return 1 if wind else -1
def intersect(a,b,c,d):
 return (orient(a,b,c)*orient(a,b,d)<0 and orient(c,d,a)*orient(c,d,b)<0) or any((on(a,b,c),on(a,b,d),on(c,d,a),on(c,d,b)))
def faces(rect):
 out=set()
 for u in range(rect[0],rect[1]+1):
  for v in range(rect[2],rect[3]+1):
   a=(6*u,6*v)
   for i in range(6):
    for j in [i,(i-1)%6]:out.add(tuple(sorted((a,add(a,C[i]),add(a,B[j])))))
 return out

def boundary(ts):
 edges=Counter(tuple(sorted((t[i],t[(i+1)%3]))) for t in ts for i in range(3))
 adj=defaultdict(list)
 for (a,b),n in edges.items():
  assert n in (1,2)
  if n==1:adj[a].append(b);adj[b].append(a)
 assert all(len(ns)==2 for ns in adj.values()),'pinch'
 loops=[];remaining=set(adj)
 while remaining:
  start=min(remaining);loop=[start];prev=None;cur=start
  while True:
   nxt=next(v for v in adj[cur] if v!=prev)
   if nxt==start:break
   assert nxt not in loop
   loop.append(nxt);prev,cur=cur,nxt
  remaining.difference_update(loop)
  poly=[p for i,p in enumerate(loop) if orient(loop[i-1],p,loop[(i+1)%len(loop)])]
  if sum(cross(a,b) for a,b in zip(poly,poly[1:]+poly[:1]))<0:poly=list(reversed(poly))
  loops.append(poly)
 return sorted(loops,key=lambda p:abs(sum(cross(a,b) for a,b in zip(p,p[1:]+p[:1]))),reverse=True)

def verify(poly,claimed_sources=()):
 n=len(poly);assert len(set(poly))==n and n>=3
 for i in range(n):
  assert orient(poly[i-1],poly[i],poly[(i+1)%n])
  for j in range(i+1,n):
   if j==i+1 or (i==0 and j==n-1):continue
   assert not intersect(poly[i],poly[(i+1)%n],poly[j],poly[(j+1)%n]),'not simple'
 cert=[]
 for a,b in zip(poly,poly[1:]+poly[:1]):
  t=ref((0,0),a,b)
  assert all((x/6).denominator==1 for x in t),'A translation'
  cols=[sub(ref(e,a,b),t) for e in [(1,0),(0,1)]]
  assert all(x.denominator==1 for c in cols for x in c),'lattice linear part'
  assert cross(*cols)==-1
  cert.append({'translation':[str(x) for x in t],'linear_columns':[[str(x) for x in c] for c in cols]})
 blocker=[];inside=[];boundary_A=[]
 for u in range(min(p[0] for p in poly)//3,max(p[0] for p in poly)//3+1):
  for v in range(min(p[1] for p in poly)//3,max(p[1] for p in poly)//3+1):
   p=(3*u,3*v);l=loc(poly,p)
   if l<0:continue
   if u%2 or v%2:
    assert p in poly,('unblocked C',p)
    blocker.append(p)
   elif l==1:inside.append(p)
   else:boundary_A.append(p)
 assert all(tuple(p) in inside for p in claimed_sources)
 return {'corners':n,'interior_A':inside,'boundary_A':boundary_A,'C_corners':blocker,'wall_reflections':cert,'status':'exact geometric and C-only lattice verification passed'}

def transform(p,k,flip):
 u,v=p
 if flip:u,v=v,u
 for _ in range(k):u,v=-v,u+v
 return u,v

def canon(ts):
 return min(tuple(sorted(tuple(sorted(transform(p,k,f) for p in t)) for t in ts)) for k in range(6) for f in (False,True))
