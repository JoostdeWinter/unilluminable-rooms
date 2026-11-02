"""Exact integer checker for rooms with posts and holes; standard library only."""
from math import gcd
import json,sys

def cross(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def on(a,b,p):return cross(a,b,p)==0 and min(a[0],b[0])<=p[0]<=max(a[0],b[0]) and min(a[1],b[1])<=p[1]<=max(a[1],b[1])
def meet(a,b,c,d):
 x,y,z,w=cross(a,b,c),cross(a,b,d),cross(c,d,a),cross(c,d,b)
 return ((x>0 and y<0 or x<0 and y>0) and (z>0 and w<0 or z<0 and w>0)) or any([on(a,b,c),on(a,b,d),on(c,d,a),on(c,d,b)])
def locate(loop,p):
 wn=0
 for a,b in zip(loop,loop[1:]+loop[:1]):
  if on(a,b,p):return 0
  if a[1]<=p[1]<b[1] and cross(a,b,p)>0:wn+=1
  if b[1]<=p[1]<a[1] and cross(a,b,p)<0:wn-=1
 return 1 if wn else -1

def verify(obj):
 posts=set(map(tuple,obj.get('posts',[])))
 loops=[[tuple(p) for p in r] for r in obj['loops']]; verts=set(sum(loops,[])); edges=[]
 assert len(verts)==sum(map(len,loops)), 'Repeated vertex'
 sig={'A':0,'B':0,'C':0};flat=0
 for li,loop in enumerate(loops):
  assert len(loop)>=3
  for i,b in enumerate(loop):
   assert all(isinstance(z,int) for z in b)
   a,c=loop[i-1],loop[(i+1)%len(loop)]
   assert cross(a,b,c)!=0,('Flat corner',b)
   dx,dy=c[0]-b[0],c[1]-b[1]
   assert dx==0 or dy==0 or abs(dx)==abs(dy) and (b[0]+b[1])%2==0,('Illegal edge',b,c)
   length=gcd(abs(dx),abs(dy));assert length in (1,2)
   flat+=length-1
   for k in range(1,length):
    p=(b[0]+dx*k//length,b[1]+dy*k//length)
    assert p[0]%2==p[1]%2==0
   typ='A' if b[0]%2==b[1]%2==0 else 'B' if b[0]%2==b[1]%2==1 else 'C';sig[typ]+=1
   edges.append((li,i,b,c))
 for ei,(li,i,a,b) in enumerate(edges):
  for lj,j,c,d in edges[ei+1:]:
   if li==lj and ((i-j)%len(loops[li]) in (1,len(loops[li])-1)):continue
   assert not meet(a,b,c,d),('Boundary crossing/contact',a,b,c,d)
 for hole in loops[1:]:assert locate(loops[0],hole[0])==1
 for i,h in enumerate(loops[1:]):
  for hh in loops[1:][i+1:]:assert locate(h,hh[0])==-1 and locate(hh,h[0])==-1
 def material(p):
  out=locate(loops[0],p)
  if out<0:return -1
  for h in loops[1:]:
   hl=locate(h,p)
   if hl==1:return -1
   if hl==0:return 0
  return out
 interior=[]
 for x in range(min(p[0] for p in verts),max(p[0] for p in verts)+1):
  for y in range(min(p[1] for p in verts),max(p[1] for p in verts)+1):
   pos=material((x,y))
   if pos>=0 and (x%2 or y%2):assert (x,y) in (posts if pos==1 else verts),('Unblocked non-A closure point',x,y)
   if pos==1:interior.append((x,y))
 for p in posts:assert p in interior and (p[0]%2 or p[1]%2)
 for s in obj['sources']:assert tuple(s) in interior and s[0]%2==s[1]%2==0
 def area2(l):return abs(sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(l,l[1:]+l[:1])))
 T=area2(loops[0])-sum(area2(l) for l in loops[1:])
 n=sum(map(len,loops)); h=len(loops)-1
 assert T==n+flat+2*len(interior)-2+2*h
 assert n==obj['corners'] and h==obj['holes'] and T==obj['triangles']
 return {'valid':True,'posts':sorted(posts),'corners':n,'holes':h,'triangles':T,'signature':sig,'flat_A_midpoints':flat,'interior_lattice_points':interior}
if __name__=='__main__':
 for fn in sys.argv[1:]:
  obj=json.load(open(fn));print(fn,json.dumps(verify(obj)))
