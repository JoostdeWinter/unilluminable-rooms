#!/usr/bin/env python3
"""Independent check of the rooms listed by enumerate27.js, and their types.

Coordinates (u,v) denote the point (sqrt(3)u/2, v/2). For every room the
script checks with integer arithmetic that the boundary is a simple polygon
whose sides lie on mirror lines of K, that every C-point of the closed room
is a corner, and that the interior A-points are exactly the two sources. Types
are counted up to congruence with a complete invariant: the cyclic sequence
of squared distances 3du^2 + dv^2 between all pairs of corners.
Standard library only. Usage: python check_27gons.py
"""
import json
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
HERE=Path(__file__).resolve().parent
D=json.load(open(HERE/'rooms27_cap27.json'))
DIRS={(1,0),(1,3),(-1,3),(0,1),(1,1),(-1,1)}
def prim(d):
    import math
    g=math.gcd(abs(d[0]),abs(d[1])); return (d[0]//g,d[1]//g)
def isA(p): # Lambda_A = {(4m+2n,6n)}
    u,v=p
    if v%6: return False
    n=v//6; return (u-2*n)%4==0
def isC(p): # half-lattice minus lattice: (2m+n,3n)
    u,v=p
    if v%3: return False
    n=v//3; return (u-n)%2==0 and not isA(p)
def cross(a,b,c): return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def on(p,a,b): return cross(a,b,p)==0 and min(a[0],b[0])<=p[0]<=max(a[0],b[0]) and min(a[1],b[1])<=p[1]<=max(a[1],b[1])
def inside(p,V):
    if any(on(p,a,b) for a,b in zip(V,V[1:]+V[:1])): return 0
    w=0
    for a,b in zip(V,V[1:]+V[:1]):
        if a[1]<=p[1]<b[1] and cross(a,b,p)>0: w+=1
        elif b[1]<=p[1]<a[1] and cross(a,b,p)<0: w-=1
    return 1 if w else -1
def inter(a,b,c,d):
    q=[cross(a,b,c),cross(a,b,d),cross(c,d,a),cross(c,d,b)]
    return (q[0]*q[1]<0 and q[2]*q[3]<0) or on(c,a,b) or on(d,a,b) or on(a,c,d) or on(b,c,d)
def mirror_line(a, b):
    # Test reflection of an affine basis of the A lattice.
    du, dv = b[0] - a[0], b[1] - a[1]
    den = 3*du*du + dv*dv
    for u, v in [(0, 0), (4, 0), (2, 6)]:
        t = F(3*(u-a[0])*du + (v-a[1])*dv, den)
        ru = 2*(a[0] + t*du) - u
        rv = 2*(a[1] + t*dv) - v
        n = rv / 6
        m = (ru - 2*n) / 4
        if n.denominator != 1 or m.denominator != 1:
            return False
    return True
def check(V,Q):
    n=len(V); V=[tuple(p) for p in V]
    assert len(set(V))==n
    for i in range(n):
        a,b=V[i],V[(i+1)%n]; d=prim((b[0]-a[0],b[1]-a[1]))
        assert d in DIRS or (-d[0],-d[1]) in DIRS, ('edge direction',a,b)
        assert mirror_line(a, b), ('invalid mirror line', a, b)
        assert cross(V[i-1],a,b)!=0
        for j in range(i+2,n):
            if i==0 and j==n-1: continue
            assert not inter(a,b,V[j],V[(j+1)%n]), ('not simple',i,j)
    a2=sum(p[0]*q[1]-p[1]*q[0] for p,q in zip(V,V[1:]+V[:1])); assert a2>0
    us=[p[0] for p in V]; vs=[p[1] for p in V]
    As=[];bad=[]
    for u in range(min(us),max(us)+1):
        for v in range(min(vs),max(vs)+1):
            p=(u,v); s=inside(p,V)
            if s==1 and isA(p): As.append(p)
            if s>=0 and isC(p) and p not in V: bad.append(p)
    assert not bad, ('C-point not a corner',bad)
    assert sorted(As)==sorted([(0,0),Q]), As
    return a2
def sig(V):
    n=len(V); best=None
    for st in range(n):
        for s in (1,-1):
            w=[V[(st+s*i)%n] for i in range(n)]
            t=tuple(3*(a[0]-b[0])**2+(a[1]-b[1])**2 for i,a in enumerate(w) for b in w[i+1:])
            if best is None or t<best: best=t
    return best
allrooms=[]
for P in D['pairs']:
    m,nn=P['pair']; Q=(4*m+2*nn,6*nn)
    for r in P['rooms']:
        a2 = check(r['boundary'], Q)
        assert len(r['boundary']) == r['corners'] == 27
        assert a2 == 4*r['tiles'] and r['tiles'] == 42, (
            'tile count versus polygon area', a2, r['tiles']
        )
        allrooms.append((tuple(P['pair']), r))
types={}
for pair,r in allrooms: types.setdefault(sig([tuple(p) for p in r['boundary']]),[]).append(r)
print('rooms verified:',len(allrooms),'| congruence types:',len(types))
print('orbit sizes:',sorted(Counter(len(v) for v in types.values()).items()))
print('tiles per type:',sorted(Counter(v[0]['tiles'] for v in types.values()).items()))
print('reflex C per type:',sorted(Counter(v[0]['reflex_C'] for v in types.values()).items()))
assert len(allrooms)==50 and len(types)==15
assert all(r['corners']==27 for p,r in allrooms)
(HERE/'rooms27_types.json').write_text(json.dumps({'rooms':len(allrooms),'types':len(types),'orbit_sizes':dict(Counter(len(v) for v in types.values())),'representatives':[{'boundary':v[0]['boundary'],'rooms':len(v),'tiles':v[0]['tiles']} for k,v in sorted(types.items())]},indent=1)+'\n')
