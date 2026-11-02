#!/usr/bin/env python3
"""Exact checks of the straight snakes (2 to 21 sources) and the bent snakes
(3 to 21 sources) of Section 6 and Appendix B of the paper."""
from pathlib import Path
import importlib.util
import json
from collections import Counter
from math import gcd

BASE = Path(__file__).resolve().parent
path = BASE / 'bent_snakes.py'
spec = importlib.util.spec_from_file_location('bent_snakes', path)
b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b)

def straight(m):
    d = 4*(m-1)
    upper = [(-2,0),(-1,1),(0,1),(0,2),(1,1),(2,1),(2,2),(3,1),(4,2)]
    for k in range(2,d//2):
        upper += [(2*k,1),(2*k+1,1),(2*k+2,2)]
    upper += [(d,1),(d+1,1),(d+2,0)]
    lower = [(d+1,0),(d+1,-1),(d,-2),(d,-1)]
    for c in range(d-4,3,-4):
        lower += [(c+3,-1),(c+3,0),(c+1,0),(c+1,-1),(c,-2),(c,-1)]
    lower += [(3,-1),(3,0),(1,0),(1,-1),(0,-1),(0,-2),(-1,-1),(-1,0)]
    return upper+lower

def exact_audit(v, sources):
    n=len(v); m=len(sources)
    assert n==12*m and len(set(v))==n
    assert all(b.edge_admissible(v[i],v[(i+1)%n]) for i in range(n))
    assert all(b.orient(v[i-1],v[i],v[(i+1)%n]) for i in range(n))
    for i in range(n):
        for j in range(i+1,n):
            if j==i+1 or (i==0 and j==n-1): continue
            assert not b.segments_intersect(v[i],v[(i+1)%n],v[j],v[(j+1)%n])
    area2=abs(sum(v[i][0]*v[(i+1)%n][1]-v[(i+1)%n][0]*v[i][1] for i in range(n)))
    assert area2==15*m-3
    assert Counter(map(b.ptype,v))=={'A':3*m+1,'B':4*m,'C':5*m-1}
    inside=set(); boundary=set(); rows={}
    for y in range(min(t[1] for t in v),max(t[1] for t in v)+1):
        rows[y]=set()
        for x in range(min(t[0] for t in v),max(t[0] for t in v)+1):
            loc=b.location((x,y),v)
            if loc=='inside': inside.add((x,y))
            if loc=='boundary': boundary.add((x,y))
            if loc!='outside': rows[y].add(x)
    assert inside==sources
    assert all(b.ptype(q)=='A' for q in boundary-set(v))
    assert len(boundary-set(v))==m-1
    return rows

def bent_rows(p):
    d=4*(p-1)
    return {
      -2:set(range(0,d+1,2)), -1:set(range(-1,d+2)), 0:set(range(-2,d+3)),
      1:{-1,0,1}|{4*k+t for k in range(1,p) for t in (-1,0,1)},
      2:{-2,-1,0}|{4*k for k in range(1,p)}, 3:{-1,0,1},
      4:{-2,-1,0,1,2}, 5:{-1,0,1}, 6:{0}}

results=[]
for m in range(2,22):
    v=straight(m)
    rows=exact_audit(v,{(4*j,0) for j in range(m)})
    d=4*(m-1)
    expected={-2:set(range(0,d+1,4)),
      -1:set(range(-1,d+2,2))|set(range(0,d+1,4)),
      0:set(range(-2,d+3)),1:set(range(-1,d+2)),2:set(range(0,d+1,2))}
    assert rows==expected
    results.append({'family':'straight','sources':m,'corners':len(v),'passed':True})
for p in range(2,21):
    v=b.construct(p)
    rows=exact_audit(v,b.source_set(p))
    assert rows==bent_rows(p)
    results.append({'family':'bent','sources':p+1,'corners':len(v),'passed':True})
out=BASE/'snake_certificates.json'
out.write_text(json.dumps(results,indent=2)+'\n')
print(f'PASS: {len(results)} exact geometry and row-identity checks; written to {out.name}')
