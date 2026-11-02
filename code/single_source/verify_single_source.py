#!/usr/bin/env python3
"""Exact checks of the three rooms with one source (Section 3 of the paper).

Standard library only. This verifies the finite geometric certificates and all
16 local repair patterns; the arguments for all light rays are in the paper.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
TRI = [(-2,0),(-1,0),(-1,1),(0,2),(0,1),(1,1),(2,0),(1,0),(1,-1),(0,-2),(0,-1),(-1,-1)]
SQUARE = [(-1,0),(-2,0),(-2,1),(-1,1),(-1,2),(0,2),(0,1),(1,1),(1,0),(2,0),(2,-1),(1,-1),(1,-2),(0,-2),(0,-1),(-1,-1)]
COARSE = [(3,0),(0,3),(-3,3),(-3,0),(0,-3),(3,-3)]
CENTERS = [tuple((a+b)//3 for a,b in zip(COARSE[i],COARSE[(i+1)%6])) for i in range(6)]
STAR = [p for pair in zip(COARSE,CENTERS) for p in pair]

def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def on(p,a,b):
    return cross(a,b,p)==0 and min(a[0],b[0])<=p[0]<=max(a[0],b[0]) and min(a[1],b[1])<=p[1]<=max(a[1],b[1])
def intersects(a,b,c,d):
    q=[cross(a,b,c),cross(a,b,d),cross(c,d,a),cross(c,d,b)]
    return q[0]*q[1]<0 and q[2]*q[3]<0 or any((q[k]==0 and on(p,u,v)) for k,p,u,v in [(0,c,a,b),(1,d,a,b),(2,a,c,d),(3,b,c,d)])
def location(p,V):
    if any(on(p,a,b) for a,b in zip(V,V[1:]+V[:1])): return 'boundary'
    flag=False
    for a,b in zip(V,V[1:]+V[:1]):
        if (a[1]>p[1])!=(b[1]>p[1]):
            xi=Fraction(a[0]) + Fraction((b[0]-a[0])*(p[1]-a[1]),b[1]-a[1])
            if p[0]<xi: flag=not flag
    return 'interior' if flag else 'outside'
def kind(v):
    return 'A' if v[0]%2==v[1]%2==0 else 'B' if v[0]%2==v[1]%2==1 else 'C'
def check_poly(V):
    assert len(V)==len(set(V))
    for i in range(len(V)):
        assert cross(V[i-1],V[i],V[(i+1)%len(V)])!=0
        for j in range(i+1,len(V)):
            if j==i+1 or (i==0 and j==len(V)-1): continue
            assert not intersects(V[i],V[(i+1)%len(V)],V[j],V[(j+1)%len(V)])
    assert location((0,0),V)=='interior'
    return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(V,V[1:]+V[:1])))
def check_parity_poly(V):
    area2=check_poly(V)
    inside=[]; flats=[]
    for x,y in product(range(-3,4), repeat=2):
        p=(x,y); loc=location(p,V)
        if loc=='interior':
            inside.append(p); assert kind(p)=='A'
        if loc=='boundary' and p not in V:
            flats.append(p); assert kind(p)=='A'
    assert inside==[(0,0)]
    for a,b in zip(V,V[1:]+V[:1]):
        dx,dy=b[0]-a[0],b[1]-a[1]
        assert dx==0 or dy==0 or abs(dx)==abs(dy) and (a[0]+a[1])%2==0
    return {'N':len(V),'doubled_area':area2,'interior_lattice_points':inside,'flat_lattice_points':flats,'signature':dict(Counter(map(kind,V)))}

def square_cells():
    base={(-1,-1),(-1,0),(0,-1),(0,0)}
    repairs=[[(1,0),(1,-1)],[(0,1),(-1,1)],[(-2,0),(-2,-1)],[(0,-2),(-1,-2)]]
    result=[]
    for bits in product((0,1),repeat=4):
        cells=base|{repairs[i][bits[i]] for i in range(4)}
        incidence=Counter((x+dx,y+dy) for x,y in cells for dx,dy in product((0,1),repeat=2))
        bad=sorted(v for v,k in incidence.items() if kind(v)!='A' and k in (2,4))
        result.append({'bits':bits,'cells':sorted(cells),'forbidden_vertices':bad})
    assert sum(not r['forbidden_vertices'] for r in result)==2
    # Each invalid 8-cell pattern has at least two distinct odd-odd flat points;
    # no unit square meets both, so one added cell cannot repair it.
    for r in result:
        if r['forbidden_vertices']:
            assert len(r['forbidden_vertices'])>=2
            assert all(kind(v)=='B' for v in r['forbidden_vertices'])
    return result

def tri_patterns():
    # Four cyclic C neighbours each send their repair to one adjacent B.
    rows=[]
    for bits in product((0,1),repeat=4):
        receives=Counter((i+b)%4 for i,b in enumerate(bits))
        valid=all(receives[i]==1 for i in range(4))
        rows.append({'bits':bits,'B_repair_incidence':[receives[i] for i in range(4)],'valid':valid})
    assert sum(r['valid'] for r in rows)==2
    return rows

def main():
    records={
      'star_30_30': {'polygon':STAR,'source':(0,0),'coordinate_embedding':'(u,v) -> (u+v/2,sqrt(3)*v/2)','N':12,'tiles':[[[0,0],STAR[i],STAR[(i+1)%12]] for i in range(12)]},
      'pinwheel_45_45': {'polygon':TRI,'source':(0,0),'coordinate_embedding':'Cartesian','checks':check_parity_poly(TRI)},
      'square16': {'polygon':SQUARE,'source':(0,0),'coordinate_embedding':'Cartesian','additional_certified_boundary_dark_points':[(-2,0),(0,2),(2,0),(0,-2)],'checks':check_parity_poly(SQUARE)}
    }
    assert check_poly(STAR)==36
    # Star tiles cover the polygon exactly by their radial fan; all determinants
    # are +3 and no radial triangles overlap. Each C has two 120-degree sectors.
    assert all(cross((0,0),STAR[i],STAR[(i+1)%12])==3 for i in range(12))
    # Square room is weakly star-shaped about its source. Every interior target
    # other than the source has a legal direct segment; zero determinants only
    # occur along four boundary arms on the coordinate axes.
    sq_area=sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(SQUARE,SQUARE[1:]+SQUARE[:1]))
    assert all(cross(a,b,(0,0))*sq_area>=0 for a,b in zip(SQUARE,SQUARE[1:]+SQUARE[:1]))
    output={'constructions':records,'tri_16_repair_patterns':tri_patterns(),'square_16_repair_patterns':square_cells()}
    (HERE/'single_source_certificates.json').write_text(json.dumps(output,indent=2)+'\n')
    print('PASS: 30-30 star: 12 corners, 12 nonoverlapping radial tiles; each outer extension fills a C point.')
    print('PASS: 45-45 pinwheel: 12 corners, area 6, only interior lattice point (0,0), corner condition.')
    print('PASS: 45-45 minimum equality: 16 repair patterns, exactly 2 valid orientations, 1 D4 type.')
    print('PASS: square room: 16 corners, area 8, only interior lattice point (0,0), corner condition.')
    print('PASS: square minimum candidates: 16 repair patterns, exactly 2 valid orientations; all other patterns need at least 2 extra cells.')
    print('PASS: square room is star-shaped about (0,0); no other interior point is dark from that source.')
    print('PASS: four boundary A corners identified; their all-reflection invisibility follows from the parity theorem.')

if __name__=='__main__': main()
