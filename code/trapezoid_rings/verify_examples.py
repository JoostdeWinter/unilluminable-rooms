"""Exact checks of the trapezoid rings and their corner returns (Section 8 of the paper).
Standard library only; independent of examples.py."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import json
ROOT=Path(__file__).resolve().parent
def vec(a,b):return b[0]-a[0],b[1]-a[1]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def dot(a,b):return a[0]*b[0]+3*a[1]*b[1]
def ed(V):return list(zip(V,V[1:]+V[:1]))
def orient(a,b,c):return det(vec(a,b),vec(a,c))
def on(p,a,b):return orient(a,b,p)==0 and dot(vec(a,p),vec(b,p))<=0
def intersect(a,b,c,d):
    return orient(a,b,c)*orient(a,b,d)<0 and orient(c,d,a)*orient(c,d,b)<0 or any((on(a,c,d),on(b,c,d),on(c,a,b),on(d,a,b)))
def winding(p,V):
    assert not any(on(p,a,b) for a,b in ed(V))
    return sum(1 if a[1]<=p[1]<b[1] and orient(a,b,p)>0 else -1 if b[1]<=p[1]<a[1] and orient(a,b,p)<0 else 0 for a,b in ed(V))
def area(V):return sum(det(a,b) for a,b in ed(V))/2
def mirror(p,a,b):
    e=vec(a,b);s=dot(vec(a,p),e)/dot(e,e)
    return tuple(2*(a[k]+s*e[k])-p[k] for k in (0,1))
def check(d):
    convert=lambda V:[tuple(map(F,p)) for p in V]
    tiles=[convert(T) for T in d['tiles_ABCD']];loops=[convert(V) for V in d['boundary_loops']]
    P=tuple(map(F,d['source']));path=convert(d['return']['path']);E=[e for V in loops for e in ed(V)]
    for V in loops:
        assert len(V)==len(set(V))
        for i,(a,b) in enumerate(ed(V)):
            assert orient(V[i-1],a,b)!=0
            for j,(c,e) in enumerate(ed(V)):
                if i<j and j-i not in (1,len(V)-1):assert not intersect(a,b,c,e)
    assert area(loops[0])>0 and area(loops[1])<0
    assert all(winding(p,loops[0])==1 for p in loops[1])
    assert not any(intersect(a,b,c,e) for a,b in ed(loops[0]) for c,e in ed(loops[1]))
    inc=defaultdict(list)
    for i,T in enumerate(tiles):
        assert [dot(vec(a,b),vec(a,b)) for a,b in ed(T)]==[144,12,36,12]
        for j,p in enumerate(T):
            u=vec(p,T[j-1]);v=vec(p,T[(j+1)%4]);q=dot(u,v)
            assert 4*q*q==3*dot(u,u)*dot(v,v)
            assert (q>0)==(j<2)
        for a,b in ed(T):inc[tuple(sorted((a,b)))].append(i)
        for U in tiles[:i]:
            # Separating-axis test with exact signs, allowing boundary contact.
            assert any((all(orient(a,b,p)>=0 for p in T) and all(orient(a,b,p)<=0 for p in U)) or (all(orient(a,b,p)<=0 for p in T) and all(orient(a,b,p)>=0 for p in U)) for a,b in ed(T)+ed(U))
    assert sum(abs(area(T)) for T in tiles)==sum(area(V) for V in loops)
    adj=defaultdict(set)
    for e,ids in inc.items():
        assert len(ids)<=2
        if len(ids)==2:
            i,j=ids;adj[i].add(j);adj[j].add(i)
            assert {mirror(p,*e) for p in tiles[i]}==set(tiles[j])
    seen={0};todo=[0]
    for i in todo:
        for j in adj[i]-seen:seen.add(j);todo.append(j)
    assert len(seen)==len(tiles)
    assert path[0]==path[-1]==P and P in loops[0]
    assert len(path)==d['return']['reflections']+2
    for j,i in enumerate(d['return']['wall_indices'],1):
        a,b=E[i];q=path[j];e=vec(a,b)
        assert on(q,a,b) and q not in (a,b)
        u=vec(path[j-1],q);v=vec(q,path[j+1]);norm=dot(e,e)
        r=tuple(2*dot(u,e)*e[k]-norm*u[k] for k in (0,1))
        assert det(r,v)==0 and dot(r,v)>0
    for a,b in zip(path,path[1:]):
        v=vec(a,b);assert dot(v,v)>0
        mid=tuple((a[k]+b[k])/2 for k in (0,1))
        assert winding(mid,loops[0])==1 and winding(mid,loops[1])==0
        for c,e in E:
            f=vec(c,e);w=vec(a,c);den=det(v,f)
            if den:
                t=det(w,f)/den;u=det(w,v)/den
                assert not(0<t<1 and 0<=u<=1)
            elif det(w,v)==0:
                t=dot(vec(a,c),v)/dot(v,v);u=dot(vec(a,e),v)/dot(v,v)
                assert max(min(t,u),F(0))>=min(max(t,u),F(1))
    assert winding((F(0),F(2)),path[:-1])==d['return']['winding']
    # Compute the tile itinerary from all internal-edge intersection events.
    route=[]
    for a,b in zip(path,path[1:]):
        v=vec(a,b);params={F(0),F(1)}
        for (c,e),ids in inc.items():
            if len(ids)!=2:continue
            f=vec(c,e);den=det(v,f)
            if not den:continue
            t=det(vec(a,c),f)/den;u=det(vec(a,c),v)/den
            if 0<t<1 and 0<u<1:params.add(t)
        ts=sorted(params)
        for t,u in zip(ts,ts[1:]):
            mid=tuple(a[k]+(t+u)/2*v[k] for k in (0,1))
            found=[i for i,T in enumerate(tiles) if abs(winding(mid,T))==1]
            assert len(found)==1
            if not route or route[-1]!=found[0]:route.append(found[0])
    assert route==d['label_transport']['tile_itinerary']
    labels=tiles[route[0]].copy()
    if labels[1]==P:labels=[labels[i] for i in (1,0,3,2)]
    assert labels[0]==P
    for i,j in zip(route,route[1:]):
        e=next(e for e,ids in inc.items() if set(ids)=={i,j})
        labels=[mirror(p,*e) for p in labels]
        assert set(labels)==set(tiles[j])
    assert labels[1]==P
    return {'name':d['name'],'passed':True,'tiles':len(tiles),'outer_corners':len(loops[0]),'hole_corners':len(loops[1]),
            'reflections':d['return']['reflections'],'winding':d['return']['winding'],'transport':'A to B'}
if __name__=='__main__':
    out=[check(d) for d in json.loads((ROOT/'verified_examples.json').read_text())]
    (ROOT/'independent_verification.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
