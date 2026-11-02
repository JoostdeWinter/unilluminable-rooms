"""Exact check of the geometric hypotheses of the symmetry theorem (Theorem 7.4
of the paper) for the 42-sided room and a 32-sided room.

Standard library only. The argument for all light rays is in the paper.
"""
from fractions import Fraction as F
from pathlib import Path
import json,sys
ROOT=Path(__file__).resolve().parent
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def on(p,a,b):return cross(sub(p,a),sub(b,a))==0 and dot(sub(p,a),sub(p,b))<=0
def intersect(a,b,c,d):
    oa=cross(sub(b,a),sub(c,a));ob=cross(sub(b,a),sub(d,a));oc=cross(sub(d,c),sub(a,c));od=cross(sub(d,c),sub(b,c))
    return oa*ob<0 and oc*od<0 or any([oa==0 and on(c,a,b),ob==0 and on(d,a,b),oc==0 and on(a,c,d),od==0 and on(b,c,d)])
def location(p,V):
    winding=0
    for a,b in zip(V,V[1:]+V[:1]):
        if on(p,a,b):return 0
        z=cross(sub(b,a),sub(p,a))
        if a[1]<=p[1]<b[1] and z>0:winding+=1
        if b[1]<=p[1]<a[1] and z<0:winding-=1
    return 1 if winding else -1
def canonical(V):
    forms=[]
    for W in [V,V[::-1]]:
        k=W.index(min(W));forms.append(tuple(W[k:]+W[:k]))
    return min(forms)
def reflect_vector(v,e):
    k=F(2*dot(v,e),dot(e,e));return k*e[0]-v[0],k*e[1]-v[1]
def check_path(points,V):
    assert len(points)==3 and location(points[0],V)==location(points[-1],V)==1
    p,f,q=points;hits=[(a,b) for a,b in zip(V,V[1:]+V[:1]) if on(f,a,b)];assert len(hits)==1 and f not in V
    for a,b in [(p,f),(q,f)]:
        assert location(tuple(F(a[k]+b[k],2) for k in [0,1]),V)==1
        for c,d in zip(V,V[1:]+V[:1]):
            if intersect(a,b,c,d):assert on(f,c,d) and not on(a,c,d)
    e=sub(hits[0][1],hits[0][0]);u=reflect_vector(sub(f,p),e);v=sub(q,f)
    assert cross(u,v)==0 and dot(u,v)>0
    return {'path':points,'reflections':1,'valid':True}
def verify(name):
    D=json.loads((ROOT/(name+'.json')).read_text());V=list(map(tuple,D['boundary']));P,Q=map(tuple,D['sources']);n=len(V)
    assert len(set(V))==n and sum(cross(a,b) for a,b in zip(V,V[1:]+V[:1]))>0
    for i,p in enumerate(V):assert cross(sub(p,V[i-1]),sub(V[(i+1)%n],p))!=0
    E=list(zip(V,V[1:]+V[:1]))
    for i,(a,b) in enumerate(E):
        for j,(c,d) in enumerate(E):
            if j<=i or j==i+1 or (i==0 and j==n-1):continue
            assert not intersect(a,b,c,d),(i,j)
    def sigma(p):
        if D['symmetry']=='vertical':return (-p[0],p[1])
        if D['symmetry'] in ('halfturn_c','halfturn'):
            c=D.get('symmetry_center',(1,0) if D['symmetry']=='halfturn_c' else (1,1))
            return (2*c[0]-p[0],2*c[1]-p[1])
        return (p[1],p[0])
    def linear(v):return sub(sigma(v),sigma((0,0)))
    assert canonical(V)==canonical(list(map(sigma,V)))
    orbitP={P,sigma(P)};orbitQ={Q,sigma(Q)};assert not orbitP&orbitQ
    for p in orbitP|orbitQ:assert location(p,V)==1 and all(v%2==0 for v in p)
    # Check every supporting-line reflection preserves Z^2 and 2Z^2.
    for a,b in E:
        e=sub(b,a);col0=reflect_vector((1,0),e);col1=reflect_vector((0,1),e);ra=reflect_vector(a,e);shift=sub(a,ra)
        assert all(x.denominator==1 for x in col0+col1+shift)
        assert all(x%2==0 for x in shift)
    points=[(x,y) for x in range(min(v[0] for v in V),max(v[0] for v in V)+1) for y in range(min(v[1] for v in V),max(v[1] for v in V)+1)]
    exception=[];corner_blockers=[]
    for p in points:
        if not (p[0]%2 or p[1]%2) or location(p,V)<0:continue
        if p in V:corner_blockers.append(p);continue
        assert sigma(p)==p
        if location(p,V)==1:
            assert all(linear(v)==(-v[0],-v[1]) for v in [(1,0),(0,1)])
        else:
            containing=[(a,b) for a,b in E if on(p,a,b)];assert len(containing)==1
            e=sub(containing[0][1],containing[0][0])
            for v in [(1,0),(0,1)]:
                rv=reflect_vector(v,e);sv=linear(v);assert rv==(-sv[0],-sv[1])
        exception.append(p)
    assert exception and sorted(exception)==sorted(map(tuple,D['passable_blockers']))
    paths=[]
    if name=='boundary_32_room':
        paths.append(check_path([P,(0,1),P],V))
        paths.append(check_path([Q,(0,-1),sigma(Q)],V))
    straight=[]
    if name=='interior_42_room':
        end=sigma(P)
        assert location(P,V)==location(end,V)==1
        assert all(not intersect(P,end,a,b) for a,b in E)
        assert location(tuple(F(P[k]+end[k],2) for k in [0,1]),V)==1
        straight.append({'path':[P,end],'reflections':0,'valid':True})
    result={'all_geometric_hypotheses_verified':True,'corners':n,'simple':True,'holes':0,'slits':0,
            'sources':[P,Q],'source_orbits':[sorted(orbitP),sorted(orbitQ)],'passable_blockers':[{'point':p,'location':'interior' if location(p,V)==1 else 'straight wall'} for p in exception],
            'genuine_corner_blockers':corner_blockers,'one_reflection_paths':paths,'straight_paths':straight,
            'proof':'Blocking lemma and symmetry theorem of the paper (Lemma 2.2, Theorem 7.4).'}
    (ROOT/(name+'_verification.json')).write_text(json.dumps(result,indent=2));print(json.dumps(result),flush=True)
    return result
if __name__=='__main__':
    for name in (sys.argv[1:] or ['interior_42_room','boundary_32_room']):verify(name)
