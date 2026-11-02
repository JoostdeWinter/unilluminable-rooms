"""Exact enumeration of the pinched rooms with 22 sides over all 256 repair
choices (Theorem 4.5 of the paper).

Python standard library only. No search window or numerical solver.
"""
import itertools,json
from collections import Counter
from pathlib import Path
from verify_posts import cross,on,meet,locate

def triangles(i,j):
    if (i-j)%2==0:
        raw=[((i,j),(i+1,j),(i+1,j+1)),((i,j),(i,j+1),(i+1,j+1))]
    else:raw=[((i,j),(i+1,j),(i,j+1)),((i+1,j),(i,j+1),(i+1,j+1))]
    return {tuple(sorted(t)) for t in raw}
def star(p):
    x,y=p
    return {t for i in (x-1,x) for j in (y-1,y) for t in triangles(i,j) if p in t}
def area2(L):return abs(sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(L,L[1:]+L[:1])))
def connected(S):
    edges={};adj={t:set() for t in S}
    for t in S:
        for e in itertools.combinations(t,2):edges.setdefault(e,[]).append(t)
    for ts in edges.values():
        if len(ts)==2:a,b=ts;adj[a].add(b);adj[b].add(a)
    todo=[next(iter(S))];seen=set(todo)
    while todo:
        for t in adj[todo.pop()]:
            if t not in seen:seen.add(t);todo.append(t)
    return seen==S

def verify(S,sources):
    assert connected(S)
    ec=Counter(e for t in S for e in itertools.combinations(t,2));es={e for e,c in ec.items() if c==1}
    adj={}
    for a,b in es:adj.setdefault(a,[]).append(b);adj.setdefault(b,[]).append(a)
    pins=[p for p,ns in adj.items() if len(ns)==4]
    assert len(pins)==1 and all(len(ns) in (2,4) for ns in adj.values())
    pinch=pins[0];loops=[];unused=set(es)
    while unused:
        L=[pinch];prev=pinch;cur=next(q for q in adj[pinch] if tuple(sorted((pinch,q))) in unused)
        unused.remove(tuple(sorted((pinch,cur))))
        while cur!=pinch:
            assert cur not in L
            L.append(cur);nxt=next(q for q in adj[cur] if q!=prev)
            unused.remove(tuple(sorted((cur,nxt))));prev,cur=cur,nxt
        # At equality there are no ordinary flat boundary points. The
        # singular pinch is retained even if collinear in one geometric
        # loop: its two MATERIAL boundary visits remain distinct faces.
        assert all(p==pinch or cross(L[i-1],p,L[(i+1)%len(L)])!=0 for i,p in enumerate(L))
        loops.append(L)
    assert len(loops)==2
    loops.sort(key=area2,reverse=True);outer,inner=loops
    assert len(outer)+len(inner)==22
    assert set(outer)&set(inner)=={pinch}
    assert all(locate(outer,p)==1 for p in inner if p!=pinch)
    ed=[(li,i,a,b) for li,L in enumerate(loops) for i,(a,b) in enumerate(zip(L,L[1:]+L[:1]))]
    for k,(li,i,a,b) in enumerate(ed):
        for lj,j,c,d in ed[k+1:]:
            shared=set((a,b))&set((c,d))
            if li==lj and ((i-j)%len(loops[li]) in (1,len(loops[li])-1)):continue
            if shared=={pinch}:
                # Distinct incident rays may meet only at the pinch.
                a1=next(p for p in (a,b) if p!=pinch);b1=next(p for p in (c,d) if p!=pinch)
                assert not on(pinch,a1,b1) and not on(pinch,b1,a1)
                continue
            assert not meet(a,b,c,d)
    verts=set(outer)|set(inner);interior=[]
    for x in range(min(p[0] for p in verts),max(p[0] for p in verts)+1):
        for y in range(min(p[1] for p in verts),max(p[1] for p in verts)+1):
            p=(x,y);a=locate(outer,p);b=locate(inner,p)
            closure=a>=0 and b<=0
            if closure and (x%2 or y%2):assert p in verts
            if a==1 and b==-1:interior.append(p)
    assert set(interior)==set(sources)
    assert area2(outer)-area2(inner)==len(S)==24
    return {'outer':outer,'inner':inner,'pinch':pinch,'sources':sources,
            'counted_faces':22,'triangles':24,'interior_lattice_points':interior,'valid':True}

def tf(p,g):
    x,y=p
    return [(x,y),(-y,-x),(2-x,-2-y),(y+2,x-2)][g]
def canonical(S):return min(tuple(sorted(tuple(sorted(tf(p,g) for p in t)) for t in S)) for g in range(4))

sources=[(0,0),(2,-2)];base=star(sources[0])|star(sources[1])
Cs=sorted({p for t in base for p in t if (p[0]-p[1])%2})
assert len(base)==16 and len(Cs)==8 and all(len(star(p)&base)==2 for p in Cs)
options=[sorted(star(p)-base) for p in Cs];groups={};raw=0
for choices in itertools.product(*options):
    S=base|set(choices)
    try:r=verify(S,sources)
    except (AssertionError,StopIteration):continue
    raw+=1;groups.setdefault(canonical(S),[]).append(r)
reps=[]
for S,rs in sorted(groups.items()):reps.append({'class':len(reps)+1,'orbit_size':len(rs),**verify(set(S),sources)})
out={'candidate_sets':256,'raw_rooms':raw,'types':len(reps),
     'orbit_sizes':Counter(r['orbit_size'] for r in reps),'representatives':reps}
print({k:v for k,v in out.items() if k!='representatives'})
(Path(__file__).parent/'pinched_rooms.json').write_text(json.dumps(out,indent=2))
