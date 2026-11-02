"""Exact enumeration of the post rooms with 18 and 19 sides and of the
partition rooms with 20 sides (Theorem 4.2 and Corollary 4.4 of the paper).

No search window is used: start from the two full source stars, repair their
six outer half-stars at type C, and optionally add one edge-adjacent triangle.
The counting argument in the paper shows that this finite family contains
every room with N<=19, one post and two interior A-points.
"""
import itertools, json, sys
from collections import Counter
from pathlib import Path

from verify_posts import verify

def triangles(i,j):
    if (i-j)%2==0:
        raw=[((i,j),(i+1,j),(i+1,j+1)),((i,j),(i,j+1),(i+1,j+1))]
    else:
        raw=[((i,j),(i+1,j),(i,j+1)),((i+1,j),(i,j+1),(i+1,j+1))]
    return {tuple(sorted(t)) for t in raw}

def star(p):
    x,y=p
    return {t for i in (x-1,x) for j in (y-1,y) for t in triangles(i,j) if p in t}

def edges(S):
    C=Counter(e for t in S for e in itertools.combinations(t,2))
    return [e for e,c in C.items() if c==1]

def boundary(S):
    es=edges(S); adj={}
    for a,b in es: adj.setdefault(a,[]).append(b);adj.setdefault(b,[]).append(a)
    assert all(len(v)==2 for v in adj.values())
    out=[min(adj)]; prev=None;cur=out[0]
    while True:
        nxt=next(v for v in adj[cur] if v!=prev)
        if nxt==out[0]:break
        assert nxt not in out
        out.append(nxt);prev,cur=cur,nxt
    assert len(out)==len(es)
    def cross(a,b,c):return (b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0])
    return [p for i,p in enumerate(out) if cross(out[i-1],p,out[(i+1)%len(out)])]

def triangle_neighbours(S):
    out=set()
    for a,b in edges(S):
        out.update(t for t in star(a)&star(b) if t not in S)
    return out

def transform(p,g):
    x,y=p;return (2-x if g&1 else x,-y if g&2 else y)

def canonical(S):
    return min(tuple(sorted(tuple(sorted(transform(p,g) for p in t)) for t in S)) for g in range(4))

base=star((0,0))|star((2,0))
Cs=sorted({p for t in base for p in t if (p[0]-p[1])%2})
repair=[(p,sorted(star(p)-base)) for p in Cs if len(star(p)&base)==2]
assert len(base)==16 and len(repair)==6 and all(len(ts)==2 for p,ts in repair)
seeds={frozenset(base|set(choice)) for choice in itertools.product(*(ts for p,ts in repair))}
assert len(seeds)==64
families={18:set(seeds),19:{frozenset(S|{t}) for S in seeds for t in triangle_neighbours(S)}}
result={'sources':[[0,0],[2,0]],'post':[1,0],'mandatory_star_triangles':16,
        'repair_C_vertices':[p for p,ts in repair],'repair_patterns':len(seeds),'catalogues':{}}
for n,family in families.items():
    accepted=[];groups={}
    for S in family:
        try:
            loop=boundary(S)
            assert len(loop)==n
            obj={'loops':[loop],'posts':[(1,0)],'sources':[(0,0),(2,0)],'corners':n,'holes':0,'triangles':len(S)}
            audit=verify(obj)
            assert set(audit['interior_lattice_points'])=={(0,0),(2,0),(1,0)}
        except (AssertionError,StopIteration):continue
        accepted.append(S); groups.setdefault(canonical(S),[]).append(S)
    reps=[]
    for k,group in sorted(groups.items()):
        S=set(k);P=boundary(S)
        obj={'loops':[P],'posts':[(1,0)],'sources':[(0,0),(2,0)],'corners':n,'holes':0,'triangles':len(S)}
        reps.append({'class':len(reps)+1,'orbit_size':len(group),**obj,'verification':verify(obj)})
    row={'candidate_triangle_sets':len(family),'raw_rooms':len(accepted),'types':len(reps),
         'orbit_sizes':Counter(r['orbit_size'] for r in reps),'representatives':reps}
    result['catalogues'][str(n)]=row
    print(n,{k:v for k,v in row.items() if k!='representatives'})

# A unit attached partition replaces the one post. Its only possible
# boundary attachments are the two vertical neighbours of the post.
def decorated_key(S,slit):
    return min((tuple(sorted(tuple(sorted(transform(p,g) for p in t)) for t in S)),
                tuple(sorted(transform(p,g) for p in slit))) for g in range(4))

groups={}; raw=set()
for S in families[18]:
    try:
        P=boundary(S)
        if len(P)!=18:continue
        audit=verify({'loops':[P],'posts':[(1,0)],'sources':[(0,0),(2,0)],'corners':18,'holes':0,'triangles':22})
    except (AssertionError,StopIteration):continue
    for q in ((1,1),(1,-1)):
        slit=((1,0),q)
        assert q in P
        # The segment's two incident triangles belong to the room.
        assert star((1,0))&star(q)<=S
        key=(tuple(sorted(S)),slit)
        raw.add(key);groups.setdefault(decorated_key(S,slit),[]).append((S,slit))
reps=[]
for k,group in sorted(groups.items()):
    S,slit=k
    reps.append({'class':len(reps)+1,'orbit_size':len(group),'outer':boundary(set(S)),
                 'partition':slit,'sources':[[0,0],[2,0]],'outer_sides':18,'counted_faces':20})
result['catalogues']['20_partition']={'raw_rooms':len(raw),'types':len(reps),
    'orbit_sizes':Counter(r['orbit_size'] for r in reps),'representatives':reps}
print('20_partition',{k:v for k,v in result['catalogues']['20_partition'].items() if k!='representatives'})
(Path(__file__).parent/'post_rooms.json').write_text(json.dumps(result,indent=2))
