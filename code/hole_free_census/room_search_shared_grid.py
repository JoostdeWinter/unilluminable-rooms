"""Exhaustive search for hole-free lattice rooms with two sources.
Python standard library only.

Tiles and incidence masks are built directly from the tilings.
Search only adds tiles; an invalid vertex is repaired by every inclusion-minimal
valid superset of its current mask. Valid states are extended at every edge.
No claimed counts or example rooms are used by the search.
This variant uses one grid for all source displacements and also prunes
partial states by connectivity; it is used for the census on the triangular
tiling.
"""
import argparse, collections, itertools, json, math, time
from pathlib import Path

OUT = Path(__file__).resolve().parent
P24=[(-2,0),(-1,1),(0,1),(0,2),(1,1),(2,1),(2,2),(3,1),(4,2),(4,1),(5,1),(6,0),(5,0),(5,-1),(4,-2),(4,-1),(3,-1),(3,0),(1,0),(1,-1),(0,-1),(0,-2),(-1,-1),(-1,0)]
P25=[(0,0),(1,-1),(1,0),(2,0),(2,1),(3,1),(4,2),(5,2),(5,1),(6,2),(6,3),(7,3),(6,4),(5,4),(5,5),(4,4),(4,3),(3,3),(3,2),(2,2),(1,3),(1,2),(0,2),(-1,1),(0,1)]

# Exact circular order of every possible tile-centroid ray.
# Triangles (sums of three offsets) and unit squares (sums of four offsets).
_RAY_RANK={p:i for i,p in enumerate([(-2, -1), (-1, -1), (-1, -2), (1, -2), (1, -1), (2, -1), (2, 1), (1, 1), (1, 2), (-1, 2), (-1, 1), (-2, 1)])}
_RAY_RANK.update({(2*x,2*y):_RAY_RANK[(x,y)] for x,y in [(-1,-1),(1,-1),(1,1),(-1,1)]})

def kind(v):
    x,y=v
    return 'A' if x%2==y%2==0 else 'B' if x%2==y%2==1 else 'C'

def area2(poly):
    return sum(x*v-y*u for (x,y),(u,v) in zip(poly,poly[1:]+poly[:1]))

def inside(p,poly):
    # Strict containment, exact rational inputs supported.
    x,y=p; flag=False
    for (a,b),(c,d) in zip(poly,poly[1:]+poly[:1]):
        orient=(c-a)*(y-b)-(d-b)*(x-a)
        if orient==0 and min(a,c)<=x<=max(a,c) and min(b,d)<=y<=max(b,d): return False
        if (b>y)!=(d>y) and ((d>b and orient>0) or (d<b and orient<0)): flag=not flag
    return flag

class Grid:
    def __init__(self,mode,box):
        self.mode=mode; self.box=box
        x0,x1,y0,y1=box
        tiles=[]
        for x in range(x0,x1):
            for y in range(y0,y1):
                a,b,c,d=(x,y),(x+1,y),(x+1,y+1),(x,y+1)
                tiles.extend([(a,b,c),(a,c,d)] if mode=='tri' and (x+y)%2==0 else [(a,b,d),(b,c,d)] if mode=='tri' else [(a,b,c,d)])
        self.tiles=tiles
        self.lookup={tuple(sorted(t)):i for i,t in enumerate(tiles)}
        inc=collections.defaultdict(list); edges=collections.defaultdict(list)
        for i,t in enumerate(tiles):
            for v in t: inc[v].append(i)
            for a,b in zip(t,t[1:]+t[:1]): edges[tuple(sorted((a,b)))].append(i)
        self.vertices=sorted(inc); self.vi={v:i for i,v in enumerate(self.vertices)}
        self.inc=[]; self.allowed=[]; self.repairs=[]; self.vm=[]
        for v in self.vertices:
            ids=sorted(inc[v],key=lambda i:_RAY_RANK[(sum(p[0]-v[0] for p in tiles[i]),sum(p[1]-v[1] for p in tiles[i]))])
            size=8 if mode=='tri' and kind(v)!='C' else 4
            assert len(ids)<=size
            self.inc.append(ids); self.vm.append(sum(1<<i for i in ids))
            # At grid edges prohibit all nonzero masks: search cannot be truncated silently.
            allowed={0}
            if len(ids)==size:
                for mask in range(1,1<<size):
                    k=mask.bit_count(); bits=[(mask>>j)&1 for j in range(size)]
                    t=sum(bits[j]!=bits[(j+1)%size] for j in range(size))
                    if t>2: continue
                    if kind(v)!='A' and (k==size or 2*k==size): continue
                    allowed.add(mask)
            self.allowed.append(allowed)
            rep={}
            for mask in range(1<<len(ids)):
                if mask in allowed: continue
                missing=[a^mask for a in allowed if a&mask==mask]
                minimal=[a for a in missing if not any(b!=a and b&a==b for b in missing)]
                rep[mask]=minimal
            self.repairs.append(rep)
        self.tv=[[self.vi[v] for v in t] for t in tiles]
        self.nb=[0]*len(tiles)
        for ids in edges.values():
            if len(ids)==2:
                a,b=ids; self.nb[a]|=1<<b; self.nb[b]|=1<<a

    def mask(self,S,v):
        return sum(1<<j for j,i in enumerate(self.inc[v]) if S>>i&1)

    def selected(self,S):
        while S:
            bit=S&-S; yield bit.bit_length()-1; S^=bit

    def inspect(self,S):
        touched=set(v for i in self.selected(S) for v in self.tv[i])
        M=[]; flats=[]; signature=collections.Counter(); bad=[]
        for v in touched:
            mask=self.mask(S,v); k=mask.bit_count(); size=len(self.inc[v]); point=self.vertices[v]
            if mask not in self.allowed[v]: bad.append(point)
            if k==size: M.append(point)
            elif k*2==size: flats.append(point)
            else: signature[kind(point)]+=1
        return {'T':S.bit_count(),'M':sorted(M),'f':sorted(flats),'signature':dict(sorted(signature.items())),'n':sum(signature.values()),'bad':sorted(bad)}

    def boundary(self,S):
        edges={}
        for i in self.selected(S):
            t=self.tiles[i]
            for a,b in zip(t,t[1:]+t[:1]):
                if (b,a) in edges: del edges[(b,a)]
                else: edges[(a,b)]=True
        outgoing={}; incoming=collections.Counter()
        for a,b in edges:
            assert a not in outgoing, ('pinched',a)
            outgoing[a]=b; incoming[b]+=1
        assert all(v==1 for v in incoming.values())
        loops=[]
        while outgoing:
            start=next(iter(outgoing)); p=[start]; v=outgoing.pop(start)
            while v!=start: p.append(v); v=outgoing.pop(v)
            # Drop every collinear intermediate vertex, whatever its parity class.
            corners=[]
            for j,b in enumerate(p):
                a,c=p[j-1],p[(j+1)%len(p)]
                if (b[0]-a[0])*(c[1]-b[1])!=(b[1]-a[1])*(c[0]-b[0]): corners.append(b)
            loops.append(corners)
        return sorted(loops,key=lambda p:-area2(p))

    def independent_verify(self,S,sources):
        loops=self.boundary(S)
        # Every enumerated output here is required to have exactly one boundary loop.
        assert len(loops)==1
        p=loops[0]; assert area2(p)>0
        assert area2(p)==S.bit_count()*(1 if self.mode=='tri' else 2)
        assert all(inside(s,p) for s in sources)
        corners=set(p)
        for a,b in zip(p,p[1:]+p[:1]):
            dx,dy=b[0]-a[0],b[1]-a[1]
            assert dx==0 or dy==0 or (self.mode=='tri' and abs(dx)==abs(dy) and (a[0]+a[1])%2==0)
            steps=math.gcd(abs(dx),abs(dy))
            for j in range(1,steps):
                v=(a[0]+dx*j//steps,a[1]+dy*j//steps)
                assert kind(v)=='A', ('flat non-A',v)
        xmin,xmax=min(x for x,y in p),max(x for x,y in p)
        ymin,ymax=min(y for x,y in p),max(y for x,y in p)
        M=[(x,y) for x in range(xmin,xmax+1) for y in range(ymin,ymax+1) if inside((x,y),p)]
        assert all(kind(v)=='A' for v in M)
        info=self.inspect(S)
        assert not info['bad'] and len(p)==info['n'] and sorted(M)==info['M']
        assert len(p)==(S.bit_count() if self.mode=='tri' else 2*S.bit_count())-2*len(M)+2-len(info['f'])
        return p

    def search(self,sources,budget,nmax,nmin=0):
        start=0
        for v in sources: start|=self.vm[self.vi[v]]
        seen=set(); found=collections.defaultdict(set); stats=collections.Counter()
        def can_connect(S,remaining):
            # Necessary connectivity bound: permit remaining unselected tiles
            # on EACH path from the first component (a relaxation of a common
            # total budget). A failed reachability test is therefore conclusive.
            reach=S&-S
            for cost in range(remaining+1):
                while True:
                    adjacent=0
                    for i in self.selected(reach): adjacent|=self.nb[i]
                    enlarged=reach|(adjacent&S)
                    if enlarged==reach: break
                    reach=enlarged
                if reach&S==S: return True
                if cost<remaining: reach|=adjacent
            return False
        def visit(S):
            if S.bit_count()>budget or S in seen: return
            seen.add(S); stats['visited']+=1
            # The necessary connectivity test below is valid for partial states too.
            if not can_connect(S,budget-S.bit_count()):
                stats['early_connectivity_pruned']+=1
                return
            touched=set(v for i in self.selected(S) for v in self.tv[i])
            best=None; bestscore=None
            for v in touched:
                mask=self.mask(S,v)
                if mask in self.allowed[v]: continue
                adds=[sum(1<<self.inc[v][j] for j in range(len(self.inc[v])) if a>>j&1) for a in self.repairs[v][mask] if S.bit_count()+a.bit_count()<=budget]
                if not adds: return
                score=(len(adds),-min(a.bit_count() for a in adds))
                if bestscore is None or score<bestscore: best,bestscore=adds,score
            if best is not None:
                for a in best: visit(S|a)
                return
            stats['locally_valid']+=1
            if not can_connect(S,budget-S.bit_count()):
                stats['connectivity_pruned']+=1
                return
            info=self.inspect(S)
            if nmin<=info['n']<=nmax:
                loops=self.boundary(S)
                if len(loops)==1:
                    self.independent_verify(S,sources)
                    found[info['n']].add(S)
            if S.bit_count()==budget: return
            frontier=0
            for i in self.selected(S): frontier|=self.nb[i]
            frontier &= ~S
            for i in self.selected(frontier): visit(S|(1<<i))
        visit(start)
        return found,dict(stats)

def transforms(sources):
    # All signed permutation matrices plus even translations fixing the unordered pair.
    result=[]
    for swap,sx,sy in itertools.product([False,True],[-1,1],[-1,1]):
        def linear(p,swap=swap,sx=sx,sy=sy):
            x,y=p; return (sx*(y if swap else x),sy*(x if swap else y))
        p=linear(sources[0])
        for dest in sources:
            dx,dy=dest[0]-p[0],dest[1]-p[1]
            if dx%2 or dy%2: continue
            def fn(p,linear=linear,dx=dx,dy=dy):
                x,y=linear(p); return x+dx,y+dy
            if {fn(s) for s in sources}==set(sources): result.append(fn)
    return result

def canonical(grid,S,group):
    return min(tuple(sorted(tuple(sorted(fn(v) for v in grid.tiles[i])) for i in grid.selected(S))) for fn in group)

def test_vectors():
    from fractions import Fraction
    g=Grid('tri',(-5,10,-5,8)); results=[]
    for name,p,sources in [('24-gon',P24,[(0,0),(4,0)]),('25-gon',P25,[(0,0),(4,2)]),('25-gon translated (-1,-1)',[(x-1,y-1) for x,y in P25],[(0,0),(4,2)])]:
        S=sum(1<<i for i,t in enumerate(g.tiles) if inside((Fraction(sum(v[0] for v in t),3),Fraction(sum(v[1] for v in t),3)),p))
        info=g.inspect(S); info.update(name=name,signed_area2=area2(p),source_inside={str(s):inside(s,p) for s in sources})
        if not info['bad']: g.independent_verify(S,sources)
        results.append(info)
    print(json.dumps({'test_vectors':results}),flush=True)

def run(mode,amax,budget,nmax,nmin=0,one=False,pairs=None):
    pairs=pairs or ([(0,0)] if one else [(2*a,2*b) for a in range(1,amax+1) for b in range(a+1)])
    records=[]; allrooms=[]; start=time.time()
    # Search can never travel farther than budget unit cells/triangles from a source.
    # Smaller safe geometric window: every tile belongs to one even-even A;
    # connected valid rooms of these corner bounds fit the proven side-span bound.
    margin=nmax+2
    # Every connected target contains the origin star and at most budget tiles.
    # Thus every target tile is within budget unit coordinate steps of that star.
    common_grid=Grid(mode,(-budget-2,budget+3,-budget-2,budget+3))
    for d in pairs:
        sources=[(0,0)] if one else [(0,0),d]
        # A large grid ensures no possible budget-size connected room is clipped.
        g=common_grid
        found,stats=g.search(sources,budget,nmax,nmin)
        group=transforms(sources); counts={}
        for n,sets in sorted(found.items()):
            types={canonical(g,S,group) for S in sets}
            counts[n]={'rooms':len(sets),'types':len(types),'T':dict(sorted(collections.Counter(S.bit_count() for S in sets).items()))}
            for S in sorted(sets):
                allrooms.append({'mode':mode,'sources':sources,'polygon':g.independent_verify(S,sources),'tiles':[g.tiles[i] for i in g.selected(S)],**g.inspect(S)})
        rec={'pair':d,'group_order':len(group),'counts':counts,'stats':stats}
        records.append(rec); print(json.dumps(rec),flush=True)
    result={'mode':mode,'one_source':one,'budget':budget,'nmax':nmax,'nmin':nmin,'complete':True,'pairs':len(pairs),'records':records,'seconds':time.time()-start}
    stem=f'{mode}_{"one" if one else "two"}_T{budget}_n{nmax}'
    (OUT/(stem+'_summary.json')).write_text(json.dumps(result,indent=2))
    (OUT/(stem+'_rooms.json')).write_text(json.dumps(allrooms,indent=2))
    print(json.dumps({'finished':stem,'seconds':result['seconds'],'total_rooms':len(allrooms)}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--mode',choices=['tri','square']); p.add_argument('--amax',type=int,default=2); p.add_argument('--budget',type=int,default=28); p.add_argument('--nmax',type=int,default=25); p.add_argument('--nmin',type=int,default=0); p.add_argument('--one',action='store_true'); p.add_argument('--tests',action='store_true'); p.add_argument('--pair',type=int,nargs=2)
    a=p.parse_args()
    if a.tests: test_vectors()
    if a.mode: run(a.mode,a.amax,a.budget,a.nmax,a.nmin,a.one,[tuple(a.pair)] if a.pair else None)
