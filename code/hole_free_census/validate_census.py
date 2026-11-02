"""Exact checks of the completed census: polygons, tiles, symmetry orbits,
search summaries and catalogue identifiers.
Uses integer predicates only; does not import either search program.
"""
from pathlib import Path
from collections import Counter,defaultdict
import itertools,json,hashlib,sys
HERE=Path(__file__).resolve().parent

def cross(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def on(p,a,b):return cross(a,b,p)==0 and all(min(a[k],b[k])<=p[k]<=max(a[k],b[k]) for k in (0,1))
def loc(p,poly):
    es=list(zip(poly,poly[1:]+poly[:1]))
    if any(on(p,a,b) for a,b in es):return 0
    w=sum(1 if a[1]<=p[1]<b[1] and cross(a,b,p)>0 else -1 if b[1]<=p[1]<a[1] and cross(a,b,p)<0 else 0 for a,b in es)
    return 1 if w else -1

def intersects(a,b,c,d):
    return any(on(p,u,v) for p,u,v in [(a,c,d),(b,c,d),(c,a,b),(d,a,b)]) or (cross(a,b,c)*cross(a,b,d)<0 and cross(c,d,a)*cross(c,d,b)<0)
def kind(p):return 'A' if p[0]%2==p[1]%2==0 else 'B' if p[0]%2==p[1]%2==1 else 'C'
def tkey(tiles):return tuple(sorted(tuple(sorted(tuple(v) for v in t)) for t in tiles))
def distance_signature(v):
    n=len(v)
    return min(tuple((a[0]-b[0])**2+(a[1]-b[1])**2 for i,a in enumerate(w) for b in w[i+1:]) for st in range(n) for s in (-1,1) for w in [[v[(st+s*i)%n] for i in range(n)]])
def verify(r):
    p=list(map(tuple,r['polygon']));n=len(p);es=list(zip(p,p[1:]+p[:1]));mode=r['mode']
    assert len(set(p))==n and n==r['n']
    for i,(a,b) in enumerate(es):
        assert a!=b and cross(p[i-1],a,b)!=0
        dx,dy=b[0]-a[0],b[1]-a[1]
        assert dx==0 or dy==0 or mode=='tri' and abs(dx)==abs(dy) and (a[0]+a[1])%2==0
        for j,(c,d) in enumerate(es[:i]):
            if j==i-1 or (j==0 and i==n-1):continue
            assert not intersects(a,b,c,d)
    a2=sum(a[0]*b[1]-a[1]*b[0] for a,b in es)
    assert a2>0 and a2==r['T']*(1 if mode=='tri' else 2)
    tiles=tkey(r['tiles']);assert len(set(tiles))==len(tiles)==r['T']
    for t in tiles:
        x=min(v[0] for v in t);y=min(v[1] for v in t)
        a,b,c,d=(x,y),(x+1,y),(x+1,y+1),(x,y+1)
        legal=[tuple(sorted(q)) for q in ([(a,b,c),(a,c,d)] if mode=='tri' and (x+y)%2==0 else [(a,b,d),(b,c,d)] if mode=='tri' else [(a,b,c,d)])]
        assert t in legal
        k=len(t);q=(sum(v[0] for v in t),sum(v[1] for v in t))
        assert loc(q,[(k*a,k*b) for a,b in p])==1
    interior=[];flat=[]
    for x in range(min(v[0] for v in p),max(v[0] for v in p)+1):
        for y in range(min(v[1] for v in p),max(v[1] for v in p)+1):
            q=(x,y);state=loc(q,p)
            if state==1:interior.append(q);assert kind(q)=='A'
            elif state==0 and q not in p:flat.append(q);assert kind(q)=='A'
            if state>=0 and kind(q)!='A':assert q in p
    assert sorted(interior)==sorted(map(tuple,r['M'])) and sorted(flat)==sorted(map(tuple,r['f']))
    assert dict(Counter(map(kind,p)))==r['signature'] and not r['bad']
    assert all(tuple(q) in interior for q in r['sources'])
    assert n==(r['T'] if mode=='tri' else 2*r['T'])-2*len(interior)+2-len(flat)
    assert (r['T'] if mode=='tri' else 2*r['T'])>=12*len(interior)+3*len(flat)
    return p

def symmetries(src):
    result=[]
    for swap,sx,sy in itertools.product((0,1),(-1,1),(-1,1)):
        def linear(p,swap=swap,sx=sx,sy=sy):return sx*p[swap],sy*p[1-swap]
        for dest in src:
            origin=linear(src[0]);dx,dy=dest[0]-origin[0],dest[1]-origin[1]
            if dx%2 or dy%2:continue
            def f(p,linear=linear,dx=dx,dy=dy):
                x,y=linear(p);return x+dx,y+dy
            if {f(p) for p in src}==set(src):result.append(f)
    return result

def check(root,stem):
    rows=json.loads((root/(stem+'_rooms.json')).read_text());groups=defaultdict(list)
    for r in rows:verify(r);groups[(tuple(map(tuple,r['sources'])),r['n'])].append(r)
    results=[]
    for (src,n),rooms in sorted(groups.items()):
        group=symmetries(src);keys={tkey(r['tiles']) for r in rooms};orbits=defaultdict(int)
        assert len(keys)==len(rooms)
        for r in rooms:
            images=[tkey([[f(tuple(v)) for v in t] for t in r['tiles']]) for f in group]
            assert all(k in keys for k in images)
            orbits[min(images)]+=1
        euclidean=len({distance_signature(list(map(tuple,r['polygon']))) for r in rooms})
        assert euclidean==len(orbits)
        results.append({'sources':src,'corners':n,'rooms':len(rooms),'types':len(orbits),'euclidean_congruence_types':euclidean,'group_order':len(group),'orbit_sizes':dict(Counter(orbits.values())),'T_M_f':dict(Counter(str((r['T'],len(r['M']),len(r['f']))) for r in rooms))})
    return {'dataset':stem,'rooms_verified':len(rows),'exact_geometry_passed':True,'groups':results},rows

def check_completed_summary(summary, rows, mode, amax, budget, nmax):
    """Reject missing/duplicated displacements and inconsistent saved counts.

    A summary without the explicit complete/nmin fields is accepted only when
    every required pair occurs exactly once and all of the recorded counts
    agree with the independently verified room coordinates.
    """
    expected=[(2*a,2*b) for a in range(1,amax+1) for b in range(a+1)]
    assert summary['mode']==mode and summary['one_source'] is False
    assert summary['budget']==budget and summary['nmax']==nmax
    assert summary.get('nmin',0)==0 and summary.get('complete',True) is True
    assert summary['pairs']==len(expected)==len(summary['records'])
    actual=[tuple(r['pair']) for r in summary['records']]
    assert len(set(actual))==len(actual) and set(actual)==set(expected)
    by_pair=defaultdict(list)
    for r in rows:
        assert r['mode']==mode and r['sources'][0]==[0,0]
        assert r['T']<=budget and 0<=r['n']<=nmax
        by_pair[tuple(r['sources'][1])].append(r)
    assert set(by_pair)<=set(expected)
    for rec in summary['records']:
        pair=tuple(rec['pair']); src=((0,0),pair); group=symmetries(src)
        assert rec['group_order']==len(group)
        assert isinstance(rec['stats']['visited'],int) and rec['stats']['visited']>=1
        grouped=defaultdict(list)
        for r in by_pair[pair]:grouped[r['n']].append(r)
        assert set(rec['counts'])=={str(n) for n in grouped}
        for n, rr in grouped.items():
            canonical={min(tkey([[f(tuple(v)) for v in t] for t in r['tiles']]) for f in group) for r in rr}
            assert rec['counts'][str(n)]=={'rooms':len(rr),'types':len(canonical),
                'T':{str(k):v for k,v in Counter(r['T'] for r in rr).items()}}
    return len(expected)

def check_catalogue_ids(all_rows):
    """Tie every catalogue identifier to the verified coordinates."""
    actual=json.loads((HERE.parents[1]/'data/hole_free_catalogue.json').read_text(encoding='utf-8'))['rooms']
    expected=[]
    for mode,n,prefix in [('tri',24,'T24'),('tri',25,'T25'),('square',34,'S34')]:
        groups=defaultdict(list)
        for r in all_rows:
            if r['mode']==mode and r['n']==n:groups[tuple(r['sources'][1])].append(r)
        index=0
        for pair,rows in sorted(groups.items()):
            fs=symmetries(tuple(map(tuple,rows[0]['sources'])))
            bykey={tkey(r['tiles']):r for r in rows};orbits=defaultdict(list)
            for r in rows:
                key=min(tkey([[f(tuple(v)) for v in t] for t in r['tiles']]) for f in fs)
                orbits[key].append(r)
            for key,orbit in sorted(orbits.items()):
                index+=1;r=bykey[key]
                expected.append({'id':f'{prefix}-{index:03d}','mode':mode,'corners':n,
                    'sources':r['sources'],'polygon':r['polygon'],'tiles':r['tiles'],'T':r['T'],
                    'interior_A_points':r['M'],'flat_A_points':r['f'],'orbit_size':len(orbit),
                    'corner_signature':r['signature']})
    assert len(actual)==len(expected)==115
    assert actual==expected, 'Catalogue IDs or coordinates differ from the verified census.'
    return {'verified_ids':115,'counts':{'T24':12,'T25':89,'S34':14},'exact_coordinate_match':True}

def main():
    report={'description':'Exact integer checks of the completed census: geometry, tiles, symmetry orbits, search summaries and catalogue identifiers.','datasets':[],'searches':[]}
    all_rows=[]
    for stem in ['tri_two_T28_n25','square_two_T22_n34']:
        out,rows=check(HERE,stem);report['datasets'].append(out)
        s=json.loads((HERE/(stem+'_summary.json')).read_text())
        check_completed_summary(s,rows,*('tri',11,28,25) if stem.startswith('tri') else ('square',7,22,34))
        all_rows.extend(rows)
        report['searches'].append({'dataset':stem,'displacements_completed':s['pairs'],'seconds':s['seconds'],'completed':True})
    ind=json.loads((HERE/'enumeration_cap21.json').read_text())
    assert ind['complete'] is True and ind['best_corners']==34 and ind['optimal_shape_count']==14
    assert ind['cell_budget']==21 and ind['processed_states']==ind['stable_states']
    assert len(ind['optimal_shapes'])==14
    report['independent_square_search']={k:ind[k] for k in ('cell_budget','complete','processed_states','stable_states','closure_states','seconds','best_corners','optimal_shape_count')}
    def shape(tiles):
        choices=[]
        for swap,sx,sy in itertools.product((0,1),(-1,1),(-1,1)):
            ts=[[(sx*v[swap],sy*v[1-swap]) for v in t] for t in tiles]
            xmin=min(x for t in ts for x,y in t);ymin=min(y for t in ts for x,y in t)
            choices.append(tkey([[(x-xmin,y-ymin) for x,y in t] for t in ts]))
        return min(choices)
    a={shape([[(x,y),(x+1,y),(x+1,y+1),(x,y+1)] for x,y in r['cells']]) for r in ind['optimal_shapes']}
    b={shape(r['tiles']) for r in all_rows if r['mode']=='square'}
    assert len(a)==len(b)==14 and a==b
    report['independent_square_search']['exact_shapes_match_pair_search']=True
    assert len(all_rows)==396
    report['catalogue_id_validation']=check_catalogue_ids(all_rows)
    report['source_sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [HERE/'room_search.py',HERE/'room_search_shared_grid.py',HERE/'enumerate_orthogonal.py',Path(__file__)]}
    (HERE/'exact_validation.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
