#!/usr/bin/env python3
"""Offline checks of the computations in "Unilluminable rooms: minimal
examples, classifications and exceptions".

Default: check the saved results of the longer searches and run all other
checks. Use --full-census to repeat the longer searches first (Sections 3.1
and 5, Theorems 4.3, 4.8 and 6.5); this takes about fifteen minutes. No network
access, package installation or shell commands are used.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
import traceback

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
CODE = ROOT / 'code'
VALIDATION = ROOT / 'validation'

def read(path):
    return json.loads(path.read_text(encoding='utf-8'))

def census_contract():
    d=read(CODE/'hole_free_census/exact_validation.json')
    rows={r['dataset']:r for r in d['datasets']}
    assert rows['tri_two_T28_n25']['rooms_verified']==356
    assert rows['square_two_T22_n34']['rooms_verified']==40
    tri=rows['tri_two_T28_n25']['groups'];sq=rows['square_two_T22_n34']['groups']
    assert [(r['corners'],r['rooms'],r['types']) for r in tri]==[(24,48,12),(25,260,65),(25,48,24)]
    assert [(r['rooms'],r['types']) for r in sq]==[(24,6),(14,7),(2,1)]
    assert all(r['completed'] for r in d['searches'])
    assert [r['displacements_completed'] for r in d['searches']]==[77,35]
    assert d['independent_square_search']['exact_shapes_match_pair_search']
    assert d['catalogue_id_validation']['exact_coordinate_match']
    return {'types':{'triangular24':12,'triangular25':89,'square34':14},'rooms_checked':396,'source_displacements':[77,35]}

def post_contract():
    d=read(CODE/'rooms_with_holes/post_rooms.json')['catalogues']
    assert [(d[k]['raw_rooms'],d[k]['types']) for k in ['18','19','20_partition']]==[(14,5),(84,21),(28,8)]
    assert d['18']['candidate_triangle_sets']==64 and d['19']['candidate_triangle_sets']==576
    assert all(r['verification']['valid'] for k in ['18','19'] for r in d[k]['representatives'])
    return {'post18':{'candidates':64,'rooms':14,'types':5},'post19':{'candidates':576,'rooms':84,'types':21},'partition20':{'rooms':28,'types':8,'sides':'18 outer sides plus the two sides of the partition'}}

def pinched_contract():
    d=read(CODE/'rooms_with_holes/pinched_rooms.json')
    assert (d['candidate_sets'],d['raw_rooms'],d['types'])==(256,14,4)
    corner_counts=[];hole_counts=[]
    def cross(a,b,c):return (b[0]-a[0])*(c[1]-b[1])-(b[1]-a[1])*(c[0]-b[0])
    def unit(a,b):
        dx,dy=b[0]-a[0],b[1]-a[1];g=max(abs(dx),abs(dy));return (dx//g,dy//g)
    for r in d['representatives']:
        assert r['valid'] and r['counted_faces']==22 and r['triangles']==24
        assert len(r['outer'])+len(r['inner'])==22
        turning=sum(cross(loop[i-1],p,loop[(i+1)%len(loop)])!=0 for loop in [r['outer'],r['inner']] for i,p in enumerate(loop))
        # Maximal straight segments of the whole boundary: a side of the hole that is
        # collinear with a side of the outer polygon at the pinch point q joins it.
        q=tuple(r['pinch']);at_q=[]
        for loop in [r['outer'],r['inner']]:
            pts=[tuple(p) for p in loop];i=pts.index(q)
            at_q.append([unit(q,pts[i-1]),unit(q,pts[(i+1)%len(pts)])])
        joined=sum(1 for u in at_q[0] for v in at_q[1] if u==(-v[0],-v[1]))
        corner_counts.append(turning-joined)
        hole_counts.append(len(r['inner']))
    assert sorted(corner_counts)==[21,22,22,22] and sorted(hole_counts)==[3,3,3,4]
    return {'candidates':256,'rooms':14,'types':4,'sides':[22]*4,'maximal_straight_segments':corner_counts,'hole_corners':hole_counts}

def snake_contract():
    d=read(CODE/'assemblies/snake_certificates.json')
    assert len(d)==39 and all(r['passed'] and r['corners']==12*r['sources'] for r in d)
    return {'snakes_checked':39,'families':['straight: 2 to 21 sources','bent: 3 to 21 sources']}

def assembly_contract():
    d=read(CODE/'assemblies/assembly_certificates.json')
    for name,c,h in [('degree3_tree',3,0),('closed_snake',4,1)]:
        r=d[name];assert r['passed'] and r['module_attachment_pattern_verified']
        assert (r['n_sources'],r['connectors'],r['holes'],r['corners'])==(4,c,h,48)
    return {'branching_tree':{'sources':4,'connectors':3,'holes':0,'sides':48},'closed_snake':{'sources':4,'connectors':4,'holes':1,'sides':48}}

def minimum27_contract():
    d=read(CODE/'minimum27/minimum_verification.json')
    assert d['cases']==13 and d['all_below27_infeasible']
    assert all(r['found'] is None and not r['truncated'] for r in d['results'])
    assert d['positive_control']['found']['corners']==27 and not d['positive_control']['truncated']
    return {'cases_infeasible_below_27':13,'branch_nodes':d['total_nodes'],'example_with_27_sides_found':True}

def symmetry_contract():
    p=CODE/'symmetry_rooms'
    a=read(p/'interior_42_room_verification.json');b=read(p/'boundary_32_room_verification.json')
    assert a['all_geometric_hypotheses_verified'] and a['corners']==42 and len(a['straight_paths'])==1
    assert b['all_geometric_hypotheses_verified'] and b['corners']==32 and len(b['one_reflection_paths'])==2
    assert sorted(map(len,a['source_orbits']))==[2,2]
    return {'room42':True,'room32':True,'visible_paths_checked':3}

ONE_SOURCE_TYPES={12:1,13:3,14:4,15:19,16:67,17:84,18:253,19:783,20:1346}

def one_source_contract(nmax):
    def check():
        for n in (nmax,20):
            d=read(VALIDATION/f'one_source_census_N{n}.json' if n==nmax else CODE/f'single_source/one_source_census_N{n}.json')['counts']
            assert {int(k):v['types'] for k,v in d.items()}=={k:v for k,v in ONE_SOURCE_TYPES.items() if k<=n}
        return {'types_by_sides':ONE_SOURCE_TYPES}
    return check

def posts_contract():
    expected={(1,18):{'18_1':(14,5)},(2,17):{'17_2':(24,6)},(3,16):{'16_3':(9,4)},(4,15):{}}
    budgets={(1,18):22,(2,17):24,(3,16):27,(4,15):29}
    for (k,n),want in expected.items():
        d=read(CODE/f'rooms_with_holes/posts_k{k}_n{n}.json')
        # Search parameters of the proof of Theorem 4.3: tile budget T and source distance T-14.
        assert (d['kmax'],d['nmax'],d['tile_budget'],d['source_distance'])==(k,n,budgets[(k,n)],budgets[(k,n)]-14), (k,n)
        assert {key:(v['rooms'],v['types']) for key,v in d['counts'].items()}==want, (k,n)
        assert {key:len(v) for key,v in d['types'].items()}=={key:t for key,(r,t) in want.items()}, (k,n)
    return {'least_sides':{'one_post':18,'two_posts':17,'three_posts':16},'rooms_with_at_most_15_sides_and_at_most_4_posts':0,'types':{'two_posts_17':6,'three_posts_16':4}}

def hole_contract():
    sys.path.insert(0,str(CODE/'rooms_with_holes'))
    from verify_posts import verify
    d=read(CODE/'rooms_with_holes/hole_rooms.json')
    assert (d['tile_budget'],d['max_sides'])==(33,26)
    # One record per source position (0,0),(2a,2b) with 0<=b<=a<=6; only (2,2) gives rooms.
    found={tuple(map(tuple,p['sources'])):p['rooms'] for p in d['positions']}
    expected=[((0,0),(2*a,2*b)) for a in range(1,7) for b in range(a+1)]
    assert len(d['positions'])==27 and sorted(found)==sorted(expected)
    assert all(v=={} for k,v in found.items() if k!=((0,0),(2,2))) and found[((0,0),(2,2))]=={'26':42}
    assert list(d['counts'])==['26'] and d['counts']['26']=={'rooms':42,'types':12,'orbit_sizes':{'4':9,'2':3}}
    reps=d['types']['26']
    assert len(reps)==12 and sum(r['orbit_size'] for r in reps)==42
    assert sorted(r['orbit_size'] for r in reps)==[2]*3+[4]*9
    for r in reps:
        loops=[[tuple(p) for p in lp] for lp in r['loops']]
        verify({'loops':loops,'posts':[],'sources':r['sources'],'corners':26,'holes':1,'triangles':len(r['tiles'])})
        assert sorted(map(tuple,r['sources']))==[(0,0),(2,2)]
    return {'least_sides':26,'rooms':42,'types':12}

def three_contract():
    d=read(CODE/'hole_free_census/three_sources_summary.json')
    assert (d['configurations'],d['tile_budget'],d['max_sides'],d['rooms_found'])==(281,40,35,0)
    # The stored records must be exactly the 281 source positions of the proof of Theorem 6.5.
    spec=importlib.util.spec_from_file_location('three_sources',CODE/'hole_free_census/three_sources.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    expected=mod.configurations(8)
    stored=[mod.canonical([tuple(p) for p in r['sources']]) for r in d['per_configuration']]
    assert len(expected)==281 and len(stored)==281 and sorted(stored)==sorted(expected)
    assert all(r['rooms']==0 and r['visited']>=1 for r in d['per_configuration'])
    assert min(d['positive_controls_36_sides'].values())>0
    return {'positions_searched':281,'rooms_with_at_most_35_sides':0,'least_sides':36}

def k27_contract():
    d=read(CODE/'minimum27/rooms27_types.json')
    assert (d['rooms'],d['types'])==(50,15)
    return {'rooms_with_27_sides':50,'types':15}

def nonagon_check():
    p=CODE/'nonagon'
    spec=importlib.util.spec_from_file_location('nonagon_geometry',p/'geometry.py')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    d=read(p/'nonagon.json');v=list(map(tuple,d['vertices']))
    cert=mod.verify(v)
    assert cert['corners']==9 and cert['interior_A']==[]
    assert set(map(tuple,cert['boundary_A']))=={(0,0),(0,6),(6,0)}
    loops=mod.boundary([[tuple(q) for q in t] for t in d['faces']])
    def cyc(V):return min(tuple(V[i:]+V[:i]) for V in [V,V[::-1]] for i in range(len(V)))
    assert len(loops)==1 and cyc(loops[0])==cyc(v)
    out={'passed':True,'corners':9,'interior_A_points':0,'boundary_A_points':cert['boundary_A'],'tile_count':len(d['faces'])}
    (VALIDATION/'nonagon_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    return out

def trapezoid_contract():
    d=read(CODE/'trapezoid_rings/independent_verification.json')
    assert len(d)==3 and all(r['passed'] and r['transport']=='A to B' for r in d)
    assert [r['reflections'] for r in d]==[5,5,19]
    return {'examples':3,'reflections':[5,5,19],'transport':'A to B'}

def main():
    if not __debug__:
        raise SystemExit('Run without -O/-OO or PYTHONOPTIMIZE: the checks use assertions.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full-census',action='store_true',help='Repeat the longer searches before checking them.')
    ap.add_argument('--node',default=os.environ.get('NODE_BINARY'),help='Node.js executable; defaults to node/nodejs on PATH.')
    args=ap.parse_args()
    VALIDATION.mkdir(exist_ok=True);logs=VALIDATION/'logs';logs.mkdir(exist_ok=True)
    node=args.node or shutil.which('node') or shutil.which('nodejs')
    env=os.environ.copy();env.pop('PYTHONOPTIMIZE',None);env['PYTHONDONTWRITEBYTECODE']='1';env['MPLBACKEND']='Agg';env['PYTHONUTF8']='1'
    steps=[]
    def py(name,script,arguments=(),check=None,timeout=600):
        steps.append((name,[sys.executable,'-B',str(CODE/script),*arguments],check,timeout))
    py('one_source_rooms','single_source/verify_single_source.py')
    if args.full_census:
        py('one_source_census_to_20_sides','single_source/one_source_census.py',('20',),timeout=3600)
    py('one_source_census_to_16_sides','single_source/one_source_census.py',('16',str(VALIDATION)),check=one_source_contract(16))
    if args.full_census:
        py('census_search_triangular','hole_free_census/room_search_shared_grid.py',('--mode','tri','--amax','11','--budget','28','--nmax','25'),timeout=3600)
        py('census_search_square','hole_free_census/room_search.py',('--mode','square','--amax','7','--budget','22','--nmax','34'),timeout=3600)
        py('census_search_square_second_program','hole_free_census/enumerate_orthogonal.py',('21','600'),timeout=900)
    py('hole_free_census','hole_free_census/validate_census.py',check=census_contract)
    py('post_and_partition_rooms','rooms_with_holes/enumerate_posts.py',check=post_contract)
    py('pinched_rooms','rooms_with_holes/enumerate_pinched.py',check=pinched_contract)
    if args.full_census:
        for k,n in ((1,18),(3,16),(4,15)):
            py(f'posts_{k}_sides_{n}','rooms_with_holes/post_search.py',(str(k),str(n)),timeout=3600)
        py('one_hole_search','rooms_with_holes/hole_search.py',timeout=3600)
        py('three_sources_search','hole_free_census/three_sources.py',timeout=3600)
    py('two_posts','rooms_with_holes/post_search.py',('2','17'),check=posts_contract)
    steps.append(('one_hole',None,hole_contract,600))
    steps.append(('three_sources',None,three_contract,600))
    py('wolecki_room','rooms_with_holes/wolecki22_match.py')
    py('consistency_checks','consistency_checks.py')
    py('snakes','assemblies/verify_snakes.py',check=snake_contract)
    py('tree_and_closed_snake','assemblies/verify_assemblies.py',('--no-plots',),check=assembly_contract)
    py('room27','minimum27/example27/verify_example.py')
    steps.append(('minimum27_finite_cases',[node or 'NODE_JS_NOT_FOUND',str(CODE/'minimum27/verify_minimum.js')],minimum27_contract,600))
    steps.append(('rooms27_enumeration',[node or 'NODE_JS_NOT_FOUND',str(CODE/'minimum27/enumerate27.js'),'9','27','3'],None,600))
    py('rooms27_types','minimum27/check_27gons.py',check=k27_contract)
    py('symmetry_rooms','symmetry_rooms/verify_symmetry_room.py',('interior_42_room','boundary_32_room'),check=symmetry_contract)
    steps.append(('nonagon',None,nonagon_check,600))
    py('trapezoid_rings','trapezoid_rings/verify_examples.py',check=trapezoid_contract)
    result={'checked_at_utc':datetime.now(timezone.utc).isoformat(timespec='seconds'),'python_version':platform.python_version(),'full_census':args.full_census,'checks':[]}
    begin=time.monotonic()
    for name,cmd,contract,limit in steps:
        print(f'Checking {name} ...',flush=True)
        started=time.monotonic();row={'name':name,'status':'failed'};out=''
        if cmd:row['command']=[Path(x).name if i==0 else str(x).replace(str(ROOT)+os.sep,'').replace(os.sep,'/') for i,x in enumerate(cmd)]
        try:
            if cmd:
                proc=subprocess.run(cmd,cwd=ROOT,env=env,text=True,encoding='utf-8',stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=limit,check=False)
                out=proc.stdout;row['returncode']=proc.returncode
                if proc.returncode:raise RuntimeError(f'Checker exited with status {proc.returncode}.')
            if contract:row['details']=contract()
            row['status']='passed'
        except Exception as exc:
            row['error']=str(exc);out+='\n'+traceback.format_exc()
        row['seconds']=round(time.monotonic()-started,3)
        log=logs/(name+'.log');log.write_text(out,encoding='utf-8');row['log']=log.relative_to(ROOT).as_posix()
        result['checks'].append(row)
        print(f"  {row['status'].upper()} ({row['seconds']:.2f} s)",flush=True)
    result['seconds']=round(time.monotonic()-begin,3)
    result['passed']=sum(r['status']=='passed' for r in result['checks'])
    result['failed']=len(result['checks'])-result['passed']
    result['all_passed']=result['failed']==0
    source_paths=[ROOT/'run_checks.py']+sorted(CODE.rglob('*.py'))+sorted(CODE.rglob('*.js'))
    result['source_sha256']={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths}
    (VALIDATION/'checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    text=['Unilluminable rooms: offline checks',f"Result: {result['passed']} passed, {result['failed']} failed",f"Census searches repeated: {args.full_census}",'']
    for r in result['checks']:
        text.append(f"{r['status'].upper()}: {r['name']} ({r['seconds']:.2f} s)")
        if 'details' in r:text.append(json.dumps(r['details'],ensure_ascii=False,sort_keys=True))
        if 'error' in r:text.append(r['error'])
    text+=['','The programs check finite certificates and carry out the finite searches.','The general lemmas and the reductions to finite cases are proved in the paper.']
    (VALIDATION/'checks.txt').write_text('\n'.join(text)+'\n',encoding='utf-8')
    print(f"Finished: {result['passed']} passed, {result['failed']} failed. See validation/checks.txt.",flush=True)
    return 0 if result['all_passed'] else 1

if __name__=='__main__':raise SystemExit(main())
