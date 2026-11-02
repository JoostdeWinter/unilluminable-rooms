"""Independent Python/OR-Tools check of the finite cases.

Builds its own geometry, graph, cases and constraint tables; it does not
use verify_minimum.js or its output.
Run: python3 independent_cp_check.py (requires ortools).
"""
from collections import defaultdict, Counter
from functools import cmp_to_key
from itertools import combinations
from pathlib import Path
import json
import ortools
from ortools.sat.python import cp_model

ROOT = Path(__file__).parent
def ap(m,n): return (4*m+2*n,6*n)
def norm(m,n): return max(abs(m),abs(n),abs(m+n))

tiles=[]
for m in range(-8,9):
    for n in range(-8,9):
        for inds in (((m,n),(m+1,n),(m,n+1)),((m+1,n+1),(m,n+1),(m+1,n))):
            if not all(norm(*p)<=8 for p in inds): continue
            A=[ap(*p) for p in inds]
            B=tuple(sum(p[k] for p in A)//3 for k in (0,1))
            for i in range(3):
                C=tuple((A[i][k]+A[(i+1)%3][k])//2 for k in (0,1))
                for P in (A[i],A[(i+1)%3]): tiles.append((P,B,C))
inc=defaultdict(list);kinds={};port=defaultdict(list)
for i,t in enumerate(tiles):
    for k,p in enumerate(t):
        inc[p].append(i)
        if p in kinds: assert kinds[p]==k
        kinds[p]=k
    port[t[:2]].append(t[2])
graph=defaultdict(set)
for Cs in port.values():
    if len(Cs)==2:
        a,b=Cs; graph[a].add(b); graph[b].add(a)

def ring(p): return {tiles[i][2] for i in inc[p]}
def connected(S):
    seen={next(iter(S))}; todo=list(seen)
    while todo:
        for v in graph[todo.pop()] & S-seen: seen.add(v);todo.append(v)
    return seen==S
def configurations(pair):
    U=ring((0,0))|ring(ap(*pair));assert len(U)==12
    near=set(U)
    for _ in range(2): near |= set().union(*(graph[c] for c in list(near)))
    outside=sorted(near-U)
    return [U|set(extra) for k in range(3) for extra in combinations(outside,k) if connected(U|set(extra))]

def around(p):
    def compare(i,j):
        u=tuple(sum(q[k]-p[k] for q in tiles[i]) for k in (0,1))
        v=tuple(sum(q[k]-p[k] for q in tiles[j]) for k in (0,1))
        h1=int(u[1]<0 or (u[1]==0 and u[0]<0)); h2=int(v[1]<0 or (v[1]==0 and v[0]<0))
        det=u[0]*v[1]-u[1]*v[0]
        return h1-h2 if h1!=h2 else -(det>0)+(det<0)
    ids=sorted(inc[p],key=cmp_to_key(compare))
    assert len(ids)==(12,6,4)[kinds[p]]
    return ids

def solve(pair,R,cap):
    Cs=R|set().union(*(graph[c] for c in R))
    chosen_ids=[i for i,t in enumerate(tiles) if t[2] in Cs]
    model=cp_model.CpModel();x={i:model.new_bool_var(f't{i}') for i in chosen_ids}
    verts=sorted({p for i in chosen_ids for p in tiles[i]})
    costs=[];turns=[]
    for j,p in enumerate(verts):
        ids=around(p);k=kinds[p];degree=len(ids)
        c=model.new_bool_var(f'corner{j}');turn=model.new_int_var(-5,5,f'turn{j}')
        costs.append(c);turns.append(turn);rows=[]
        for mask in range(1<<degree):
            bits=[(mask>>s)&1 for s in range(degree)];cnt=sum(bits)
            if any(bit and i not in x for bit,i in zip(bits,ids)): continue
            transitions=sum(bits[s]!=bits[(s+1)%degree] for s in range(degree))
            if not (cnt in (0,degree) or transitions==2):continue
            if k==2 and (cnt!=3 if p in R else cnt not in (0,1)):continue
            value=6-(1,2,3)[k]*cnt if 0<cnt<degree else 0
            rows.append(bits+[int(value!=0),value])
        model.add_allowed_assignments([x.get(i,0) for i in ids]+[c,turn],rows)
    for p in ((0,0),ap(*pair)):
        for i in inc[p]:model.add(x[i]==1)
    model.add(sum(costs)<=cap);model.add(sum(turns)==12)
    solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=30
    solver.parameters.num_search_workers=1
    status=solver.solve(model)
    return {'pair':pair,'reflex_C':sorted(R),'reflex_C_count':len(R),'cap':cap,
            'status':solver.status_name(status),'branches':solver.num_branches,
            'seconds':solver.wall_time,'selected_tiles':sum(solver.value(v) for v in x.values()) if status in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None}

if __name__=='__main__':
    results=[]
    for pair in ((1,1),(2,0)):
        cases=configurations(pair)
        assert Counter(map(len,cases))==({13:1,14:10} if pair==(1,1) else {14:2})
        for case in cases:
            r=solve(pair,case,26);assert r['status']=='INFEASIBLE',r
            results.append(r);print(json.dumps(r),flush=True)
    positive=solve((2,0),configurations((2,0))[0],27)
    assert positive['status'] in ('OPTIMAL','FEASIBLE')
    out={'independent_geometry_and_cases':True,'ortools_version':ortools.__version__,
         'all_13_cases_infeasible_at26':True,'results':results,'positive_control':positive}
    (ROOT/'independent_cp_result.json').write_text(json.dumps(out,indent=2))
    print(json.dumps({'all_13_cases_infeasible_at26':True,'positive_control':positive['status']}))
