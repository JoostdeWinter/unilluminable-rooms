"""Builds the trapezoid rings and searches for corner returns (needs NumPy and Shapely).
The output verified_examples.json is checked exactly by verify_examples.py."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import json,math
import numpy as np
from shapely.geometry import Polygon,Point
import shapely
ROOT=Path(__file__).resolve().parent
METRIC=(1,3)
def sub(a,b):return tuple(a[j]-b[j] for j in (0,1))
def add(a,b):return tuple(a[j]+b[j] for j in (0,1))
def mul(s,a):return tuple(s*a[j] for j in (0,1))
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def dot(a,b):return a[0]*b[0]+3*a[1]*b[1]
def reflect(p,a,b):
    e=sub(b,a);h=add(a,mul(dot(sub(p,a),e)/dot(e,e),e))
    return sub(mul(2,h),p)
def edges(V):return list(zip(V,V[1:]+V[:1]))
def area(V):return sum(cross(a,b) for a,b in edges(V))/2
def ccw(V):return V if area(V)>0 else V[::-1]
def reflected(T,i):return tuple(reflect(p,*edges(T)[i]) for p in T)
def encode(x):
    if isinstance(x,F):return str(x)
    if isinstance(x,(list,tuple)):return [encode(v) for v in x]
    if isinstance(x,dict):return {k:encode(v) for k,v in x.items()}
    return x
def winding(p,V):
    w=0
    for a,b in edges(V):
        det=cross(sub(b,a),sub(p,a))
        if not det and min(a[0],b[0])<=p[0]<=max(a[0],b[0]) and min(a[1],b[1])<=p[1]<=max(a[1],b[1]):return None
        if a[1]<=p[1]<b[1] and det>0:w+=1
        if b[1]<=p[1]<a[1] and det<0:w-=1
    return w
def geometry(tiles):
    E={};inc=defaultdict(list)
    for i,T in enumerate(tiles):
        for a,b in edges(ccw(T)):
            k=tuple(sorted((a,b)));inc[k].append(i)
            if k in E:del E[k]
            else:E[k]=(a,b)
    nxt=dict(E.values());assert len(nxt)==len(E)
    loops=[]
    while nxt:
        p=start=next(iter(nxt));V=[]
        while True:
            V.append(p);p=nxt.pop(p)
            if p==start:break
        loops.append([p for i,p in enumerate(V) if cross(sub(p,V[i-1]),sub(V[(i+1)%len(V)],p))])
    loops.sort(key=area,reverse=True)
    assert len(loops)==2 and area(loops[0])>0 and area(loops[1])<0
    polygons=[Polygon([(float(x),float(y)) for x,y in t]) for t in tiles]
    for i,p in enumerate(polygons):
        for q in polygons[:i]:assert p.intersection(q).area<1e-10
    room=Polygon(loops[0],loops[1:]);assert room.is_valid
    assert abs(sum(p.area for p in polygons)-room.area)<1e-10
    assert Polygon(loops[0]).boundary.distance(Polygon(loops[1]).boundary)>0
    return loops,inc
def exact_path(loops,P,word):
    E=[e for V in loops for e in edges(V)];images=[P]
    for i in word:images.append(reflect(images[-1],*E[i]))
    path=[P];end=P
    for k in range(len(word)-1,-1,-1):
        a,b=E[word[k]];e=sub(b,a);d=sub(end,images[k+1]);den=cross(d,e)
        if not den:return None
        v=sub(a,images[k+1]);t=cross(v,e)/den;u=cross(v,d)/den
        if not(0<t<1 and 0<u<1):return None
        end=add(images[k+1],mul(t,d));path.append(end)
    path.append(P);path=path[::-1]
    for a,b in zip(path,path[1:]):
        d=sub(b,a)
        if not dot(d,d):return None
        for c,e in E:
            v=sub(e,c);den=cross(d,v);q=sub(c,a)
            if den:
                t=cross(q,v)/den;u=cross(q,d)/den
                if 0<t<1 and 0<=u<=1:return None
            elif cross(q,d)==0:
                s=dot(sub(c,a),d)/dot(d,d);t=dot(sub(e,a),d)/dot(d,d)
                if max(min(s,t),F(0))<min(max(s,t),F(1)):return None
        mid=mul(F(1,2),add(a,b))
        if winding(mid,loops[0])!=1 or any(winding(mid,H)!=0 for H in loops[1:]):return None
    for j,i in enumerate(word,1):
        e=sub(E[i][1],E[i][0]);v=sub(path[j],path[j-1]);u=sub(path[j+1],path[j])
        r=sub(mul(2*dot(v,e)/dot(e,e),e),v)
        assert cross(r,u)==0 and dot(r,u)>0
    return path
def find_return(loops,P,samples=6000,bounces=55,accept=lambda path:True):
    scale=np.array([1,math.sqrt(3)]);pn=np.array(P,float)*scale
    E=[e for V in loops for e in edges(V)]
    A=np.array([e[0] for e in E],float)*scale
    B=np.array([e[1] for e in E],float)*scale;D=B-A
    room=Polygon(np.array(loops[0],float)*scale,[np.array(V,float)*scale for V in loops[1:]])
    theta=(np.arange(samples)+.38196601125)*2*math.pi/samples
    directions=np.column_stack([np.cos(theta),np.sin(theta)])
    near=pn+1e-5*directions
    keep=shapely.contains_xy(room,near[:,0],near[:,1]);directions=directions[keep];samples=len(directions)
    pos=np.repeat(pn[None,:],samples,axis=0);hist=np.full((samples,bounces),-1,int);tried=set()
    for depth in range(bounces+1):
        av=A[None,:,:]-pos[:,None,:];den=directions[:,None,0]*D[None,:,1]-directions[:,None,1]*D[None,:,0]
        with np.errstate(divide='ignore',invalid='ignore'):
            ts=(av[:,:,0]*D[None,:,1]-av[:,:,1]*D[None,:,0])/den
            us=(av[:,:,0]*directions[:,None,1]-av[:,:,1]*directions[:,None,0])/den
        ts[(ts<1e-8)|(us<-1e-9)|(us>1+1e-9)|(~np.isfinite(ts))]=np.inf
        wall=np.argmin(ts,axis=1);length=ts[np.arange(samples),wall]
        if depth:
            delta=pn-pos;proj=np.sum(delta*directions,axis=1)
            distance=np.abs(delta[:,0]*directions[:,1]-delta[:,1]*directions[:,0])
            # At a corner target, a nearby sampled ray hits an adjacent wall
            # before reaching the perpendicular projection of the target.
            # Proposals may overshoot that wall; exact_path decides legality.
            distance[proj<=1e-8]=np.inf
            for i in np.argsort(distance)[:90]:
                if not np.isfinite(distance[i]):break
                word=tuple(map(int,hist[i,:depth]))
                if word in tried:continue
                tried.add(word);path=exact_path(loops,P,word)
                if path and accept(path):return {'reflections':depth,'wall_indices':word,'path':path,'winding':winding((F(0),F(2)),path[:-1]),'tested_words':len(tried)}
        if depth==bounces:break
        assert np.all(np.isfinite(length))
        pos+=length[:,None]*directions;e=D[wall]
        directions=2*np.sum(directions*e,axis=1)[:,None]/np.sum(e*e,axis=1)[:,None]*e-directions
        hist[:,depth]=wall
    return None
def trace_labels(tiles,inc,path):
    internal=[(e,ids) for e,ids in inc.items() if len(ids)==2]
    timeline=[]
    for a,b in zip(path,path[1:]):
        d=sub(b,a);cuts={F(0),F(1)}
        for (c,e),ids in internal:
            v=sub(e,c);den=cross(d,v)
            if den:
                t=cross(sub(c,a),v)/den;u=cross(sub(c,a),d)/den
                if 0<t<1 and 0<u<1:cuts.add(t)
        ts=sorted(cuts)
        for t,u in zip(ts,ts[1:]):
            mid=add(a,mul((t+u)/2,d))
            found=[i for i,T in enumerate(tiles) if winding(mid,ccw(T))==1]
            assert len(found)==1
            i=found[0]
            if not timeline or timeline[-1]!=i:timeline.append(i)
    current=tiles[timeline[0]]
    # Exchange A/B and C/D if needed so the starting corner is called A.
    assert path[0] in current[:2]
    if current[1]==path[0]:current=(current[1],current[0],current[3],current[2])
    assert current[0]==path[0]
    for i,j in zip(timeline,timeline[1:]):
        common=[e for e,ids in internal if set(ids)=={i,j}];assert len(common)==1
        current=tuple(reflect(p,*common[0]) for p in current)
        assert set(current)==set(tiles[j])
    end='ABCD'[current.index(path[-1])]
    return {'tile_itinerary':timeline,'seam_crossings':len(timeline)-1,'start_label':'A','end_label':end}
def main():
    T=tuple(tuple(map(F,p)) for p in [(-6,0),(6,0),(3,1),(-3,1)])
    left=reflected(T,3);right=reflected(T,1)
    triangles=[T,left,right];P=(F(0),F(6))
    append=reflected(T,0)
    last=reflected(append,2)
    out=[]
    for name,tiles in [('triangle_control',triangles),('pentagon_outer',triangles+[append]),('heptagon_outer',triangles+[append,last])]:
        loops,inc=geometry(tiles)
        accept=(lambda path:min(p[1] for p in path)<-1) if name=='heptagon_outer' else (lambda path:True)
        w=find_return(loops,P,accept=accept)
        assert w is not None,name
        labels=trace_labels(tiles,inc,w['path'])
        assert labels['end_label']=='B' and abs(w['winding'])%2==1
        d={'name':name,'coordinate_map':'Cartesian (x, sqrt(3)*y)','metric':METRIC,'base_ABCD':T,'tiles_ABCD':tiles,'boundary_loops':loops,
           'outer_corners':len(loops[0]),'hole_corners':len(loops[1]),'source':P,'return':w,'label_transport':labels}
        out.append(d);print(json.dumps(encode({'name':name,'outer_corners':len(loops[0]),'hole_corners':len(loops[1]),'return':w,'label_transport':labels})),flush=True)
    (ROOT/'verified_examples.json').write_text(json.dumps(encode(out),indent=2))
if __name__=='__main__':main()
