// All rooms with 27 sides in the class of Theorem 7.2 (Node.js, no dependencies).
// A room with N <= 27 sides has at most r <= 15 corners of angle 270 degrees,
// so besides the twelve cells around the two sources at most three further
// cells have three tiles, |PQ| <= 6 sqrt(3), and Q - P = m(4,0) + n(2,6) with
// (m,n) in {(1,1),(2,0),(2,1),(3,0)} after a symmetry of K (proof of Theorem 7.2).
// For each pair and each connected set of at most 15 three-tile cells the
// exhaustive search of verify_minimum.js lists every room with <= 27 corners.
function makePatch(radius) {
 const key=p=>p.join(","),norm=(m,n)=>Math.max(Math.abs(m),Math.abs(n),Math.abs(m+n)),lattice=(m,n)=>[4*m+2*n,6*n];
 let full=[],tiles=[];
 for(let m=-radius-2;m<=radius+1;m++)for(let n=-radius-2;n<=radius+1;n++)for(const ind of [[[m,n],[m+1,n],[m,n+1]],[[m+1,n+1],[m,n+1],[m+1,n]]]){
  const a=ind.map(p=>lattice(...p)),b=[0,1].map(k=>a.reduce((s,p)=>s+p[k],0)/3);
  for(let i=0;i<3;i++){const c=[0,1].map(k=>(a[i][k]+a[(i+1)%3][k])/2);for(const p of [a[i],a[(i+1)%3]]) {const t=[p,b,c];full.push(t);if(ind.every(p=>norm(...p)<=radius))tiles.push(t);}}
 }
 const tkey=t=>t.map(key).join(";"),ids=new Map(tiles.map((t,i)=>[tkey(t),i])),inc=new Map();
 for(const t of full)for(let k=0;k<3;k++){const p=t[k],v=inc.get(key(p))??{p,kind:k,ts:[]};v.ts.push(t);inc.set(key(p),v);}
 let verts=[],vindex=new Map();
 for(const t of tiles)for(const p of t)if(!vindex.has(key(p))){vindex.set(key(p),verts.length);verts.push(inc.get(key(p)));}
 for(const v of verts){
  v.ts.sort((t,s)=>{
   const v1=[0,1].map(k=>t.reduce((z,q)=>z+q[k]-v.p[k],0));
   const v2=[0,1].map(k=>s.reduce((z,q)=>z+q[k]-v.p[k],0));
   const h1=+(v1[1]<0||(v1[1]===0&&v1[0]<0)),h2=+(v2[1]<0||(v2[1]===0&&v2[0]<0));
   return h1-h2||-Math.sign(v1[0]*v2[1]-v1[1]*v2[0]);
  });
  v.tids=v.ts.map(t=>ids.get(tkey(t))??-1);v.domain=v.tids.reduce((m,id,k)=>m|(id>=0?1<<k:0),0);v.allowed=[];
  for(let mask=0;mask<(1<<v.ts.length);mask++){
   if(mask&~v.domain)continue;
   const n=mask.toString(2).replace(/0/g,"").length,d=v.ts.length,tr=Array.from({length:d},(_,k)=>((mask>>k)&1)!==((mask>>((k+1)%d))&1)).filter(Boolean).length;
   if(n===0||(v.kind!==2&&n===d)||(tr===2&&(v.kind!==2||n!==2)))v.allowed.push(mask);
  }
  delete v.ts;
 }
 return {radius,tiles,verts,tverts:tiles.map(t=>t.map(p=>vindex.get(key(p))))};
}
function solveReflexSet(patch,graphEntries,config,pair,opts={}) {
 const start=Date.now(),cap=opts.cap??26,limit=opts.seconds??25,maxNodes=opts.maxNodes??1000000;
 const pop=m=>{let n=0;while(m){m&=m-1;n++}return n;};
 const graph=new Map(graphEntries),R=new Set(config),allowedC=new Set(config);
 for(const c of R)for(const d of graph.get(c)??[])allowedC.add(d);
 const globalIds=patch.tiles.map((t,i)=>[t,i]).filter(([t])=>allowedC.has(t[2].join(","))).map(([,i])=>i);
 const idMap=new Map(globalIds.map((id,i)=>[id,i])),N=globalIds.length;
 const vertexIds=[...new Set(globalIds.flatMap(id=>patch.tverts[id]))];
 const constraints=vertexIds.map(j=>{
  const v=patch.verts[j],scope=v.tids.map(i=>idMap.get(i)??-1),domain=scope.reduce((s,i,k)=>s|(i>=0?1<<k:0),0);
  const rows=v.allowed.filter(m=>!(m&~domain)&&(v.kind!==2||(R.has(v.p.join(","))?pop(m)===3:pop(m)<=1)));
  return {p:v.p,kind:v.kind,reflex:R.has(v.p.join(",")),scope,rows,cache:new Map()};
 });
 const incident=Array.from({length:N},()=>[]);
 constraints.forEach((c,j)=>c.scope.forEach(i=>{if(i>=0)incident[i].push(j);}));
 const state=new Int8Array(N),sources=[[0,0],[4*pair[0]+2*pair[1],6*pair[1]]];
 for(const c of constraints)if(c.kind===0&&sources.some(s=>s[0]===c.p[0]&&s[1]===c.p[1]))for(const i of c.scope){if(i<0)return {error:"patch boundary"};state[i]=1;}
 function domain(j,vals) {
  const c=constraints[j];let yes=0,no=0;
  c.scope.forEach((i,k)=>{if(i<0||vals[i]===-1)no|=1<<k;else if(vals[i]===1)yes|=1<<k;});
  const key=yes+(no<<c.scope.length);let d=c.cache.get(key);if(d)return d;
  const rows=c.rows.filter(m=>(m&yes)===yes&&!(m&no));
  let and=(1<<c.scope.length)-1,or=0,mincost=99,minp=99,minturn=99,maxturn=-99;
  for(const m of rows){
   and&=m;or|=m;
   const k=pop(m),isBoundary=k>0&&k<c.scope.length,turn=isBoundary?6-(c.kind===0?1:c.kind===1?2:3)*k:0,cost=turn!==0?1:0;
   mincost=Math.min(mincost,cost);minp=Math.min(minp,5*cost-turn);minturn=Math.min(minturn,turn);maxturn=Math.max(maxturn,turn);
  }
  d={rows,and,or,mincost,minp,minturn,maxturn};c.cache.set(key,d);return d;
 }
 function propagate(vals,initial) {
  const queue=[...initial],queued=new Uint8Array(constraints.length);for(const j of queue)queued[j]=1;
  for(let at=0;at<queue.length;at++){
   const j=queue[at];queued[j]=0;const d=domain(j,vals),c=constraints[j];if(!d.rows.length)return false;
   for(let k=0;k<c.scope.length;k++){
    const i=c.scope[k];if(i<0||vals[i])continue;
    const bit=1<<k,value=d.and&bit?1:!(d.or&bit)?-1:0;
    if(value){vals[i]=value;for(const h of incident[i])if(!queued[h]){queued[h]=1;queue.push(h);}}
   }
  }
  return true;
 }
 function geometry(vals) {
  const edges=new Map(),chosen=[];
  for(let i=0;i<N;i++)if(vals[i]===1){
   const gid=globalIds[i];chosen.push(gid);let t=patch.tiles[gid];
   if((t[1][0]-t[0][0])*(t[2][1]-t[0][1])-(t[1][1]-t[0][1])*(t[2][0]-t[0][0])<0)t=[...t].reverse();
   for(let k=0;k<3;k++){const a=t[k],b=t[(k+1)%3],key=[a.join(","),b.join(",")].sort().join(";");if(edges.has(key))edges.delete(key);else edges.set(key,[a,b]);}
  }
  const next=new Map([...edges.values()].map(([a,b])=>[a.join(","),b])),loops=[],areas=[];
  if(next.size!==edges.size)return null;
  while(next.size){
   const start=next.keys().next().value;let curr=start,loop=[];
   do{loop.push(curr.split(",").map(Number));const b=next.get(curr);if(!b)return null;next.delete(curr);curr=b.join(",");}while(curr!==start);
   areas.push(loop.reduce((s,a,i)=>s+a[0]*loop[(i+1)%loop.length][1]-a[1]*loop[(i+1)%loop.length][0],0));
   loops.push(loop.filter((b,i)=>{const a=loop[(i+loop.length-1)%loop.length],c=loop[(i+1)%loop.length];return (b[0]-a[0])*(c[1]-b[1])!==(b[1]-a[1])*(c[0]-b[0]);}));
  }
  if(loops.length!==1||areas[0]<=0)return null;
  return {corners:loops[0].length,boundary:loops[0],selected:chosen,area:chosen.length,sources,source_pair:pair,reflex_C:config};
 }
 let nodes=0,pruned=0,leaves=0,found=null,truncated=false;
 function dfs(vals,changed){
  if(++nodes>maxNodes||(nodes%1000===0&&(Date.now()-start)/1000>limit)){truncated=true;return}
  if(!propagate(vals,changed)){pruned++;return;}
  let lower=0,pbound=0,minturn=0,maxturn=0,best=-1,score=Infinity;
  for(let j=0;j<constraints.length;j++){
   const d=domain(j,vals),c=constraints[j];
   lower+=d.mincost;pbound+=d.minp;minturn+=d.minturn;maxturn+=d.maxturn;
   if(c.kind===2&&d.rows.length>1){
    const s=d.rows.length+(c.reflex?0:10);
    if(s<score){score=s;best=j;}
   }
  }
  if(lower>cap||pbound+12>5*cap||minturn>12||maxturn<12){pruned++;return;}
  if(best===-1){
   leaves++;const g=geometry(vals);if(g&&g.corners<=cap){if(opts.all){(found??=[]).push(g);}else found=g;}return;
  }
  const c=constraints[best],d=domain(best,vals);
  for(const row of d.rows){
   const next=vals.slice(),changed=[];
   for(let k=0;k<c.scope.length;k++){
    const i=c.scope[k];if(i>=0&&!next[i]){next[i]=row&(1<<k)?1:-1;changed.push(...incident[i]);}
   }
   dfs(next,changed);if((found&&!opts.all)||truncated)return;
  }
 }
 dfs(state,Array.from({length:constraints.length},(_,i)=>i));
 return {pair,reflex_C_count:R.size,reflex_C:config,cap,variables:N,constraints:constraints.length,nodes,pruned,leaves,found,truncated,seconds:(Date.now()-start)/1000};
}


const fs=require("node:fs"),assert=require("node:assert/strict");
const RADIUS=+(process.argv[2]||9), CAP=+(process.argv[3]||27), EXTRA=+(process.argv[4]||3);
const patch=makePatch(RADIUS),edges=new Map(),graph=new Map();
for(let i=0;i<patch.tiles.length;i++){
 const t=patch.tiles[i],k=t.slice(0,2).map(q=>q.join(",")).join(";");
 if(edges.has(k)){
  const c=patch.tiles[edges.get(k)][2].join(","),d=t[2].join(",");
  if(!graph.has(c))graph.set(c,new Set());if(!graph.has(d))graph.set(d,new Set());
  graph.get(c).add(d);graph.get(d).add(c);
 }else edges.set(k,i);
}
const graphEntries=[...graph].map(([k,s])=>[k,[...s]]);
const vertexByKey=new Map(patch.verts.map(v=>[v.p.join(','),v]));
function infiniteNeighbors(key){
 const [u,v]=key.split(',').map(Number);
 const isC=(x,y)=>{const n=y/3,m=(x-n)/2;return Number.isInteger(m)&&Number.isInteger(n)&&!(m%2===0&&n%2===0);};
 return [[2,0],[-2,0],[1,3],[-1,-3],[-1,3],[1,-3]].map(([a,b])=>[u+a,v+b]).filter(([x,y])=>isC(x,y)).map(p=>p.join(','));
}
function complete(c){const v=vertexByKey.get(c);return v&&v.kind===2&&v.tids.length===4&&!v.tids.includes(-1);}
function ring(m,n){
 const v=patch.verts.find(v=>v.kind===0&&v.p[0]===4*m+2*n&&v.p[1]===6*n);
 assert(v&&!v.tids.includes(-1));
 return [...new Set(v.tids.map(i=>patch.tiles[i][2].join(",")))];
}
function configs(pair){
 const required=[...new Set([...ring(0,0),...ring(...pair)])],U=new Set(required),near=new Set(required);
 assert.equal(required.length,12);
 for(let i=0;i<EXTRA;i++)for(const c of [...near])for(const d of infiniteNeighbors(c))near.add(d);
 for(const c of near){assert.deepEqual([...(graph.get(c)||[])].sort(),infiniteNeighbors(c).sort());assert(complete(c));
   for(const d of infiniteNeighbors(c))assert(complete(d));}
 const possible=[...near].filter(c=>!U.has(c)),sets=[];
 function connected(S){const seen=new Set([required[0]]),queue=[required[0]];
  for(let i=0;i<queue.length;i++)for(const c of graph.get(queue[i])||[])if(S.has(c)&&!seen.has(c)){seen.add(c);queue.push(c);}
  return seen.size===S.size;}
 function rec(start,extras){
  const S=new Set([...required,...extras]);if(connected(S))sets.push([...required,...extras]);
  if(extras.length===EXTRA)return;
  for(let i=start;i<possible.length;i++)rec(i+1,[...extras,possible[i]]);
 }
 rec(0,[]);
 return {pair,required,sets};
}
const pairs=[[1,1],[2,0],[2,1],[3,0]];
const out={radius:RADIUS,cap:CAP,extra:EXTRA,pairs:[]};let total=0;
for(const pair of pairs){
 const cfg=configs(pair);let rooms=[],nodes=0;
 for(const set of cfg.sets){
  const r=solveReflexSet(patch,graphEntries,set,pair,{cap:CAP,seconds:3600,maxNodes:1e9,all:true});
  assert(!r.truncated&&!r.error);nodes+=r.nodes;
  for(const g of r.found||[])rooms.push({corners:g.corners,boundary:g.boundary,tiles:g.selected.length,reflex_C:set.length});
 }
 total+=rooms.length;
 out.pairs.push({pair,configurations:cfg.sets.length,nodes,rooms});
 console.log(JSON.stringify({pair,configurations:cfg.sets.length,nodes,rooms:rooms.length,byCorners:rooms.reduce((m,r)=>(m[r.corners]=(m[r.corners]||0)+1,m),{})}));
}
fs.writeFileSync(require("node:path").join(__dirname,`rooms27_cap${CAP}.json`),JSON.stringify(out));
console.log('total',total);
