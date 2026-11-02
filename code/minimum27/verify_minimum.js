// Exact finite-case checker. Run with Node.js; no dependencies.
// The reduction to these finite cases is proved in the paper (Theorem 7.2).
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
   leaves++;const g=geometry(vals);if(g&&g.corners<=cap)found=g;return;
  }
  const c=constraints[best],d=domain(best,vals);
  for(const row of d.rows){
   const next=vals.slice(),changed=[];
   for(let k=0;k<c.scope.length;k++){
    const i=c.scope[k];if(i>=0&&!next[i]){next[i]=row&(1<<k)?1:-1;changed.push(...incident[i]);}
   }
   dfs(next,changed);if(found||truncated)return;
  }
 }
 dfs(state,Array.from({length:constraints.length},(_,i)=>i));
 return {pair,reflex_C_count:R.size,reflex_C:config,cap,variables:N,constraints:constraints.length,nodes,pruned,leaves,found,truncated,seconds:(Date.now()-start)/1000};
}

const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const patch=makePatch(6),edges=new Map(),graph=new Map();
for(let i=0;i<patch.tiles.length;i++){
 const t=patch.tiles[i],k=t.slice(0,2).map(q=>q.join(",")).join(";");
 if(edges.has(k)){
  const c=patch.tiles[edges.get(k)][2].join(","),d=t[2].join(",");
  if(!graph.has(c))graph.set(c,new Set());if(!graph.has(d))graph.set(d,new Set());
  graph.get(c).add(d);graph.get(d).add(c);
 }else edges.set(k,i);
}
const graphEntries=[...graph].map(([k,s])=>[k,[...s]]);
function infiniteNeighbors(key){
 const [u,v]=key.split(',').map(Number);
 const isC=(x,y)=>{
  const n=y/3,m=(x-n)/2;
  return Number.isInteger(m)&&Number.isInteger(n)&&!(m%2===0&&n%2===0);
 };
 return [[2,0],[-2,0],[1,3],[-1,-3],[-1,3],[1,-3]]
  .map(([a,b])=>[u+a,v+b]).filter(([x,y])=>isC(x,y)).map(p=>p.join(','));
}
function ring(m,n){
 const v=patch.verts.find(v=>v.kind===0&&v.p[0]===4*m+2*n&&v.p[1]===6*n);
 assert(v&&!v.tids.includes(-1));
 return [...new Set(v.tids.map(i=>patch.tiles[i][2].join(",")))];
}
function configs(pair){
 const required=[...new Set([...ring(0,0),...ring(...pair)])],U=new Set(required),near=new Set(required);
 assert.equal(required.length,12);
 for(let i=0;i<2;i++)for(const c of [...near])for(const d of infiniteNeighbors(c))near.add(d);
 // Check that the generated geometry contains the complete infinite-graph
 // neighbourhood used by the global reduction: there is no patch cutoff.
 for(const c of near){
  assert.deepEqual([...(graph.get(c)||[])].sort(),infiniteNeighbors(c).sort());
  const vertex=patch.verts.find(v=>v.kind===2&&v.p.join(',')===c);
  assert(vertex&&vertex.tids.length===4&&!vertex.tids.includes(-1));
 }
 const possible=[...near].filter(c=>!U.has(c)),sets=[];
 function add(extras){
  const S=new Set([...required,...extras]),seen=new Set([required[0]]),queue=[required[0]];
  for(let i=0;i<queue.length;i++)for(const c of graph.get(queue[i])||[])if(S.has(c)&&!seen.has(c)){seen.add(c);queue.push(c);}
  if(seen.size===S.size)sets.push([...required,...extras]);
 }
 add([]);for(let i=0;i<possible.length;i++){add([possible[i]]);for(let j=i+1;j<possible.length;j++)add([possible[i],possible[j]]);}
 return {pair,required,sets};
}
const configurations=[[1,1],[2,0]].map(configs);
assert.equal(configurations[0].sets.filter(s=>s.length===13).length,1);
assert.equal(configurations[0].sets.filter(s=>s.length===14).length,10);
assert.equal(configurations[1].sets.length,2);
const results=[];
for(const cfg of configurations)for(let i=0;i<cfg.sets.length;i++){
 const r=solveReflexSet(patch,graphEntries,cfg.sets[i],cfg.pair,{cap:26,seconds:60});
 assert(!r.truncated);assert.equal(r.found,null);results.push(r);
 console.log(JSON.stringify({pair:cfg.pair,case:i,reflex_C:r.reflex_C_count,nodes:r.nodes,status:"INFEASIBLE"}));
}
const witness=solveReflexSet(patch,graphEntries,configurations[1].sets[0],[2,0],{cap:27,seconds:60});
assert(!witness.truncated&&witness.found&&witness.found.corners===27);
const document={scope:"Simple hole-free unions of standard 30-60-90 tiles; two distinct interior A points; every C in the closed room is a genuine corner.",arithmetic:"All geometric predicates and constraint calculations use exact integers.",cases:results.length,total_nodes:results.reduce((s,r)=>s+r.nodes,0),all_below27_infeasible:true,results,positive_control:witness};
fs.writeFileSync(path.join(__dirname,"minimum_verification.json"),JSON.stringify(document,(key,value)=>key==="seconds"?undefined:value,2));
fs.writeFileSync(path.join(__dirname,"finite_cases.json"),JSON.stringify({patch,graph:graphEntries,configurations},null,2));
console.log(JSON.stringify({cases:results.length,all_below27_infeasible:true,positive_control_corners:witness.found.corners}));
