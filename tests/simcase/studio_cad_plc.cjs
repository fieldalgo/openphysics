// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The worker's --plc reply, PLC version 2 (CAD document version 6, section 8), for planar models:
// every body a closed set of facets with a seed strictly inside, faces with holes as facets with
// several loops, contact areas as facets shared by both bodies and tagged `~a|b`, and coincident
// vertices and edges of different bodies as one vertex and one edge. Expected areas are closed forms.
// Skipped without OPENPHYSICS_CAD_WORKER; a skip is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};

function plc(doc,args=['--plc']){
 const job=spawnSync(WORKER,args,{input:JSON.stringify(doc),encoding:'utf8',timeout:60000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);const r=JSON.parse(job.stdout);assert.ok(r.ok,`${r.code} ${r.refused}`);
 assert.equal(r.plc.version,2);return r;
}
const doc=(commands,workplanes=[])=>({format:'openphysics-cad',version:5,name:'PLC',unit:'mm',next_id:100,workplanes,commands,conditions:[]});
const k=(id,kind,f)=>({id,kind,...f});
function rect(id,plane,x,y,w,h,p){
 const n=['a','b','c','d'].map(s=>p+s),xy=[[x,y],[x+w,y],[x+w,y+h],[x,y+h]];
 const l=[[p+'1',n[0],n[1]],[p+'2',n[1],n[2]],[p+'3',n[2],n[3]],[p+'4',n[3],n[0]]];
 return {op:'sketch',id,plane,points:n.map((id,i)=>({id,xy:xy[i].map(v=>v+0.1)})),lines:l.map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k(p+'x','coordinate',{point:n[0],axis:'x',value:x}),k(p+'y','coordinate',{point:n[0],axis:'y',value:y}),
   k(p+'h1','horizontal',{line:l[0][0]}),k(p+'v1','vertical',{line:l[1][0]}),k(p+'h2','horizontal',{line:l[2][0]}),k(p+'v2','vertical',{line:l[3][0]}),
   k(p+'w','length',{line:l[0][0],value:w}),k(p+'h','length',{line:l[1][0],value:h})]};
}
const extrude=(id,sketch,body,depth)=>({op:'extrude',id,sketch,body,operation:'new',depth,flip:false});
const at=z=>[{id:'wp9',origin:[0,0,z],x_axis:[1,0,0],normal:[0,0,1]}];
const base=[rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5)];
const P='body3/extrude2/sketch1/',Q='body6/extrude5/sketch4/';

const owners=t=>t.startsWith('~')?t.slice(1).split('|'):[t.replace(/^\?/,'').split('/')[0]];
const sub=(a,b)=>a.map((v,i)=>v-b[i]),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
/** The area enclosed by a planar loop (Newell). */
function loopArea(V,loop){let n=[0,0,0];loop.forEach((v,i)=>{const c=cross(V[v],V[loop[(i+1)%loop.length]]);n=n.map((x,j)=>x+c[j]);});return Math.hypot(...n)/2;}
/** Each body's facets form a closed surface: every loop segment is used by exactly two facets of the body. */
function closed(r){
 for(const {id} of r.bodies){
  const uses=new Map();
  r.plc.facets.forEach((f,i)=>{if(!owners(r.plc.tags[i]).includes(id))return;
   for(const loop of f)loop.forEach((v,j)=>{const w=loop[(j+1)%loop.length],key=v<w?`${v},${w}`:`${w},${v}`;uses.set(key,(uses.get(key)??0)+1);});});
  const bad=[...uses].filter(([,n])=>n!==2);
  assert.deepEqual(bad,[],`${id}: segments not used twice`);
 }
 encloses(r);
}
/** Each facet turns about the outward normal of the body that comes first in its tag (holes the
 * other way), so each body's facets enclose its exact volume: the divergence theorem over the
 * facets' area vectors, a shared contact facet counted against the second body. A curved face's
 * triangles lie within its deviation of the exact surface, so they move the volume by at most the
 * deviation times their area: that bound (doubled) is the tolerance, else 1e-9 relative. */
function encloses(r){
 const V=r.plc.vertices_mm,volume={},slack={};
 const deviation=Object.fromEntries(r.plc.curved.map(c=>[c.tag,c.deviation_mm]));
 r.plc.facets.forEach((f,i)=>{
  const A=[0,0,0];
  for(const loop of f)loop.forEach((v,j)=>{const c=cross(V[v],V[loop[(j+1)%loop.length]]);c.forEach((x,k)=>A[k]+=x/2);});
  const p=V[f[0][0]],flux=(p[0]*A[0]+p[1]*A[1]+p[2]*A[2])/3,tag=r.plc.tags[i];
  owners(tag).forEach((id,k)=>{volume[id]=(volume[id]??0)+(k===0?flux:-flux);slack[id]=(slack[id]??0)+2*(deviation[tag]??0)*Math.hypot(...A);});
 });
 for(const b of r.bodies){
  const err=Math.abs(volume[b.id]-b.measure.volume),bound=slack[b.id]||1e-9*b.measure.volume;
  assert.ok(err<=bound,`${b.id} encloses ${volume[b.id]} mm³, exact ${b.measure.volume} (bound ${bound})`);
 }
}
/** The area of each tag's facets (outer loop minus holes). */
function tagAreas(r){
 const out={};r.plc.facets.forEach((f,i)=>{const t=r.plc.tags[i];out[t]=(out[t]??0)+loopArea(r.plc.vertices_mm,f[0])-f.slice(1).reduce((s,h)=>s+loopArea(r.plc.vertices_mm,h),0);});
 return out;
}
const near=(a,b,what)=>assert.ok(Math.abs(a-b)<=1e-9*Math.max(1,Math.abs(b)),`${what}: ${a} vs ${b}`);

test('one plate: six facets, one region seeded inside it',opts,()=>{
 const r=plc(doc(base));
 assert.equal(r.plc.facets.length,6);assert.equal(r.plc.vertices_mm.length,8);closed(r);
 assert.deepEqual(r.plc.locked,[]);assert.deepEqual(r.plc.curved,[]);
 assert.deepEqual(r.plc.regions.map(x=>x.body),['body3']);
 const s=r.plc.regions[0].seed_mm;assert.ok(s[0]>0&&s[0]<20&&s[1]>0&&s[1]<10&&s[2]>0&&s[2]<5,`seed ${s}`);
 const a=tagAreas(r);near(a[P+'end'],200,'end');near(a[P+'side/a1'],100,'side');
});

test('two bodies touching on part of a face: one shared contact facet and the exposed parts',opts,()=>{
 const r=plc(doc([...base,rect('sketch4','wp9',10,5,20,10,'b'),extrude('extrude5','sketch4','body6',5)],at(5)));
 closed(r);const a=tagAreas(r);
 assert.equal(r.plc.tags.filter(t=>t==='~body3|body6').length,1,'the contact facet is written once');
 near(a['~body3|body6'],50,'contact');near(a[P+'end'],150,'exposed end');near(a[Q+'start'],150,'exposed start');
 assert.deepEqual(r.plc.regions.map(x=>x.body),['body3','body6']);
 const [s3,s6]=r.plc.regions.map(x=>x.seed_mm);assert.ok(s3[2]>0&&s3[2]<5&&s6[2]>5&&s6[2]<10,`seeds ${s3} ${s6}`);
});

test('a small body standing inside a face: the face keeps a hole where the contact facet fills it',opts,()=>{
 const r=plc(doc([...base,rect('sketch4','wp9',5,2,5,5,'b'),extrude('extrude5','sketch4','body6',5)],at(5)));
 closed(r);const a=tagAreas(r);
 const end=r.plc.facets.filter((f,i)=>r.plc.tags[i]===P+'end');
 assert.deepEqual(end.map(f=>f.length),[2],'the exposed end is one facet with an outer loop and a hole');
 near(a[P+'end'],175,'exposed end');near(a['~body3|body6'],25,'contact');
});

test('bodies meeting along an edge share its vertices but no facet',opts,()=>{
 const r=plc(doc([...base,rect('sketch4','wp9',20,10,5,5,'b'),extrude('extrude5','sketch4','body6',5)],at(5)));
 closed(r);
 assert.equal(r.plc.tags.some(t=>t.startsWith('~')),false);
 // 8 + 8 corners less the one shared corner point (20, 10, 5)
 assert.equal(r.plc.vertices_mm.length,15);
});

test('a plate with a square hole: the caps are facets with two loops, the outer loop first',opts,()=>{
 const plate=rect('sketch1','XY',0,0,20,10,'a'),hole=rect('x','XY',5,3,4,4,'h');
 for(const key of ['points','lines','constraints'])plate[key].push(...hole[key]);
 const r=plc(doc([plate,extrude('extrude2','sketch1','body3',5)]));
 closed(r);const a=tagAreas(r);
 for(const cap of [P+'start',P+'end']){
  const f=r.plc.facets[r.plc.tags.indexOf(cap)];assert.equal(f.length,2,cap);
  assert.ok(loopArea(r.plc.vertices_mm,f[0])>loopArea(r.plc.vertices_mm,f[1]),`${cap}: outer loop first`);
  near(a[cap],184,cap);
 }
});

test('a blind pocket cut into a plate: the faces the cut makes face out of the material',opts,()=>{
 // A 6 x 4 pocket 2 deep from the top (z = 5): its floor faces +z and its walls into the pocket.
 const r=plc(doc([...base,rect('sketch4','wp9',7,3,6,4,'b'),{...extrude('extrude5','sketch4','body3',2),operation:'cut',flip:true}],at(5)));
 closed(r);near(r.bodies[0].measure.volume,1000-48,'volume');
 const a=tagAreas(r);near(a[P+'end'],176,'top with the pocket outline');
 const V=r.plc.vertices_mm,floor=r.plc.facets.find(f=>f.length===1&&f[0].every(v=>Math.abs(V[v][2]-3)<1e-12));
 assert.ok(floor,'the pocket floor at z = 3');
 const n=cross(sub(V[floor[0][1]],V[floor[0][0]]),sub(V[floor[0][2]],V[floor[0][1]]));
 assert.ok(n[2]>0,`the floor faces up out of the material: ${n}`);
});

test('the --plc request takes h_mm and a curve tolerance no larger than it',opts,()=>{
 const run=args=>JSON.parse(spawnSync(WORKER,args,{input:JSON.stringify(doc(base)),encoding:'utf8',timeout:60000}).stdout);
 assert.equal(run(['--plc','--h-mm=2','--curve-tolerance-mm=0.05']).plc.version,2);
 for(const args of [['--plc','--h-mm=2','--curve-tolerance-mm=3'],['--plc','--h-mm=0'],['--plc','--h-mm=x'],['--plc','--size=1'],['--mesh']]){
  const r=run(args);assert.equal(r.ok,false,args.join(' '));assert.equal(r.code,'CAD_WORKER',args.join(' '));
 }
});

// ---- Curved edges and faces (contract section 8): sampled on the exact geometry, locked ----

const CORPUS=require('./cad_parametric_cases.json');
function circle(id,plane,x,y,r,p){
 return {op:'sketch',id,plane,points:[{id:p+'c',xy:[x+0.1,y]}],lines:[],arcs:[],circles:[{id:p+'rim',center:p+'c',r:r+0.2}],
  constraints:[k(p+'x','coordinate',{point:p+'c',axis:'x',value:x}),k(p+'y','coordinate',{point:p+'c',axis:'y',value:y}),k(p+'r','radius',{curve:p+'rim',value:r})]};
}
const revolve=(id,sketch,body)=>({op:'revolve',id,sketch,body,operation:'new',axis:'y',angle:360,flip:false});
const dist=(a,b)=>Math.hypot(...sub(a,b));
/** The locked triangles: every locked facet is one loop of three vertices. */
function lockedTriangles(r){
 return r.plc.locked.map(i=>{const f=r.plc.facets[i];assert.equal(f.length,1);assert.equal(f[0].length,3);return {tag:r.plc.tags[i],v:f[0]};});
}
/** No side of a locked triangle is longer than h (the size everywhere without mesh_size). */
function within(r,h){
 const V=r.plc.vertices_mm;
 for(const {tag,v} of lockedTriangles(r))for(let k=0;k<3;k++){
  const d=dist(V[v[k]],V[v[(k+1)%3]]);assert.ok(d<=h*(1+1e-9),`${tag}: side ${d} > h ${h}`);
 }
}

/** No two locked triangles of one tag that share a side form a convex quad in one plane (six
 * times the tetrahedron of its four points below 1e-9 of its longest side cubed, the diagonals
 * crossing strictly): a mesher that must keep the locked diagonal leaves a flat tetrahedron there.
 * One exception, on contact areas (tags `~a|b`) only: the worker keeps a flat quad there whose fan
 * about its centre would hold a triangle of shape quality (4 sqrt 3 area / sum of squared sides)
 * below 0.5, because the mesher could not recover such thin fans on a surface with tetrahedra on
 * both sides (open work). Its centre is taken unprojected here, so the exception is granted below
 * 0.55, a margin for the projection. */
function noFlatQuads(r){
 const V=r.plc.vertices_mm,bySide=new Map(),dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],L=a=>Math.hypot(...a);
 lockedTriangles(r).forEach(({tag,v})=>{for(let k=0;k<3;k++){const a=v[k],c=v[(k+1)%3],key=`${tag}:${Math.min(a,c)},${Math.max(a,c)}`;
  if(!bySide.has(key))bySide.set(key,[]);bySide.get(key).push(v.find(x=>x!==a&&x!==c));}});
 const crosses=(p,q,x,y)=>{const u=cross(sub(q,p),sub(x,p)),w=cross(sub(q,p),sub(y,p));
  return L(u)>1e-6*L(sub(q,p))*L(sub(x,p))&&L(w)>1e-6*L(sub(q,p))*L(sub(y,p))&&dot(u,w)<0;};
 let flat=0;
 for(const [key,opp] of bySide){
  if(opp.length!==2)continue;
  const [a,c]=key.split(':').pop().split(',').map(Number),[pa,pc,pb,pd]=[V[a],V[c],V[opp[0]],V[opp[1]]];
  const six=Math.abs(dot(sub(pb,pa),cross(sub(pc,pa),sub(pd,pa))));
  const longest=Math.max(...[[pb,pa],[pc,pa],[pd,pa],[pc,pb],[pd,pb],[pd,pc]].map(([x,y])=>L(sub(x,y))));
  if(!(six<=1e-9*longest**3&&crosses(pa,pc,pb,pd)&&crosses(pb,pd,pa,pc)))continue;
  if(key.startsWith('~')){
   const e=[0,1,2].map(i=>(pa[i]+pb[i]+pc[i]+pd[i])/4);
   const q=(x,y,z)=>2*Math.sqrt(3)*L(cross(sub(y,x),sub(z,x)))/(dot(sub(y,x),sub(y,x))+dot(sub(z,y),sub(z,y))+dot(sub(x,z),sub(x,z)));
   if(Math.min(q(pa,pb,e),q(pb,pc,e),q(pc,pd,e),q(pd,pa,e))<0.55)continue;
  }
  flat++;
 }
 assert.equal(flat,0,'flat convex quads of locked triangles');
}

test('a cylinder: its side is locked triangles on the exact surface, no side longer than h',opts,()=>{
 const r=plc(doc([circle('sketch1','XY',0,0,5,'c'),extrude('extrude2','sketch1','body3',10)]),['--plc','--h-mm=1']);
 closed(r);within(r,1);noFlatQuads(r);
 const V=r.plc.vertices_mm,side=P+'side/crim',tris=lockedTriangles(r);
 assert.deepEqual([...new Set(tris.map(t=>t.tag))],[side]);
 assert.deepEqual(r.plc.tags.filter((t,i)=>!r.plc.locked.includes(i)).sort(),[P+'end',P+'start'],'the caps are facets, not locked');
 // every vertex of the side lies on the cylinder; the reported deviation is the largest distance of
 // a side's midpoint or a centroid from it, which on a cylinder is the exact chord sagitta
 const off=p=>5-Math.hypot(p[0],p[1]);let largest=0;
 for(const {v} of tris){
  for(const i of v)assert.ok(Math.abs(off(V[i]))<=1e-9,`vertex ${V[i]} off the cylinder`);
  const [a,b,c]=v.map(i=>V[i]);
  for(const m of [[a,b],[b,c],[c,a]].map(([x,y])=>x.map((q,j)=>(q+y[j])/2)))largest=Math.max(largest,off(m));
  largest=Math.max(largest,off(a.map((q,j)=>(q+b[j]+c[j])/3)));
 }
 assert.equal(r.plc.curved.length,1);assert.equal(r.plc.curved[0].tag,side);
 near(r.plc.curved[0].deviation_mm,largest,'deviation');
 // the caps' loops are the side's samples on each rim: one sampled edge for both faces
 for(const [cap,z] of [[P+'start',0],[P+'end',10]]){
  const loop=r.plc.facets[r.plc.tags.indexOf(cap)][0],rim=new Set(tris.flatMap(t=>t.v).filter(i=>Math.abs(V[i][2]-z)<1e-9));
  assert.deepEqual([...loop].sort((x,y)=>x-y),[...rim].sort((x,y)=>x-y),cap);
 }
});

test('a curve tolerance caps the deviation; without one it follows from the size',opts,()=>{
 const d=doc([circle('sketch1','XY',0,0,5,'c'),extrude('extrude2','sketch1','body3',10)]);
 const coarse=plc(d,['--plc','--h-mm=5']),fine=plc(d,['--plc','--h-mm=5','--curve-tolerance-mm=0.01']);
 closed(coarse);closed(fine);within(coarse,5);within(fine,5);noFlatQuads(coarse);noFlatQuads(fine);
 const dev=r=>r.plc.curved[0].deviation_mm;
 assert.ok(dev(fine)<=0.01&&dev(fine)>0,`deviation ${dev(fine)} with tolerance 0.01`);
 // a chord of at most 5 on radius 5 deviates at most 5 - sqrt(25 - 2.5^2)
 assert.ok(dev(coarse)>0.01&&dev(coarse)<=5-Math.sqrt(25-6.25)+1e-12,`deviation ${dev(coarse)} with h 5`);
});

test('a shaft through part of a hole: the cylindrical contact is locked and shared by both bodies',opts,()=>{
 const plate=rect('sketch1','XY',-10,-10,20,20,'a'),hole=circle('x','XY',0,0,5,'h');
 for(const key of ['points','circles','constraints'])plate[key].push(...hole[key]);
 const r=plc(doc([plate,extrude('extrude2','sketch1','body3',5),circle('sketch4','wp9',0,0,5,'s'),extrude('extrude5','sketch4','body6',5)],at(2)),['--plc','--h-mm=1']);
 closed(r);within(r,1);noFlatQuads(r);
 const V=r.plc.vertices_mm,contact=lockedTriangles(r).filter(t=>t.tag==='~body3|body6');
 assert.ok(contact.length>0,'contact triangles');
 assert.equal(r.plc.tags.filter(t=>t==='~body3|body6').length,contact.length,'the contact area is only locked triangles');
 // inscribed in the cylinder: its area is 30 pi less a relative 1 - sin(x)/x for chords of angle 2x <= 0.2
 const area=contact.reduce((s,{v})=>s+Math.hypot(...cross(sub(V[v[1]],V[v[0]]),sub(V[v[2]],V[v[0]])))/2,0);
 assert.ok(area<=30*Math.PI&&area>=30*Math.PI*(1-0.1**2/6),`contact area ${area} vs 30 pi`);
 assert.ok(r.plc.curved.some(c=>c.tag==='~body3|body6'),'the contact area has a deviation');
});

test('a cylinder standing on a plate: the plate keeps the rim samples as its contact outline',opts,()=>{
 const r=plc(doc([rect('sketch1','XY',0,0,20,20,'a'),extrude('extrude2','sketch1','body3',5),circle('sketch4','wp9',10,10,3,'s'),extrude('extrude5','sketch4','body6',5)],at(5)),['--plc','--h-mm=1']);
 closed(r);within(r,1);
 const V=r.plc.vertices_mm,i=r.plc.tags.indexOf('~body3|body6');
 assert.ok(i>=0&&!r.plc.locked.includes(i),'the planar contact area is one facet, not locked');
 const rim=new Set(lockedTriangles(r).flatMap(t=>t.v).filter(v=>Math.abs(V[v][2]-5)<1e-9));
 assert.deepEqual([...r.plc.facets[i][0]].sort((x,y)=>x-y),[...rim].sort((x,y)=>x-y));
 const end=r.plc.facets[r.plc.tags.indexOf(P+'end')];
 assert.equal(end.length,2,'the plate top keeps the contact outline as a hole');
 assert.deepEqual([...end[1]].sort((x,y)=>x-y),[...rim].sort((x,y)=>x-y));
});

test('every curved model of the stage 3 corpus samples into closed bodies without flat quads',opts,()=>{
 for(const name of ['cylinder','plate_hole','torus','slot','boss_join','sector_on_cap']){
  for(const args of [['--plc','--h-mm=2'],['--plc','--h-mm=2','--curve-tolerance-mm=0.01']]){
  const r=plc(CORPUS.fixtures[name],args);
  closed(r);within(r,2);noFlatQuads(r);
  assert.ok(r.plc.curved.length>0&&r.plc.curved.every(c=>c.deviation_mm>0),name);
  }
 }
});

test('a cone in its seat and a ball in its cup: contacts on a cone and a sphere, locked and shared',opts,()=>{
 const male={op:'sketch',id:'sketch1',plane:'XY',points:[['a',[0.1,0]],['b',[5.2,0]],['c',[3.1,6.1]],['d',[0,5.9]]].map(([id,xy])=>({id,xy})),
  lines:[['m1','a','b'],['m2','b','c'],['m3','c','d'],['m4','d','a']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k('o','origin',{point:'a'}),k('mh','horizontal',{line:'m1'}),k('ml','length',{line:'m1',value:5}),k('mv','vertical',{line:'m4'}),
   k('mz','length',{line:'m4',value:6}),k('mt','horizontal',{line:'m3'}),k('mx','coordinate',{point:'c',axis:'x',value:3})]};
 const female={op:'sketch',id:'sketch4',plane:'XY',points:[['e',[5.1,0]],['f',[10.2,0]],['g',[9.9,6.1]],['h',[3.2,5.8]]].map(([id,xy])=>({id,xy})),
  lines:[['f1','e','f'],['f2','f','g'],['f3','g','h'],['f4','h','e']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k('ex','coordinate',{point:'e',axis:'x',value:5}),k('ey','coordinate',{point:'e',axis:'y',value:0}),k('fh','horizontal',{line:'f1'}),
   k('fl','length',{line:'f1',value:5}),k('fv','vertical',{line:'f2'}),k('fz','length',{line:'f2',value:6}),k('ft','horizontal',{line:'f3'}),
   k('hx','coordinate',{point:'h',axis:'x',value:3})]};
 const cone=plc(doc([male,revolve('revolve2','sketch1','body3'),female,revolve('revolve5','sketch4','body6')]),['--plc','--h-mm=1']);
 const ball={op:'sketch',id:'sketch1',plane:'XY',points:[['o',[0,0.1]],['p',[5.1,0]],['q',[0.1,5.2]]].map(([id,xy])=>({id,xy})),
  lines:[['b1','o','p'],['b2','q','o']].map(([id,start,end])=>({id,start,end})),arcs:[{id:'ba',center:'o',start:'p',end:'q'}],circles:[],
  constraints:[k('bo','origin',{point:'o'}),k('bh','horizontal',{line:'b1'}),k('bl','length',{line:'b1',value:5}),k('bv','vertical',{line:'b2'})]};
 const cup={op:'sketch',id:'sketch4',plane:'XY',points:[['co',[0.1,0]],['cp',[5.1,0.1]],['cr',[8.2,0]],['cs',[7.9,8.1]],['ct',[0.1,7.8]],['cq',[0,4.9]]].map(([id,xy])=>({id,xy})),
  lines:[['c1','cp','cr'],['c2','cr','cs'],['c3','cs','ct'],['c4','ct','cq']].map(([id,start,end])=>({id,start,end})),
  arcs:[{id:'ca',center:'co',start:'cp',end:'cq'}],circles:[],
  constraints:[k('coo','origin',{point:'co'}),k('cpx','coordinate',{point:'cp',axis:'x',value:5}),k('cpy','coordinate',{point:'cp',axis:'y',value:0}),
   k('ch','horizontal',{line:'c1'}),k('cl','length',{line:'c1',value:3}),k('cv','vertical',{line:'c2'}),k('cz','length',{line:'c2',value:8}),
   k('ct3','horizontal',{line:'c3'}),k('ctx','coordinate',{point:'ct',axis:'x',value:0}),k('cv4','vertical',{line:'c4'})]};
 const sphere=plc(doc([ball,revolve('revolve2','sketch1','body3'),cup,revolve('revolve5','sketch4','body6')]),['--plc','--h-mm=1']);
 for(const [r,surface] of [[cone,'cone'],[sphere,'sphere']]){
  closed(r);within(r,1);noFlatQuads(r);
  const contact=lockedTriangles(r).filter(t=>t.tag==='~body3|body6');
  assert.ok(contact.length>0,`${surface}: contact triangles`);
  assert.ok(r.plc.curved.some(c=>c.tag==='~body3|body6'&&c.deviation_mm>0),`${surface}: contact deviation`);
 }
 // every vertex of the ball's contact lies on the sphere of radius 5 about the origin
 const V=sphere.plc.vertices_mm;
 for(const {v} of lockedTriangles(sphere).filter(t=>t.tag==='~body3|body6'))for(const i of v)
  assert.ok(Math.abs(Math.hypot(...V[i])-5)<=1e-9,`vertex ${V[i]} off the sphere`);
});

test('a ball: no side inside the sphere faces opposite angles over 180 degrees; its deviation recomputed',opts,()=>{
 // a half disc of radius 5 revolved about y: one sphere face whose seam (the arc, z = 0 and x > 0)
 // is a sampled edge; every other side of its triangles lies inside the face
 const half={op:'sketch',id:'sketch1',plane:'XY',points:[['o',[0,0.1]],['q',[0.1,5.2]],['s',[0.1,-5.2]]].map(([id,xy])=>({id,xy})),
  lines:[{id:'b2',start:'q',end:'s'}],arcs:[{id:'ba',center:'o',start:'s',end:'q'}],circles:[],
  constraints:[k('bo','origin',{point:'o'}),k('bv','vertical',{line:'b2'}),k('qx','coordinate',{point:'q',axis:'x',value:0}),
   k('qy','coordinate',{point:'q',axis:'y',value:5})]};
 const d=doc([half,revolve('revolve2','sketch1','body3')]);
 const angle=(o,a,b)=>{const u=sub(a,o),w=sub(b,o),L=x=>Math.hypot(...x);
  return Math.acos(Math.max(-1,Math.min(1,(u[0]*w[0]+u[1]*w[1]+u[2]*w[2])/(L(u)*L(w)))));};
 for(const [h,tol] of [[2,null],[1,null],[2,0.01]]){
  const r=plc(d,['--plc',`--h-mm=${h}`,...(tol?[`--curve-tolerance-mm=${tol}`]:[])]);
  closed(r);within(r,h);noFlatQuads(r);
  const V=r.plc.vertices_mm,tris=lockedTriangles(r),off=p=>5-Math.hypot(...p),seam=i=>Math.abs(V[i][2])<=1e-9&&V[i][0]>0;
  const sides=new Map();
  for(const {v} of tris){
   for(const i of v)assert.ok(Math.abs(off(V[i]))<=1e-9,`vertex ${V[i]} off the sphere`);
   for(let j=0;j<3;j++){const a=v[j],b=v[(j+1)%3],key=`${Math.min(a,b)},${Math.max(a,b)}`;
    if(!sides.has(key))sides.set(key,[]);sides.get(key).push(v.find(x=>x!==a&&x!==b));}
  }
  // Lawson: a side inside the face whose opposite angles add up to more than 180 degrees is not
  // Delaunay, and the mesher, which keeps it locked, could only recover it with a point on it
  let inside=0;
  for(const [key,opp] of sides){
   const [a,b]=key.split(',').map(Number);
   assert.equal(opp.length,2,`side ${key} of one triangle`);
   if(seam(a)&&seam(b))continue;
   inside++;
   const sum=angle(V[opp[0]],V[a],V[b])+angle(V[opp[1]],V[a],V[b]);
   assert.ok(sum<=Math.PI*(1+1e-9),`h ${h}: side ${V[a]} - ${V[b]} faces ${sum/Math.PI} pi`);
  }
  assert.ok(inside>tris.length,'most sides lie inside the face');
  // the reported deviation is the largest distance from the sphere of a side midpoint or a centroid
  // (on a sphere the chord sagitta is at the midpoint), recomputed here from the vertices
  let largest=0;
  for(const {v} of tris){
   const [a,b,c]=v.map(i=>V[i]);
   for(const [x,y] of [[a,b],[b,c],[c,a]])largest=Math.max(largest,off(x.map((q,j)=>(q+y[j])/2)));
   largest=Math.max(largest,off(a.map((q,j)=>(q+b[j]+c[j])/3)));
  }
  assert.equal(r.plc.curved.length,1);
  near(r.plc.curved[0].deviation_mm,largest,'deviation');
  assert.ok(largest>0,'positive deviation');
  if(tol)assert.ok(largest<=tol,`deviation ${largest} over the tolerance ${tol}`);
 }
});

test('a cavity: one hole point in each, outside every body; none without a cavity',opts,()=>{
 // a cube cavity inside one box and a hollow sphere (stage 4 corpus); cavities of two bodies: a
 // pocket closed by a lid and two hemispherical shells; a box floating in the cube cavity. Each hole
 // lies strictly inside the cavity's exact bounds, and every body's facets wind 0 about it (it lies
 // in no body); a plate, a plate with an open pocket and the torus have none
 const ANALYSIS=require('./cad_analysis_cases.json').fixtures;
 const winding=(r,id,q)=>{const V=r.plc.vertices_mm;let w=0;
  r.plc.facets.forEach((f,i)=>{const k=owners(r.plc.tags[i]).indexOf(id);if(k<0)return;
   for(const loop of f){const a=sub(V[loop[0]],q);for(let j=1;j+1<loop.length;j++){const b=sub(V[loop[j]],q),c=sub(V[loop[j+1]],q);
    const la=Math.hypot(...a),lb=Math.hypot(...b),lc=Math.hypot(...c),dt=(x,y)=>x[0]*y[0]+x[1]*y[1]+x[2]*y[2];
    w+=(k===0?2:-2)*Math.atan2(dt(a,cross(b,c)),la*lb*lc+dt(a,b)*lc+dt(a,c)*lb+dt(b,c)*la);}}});
  return w/(4*Math.PI);};
 const pocket=[...base,rect('sketch4','wp9',7,3,6,4,'b'),{...extrude('extrude5','sketch4','body3',2),operation:'cut',flip:true}];
 const lid=[...pocket,rect('sketch6','wp9',0,0,20,10,'c'),extrude('extrude7','sketch6','body8',3)];
 // two hemispherical shells (radii 5 and 10) meeting on y = 0: the inner sphere is their cavity
 const half=(id,body,rev,sign,p)=>{const P=[['o',[0.2,-0.1]],['in-r',[5.1,0.2]],['out-r',[9.8,-0.2]],['out-y',[0.3,10.2*sign]],['in-y',[-0.2,4.9*sign]]];
  const arc=(a,b)=>sign>0?{start:p+a,end:p+b}:{start:p+b,end:p+a};
  return [{op:'sketch',id,plane:'XY',points:P.map(([id,xy])=>({id:p+id,xy})),
   lines:[{id:p+'base',start:p+'in-r',end:p+'out-r'},{id:p+'axis',start:p+'in-y',end:p+'out-y'}],
   arcs:[{id:p+'outer',center:p+'o',...arc('out-r','out-y')},{id:p+'inner',center:p+'o',...arc('in-r','in-y')}],circles:[],
   constraints:[k(p+'origin','origin',{point:p+'o'}),k(p+'r-outer','radius',{curve:p+'outer',value:10}),k(p+'r-inner','radius',{curve:p+'inner',value:5}),
    k(p+'flat','horizontal',{line:p+'base'}),k(p+'upright','vertical',{line:p+'axis'}),k(p+'in-y-x','coordinate',{point:p+'in-y',axis:'x',value:0}),
    k(p+'in-r-y','coordinate',{point:p+'in-r',axis:'y',value:0})]},
   {op:'revolve',id:rev,sketch:id,body,operation:'new',axis:'y',angle:360,flip:false}];};
 // a small box floating in the cube cavity: the space between them is the cavity, the box no hole
 const box=structuredClone(ANALYSIS.cavity_box);
 box.workplanes.push({id:'wp20',origin:[0,0,8],x_axis:[1,0,0],normal:[0,0,1]});
 box.commands.push(rect('sketch21','wp20',8,8,4,4,'f'),extrude('extrude22','sketch21','body23',4));
 const inCube=q=>q.every(x=>x>5&&x<15);
 const cases=[['cube cavity',ANALYSIS.cavity_box,inCube],
  ['hollow sphere',ANALYSIS.shell,q=>Math.hypot(...q)<5],
  ['pocket under a lid',doc(lid,at(5)),q=>q[0]>7&&q[0]<13&&q[1]>3&&q[1]<7&&q[2]>3&&q[2]<5],
  ['two hemispherical shells',doc([...half('sketch1','body3','revolve2',1,'u'),...half('sketch4','body6','revolve5',-1,'l')]),q=>Math.hypot(...q)<5],
  ['a box floating in the cube cavity',box,q=>inCube(q)&&!q.every(x=>x>8&&x<12)]];
 for(const [name,d,inside] of cases)for(const h of [2,1]){
  const r=plc(d,['--plc',`--h-mm=${h}`]);
  closed(r);
  assert.equal(r.plc.holes.length,1,`${name}: one hole`);
  const q=r.plc.holes[0].seed_mm;
  assert.ok(inside(q),`${name}: hole ${q} outside the cavity`);
  for(const {id} of r.bodies)assert.ok(Math.abs(winding(r,id,q))<1e-6,`${name}: ${id} winds ${winding(r,id,q)} about the hole`);
  for(const {body,seed_mm} of r.plc.regions)assert.ok(Math.abs(winding(r,body,seed_mm)-1)<1e-6,`${name}: ${body}'s seed`);
 }
 for(const d of [doc(base),doc(pocket,at(5)),CORPUS.fixtures.torus])assert.deepEqual(plc(d,['--plc','--h-mm=2']).plc.holes,[]);
});

// ---- Exactly coplanar planar facets (contract section 8): the mesher checks it exactly ----

/** A double as an exact integer multiple of 2^-1100 (BigInt), from its bits. */
function exact(x){
 const view=new DataView(new ArrayBuffer(8));view.setFloat64(0,x);
 const bits=view.getBigUint64(0),sign=bits>>63n?-1n:1n,e=Number((bits>>52n)&0x7ffn),f=bits&((1n<<52n)-1n);
 const [m,p]=e===0?[f,-1074]:[f|(1n<<52n),e-1075];
 return sign*(m<<BigInt(p+1100));
}
/** The exact sign of orient3d(a, b, c, d) on the doubles. */
function orient3d(a,b,c,d){
 const [A,B,C,D]=[a,b,c,d].map(p=>p.map(exact));
 const u=A.map((x,i)=>x-D[i]),v=B.map((x,i)=>x-D[i]),w=C.map((x,i)=>x-D[i]);
 const det=u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]);
 return det>0n?1:det<0n?-1:0;
}
/** Whether every point of a facet lies exactly in one plane. */
function coplanar(V,f){
 const o=f[0],[a,b]=[V[o[0]],V[o[1]]];
 const c=o.map(i=>V[i]).find(p=>[[0,1],[1,2],[2,0]].some(([i,j])=>{const s=exact,d=(q,r)=>(s(q[i])-s(r[i]))*(s(b[j])-s(a[j]))-(s(q[j])-s(r[j]))*(s(b[i])-s(a[i]));return d(p,a)!==0n;}));
 return !!c&&f.flat().every(i=>orient3d(a,b,c,V[i])===0);
}
const tilted=(normal,x_axis,shape)=>doc([shape,extrude('extrude2','sketch1','body3',5)],[{id:'wp9',origin:[1,2,3],x_axis,normal}]);

test('planar facets are exactly coplanar; a planar face that is not is sampled into triangles in its plane',opts,()=>{
 const s=Math.sqrt(0.5),box=rect('sketch1','wp9',0,0,20,10,'a');
 // a cylinder's caps on axis planes take the plane's exact coordinate
 const cyl=plc(doc([circle('sketch1','XY',0,0,5,'c'),extrude('extrude2','sketch1','body3',10)]),['--plc','--h-mm=1']);
 cyl.plc.facets.forEach((f,i)=>{if(!cyl.plc.locked.includes(i))assert.ok(coplanar(cyl.plc.vertices_mm,f),cyl.plc.tags[i]);});
 // boxes at 45 and 30 degrees whose corners happen to lie exactly in their planes are accepted,
 // and every facet is exactly coplanar
 for(const normal of [[0,s,s],[0,0.5,Math.sqrt(3)/2]]){
  const r=plc(tilted(normal,[1,0,0],box),['--plc','--h-mm=2']);closed(r);
  r.plc.facets.forEach((f,i)=>assert.ok(coplanar(r.plc.vertices_mm,f),`${normal}: ${r.plc.tags[i]}`));
 }
 // a box on a skew plane, and a cylinder on a tilted one, have caps that are not; those caps, and
 // the box's sides once the refinement of the caps' edges takes them out of their planes, are
 // sampled into locked triangles whose points lie in the exact plane (contract version 7 section
 // 8), not refused as surface
 const skew=['start','end','side/a1','side/a2','side/a3','side/a4'];
 for(const [d,planes] of [[tilted([1/3,2/3,2/3],[2/3,1/3,-2/3],box),skew],[tilted([0,s,s],[1,0,0],circle('sketch1','wp9',0,0,5,'c')),['start','end']]]){
  const r=plc(d,['--plc','--h-mm=2']);closed(r);
  r.plc.facets.forEach((f,i)=>{if(!r.plc.locked.includes(i))assert.ok(coplanar(r.plc.vertices_mm,f),r.plc.tags[i]);});
  const faces=JSON.parse(spawnSync(WORKER,[],{input:JSON.stringify(d),encoding:'utf8',timeout:60000}).stdout).bodies[0].face_table;
  for(const name of planes){
   const c=r.plc.curved.find(x=>x.tag===P+name);
   assert.ok(c&&c.triangles>0,`${name} is sampled into triangles`);
   assert.ok(c.deviation_mm<1e-12,`${name}: deviation ${c.deviation_mm}`);
   assert.ok(faces.some(f=>f.reference===P+name&&f.surface==='plane'),`${name} is a planar face`);
  }
 }
});
