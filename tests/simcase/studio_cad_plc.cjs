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

function plc(doc){
 const job=spawnSync(WORKER,['--plc'],{input:JSON.stringify(doc),encoding:'utf8',timeout:60000});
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
 * facets' area vectors, a shared contact facet counted against the second body. */
function encloses(r){
 const V=r.plc.vertices_mm,volume={};
 r.plc.facets.forEach((f,i)=>{
  const A=[0,0,0];
  for(const loop of f)loop.forEach((v,j)=>{const c=cross(V[v],V[loop[(j+1)%loop.length]]);c.forEach((x,k)=>A[k]+=x/2);});
  const p=V[f[0][0]],flux=(p[0]*A[0]+p[1]*A[1]+p[2]*A[2])/3;
  owners(r.plc.tags[i]).forEach((id,k)=>volume[id]=(volume[id]??0)+(k===0?flux:-flux));
 });
 for(const b of r.bodies)near(volume[b.id],b.measure.volume,`${b.id} enclosed volume`);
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
