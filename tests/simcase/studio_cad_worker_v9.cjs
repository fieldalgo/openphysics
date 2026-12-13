// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The worker's version 9 feature steps (CAD document version 9, sections 3 to 6): sweeps along a path
// sketch and along a helix, and lofts, with their face references, the workplanes and directions their
// caps may carry and the faces that refuse them. Expected volumes are closed forms: a disc of radius 3
// swept 10 mm along +z (90pi), a square frustum 4 x 4 to 2 x 2 over 6 mm (h/3 (A1 + A2 + sqrt(A1 A2))
// = 56), and the bosses and holes added to them. Skipped without OPENPHYSICS_CAD_WORKER; a skip is not
// a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};

function run(input){
 const job=spawnSync(WORKER,[],{input:JSON.stringify(input),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}
const near=(a,b,what,abs=1e-6)=>assert.ok(Math.abs(a-b)<=abs,`${what}: ${a} vs ${b}`);
const k=(id,kind,f)=>({id,kind,...f});
const circle=(id,plane,p,x,y,r)=>({op:'sketch',id,plane,points:[{id:p,xy:[x+0.1,y-0.1]}],lines:[],arcs:[],
 circles:[{id:p+'c',center:p,r:r+0.1}],
 constraints:[k(p+'x','coordinate',{point:p,axis:'x',value:x}),k(p+'y','coordinate',{point:p,axis:'y',value:y}),
  k(p+'r','radius',{curve:p+'c',value:r})]});
function square(id,plane,s,p){
 const n=['a','b','c','d'].map(q=>p+q),xy=[[-s/2,-s/2],[s/2,-s/2],[s/2,s/2],[-s/2,s/2]];
 const l=[[p+'1',n[0],n[1]],[p+'2',n[1],n[2]],[p+'3',n[2],n[3]],[p+'4',n[3],n[0]]];
 return {op:'sketch',id,plane,points:n.map((id,i)=>({id,xy:xy[i].map(v=>v+0.05)})),lines:l.map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[k(p+'x','coordinate',{point:n[0],axis:'x',value:-s/2}),k(p+'y','coordinate',{point:n[0],axis:'y',value:-s/2}),
   k(p+'h1','horizontal',{line:l[0][0]}),k(p+'v1','vertical',{line:l[1][0]}),k(p+'h2','horizontal',{line:l[2][0]}),k(p+'v2','vertical',{line:l[3][0]}),
   k(p+'w','length',{line:l[0][0],value:s}),k(p+'h','length',{line:l[1][0],value:s})]};
}
const point=(id,plane,p,x,y)=>({op:'sketch',id,plane,points:[{id:p,xy:[x+0.1,y-0.1]}],lines:[],arcs:[],circles:[],
 constraints:[k(p+'x','coordinate',{point:p,axis:'x',value:x}),k(p+'y','coordinate',{point:p,axis:'y',value:y})]});
// The path: a line on ZX (sketch x is world z) from the origin to z = 10.
const path={op:'sketch',id:'sketch1',plane:'ZX',points:[{id:'a',xy:[0,0]},{id:'b',xy:[10,0.1]}],
 lines:[{id:'run',start:'a',end:'b'}],arcs:[],circles:[],
 constraints:[k('o','origin',{point:'a'}),k('flat','horizontal',{line:'run'}),k('len','length',{line:'run',value:10})]};
const doc=(commands,workplanes=[])=>({format:'openphysics-cad',version:9,name:'Part',unit:'mm',next_id:100,files:[],
 workplanes,commands,materials:[],bodies:[],interfaces:[],conditions:[]});
// The rod: a disc of radius 3 on XY swept along the path; caps body4/sweep3/sketch2/start (z = 0) and end.
const R='body4/sweep3/sketch2/';
const rod=(more=[],workplanes=[])=>doc([path,circle('sketch2','XY','p',0,0,3),
 {op:'sweep',id:'sweep3',sketch:'sketch2',body:'body4',operation:'new',path:{sketch:'sketch1'}},...more],workplanes);
// The frustum: squares of 4 on XY and 2 on wp9 (z = 6); caps body6/loft5/sketch1/start and end.
const L='body6/loft5/sketch1/';
const wp9={id:'wp9',origin:[0,0,6],x_axis:[1,0,0],normal:[0,0,1]};
const frustum=(more=[],workplanes=[])=>doc([square('sketch1','XY',4,'s'),square('sketch2','wp9',2,'t'),
 {op:'loft',id:'loft5',body:'body6',operation:'new',sections:[{sketch:'sketch1'},{sketch:'sketch2'}]},...more],[wp9,...workplanes]);
const volume=r=>r.bodies.reduce((v,b)=>v+b.measure.volume,0);
const refs=r=>new Set(r.bodies.flatMap(b=>b.face_table.map(f=>f.reference)));

test('a sweep and a loft build their closed forms with the references of section 5',opts,()=>{
 const r=run(rod());assert.equal(r.ok,true,r.refused);near(volume(r),90*Math.PI,'the rod');
 assert.deepEqual([...refs(r)].sort(),[R+'end',R+'side/pc',R+'start']);
 const f=run(frustum());assert.equal(f.ok,true,f.refused);near(volume(f),56,'the frustum');
 assert.deepEqual([...refs(f)].sort(),[L+'end',L+'side/s1',L+'side/s2',L+'side/s3',L+'side/s4',L+'start']);
});

test("a sweep's start cap carries a workplane in its sketch's frame, facing out of the body",opts,()=>{
 // a boss of radius 1 and 2 mm on the start cap at sketch (1, 0): out of the rod below z = 0
 const wp={id:'wp20',on_face:R+'start',offset:0};
 const r=run(rod([circle('sketch21','wp20','q',1,0,1),{op:'extrude',id:'extrude22',sketch:'sketch21',body:'body4',operation:'join',depth:2,flip:false}],[wp]));
 assert.equal(r.ok,true,r.refused);near(volume(r),92*Math.PI,'rod and boss');
 const box=r.bodies[0].measure.bbox;near(box.min[2],-2,'the boss stands below the start cap');
 assert.ok(refs(r).has('body4/extrude22/sketch21/end'),'the boss end');
});

test("a loft's start and end caps carry workplanes; a direction from a cap is its normal",opts,()=>{
 // a boss of radius 0.5 and 1 mm on the end cap (z = 6, facing +z)
 const top={id:'wp20',on_face:L+'end',offset:0};
 const r=run(frustum([circle('sketch21','wp20','q',0,0,0.5),{op:'extrude',id:'extrude22',sketch:'sketch21',body:'body6',operation:'join',depth:1,flip:false}],[top]));
 assert.equal(r.ok,true,r.refused);near(volume(r),56+0.25*Math.PI,'frustum and boss');
 near(r.bodies[0].measure.bbox.max[2],7,'the boss stands above the end cap');
 // a through hole of diameter 1 from a workplane on the start cap (z = 0, facing -z) at (1, 0), and a
 // linear pattern of it along the start cap's normal: the copy is the same cylinder, so the volume is
 // one hole's less
 const bottom={id:'wp20',on_face:L+'start',offset:0};
 const holed=more=>run(frustum([point('sketch21','wp20','q',1,0),
  {op:'hole',id:'hole22',sketch:'sketch21',body:'body6',diameter:1,depth:'through'},...more],[bottom]));
 const h=holed([]);assert.equal(h.ok,true,h.refused);
 const cut=56-volume(h);assert.ok(cut>0,'the hole cuts');
 const p=holed([{op:'pattern',id:'pattern23',body:'body6',features:['hole22'],kind:'linear',direction:{face:L+'start',flip:false},spacing:1,count:2}]);
 assert.equal(p.ok,true,p.refused);near(volume(p),volume(h),'the copy along the normal cuts nothing more');
});

test("a sweep's end cap and every wall refuse workplanes and directions",opts,()=>{
 // a workplane is resolved where a sketch uses it
 const on=()=>[circle('sketch21','wp20','q',0,0,0.5)];
 for(const face of [R+'end',R+'side/pc']){
  const w=run(rod(on(),[{id:'wp20',on_face:face,offset:0}]));
  assert.deepEqual([w.ok,w.code,w.path],[false,'CAD_PLANE_FACE','/workplanes/0/on_face'],face);
 }
 // the frustum's hole patterned along a direction from the rod's end cap
 const both=frustum([point('sketch21','wp20','q',1,0),{op:'hole',id:'hole22',sketch:'sketch21',body:'body6',diameter:1,depth:'through'},
  {...path,id:'sketch31'},{...circle('sketch32','XY','p',20,0,3)},
  {op:'sweep',id:'sweep33',sketch:'sketch32',body:'body34',operation:'new',path:{sketch:'sketch31'}},
  {op:'pattern',id:'pattern35',body:'body6',features:['hole22'],kind:'linear',direction:{face:'body34/sweep33/sketch32/end',flip:false},spacing:1,count:2}],
  [{id:'wp20',on_face:L+'start',offset:0}]);
 const d=run(both);
 assert.deepEqual([d.ok,d.code,d.path],[false,'CAD_PLANE_FACE','/commands/8/direction/face'],'a sweep end cap as a direction');
 const l=run(frustum(on(),[{id:'wp20',on_face:L+'side/s1',offset:0}]));
 assert.deepEqual([l.ok,l.code,l.path],[false,'CAD_PLANE_FACE','/workplanes/1/on_face'],'a loft wall');
});

test('a helix sweep turns right- or left-handed about its axis and rises along it',opts,()=>{
 // a circle of radius 1 at x = 5 on ZX (sketch y is world x), 2 turns of pitch 4 about +z:
 // V = pi * 2pi * 5 * 2 = 20pi^2 either hand; a quarter turn ends at y = +5 (right) or -5 (left)
 const helix=(hand,turns)=>doc([circle('sketch1','ZX','p',0,5,1),
  {op:'sweep',id:'sweep2',sketch:'sketch1',body:'body3',operation:'new',path:{axis:{plane:'XY',axis:'normal',flip:false},pitch:4,turns,hand}}]);
 for(const hand of ['right','left']){
  const r=run(helix(hand,2));assert.equal(r.ok,true,r.refused);near(volume(r),20*Math.PI**2,hand,1e-6);
  const q=run(helix(hand,0.25));assert.equal(q.ok,true,q.refused);
  const end=q.bodies[0].face_table.find(f=>f.reference==='body3/sweep2/sketch1/end');
  near(end.centroid_mm[1],hand==='right'?5:-5,hand+': the end cap after a quarter turn',1e-6);
  near(end.centroid_mm[2],1,hand+': risen a quarter pitch',1e-6);
 }
});

test("a loft's order check takes each section's centre as the centroid of its region",opts,()=>{
 // A half disc of radius 10 (a long arc and its diameter) on a plane through the origin tilted 30
 // degrees about x, then circles of radius 3 on z = h and z = 2h + 6, moved 20 and 40 mm along x so
 // that no section meets another. The half disc's centroid is 4r / 3pi = 4.244 mm along its plane's
 // y, at z = 2.122; points spread evenly along its outline average 2r / pi along y, at z = 3.18. The
 // loft turns back at the middle section exactly when h is below the centroid's height.
 const dee={op:'sketch',id:'sketch1',plane:'wp1',points:[{id:'o',xy:[0,0]},{id:'e1',xy:[10,0]},{id:'e2',xy:[-10,0]}],
  lines:[{id:'flat',start:'e2',end:'e1'}],arcs:[{id:'dome',center:'o',start:'e1',end:'e2'}],circles:[],
  constraints:[k('ko','origin',{point:'o'}),k('k1','coordinate',{point:'e1',axis:'y',value:0}),k('k2','coordinate',{point:'e2',axis:'y',value:0}),
   k('kr','radius',{curve:'dome',value:10})]};
 const t=Math.PI/6;
 const loft=h=>doc([dee,circle('sketch2','wp2','q',20,4,3),circle('sketch3','wp3','u',40,4,3),
  {op:'loft',id:'loft4',body:'body5',operation:'new',sections:[{sketch:'sketch1'},{sketch:'sketch2'},{sketch:'sketch3'}]}],
  [{id:'wp1',origin:[0,0,0],x_axis:[1,0,0],normal:[0,-Math.sin(t),Math.cos(t)]},
   {id:'wp2',origin:[0,0,h],x_axis:[1,0,0],normal:[0,0,1]},{id:'wp3',origin:[0,0,2*h+6],x_axis:[1,0,0],normal:[0,0,1]}]);
 for(const h of [2.6,2.15]){const r=run(loft(h));assert.equal(r.ok,true,`h ${h}: ${r.refused}`);assert.ok(volume(r)>0,`h ${h}`);}
 const r=run(loft(2.1));
 assert.deepEqual([r.ok,r.code,r.path,r.params],[false,'CAD_LOFT','/commands/3',{reason:'order'}],'h 2.1');
});

test("a helix's wall is measured exactly, and a 20-turn helix samples for meshing",opts,()=>{
 // A circle of radius 0.5 at radius 3 on ZX swept 2 and 20 turns of pitch 2 about +z. Under a screw
 // motion each profile point's area element is the same at every angle, so the wall's area is
 // 2 pi n rho times the integral over the profile angle phi of sqrt((R + rho cos phi)^2 +
 // (p / 2 pi)^2 sin^2 phi): 118.770213451363338 for n = 2 (30-digit quadrature, mpmath), ten times
 // that for n = 20. The kernel's own integral is 1.2e-7 off and took 7.5 s at 20 turns, and its
 // box of the 20-turn helix is 8e-6 mm wide.
 const helix=turns=>doc([circle('sketch1','ZX','p',0,3,0.5),
  {op:'sweep',id:'sweep2',sketch:'sketch1',body:'body3',operation:'new',path:{axis:{plane:'XY',axis:'normal',flip:false},pitch:2,turns,hand:'right'}}]);
 for(const [turns,area] of [[2,118.770213451363338],[20,1187.70213451363338]]){
  const r=run(helix(turns));assert.equal(r.ok,true,r.refused);
  const wall=r.bodies[0].face_table.find(f=>f.reference==='body3/sweep2/sketch1/side/pc');
  near(wall.area_mm2,area,`${turns} turns: the wall`,1e-12*area);
  near(wall.centroid_mm[2],turns,`${turns} turns: the wall's centroid halfway up`,1e-9);
  // the box in closed form: radius 3.5 about the axis in whole turns, -0.5 to 2n + 0.5 along it
  const box=r.bodies[0].measure.bbox;
  [-3.5,-3.5,-0.5].forEach((x,i)=>near(box.min[i],x,`${turns} turns: box min ${i}`,1e-12));
  [3.5,3.5,2*turns+0.5].forEach((x,i)=>near(box.max[i],x,`${turns} turns: box max ${i}`,1e-12));
 }
 const job=spawnSync(WORKER,['--plc','--h-mm=1'],{input:JSON.stringify(helix(20)),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);
 const plc=JSON.parse(job.stdout);assert.equal(plc.ok,true,plc.refused);
 assert.ok(plc.plc.facets.length>1000,'the 20-turn wall sampled');
});
