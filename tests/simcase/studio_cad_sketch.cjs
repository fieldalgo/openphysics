// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD worker sketches and planes (CAD document version 5, sections 4 and 5): curves, constraints,
// order-based diagnostics, profiles with holes and regions, and extrusions on every kind of plane.
// Expected values are closed forms written by hand. Skipped without OPENPHYSICS_CAD_WORKER; a skip
// is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};

function replay(doc){
 const job=spawnSync(WORKER,[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}
function doc({points,lines=[],arcs=[],circles=[],constraints=[],plane='XY',workplanes=[],extrude,flip=false,unit='mm',more=[]}){
 const commands=[{op:'sketch',id:'sketch1',plane,points:points.map(([id,xy])=>({id,xy})),
  lines:lines.map(([id,start,end,construction])=>({id,start,end,...(construction?{construction:true}:{})})),
  arcs:arcs.map(([id,center,start,end])=>({id,center,start,end})),
  circles:circles.map(([id,center,r])=>({id,center,r})),
  constraints:constraints.map(([id,kind,f])=>({id,kind,...f}))}];
 if(extrude!==undefined)commands.push({op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:extrude,flip});
 return {format:'openphysics-cad',version:5,name:'Sketch test',unit,next_id:20,workplanes,commands:[...commands,...more],conditions:[]};
}
// A 20 x 10 rectangle with its seeds off the solution.
const RECT={points:[['a',[0.4,-0.2]],['b',[20.7,0.9]],['c',[19.4,10.3]],['d',[-0.5,9.2]]],
 lines:[['bottom','a','b'],['right','b','c'],['top','c','d'],['left','d','a']],
 constraints:[['origin','origin',{point:'a'}],['h1','horizontal',{line:'bottom'}],['v1','vertical',{line:'right'}],
  ['h2','horizontal',{line:'top'}],['v2','vertical',{line:'left'}],['width','length',{line:'bottom',value:20}],
  ['height','length',{line:'right',value:10}]]};
const rect=(more={})=>doc({...RECT,...more,constraints:[...RECT.constraints,...(more.constraints??[])]});
const near=(a,b,tol,what)=>assert.ok(Math.abs(a-b)<=tol*Math.max(1,Math.abs(b)),`${what}: ${a} vs ${b}`);
const diagnostics=(r,id='sketch1')=>r.sketches[id];

test('order-based diagnostics: free, conflicting and redundant constraints',opts,()=>{
 const under=rect();under.commands[0].constraints.pop();
 assert.deepEqual(diagnostics(replay(under)),{degrees_of_freedom:1,free:['c','d','left','right','top'],conflicting:[],redundant:[]});
 assert.deepEqual(diagnostics(replay(rect({constraints:[['top-length','length',{line:'top',value:30}]]}))),
  {degrees_of_freedom:0,free:[],conflicting:['top-length'],redundant:[]});
 assert.deepEqual(diagnostics(replay(rect({constraints:[['top-length','length',{line:'top',value:20}]]}))),
  {degrees_of_freedom:0,free:[],conflicting:[],redundant:['top-length']});
 // An exact repeat of an earlier constraint is redundant too.
 assert.deepEqual(diagnostics(replay(rect({constraints:[['again','horizontal',{line:'bottom'}]]}))).redundant,['again']);
 assert.deepEqual(diagnostics(replay(doc({points:[['p2',[3,4]]]}))),{degrees_of_freedom:2,free:['p2'],conflicting:[],redundant:[]});
});

test('a feature on an unusable sketch is refused with its diagnostics',opts,()=>{
 const under=rect({});under.commands[0].constraints.pop();under.commands.push({op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:5,flip:false});
 const r=replay(under);
 assert.equal(r.code,'CAD_SKETCH_CONSTRAINTS');assert.equal(r.path,'/commands/1');
 assert.deepEqual(r.params,{sketch:'sketch1',degrees_of_freedom:1,free:['c','d','left','right','top'],conflicting:[],redundant:[]});
 const open=rect({extrude:5});open.commands[0].lines[3].end='c';
 assert.equal(replay(open).code,'CAD_SKETCH_OPEN');
});

test('every constraint kind solves to its closed form',opts,()=>{
 // coordinate is signed; fixed keeps the stored position; angle is in degrees.
 const r=replay(doc({points:[['p',[-3,2]],['q',[5,5]],['r',[9,3]]],lines:[['l1','p','q'],['l2','p','r']],
  constraints:[['x','coordinate',{point:'p',axis:'x',value:-4}],['y','coordinate',{point:'p',axis:'y',value:0}],
   ['h','horizontal',{line:'l1'}],['n1','length',{line:'l1',value:10}],['a','angle',{lines:['l1','l2'],value:30}],
   ['n2','distance',{from:'p',to:'r',value:10}]]}));
 assert.deepEqual(diagnostics(r),{degrees_of_freedom:0,free:[],conflicting:[],redundant:[]});
 const P=r.points_mm;
 near(P.p[0],-4,1e-9,'p.x');near(P.q[0],6,1e-9,'q.x');near(P.q[1],0,1e-9,'q.y');
 near(P.r[0],-4+10*Math.cos(Math.PI/6),1e-9,'r.x');near(P.r[1],5,1e-9,'r.y');
 // perpendicular, parallel, point-to-line distance, inches: a 20 x 10 in plate.
 const inch=replay(doc({...RECT,unit:'in',extrude:1,constraints:[['o','origin',{point:'a'}],['h','horizontal',{line:'bottom'}],
  ['p1','perpendicular',{lines:['bottom','right']}],['p2','parallel',{lines:['bottom','top']}],['p3','perpendicular',{lines:['top','left']}],
  ['w','length',{line:'bottom',value:20}],['t','distance',{from:'d',to:'bottom',value:10}]]}));
 near(inch.bodies[0].measure.volume,200*25.4**3,1e-9,'inch plate volume');
 // concentric circles, point_on, diameter and radius: a ring, one region with a hole.
 const ring=replay(doc({points:[['c1',[0,0]],['c2',[0.1,0.1]],['p',[3,0.5]]],circles:[['inner','c1',2],['outer','c2',5]],
  constraints:[['o','origin',{point:'c1'}],['cc','concentric',{curves:['inner','outer']}],['r','radius',{curve:'inner',value:2}],
   ['on','point_on',{point:'p',curve:'inner'}],['py','coordinate',{point:'p',axis:'y',value:0}],['d','diameter',{curve:'outer',value:10}]]}));
 assert.equal(ring.closed_profiles,1);near(ring.area_mm2,21*Math.PI,1e-9,'ring area');
 near(ring.points_mm.p[0],2,1e-9,'point on the inner circle');
 // midpoint on a construction diagonal: the diagonal is not part of the profile.
 const diag=replay(rect({points:[...RECT.points,['m',[9,6]]],lines:[...RECT.lines,['diag','a','c',true]],extrude:2,
  constraints:[['mid','midpoint',{point:'m',line:'diag'}]]}));
 assert.deepEqual(diag.points_mm.m.map(v=>Math.round(v*1e9)/1e9),[10,5]);
 near(diag.bodies[0].measure.volume,400,1e-9,'plate under a construction diagonal');
});

test('profiles: holes, touching and crossing loops',opts,()=>{
 const hole=(cy)=>rect({points:[...RECT.points,['cc',[9,4]]],circles:[['hole','cc',2]],extrude:5,constraints:[
  ['cx','coordinate',{point:'cc',axis:'x',value:10}],['cy','coordinate',{point:'cc',axis:'y',value:cy}],['dia','diameter',{curve:'hole',value:4}]]});
 // Without a feature the reply reports the profile: one region, the circle a hole in it.
 const sketchOnly=d=>{d.commands.pop();return replay(d);};
 const r=sketchOnly(hole(5));assert.ok(r.ok,r.refused);assert.equal(r.closed_profiles,1);
 near(r.area_mm2,200-4*Math.PI,1e-9,'plate with a hole');
 // A circle inside the hole is a new region: two regions, 200 - 16pi + 4pi.
 const nested=hole(5);nested.commands[0].circles.push({id:'island',center:'cc',r:1.5});
 nested.commands[0].circles[0].r=4;nested.commands[0].constraints.find(k=>k.id==='dia').value=8;
 nested.commands[0].constraints.push({id:'island-r',kind:'radius',curve:'island',value:2});
 const n=sketchOnly(nested);assert.deepEqual(n.sketches.sketch1.conflicting,[]);
 assert.equal(n.closed_profiles,2);near(n.area_mm2,200-16*Math.PI+4*Math.PI,1e-9,'nested regions');
 const touch=replay(hole(2));assert.equal(touch.code,'CAD_SKETCH_PROFILE');assert.equal(touch.path,'/commands/0');
 const cross=replay(hole(1));assert.equal(cross.code,'CAD_SKETCH_PROFILE');
});

test('planes: built-in and explicit frames',opts,()=>{
 const box=(r,min,max,what)=>{assert.ok(r.ok,r.refused);near(r.bodies[0].measure.volume,1000,1e-9,what+' volume');
  r.bodies[0].measure.bbox.min.forEach((v,i)=>near(v,min[i],1e-9,what+' min'));r.bodies[0].measure.bbox.max.forEach((v,i)=>near(v,max[i],1e-9,what+' max'));};
 // YZ: x -> +Y, y -> +Z, normal +X; ZX: x -> +Z, y -> +X, normal +Y.
 box(replay(rect({plane:'YZ',extrude:5})),[0,0,0],[5,20,10],'YZ');
 box(replay(rect({plane:'ZX',extrude:5})),[0,0,0],[10,5,20],'ZX');
 // Normal -Z: y = normal x x_axis runs toward -Y and the extrusion goes down.
 box(replay(rect({plane:'wp4',workplanes:[{id:'wp4',origin:[0,0,7.5],x_axis:[1,0,0],normal:[0,0,-1]}],extrude:5})),[0,-10,2.5],[20,0,7.5],'normal -Z');
 // An explicit plane in centimetres: the origin scales with the unit.
 const cm=replay(doc({...RECT,unit:'cm',plane:'wp4',workplanes:[{id:'wp4',origin:[0,0,1],x_axis:[1,0,0],normal:[0,0,1]}],extrude:0.5,constraints:RECT.constraints}));
 near(cm.bodies[0].measure.bbox.min[2],10,1e-9,'cm origin');near(cm.bodies[0].measure.bbox.max[2],15,1e-9,'cm top');
 // The plate's faces keep their references on any plane: start on the plane, end at the depth.
 const yz=replay(rect({plane:'YZ',extrude:5})),face=ref=>yz.bodies[0].face_table.find(f=>f.reference==='body3/extrude2/sketch1/'+ref).centroid_mm;
 assert.deepEqual(face('start').map(v=>Math.round(v*1e9)/1e9),[0,10,5]);
 assert.deepEqual(face('end').map(v=>Math.round(v*1e9)/1e9),[5,10,5]);
 assert.deepEqual(face('side/bottom').map(v=>Math.round(v*1e9)/1e9),[2.5,10,0]);
});

// A 2 x 2 square sketch5 with its corner at (u, v) of plane `plane`, extruded by `depth` into body7.
function square(plane,u,v,depth){
 const p=['q1','q2','q3','q4'],xy=[[u,v],[u+2,v],[u+2,v+2],[u,v+2]].map(([x,y])=>[x+0.3,y-0.2]);
 return [{op:'sketch',id:'sketch5',plane,points:p.map((id,i)=>({id,xy:xy[i]})),
  lines:[['s1','q1','q2'],['s2','q2','q3'],['s3','q3','q4'],['s4','q4','q1']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
  constraints:[{id:'k1',kind:'coordinate',point:'q1',axis:'x',value:u},{id:'k2',kind:'coordinate',point:'q1',axis:'y',value:v},
   {id:'k3',kind:'horizontal',line:'s1'},{id:'k4',kind:'vertical',line:'s2'},{id:'k5',kind:'horizontal',line:'s3'},{id:'k6',kind:'vertical',line:'s4'},
   {id:'k7',kind:'length',line:'s1',value:2},{id:'k8',kind:'length',line:'s2',value:2}]},
  {op:'extrude',id:'extrude6',sketch:'sketch5',body:'body7',operation:'new',depth,flip:false}];
}
/** The box of body7 equals [min, max] within 1e-9 mm. */
function box7(r,min,max,what){
 assert.ok(r.ok,`${what}: ${r.code} ${r.refused}`);
 const b=r.bodies.find(x=>x.id==='body7');assert.ok(b,what+': no body7');
 near(b.measure.volume,max.reduce((a,m,i)=>a*(m-min[i]),1),1e-9,what+' volume');
 for(const i of [0,1,2]){near(b.measure.bbox.min[i],min[i],1e-9,`${what} min ${b.measure.bbox.min}`);near(b.measure.bbox.max[i],max[i],1e-9,`${what} max ${b.measure.bbox.max}`);}
}
const onFace=(on_face,offset=0)=>[{id:'wp4',on_face,offset}];
const P='body3/extrude2/sketch1/';

test('planes on faces take the frame of the feature that made the face (contract section 4)',opts,()=>{
 const plate=rect({extrude:5}),build=(wp,u,v,depth)=>({...plate,workplanes:wp,commands:[...plate.commands,...square('wp4',u,v,depth)]});
 // end cap, offset 2: origin raised by depth + offset, sketch x = +X, normal +Z, sketch y = +Y.
 box7(replay(build(onFace(P+'end',2),3,4,1)),[3,4,7],[5,6,8],'end + 2');
 // start cap: normal -Z (out of the plate), so sketch y = normal x x_axis runs toward -Y.
 box7(replay(build(onFace(P+'start'),3,4,1)),[3,-6,-1],[5,-4,0],'start');
 // side of `bottom` (a -> b along +X): origin a, x along the line, normal outward -Y, y = +Z.
 box7(replay(build(onFace(P+'side/bottom'),3,1,1)),[3,-1,1],[5,0,3],'side bottom');
 // side of `right` (b -> c along +Y): origin b = (20, 0, 0), x = +Y, normal +X, y = +Z.
 box7(replay(build(onFace(P+'side/right'),3,1,1)),[20,3,1],[21,5,3],'side right');
 // A larger depth moves the end-cap plane with the face; the start-cap plane stays.
 const deeper=build(onFace(P+'end'),3,4,1);deeper.commands[1].depth=8;
 box7(replay(deeper),[3,4,8],[5,6,9],'end at depth 8');
});

test('a plane on the end cap of a quarter revolve turns with the angle',opts,()=>{
 // Ring section x 10..15, y 0..8 on XY, revolved 90 degrees about the sketch y axis: the end cap
 // lies in x = 0 with outward normal -X; its frame is XY turned by 90 degrees about +Y, so sketch
 // x = -Z and sketch y = normal x x_axis = -Y.
 const ring=doc({points:[['a',[10.2,0.1]],['b',[15.3,-0.2]],['c',[14.8,8.1]],['d',[9.9,7.7]]],
  lines:[['bottom','a','b'],['outer','b','c'],['top','c','d'],['inner','d','a']],
  constraints:[['x0','coordinate',{point:'a',axis:'x',value:10}],['y0','coordinate',{point:'a',axis:'y',value:0}],
   ['h1','horizontal',{line:'bottom'}],['v1','vertical',{line:'outer'}],['h2','horizontal',{line:'top'}],['v2','vertical',{line:'inner'}],
   ['t','length',{line:'bottom',value:5}],['h','length',{line:'outer',value:8}]]});
 ring.commands.push({op:'revolve',id:'revolve2',sketch:'sketch1',body:'body3',operation:'new',axis:'y',angle:90,flip:false});
 ring.workplanes=onFace('body3/revolve2/sketch1/end');ring.commands.push(...square('wp4',11,-6,2));
 box7(replay(ring),[-2,4,-13],[0,6,-11],'revolve end, 90 degrees');
 ring.commands[1].angle=180;
 // At 180 degrees the end cap lies in z = 0 at -X with outward normal +Z: sketch x = -X, y = -Y.
 box7(replay(ring),[-13,4,0],[-11,6,2],'revolve end, 180 degrees');
});

test('a plane on a hole floor lies at the floor, facing the opening',opts,()=>{
 // A 20 x 10 x 10 plate, a 4 mm hole 4 deep from its end cap at (10, 5): the floor is at z = 6 and
 // its frame has the hole centre as origin, the hole sketch's x and the normal +Z.
 const plate=rect({extrude:10});
 plate.workplanes=[{id:'wp8',on_face:P+'end',offset:0},{id:'wp4',on_face:'body3/hole10/sketch9/floor/hp',offset:0}];
 plate.commands.push({op:'sketch',id:'sketch9',plane:'wp8',points:[{id:'hp',xy:[9.6,5.3]}],lines:[],arcs:[],circles:[],
  constraints:[{id:'hx',kind:'coordinate',point:'hp',axis:'x',value:10},{id:'hy',kind:'coordinate',point:'hp',axis:'y',value:5}]},
  {op:'hole',id:'hole10',sketch:'sketch9',body:'body3',diameter:4,depth:4},...square('wp4',-1,-1,1));
 box7(replay(plate),[9,4,6],[11,6,7],'hole floor');
});

test('a plane on a face without a frame rule or a missing face is refused',opts,()=>{
 const circle=doc({points:[['c',[0.2,0.1]]],circles:[['rim','c',4]],extrude:5,
  constraints:[['o','origin',{point:'c'}],['d','diameter',{curve:'rim',value:10}]]});
 circle.workplanes=onFace(P+'side/rim');circle.commands.push(...square('wp4',0,0,1));
 const curved=replay(circle);assert.deepEqual([curved.ok,curved.code,curved.path],[false,'CAD_PLANE_FACE','/workplanes/0']);
 const plate=rect({extrude:5});
 const gone={...plate,workplanes:onFace(P+'side/missing'),commands:[...plate.commands,...square('wp4',0,0,1)]};
 const r=replay(gone);assert.deepEqual([r.ok,r.code,r.path],[false,'CAD_REF_UNRESOLVED','/workplanes/0/on_face']);
});
