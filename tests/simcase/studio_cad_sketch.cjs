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
