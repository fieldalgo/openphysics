// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
'use strict';
// Worker protocol 9 (cad_document_v13.md sections 4, 5, 7 and 9): an assembly's part definitions replayed
// once, instances placed by the kernel's rigid transform, the constraint check, contacts and overlaps
// between instances, and the time estimate F summed over instances. Needs OPENPHYSICS_CAD_WORKER.
const test=require('node:test');
const assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');

const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};

function run(args,input){
 const job=spawnSync(WORKER,args,{input:JSON.stringify(input),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}
const refused=(r,code,params)=>{
 assert.equal(r.ok,false,`expected ${code}`);assert.equal(r.code,code,r.refused);
 if(params!==undefined)assert.deepEqual(r.params,params);
};
const k=(id,kind,f)=>({id,kind,...f});
/** A w x d rectangle from the origin with sides bottom (y = 0), right (x = w), top (y = d), left (x = 0). */
const rect=(w,d)=>({op:'sketch',id:'sketch1',plane:'XY',
 points:[['a',0,0],['b',w,0],['c',w,d],['d',0,d]].map(([id,x,y])=>({id,xy:[x,y]})),
 lines:[['bottom','a','b'],['right','b','c'],['top','c','d'],['left','d','a']].map(([id,start,end])=>({id,start,end})),arcs:[],circles:[],
 constraints:[k('ax','coordinate',{point:'a',axis:'x',value:0}),k('ay','coordinate',{point:'a',axis:'y',value:0}),
  k('h1','horizontal',{line:'bottom'}),k('v1','vertical',{line:'right'}),k('h2','horizontal',{line:'top'}),k('v2','vertical',{line:'left'}),
  k('width','length',{line:'bottom',value:w}),k('depth','length',{line:'right',value:d})]});
/** A circle of radius r about the origin, its side `side/rim`. */
const circle=r=>({op:'sketch',id:'sketch1',plane:'XY',points:[{id:'c',xy:[0.1,0]}],lines:[],arcs:[],circles:[{id:'rim',center:'c',r:r+0.2}],
 constraints:[k('cx','coordinate',{point:'c',axis:'x',value:0}),k('cy','coordinate',{point:'c',axis:'y',value:0}),k('cr','radius',{curve:'rim',value:r})]});
const extrude=h=>({op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:h,flip:false});
const part=(id,commands,workplanes=[])=>({id,name:'Part',next_id:40,files:[],workplanes,commands});
const box=(id='partdef1',w=10,d=10,h=10)=>part(id,[rect(w,d),extrude(h)]);
const assembly=(parts,instances,constraints,conditions=[])=>({format:'openphysics-cad',version:13,kind:'assembly',name:'Assembly',unit:'mm',
 next_id:200,parts,instances,constraints,materials:[],bodies:[],interfaces:[],conditions,studies:[]});
const F=(instance,face)=>`${instance}:body3/extrude2/sketch1/${face}`;
const fixed=(instance,id='ac90')=>({id,kind:'fixed',instance});
const mate=(a,b,id='ac91',offset)=>({id,kind:'mate',faces:[a,b],...(offset===undefined?{}:{offset})});
const turned=(translation,angle=90,axis=[0,0,1])=>({translation,rotation:{axis,angle}});
// inst3 is the box turned 90 degrees about z and moved to x = 20: it fills x 10..20, y 0..10, its side
// `top` (y = 10 in the part) on the plane x = 10 against inst2's side `right`. Three mates on orthogonal
// faces determine it (section 5): `right`/`top` touching, `end`/`start` and `top`/`left` 10 mm apart
// (the second face 10 mm behind the first, along the first's outward normal).
const determined=(lateral=-10)=>[fixed('inst2'),mate(F('inst2','side/right'),F('inst3','side/top')),
 mate(F('inst2','end'),F('inst3','start'),'ac92',-10),mate(F('inst2','side/top'),F('inst3','side/left'),'ac93',lateral)];
const pair=(placement=turned([20,0,0]),constraints=determined(),conditions=[])=>
 assembly([box()],[{id:'inst2',part:'partdef1'},{id:'inst3',part:'partdef1',placement}],constraints,conditions);
const table=(r,body)=>r.bodies.find(b=>b.id===body).face_table;
const row=(r,body,reference)=>table(r,body).find(f=>f.reference===reference);

test('protocol 9 places each instance by its stored placement, qualifies every name and finds the contact between instances',opts,()=>{
 const r=run(['--plc','--h-mm=2'],pair(undefined,undefined,[k('c5','fixed_temperature',{faces:[F('inst2','side/left')],kelvin:400,unresolved:[]}),
  k('c6','fixed_temperature',{faces:[F('inst3','side/bottom')],kelvin:300,unresolved:[]})]));
 assert.equal(r.ok,true,r.refused);
 assert.equal(r.protocol,12);assert.equal(r.kind,'assembly');
 assert.deepEqual(r.bodies.map(b=>[b.id,b.instance,b.part]),[['inst2:body3','inst2','partdef1'],['inst3:body3','inst3','partdef1']]);
 // protocol 10 (cad_stage7c.md section 1.1): the patch in the assembly's coordinates, outward from inst2
 assert.deepEqual(r.contacts,[{area_mm2:100,bodies:['inst2:body3','inst3:body3'],faces:[[F('inst2','side/right'),F('inst3','side/top')]],
  patches:[{area_mm2:100,centroid_mm:[10,5,5],normal:[1,0,0],surface:'plane'}],tag:'~inst2:body3|inst3:body3'}]);
 // the part definition's geometry and the placed one, exact for a turn of 90 degrees about z
 const top=row(r,'inst3:body3',F('inst3','side/top'));
 assert.deepEqual(top.geometry,{point_mm:[0,10,0],normal:[0,1,0]});
 assert.deepEqual(top.placed_geometry,{point_mm:[10,0,0],normal:[-1,0,0]});
 assert.deepEqual(r.bodies[1].measure.bbox,{min:[10,0,0],max:[20,10,10]});
 assert.equal(row(r,'inst2:body3',F('inst2','side/left')).kelvin,400);
 assert.equal(row(r,'inst3:body3',F('inst3','side/bottom')).kelvin,300);
 assert.deepEqual(r.prescribed_temperature,{[F('inst2','side/left')]:'400 K',[F('inst3','side/bottom')]:'300 K'});
 assert.ok(r.plc.tags.includes('~inst2:body3|inst3:body3'));
 assert.equal(row(r,'inst3:body3',F('inst3','side/top')).exposed_area_mm2,0);
});

test('a turn of 180 degrees about an axis leaves no rounding tail, and the display mesh is moved with the instance',opts,()=>{
 const r=run([],pair(turned([20,10,0],180)));
 assert.equal(r.ok,true,r.refused);
 assert.deepEqual(r.bodies[1].measure.bbox,{min:[10,0,0],max:[20,10,10]});
 // protocol 11 (cad_document_v17.md section 12): the body's display mesh is its part's shared one,
 // moved by the body's motion as the server moves it
 const b=r.bodies[1],m=b.motion;assert.equal(b.mesh,undefined);assert.equal(m.length,4);
 const xs=r.meshes[b.mesh_of].mesh.vertices_mm.map(([x,y,z])=>m[0][0]*x+m[1][0]*y+m[2][0]*z+m[3][0]+0);
 assert.equal(Math.min(...xs),10);assert.equal(Math.max(...xs),20);
});

test('one instance at the identity meshes the PLC of its part document, apart from the qualified names',opts,()=>{
 const p=box();
 const doc={format:'openphysics-cad',version:12,name:'Part',unit:'mm',next_id:40,files:[],workplanes:[],commands:p.commands,
  materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
 const a=run(['--plc','--h-mm=2'],doc),b=run(['--plc','--h-mm=2'],assembly([p],[{id:'inst2',part:'partdef1'}],[fixed('inst2')]));
 assert.equal(a.ok,true,a.refused);assert.equal(b.ok,true,b.refused);
 for(const key of ['vertices_mm','facets','holes','locked','curved','version'])assert.deepEqual(b.plc[key],a.plc[key],key);
 assert.deepEqual(b.plc.tags,a.plc.tags.map(t=>`inst2:${t}`));
});

test('a stored placement that does not satisfy a mate is refused with its residuals',opts,()=>{
 refused(run(['--plc','--h-mm=2'],pair(turned([20.5,0,0]))),'CAD_ASSEMBLY_PLACEMENT',
  {reason:'residual',constraint:'ac91',residual_mm:0.5,residual_deg:0});
 refused(run(['--plc','--h-mm=2'],pair(turned([20,30,0]))),'CAD_ASSEMBLY_PLACEMENT',
  {reason:'residual',constraint:'ac93',residual_mm:30,residual_deg:0});
});

test('a mate with offset 0 whose faces are not found touching is refused as contact',opts,()=>{
 // inst3 at y 30..40: its side `top` lies on the plane x = 10 facing inst2's `right`, every residual 0
 refused(run(['--plc','--h-mm=2'],pair(turned([20,30,0]),determined(20))),'CAD_ASSEMBLY_PLACEMENT',
  {reason:'contact',constraint:'ac91',faces:[F('inst2','side/right'),F('inst3','side/top')]});
});

test('a constraint face of the wrong surface is refused with its surface kind',opts,()=>{
 refused(run(['--plc','--h-mm=2'],pair(undefined,[fixed('inst2'),{id:'ac91',kind:'concentric',faces:[F('inst2','side/right'),F('inst3','side/top')]}])),
  // document::constraints (as Studio's solve) checks the face of the instance the constraint places first
  'CAD_ASSEMBLY_FACE',{constraint:'ac91',face:F('inst3','side/top'),surface:'plane'});
});

test('concentric holes: the axis distance and angle are the residuals',opts,()=>{
 // a block with two 2 mm holes along z at (3, 5) and (7, 5); inst3 stacked on inst2, the holes in line
 const pts=[[3,5],[7,5]];
 const block=part('partdef1',[rect(10,10),extrude(10),{op:'sketch',id:'sketch6',plane:'wp5',points:pts.map(([x,y],i)=>({id:`q${i}`,xy:[x,y]})),
  lines:[],arcs:[],circles:[],constraints:pts.flatMap(([x,y],i)=>[k(`q${i}x`,'coordinate',{point:`q${i}`,axis:'x',value:x}),k(`q${i}y`,'coordinate',{point:`q${i}`,axis:'y',value:y})])},
  {op:'hole',id:'hole7',sketch:'sketch6',body:'body3',diameter:2,depth:'through'}],[{id:'wp5',on_face:'body3/extrude2/sketch1/end',offset:0}]);
 const wall=(i,q)=>`${i}:body3/hole7/sketch6/wall/${q}`;
 const doc=x=>assembly([block],[{id:'inst2',part:'partdef1'},{id:'inst3',part:'partdef1',placement:{translation:[x,0,10]}}],
  [fixed('inst2'),{id:'ac91',kind:'concentric',faces:[wall('inst2','q0'),wall('inst3','q0')]},{id:'ac92',kind:'concentric',faces:[wall('inst2','q1'),wall('inst3','q1')]},
   mate(F('inst2','end'),F('inst3','start'),'ac93')]);
 const r=run(['--plc','--h-mm=2'],doc(0));
 assert.equal(r.ok,true,r.refused);
 assert.equal(r.contacts.length,1);
 assert.ok(Math.abs(r.contacts[0].area_mm2-(100-2*Math.PI))<1e-9,`${r.contacts[0].area_mm2}`);
 const g=row(r,'inst3:body3',wall('inst3','q0')).placed_geometry;
 assert.deepEqual(g.axis_point_mm.slice(0,2),[3,5]);assert.deepEqual(g.axis.map(Math.abs),[0,0,1]);
 refused(run(['--plc','--h-mm=2'],doc(0.25)),'CAD_ASSEMBLY_PLACEMENT',{reason:'residual',constraint:'ac91',residual_mm:0.25,residual_deg:0});
});

test('an assembly that its constraints do not determine is refused before the residuals (document::constraints)',opts,()=>{
 const r=run(['--plc','--h-mm=2'],pair(turned([20.5,0,0]),[fixed('inst2'),mate(F('inst2','side/right'),F('inst3','side/top'))]));
 refused(r,'CAD_ASSEMBLY_CONSTRAINTS');
 assert.equal(r.params.degrees_of_freedom,3);assert.deepEqual(r.params.free.map(f=>f.instance),['inst3']);
 assert.equal(run([],pair(turned([20.5,0,0]),[fixed('inst2')])).ok,true,'an ordinary replay is not refused');
});

test('overlapping instances are refused with both bodies and both instances',opts,()=>{
 refused(run(['--plc','--h-mm=2'],pair(turned([19,0,0]),[fixed('inst2'),fixed('inst3','ac92')])),'CAD_MESH_UNSUPPORTED',
  {reason:'overlap',bodies:['inst2:body3','inst3:body3'],instances:['inst2','inst3']});
});

test('the time estimate F sums each part definition\'s F over its instances (16 holes x 26 instances = 416)',opts,()=>{
 const points=Array.from({length:16},(_,i)=>[5+8*(i%4),5+8*Math.floor(i/4)]);
 const holes={op:'sketch',id:'sketch4',plane:'wp5',points:points.map(([x,y],i)=>({id:`p${i}`,xy:[x,y]})),lines:[],arcs:[],circles:[],
  constraints:points.flatMap(([x,y],i)=>[k(`p${i}x`,'coordinate',{point:`p${i}`,axis:'x',value:x}),k(`p${i}y`,'coordinate',{point:`p${i}`,axis:'y',value:y})])};
 const plate=part('partdef1',[rect(40,40),extrude(2),holes,{op:'hole',id:'hole6',sketch:'sketch4',body:'body3',diameter:1,depth:'through'}],
  [{id:'wp5',on_face:'body3/extrude2/sketch1/end',offset:0}]);
 const doc=n=>assembly([plate],Array.from({length:n},(_,i)=>({id:`inst${i+10}`,part:'partdef1',...(i?{placement:{translation:[50*i,0,0]}}:{})})),
  Array.from({length:n},(_,i)=>fixed(`inst${i+10}`,`ac${i+100}`)));
 refused(run(['--plc','--h-mm=10'],doc(26)),'CAD_MESH_LIMIT',{reason:'time',estimate:416,limit:400});
 const r=run(['--plc','--h-mm=10'],doc(2));
 assert.equal(r.ok,true,r.refused);assert.equal(r.bodies.length,2);
 assert.equal(run([],doc(26)).ok,true,'a replay that is not for meshing is not refused');
});

test('limits, unknown parts and unresolved constraints are refused in the order of section 11',opts,()=>{
 refused(run([],assembly([box()],[],[])),'CAD_ASSEMBLY_LIMIT',{reason:'instances',count:0,limit:64});
 refused(run([],assembly([box()],Array.from({length:65},(_,i)=>({id:`inst${i+10}`,part:'partdef1'})),[])),'CAD_ASSEMBLY_LIMIT',
  {reason:'instances',count:65,limit:64});
 refused(run([],assembly(Array.from({length:33},(_,i)=>box(`partdef${i+10}`)),[{id:'inst2',part:'partdef10'}],[])),'CAD_ASSEMBLY_LIMIT',
  {reason:'parts',count:33,limit:32});
 const r=run([],assembly([box()],[{id:'inst2',part:'partdef9'}],[]));
 refused(r,'CAD_ID_UNKNOWN');assert.equal(r.path,'/instances/0/part');
 const u=pair(undefined,[fixed('inst2'),{...mate(F('inst2','side/right'),F('inst3','side/top')),unresolved:[{face:F('inst3','side/top'),reason:'deleted',candidates:[]}]}]);
 const plc=run(['--plc','--h-mm=2'],u);
 refused(plc,'CAD_UNRESOLVED');assert.equal(plc.path,'/constraints/1/unresolved');
 assert.equal(run([],u).ok,true,'an unresolved constraint does not block an ordinary replay');
});

test('a contact meshes only within the PLC merge distance; a wider gap or a penetration is refused as contact',opts,()=>{
 const both=[fixed('inst2'),fixed('inst3','ac92')];
 // 1e-9 of the 17.3 mm box diagonal is 1.7e-8 mm: 1e-8 either way touches and builds the PLC
 for(const d of [1e-8,-1e-8]){
  const r=run(['--plc','--h-mm=2'],pair(turned([20+d,0,0]),both));
  assert.equal(r.ok,true,`${d}: ${r.refused}`);assert.equal(r.contacts[0].area_mm2,100);
 }
 for(const d of [1e-6,-1e-6,-1e-5])
  refused(run(['--plc','--h-mm=2'],pair(turned([20+d,0,0]),both)),'CAD_MESH_UNSUPPORTED',{reason:'contact',bodies:['inst2:body3','inst3:body3']});
 // a replay that is not for meshing still lists the contact
 assert.equal(run([],pair(turned([20+1e-6,0,0]),both)).contacts.length,1);
});

test('--step-export refuses an assembly and writes nothing',opts,()=>{
 const r=run(['--step-export'],pair());
 refused(r,'CAD_EXPORT',{reason:'assembly'});assert.equal(r.path,'/kind');
 assert.equal(r.step,undefined);
});

test('an overlap is refused before a mate whose faces are not found touching (section 11)',opts,()=>{
 // inst3's mate with offset 0 does not touch (inst3 at y 30..40), and inst4, fixed, overlaps inst2
 const doc=pair(turned([20,30,0]),[...determined(20),fixed('inst4','ac94')]);
 doc.instances.push({id:'inst4',part:'partdef1',placement:{translation:[5,0,0]}});
 refused(run(['--plc','--h-mm=2'],doc),'CAD_MESH_UNSUPPORTED',{reason:'overlap',bodies:['inst2:body3','inst4:body3'],instances:['inst2','inst4']});
 doc.instances[2].placement.translation=[0,50,0];
 refused(run(['--plc','--h-mm=2'],doc),'CAD_ASSEMBLY_PLACEMENT',{reason:'contact',constraint:'ac91',faces:[F('inst2','side/right'),F('inst3','side/top')]});
});

test('256 bodies apart (4 per part definition, 64 instances) build their PLC: 256 regions, no cavity',opts,()=>{
 // four 20 x 10 x 5 mm plates 1 mm apart in y, 64 instances 1 mm apart in z: no contact anywhere
 const plates=[0,1,2,3].flatMap(b=>{
  const s=`sketch${3*b+1}`,e=`extrude${3*b+2}`,body=`body${3*b+3}`;
  // a rectangle's IDs are unique in the part definition: each plate's are prefixed
  const q=`r${b}`,sk=JSON.parse(JSON.stringify(rect(20,10)).replace(/"(id|start|end|point|line)":"([a-z0-9]+)"/g,(m,key,v)=>`"${key}":"${q}${v}"`));
  sk.id=s;
  for(const p of sk.points)p.xy[1]+=11*b;
  sk.constraints.find(c=>c.id===`${q}ay`).value=11*b;
  return [sk,{op:'extrude',id:e,sketch:s,body,operation:'new',depth:5,flip:false}];
 });
  const doc=assembly([part('partdef1',plates)],Array.from({length:64},(_,i)=>({id:`inst${i+100}`,part:'partdef1',...(i?{placement:{translation:[0,0,6*i]}}:{})})),
  Array.from({length:64},(_,i)=>fixed(`inst${i+100}`,`ac${i+300}`)));
 const t0=Date.now(),r=run(['--plc','--h-mm=2'],doc),seconds=(Date.now()-t0)/1000;
 assert.equal(r.ok,true,r.refused);
 assert.equal(r.bodies.length,256);assert.deepEqual(r.contacts,[]);
 assert.equal(r.plc.regions.length,256);assert.deepEqual(r.plc.holes,[]);
 console.log(`256 bodies apart: --plc in ${seconds.toFixed(1)} s`);
});
