// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Worker-level checks of the version 5 features and face sources (CAD document contract version 5,
// sections 6, 7 and 10) on the real SolidCore worker. Every test needs OPENPHYSICS_CAD_WORKER and
// is skipped without it; a skip is not a pass. The acceptance corpus (cad_parametric_cases.json)
// holds the independent expected values; these tests pin the worker's refusals, reply shape and
// naming rules, including the contacts that the corpus does not register yet.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),{spawnSync}=require('node:child_process');
const CORPUS=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_parametric_cases.json'),'utf8'));
const worker=process.env.OPENPHYSICS_CAD_WORKER,skip=!worker&&'OPENPHYSICS_CAD_WORKER is not set';

function replay(doc,plc=false){
 const job=spawnSync(worker,plc?['--plc']:[],{input:JSON.stringify(doc),encoding:'utf8',timeout:60000});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}
const fixture=name=>structuredClone(CORPUS.fixtures[name]);

/** A fully dimensioned axis-aligned rectangle sketch at (x, y) of size w × h on the XY plane. */
function rect(id,p,[x,y],[w,h]){
 const pt=(n,xy)=>({id:p+n,xy}),line=(n,s,e)=>({id:p+n,start:p+s,end:p+e});
 return {op:'sketch',id,plane:'XY',points:[pt('a',[x,y]),pt('b',[x+w,y]),pt('c',[x+w,y+h]),pt('d',[x,y+h])],
  lines:[line('bottom','a','b'),line('right','b','c'),line('top','c','d'),line('left','d','a')],arcs:[],circles:[],
  constraints:[{id:p+'x0',kind:'coordinate',point:p+'a',axis:'x',value:x},{id:p+'y0',kind:'coordinate',point:p+'a',axis:'y',value:y},
   ...['bottom','right','top','left'].map((l,i)=>({id:p+'k-'+l,kind:i%2?'vertical':'horizontal',line:p+l})),
   {id:p+'w',kind:'length',line:p+'bottom',value:w},{id:p+'h',kind:'length',line:p+'right',value:h}]};
}
const extrude=(id,sketch,body,operation,depth,flip=false)=>({op:'extrude',id,sketch,body,operation,depth,flip});
const doc=(commands,conditions=[])=>({format:'openphysics-cad',version:5,name:'Part',unit:'mm',next_id:100,
 workplanes:[],commands,conditions});
/** The plate 0..20 × 0..10 × 0..5 as body3, then the given commands. */
const plate=(...more)=>doc([rect('sketch1','',[0,0],[20,10]),extrude('extrude2','sketch1','body3','new',5),...more]);
const faces=reply=>reply.bodies.flatMap(b=>b.face_table.map(f=>({...f,body:b.id})));
const refs=reply=>faces(reply).map(f=>f.reference).filter(Boolean).sort();
const refused=(reply,code,reason)=>{
 assert.equal(reply.ok,false,JSON.stringify(reply).slice(0,200));
 assert.equal(reply.code,code,reply.refused);
 if(reason)assert.equal(reply.params?.reason,reason,reply.refused);
};

test('protocol 5 reply: bodies with measure, face table (surface kinds) and mesh; no top-level body fields',{skip},()=>{
 const reply=replay(plate());
 assert.equal(reply.ok,true,reply.refused);assert.equal(reply.protocol,5);
 for(const key of ['body','measure','face_table','mesh'])assert.ok(!(key in reply),key);
 assert.equal(reply.bodies.length,1);
 const [b]=reply.bodies;
 assert.equal(b.id,'body3');assert.equal(b.measure.volume,1000);
 assert.equal(b.face_table.length,6);
 assert.ok(b.face_table.every(f=>f.surface==='plane'&&f.reference));
 assert.ok(b.mesh.owners.every(i=>b.face_table.some(f=>f.index===i)));
 assert.deepEqual(reply.unresolved_sources,[]);
});

test('join, cut and intersect extrusions keep the body and name their faces through the history',{skip},()=>{
 const R='body3/extrude5/sketch4/',P='body3/extrude2/sketch1/';
 // Join an edge-adjacent box: coplanar faces merge and lose their references, the shared sides vanish.
 const joined=replay(plate(rect('sketch4','e-',[20,0],[10,10]),extrude('extrude5','sketch4','body3','join',5)));
 assert.equal(joined.ok,true,joined.refused);
 assert.equal(joined.bodies.length,1);assert.equal(joined.bodies[0].measure.volume,1500);
 assert.deepEqual(refs(joined),[P+'side/left',R+'side/e-right']);
 const merged=faces(joined).filter(f=>!f.reference);
 assert.equal(merged.length,4);assert.ok(merged.every(f=>f.sources.length===2));
 assert.ok(joined.unresolved_sources.includes('sketch1/line/right'));
 // A strip cut across the start cap splits it: both pieces carry its source and have no reference.
 const strip=replay(plate(rect('sketch4','s-',[8,-5],[4,20]),extrude('extrude5','sketch4','body3','cut',2)));
 assert.equal(strip.ok,true,strip.refused);assert.equal(strip.bodies[0].measure.volume,920);
 assert.deepEqual(faces(strip).filter(f=>f.sources.includes('extrude2/cap/start')).map(f=>f.reference),[null,null]);
 assert.ok(refs(strip).includes(R+'end'));
 // Intersect: faces on coincident faces of both operands come from the `body` operand (one source).
 const both=replay(plate(rect('sketch4','i-',[10,5],[20,20]),extrude('extrude5','sketch4','body3','intersect',5)));
 assert.equal(both.ok,true,both.refused);assert.equal(both.bodies[0].measure.volume,250);
 assert.ok(refs(both).includes(P+'start')&&refs(both).includes(P+'end'));
});

test('a flipped extrusion keeps start on the sketch plane and end at the depth',{skip},()=>{
 const reply=replay(doc([rect('sketch1','',[0,0],[20,10]),extrude('extrude2','sketch1','body3','new',5,true)]));
 assert.equal(reply.ok,true,reply.refused);
 const at=r=>faces(reply).find(f=>f.reference==='body3/extrude2/sketch1/'+r).centroid_mm[2];
 assert.equal(at('start'),0);assert.equal(at('end'),-5);
});

test('revolves turn right-handed about their axis, clockwise when flipped',{skip},()=>{
 // A quarter turn of a rectangle at x = 10..15 about +y ends at -z, flipped at +z (contract section 6).
 const turn=flip=>{const d=fixture('tube_sector');d.commands[1].flip=flip;return replay(d);};
 for(const [flip,z] of [[false,-12.5],[true,12.5]]){
  const r=turn(flip);assert.equal(r.ok,true,r.refused);
  const end=faces(r).find(f=>f.reference==='body3/revolve2/sketch1/end').centroid_mm;
  assert.ok(Math.abs(end[0])<1e-9&&Math.abs(end[2]-z)<1e-9,`flip ${flip}: end at ${end}`);
  assert.ok(Math.abs(r.bodies[0].measure.volume-250*Math.PI)<=1e-6*250*Math.PI);
 }
 // An axis that is not a construction line, and a profile across the axis, are refused.
 const line=fixture('tube_sector');line.commands[1].axis='inner';
 refused(replay(line),'CAD_REVOLVE','axis');
 const across=fixture('tube_sector');across.commands[1].axis='x';
 const r=replay(across);assert.equal(r.ok,true,'the profile touches the x axis along its bottom line: allowed');
});

test('a revolve about a construction line follows the line\'s direction: reversing it mirrors the solid',{skip},()=>{
 // The tube sector's profile turned about a construction line on the y axis, drawn upward and
 // then downward (contract section 6: the axis is directed from start to end).
 const about=(up,flip)=>{
  const d=fixture('tube_sector'),sk=d.commands[0];
  sk.points.push({id:'q0',xy:[0.2,-0.3]},{id:'q1',xy:[-0.1,7.6]});
  sk.lines.push({id:'axis',start:up?'q0':'q1',end:up?'q1':'q0',construction:true});
  sk.constraints.push({id:'q0x',kind:'coordinate',point:'q0',axis:'x',value:0},{id:'q0y',kind:'coordinate',point:'q0',axis:'y',value:0},
   {id:'q1x',kind:'coordinate',point:'q1',axis:'x',value:0},{id:'q1y',kind:'coordinate',point:'q1',axis:'y',value:8});
  Object.assign(d.commands[1],{axis:'axis',flip});
  const r=replay(d);assert.equal(r.ok,true,r.refused);
  return faces(r).find(f=>f.reference==='body3/revolve2/sketch1/end').centroid_mm;
 };
 // Upward is the y axis: as for axis "y", the end lies at z = -12.5; downward mirrors it to +12.5.
 for(const [up,flip,z] of [[true,false,-12.5],[false,false,12.5],[true,true,12.5],[false,true,-12.5]]){
  const end=about(up,flip);
  assert.ok(Math.abs(end[0])<1e-9&&Math.abs(end[2]-z)<1e-9,`axis ${up?'up':'down'}, flip ${flip}: end at ${end}`);
 }
});

test('refusal reasons: empty, disconnected, apart and the four contacts of contract section 6',{skip},()=>{
 const tool=(op,[x,y],[w,h],depth)=>plate(rect('sketch4','t-',[x,y],[w,h]),extrude('extrude5','sketch4','body3',op,depth));
 refused(replay(tool('cut',[-5,-5],[30,20],5)),'CAD_BOOLEAN','empty');
 refused(replay(tool('cut',[8,-5],[4,20],5)),'CAD_BOOLEAN','disconnected');
 refused(replay(tool('cut',[100,100],[10,10],5)),'CAD_BOOLEAN','apart');
 refused(replay(tool('join',[100,100],[10,10],5)),'CAD_BOOLEAN','disconnected');
 // Face contact: a cut or intersection that only touches is apart; a join merges into one body.
 refused(replay(tool('cut',[20,0],[10,10],5)),'CAD_BOOLEAN','apart');
 refused(replay(tool('intersect',[20,0],[10,10],5)),'CAD_BOOLEAN','apart');
 const merged=replay(tool('join',[20,0],[10,10],5));
 assert.equal(merged.ok,true,merged.refused);assert.equal(merged.bodies.length,1);
 // Edge contact only: a cut is apart, a join falls into two pieces.
 refused(replay(tool('cut',[20,10],[10,10],5)),'CAD_BOOLEAN','apart');
 refused(replay(tool('join',[20,10],[10,10],5)),'CAD_BOOLEAN','disconnected');
});

test('booleans consume their tools and move their faces to the target body',{skip},()=>{
 const two=fixture('two_boxes');
 const union=replay(fixture('boolean_union'));
 assert.equal(union.ok,true,union.refused);
 assert.deepEqual(union.bodies.map(b=>b.id),['body3']);
 assert.equal(union.bodies[0].face_table.length,10);
 assert.ok(refs(union).every(r=>r.startsWith('body3/')));
 assert.equal(replay(two).bodies.length,2);
});

test('section 10: the meshing class is refused with the first reason, after unresolved conditions',{skip},()=>{
 // Version 6 drops bodies, curved and inner_loop (contract v6 section 8). Until curved faces are
 // sampled, the first face that is not planar (body, then face-table order) is refused as surface.
 const reason=d=>{const r=replay(d,true);refused(r,'CAD_MESH_UNSUPPORTED');return [r.params.reason,r.params.face];};
 assert.deepEqual(reason(fixture('cylinder')),['surface','body3/extrude2/sketch1/side/rim']);
 assert.deepEqual(reason(fixture('plate_hole')),['surface','body3/hole7/sketch5/wall/p6']);
 assert.deepEqual(reason(fixture('sector_on_cap')),['surface','body3/revolve2/sketch1/side/outer']);
 // Version 6 meshes several bodies and faces with holes (contract v6 section 8, stage 4 cases A2,
 // A5): stacked (two bodies apart) and pocket (faces with a hole) mesh like the single-loop models.
 for(const name of ['plate','boolean_cut','joined','stacked','pocket']){
  const r=replay(fixture(name),true);assert.equal(r.ok,true,`${name}: ${r.refused}`);
  assert.equal(r.plc.version,2,name);
  // Each face is one facet (no body touches another here), tagged with its reference; a face
  // without a reference meshes under an internal tag that is never a reference.
  const tags=r.bodies.flatMap(b=>b.face_table.map((f,n)=>f.reference??`?${b.id}/${n}`));
  assert.deepEqual([...r.plc.tags].sort(),tags.sort(),name);
  assert.equal(r.plc.regions.length,r.bodies.length,name);
 }
 assert.equal(replay(fixture('pocket'),true).plc.facets.filter(f=>f.length===2).length,1,'pocket: one face with a hole');
});

test('a condition that names faces still needs a solid; one with unresolved items only does not',{skip},()=>{
 // A condition naming faces in a document without a solid is refused as before (the same code and
 // message as the version 4 worker), for a version 4 and a version 5 document.
 const v4=fixture('v4_plate_caps');v4.commands=v4.commands.filter(c=>c.op==='sketch');
 const sketchOnly=()=>{const d=fixture('plate');d.commands=d.commands.filter(c=>c.op==='sketch');return d;};
 const v5=sketchOnly();
 v5.conditions=[{id:'bc90',kind:'fixed_temperature',kelvin:300,faces:['body3/extrude2/sketch1/start'],unresolved:[]}];
 for(const d of [v4,v5])assert.deepEqual(replay(d),{ok:false,code:'CAD_REPLAY',refused:'A CAD boundary condition requires a solid'});
 // After its extrusion is deleted (case F6), a condition holds unresolved items only: the document
 // replays, and meshing it is CAD_UNRESOLVED first (contract section 10).
 const left=sketchOnly();
 left.conditions=[{id:'bc90',kind:'fixed_temperature',kelvin:300,faces:[],
  unresolved:[{face:'body3/extrude2/sketch1/start',reason:'deleted',candidates:[]}]}];
 assert.equal(replay(left).ok,true);
 const mesh=replay(left,true);
 assert.deepEqual([mesh.ok,mesh.code,mesh.path],[false,'CAD_UNRESOLVED','/conditions/0/unresolved']);
});
