// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The worker's STEP requests of protocol 7 (CAD document version 7, sections 4, 9 and 10; version 8 section 8):
// --step-export writes the replayed bodies as one AP242 file, and --step-list reads a file back and
// lists its solids. Expected measures come from the worker's own model reply of the same document,
// which the stage 3 corpus checks against closed forms. Skipped without OPENPHYSICS_CAD_WORKER; a
// skip is not a pass.
const test=require('node:test'),assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process'),crypto=require('node:crypto');
const WORKER=process.env.OPENPHYSICS_CAD_WORKER,opts={skip:!WORKER&&'OPENPHYSICS_CAD_WORKER is not set'};
const CORPUS=require('./cad_parametric_cases.json');

function run(args,input){
 const job=spawnSync(WORKER,args,{input:JSON.stringify(input),encoding:'utf8',timeout:120000,maxBuffer:1<<28});
 assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
}
const list=text=>run(['--step-list'],{protocol:7,text});
const near=(a,b,what)=>assert.ok(Math.abs(a-b)<=1e-9*Math.max(1,Math.abs(b)),`${what}: ${a} vs ${b}`);

// Two boxes, the second standing on the first (two bodies in one model).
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
const twoBoxes={format:'openphysics-cad',version:5,name:'Two boxes',unit:'mm',next_id:100,
 workplanes:[{id:'wp9',origin:[0,0,5],x_axis:[1,0,0],normal:[0,0,1]}],conditions:[],
 commands:[rect('sketch1','XY',0,0,20,10,'a'),extrude('extrude2','sketch1','body3',5),rect('sketch4','wp9',5,2,6,4,'b'),extrude('extrude5','sketch4','body6',3)]};

test('an export is AP242 with one solid per body and every referenced face named, the same bytes every time',opts,()=>{
 for(const [name,doc] of [['plate_hole',CORPUS.fixtures.plate_hole],['boss_join',CORPUS.fixtures.boss_join],['two boxes',twoBoxes]]){
  const model=run([],doc);assert.ok(model.ok,name);
  const out=run(['--step-export'],doc);assert.ok(out.ok,`${name}: ${out.refused}`);
  assert.equal(out.sha256,crypto.createHash('sha256').update(out.text,'utf8').digest('hex'),`${name}: sha256`);
  assert.equal(out.bytes,Buffer.byteLength(out.text,'utf8'),`${name}: bytes`);
  assert.equal(run(['--step-export'],doc).text,out.text,`${name}: the same bytes twice`);
  assert.match(out.text,/FILE_SCHEMA\(\('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF/);
  assert.match(out.text,/FILE_NAME\('[^']*','',/,`${name}: no time stamp`);
  assert.equal((out.text.match(/=PRODUCT\(/g)||[]).length,1,`${name}: one product`);
  const solids=[...out.text.matchAll(/=MANIFOLD_SOLID_BREP\('([^']*)'/g)].map(m=>m[1]);
  assert.deepEqual(solids,model.bodies.map(b=>b.id),`${name}: one solid per body, named by its ID`);
  assert.doesNotMatch(out.text,/VOLUME_MEASURE|AREA_MEASURE|validation/i,`${name}: no validation properties`);
  const names=[...out.text.matchAll(/=ADVANCED_FACE\('([^']*)'/g)].map(m=>m[1]);
  const refs=model.bodies.flatMap(b=>b.face_table.map(f=>f.reference??''));
  assert.deepEqual(names.slice().sort(),refs.slice().sort(),`${name}: each face named by its reference, else no name`);
 }
});

test('listing an exported file gives back each body: closed, its faces, its measures',opts,()=>{
 for(const [name,doc] of [['plate_hole',CORPUS.fixtures.plate_hole],['two boxes',twoBoxes]]){
  const model=run([],doc),text=run(['--step-export'],doc).text,r=list(text);
  assert.ok(r.ok,`${name}: ${r.refused}`);assert.equal(r.protocol,7);
  assert.match(r.schema,/^AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF/);assert.equal(r.system,'SolidCraft');
  assert.equal(r.solids.length,model.bodies.length,name);
  const items=new Set();
  r.solids.forEach((s,i)=>{
   const b=model.bodies[i];
   assert.equal(s.name,b.id);assert.equal(s.closed,true);assert.equal(s.faces,b.face_table.length);assert.equal(s.file_faces,s.faces);
   assert.ok(Number.isSafeInteger(s.item)&&s.item>0&&!items.has(s.item),`${name}: item ${s.item}`);items.add(s.item);
   // one product holds every body: the path from the roots is [0] and its name is the model's
   assert.deepEqual(s.occurrence,[0]);assert.deepEqual(s.names,[doc.name]);
   near(s.measure.volume,b.measure.volume,`${name} ${b.id} volume`);near(s.measure.area,b.measure.area,`${name} ${b.id} area`);
   for(const end of ['min','max'])for(let a=0;a<3;a++)near(s.measure.bbox[end][a],b.measure.bbox[end][a],`${name} ${b.id} box`);
   assert.equal(s.validation,null);
  });
 }
});

test('a solid whose shell lacks a face is listed as not closed, with the faces read and in the file',opts,()=>{
 const text=run(['--step-export'],CORPUS.fixtures.plate_hole).text;
 const open=text.replace(/(=CLOSED_SHELL\('[^']*',\()#\d+,/,'$1');
 assert.notEqual(open,text);
 const r=list(open);assert.ok(r.ok,r.refused);
 const [s]=r.solids;
 assert.equal(s.closed,false);assert.equal(s.faces,6);assert.equal(s.file_faces,6);
 assert.ok(r.warnings.some(w=>/not closed/.test(w)),r.warnings.join('; '));
});

test('--step-list refuses what is not a STEP file, a file without a solid and a request of another protocol',opts,()=>{
 const read=list('not a STEP file');
 assert.equal(read.code,'CAD_IMPORT');assert.equal(read.params.reason,'read');assert.ok(read.params.message.length>0);
 const empty=list('ISO-10303-21;\nHEADER;\nFILE_SCHEMA((\'AUTOMOTIVE_DESIGN\'));\nENDSEC;\nDATA;\nENDSEC;\nEND-ISO-10303-21;\n');
 assert.equal(empty.code,'CAD_IMPORT');assert.equal(empty.params.reason,'empty');
 assert.equal(run(['--step-list'],{protocol:5,text:'x'}).code,'CAD_WORKER');
 const extra=run(['--step-list'],{protocol:7,text:'x',name:'a.step'});
 assert.equal(extra.code,'CAD_SCHEMA');assert.equal(extra.path,'/name');
 assert.equal(spawnSync(WORKER,['--step-list','--x'],{input:'{}',encoding:'utf8'}).stdout.includes('CAD_WORKER'),true);
});

test('--step-export refuses a model without a body and passes on the replay\'s own refusal',opts,()=>{
 const none={...twoBoxes,commands:[]};
 const r=run(['--step-export'],none);
 assert.equal(r.code,'CAD_EXPORT');assert.equal(r.params.reason,'empty');
 const bad=run(['--step-export'],{...twoBoxes,unit:'furlong'});
 assert.equal(bad.ok,false);assert.notEqual(bad.code,'CAD_EXPORT');
});
