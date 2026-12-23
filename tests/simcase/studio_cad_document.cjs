// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
test('CAD session stores driving dimensions, ordered operations and stable entity references',async()=>{
 const {rectangleDocument,editCad,cadDimensions}=await import(root+'workspace-cad-document.mjs');
 const {readModel3dSession,writeModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 const base=rectangleDocument(),changed=editCad(base,[['width',25]],8);
 const again=editCad(changed,[['width',20]],5);
 const file=JSON.parse(writeModel3dSession(again));
 assert.deepEqual(readModel3dSession(file).document,again);
 assert.equal(cadDimensions(again).get('width'),20);assert.equal(cadDimensions(changed).get('width'),25);
 // version 4 edits dimensions in place: editing back restores the document exactly
 assert.deepEqual(again,base);assert.ok(changed.commands.every(c=>c.op!=='set_dimension'));
 assert.equal(changed.commands[0].constraints.find(r=>r.id==='width').value,25);assert.equal(changed.commands[1].depth,8);
 assert.throws(()=>readModel3dSession({...file,document:{...again,version:3}}),/unsupported CAD/);
 assert.throws(()=>writeModel3dSession(again,null,[{}]),/cannot contain/);
});

test('native replay of a saved session preserves the measured B-rep and refuses broken commands',
 {skip:!process.env.OPENPHYSICS_CAD_WORKER},async()=>{
 const {spawnSync}=require('node:child_process');
 const {rectangleDocument,editCad}=await import(root+'workspace-cad-document.mjs');
 const {readModel3dSession,writeModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 function replay(doc){
  const result=spawnSync(process.env.OPENPHYSICS_CAD_WORKER,[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
  assert.equal(result.status,0,result.stderr);
  return JSON.parse(result.stdout);
 }
 const baseline=rectangleDocument(),before=replay(baseline);
 assert.equal(before.ok,true);assert.equal(before.sketches.sketch1.degrees_of_freedom,0);
 assert.equal(before.bodies[0].measure.faces,6);assert.equal(before.bodies[0].measure.volume,1000);
 const restored=readModel3dSession(JSON.parse(writeModel3dSession(baseline))).document;
 assert.deepEqual(replay(restored),before);
 assert.equal(replay(editCad(restored,[['width',25]],8)).bodies[0].measure.volume,2000);
 const bad=structuredClone(restored);bad.commands[0].lines.pop();
 assert.equal(replay(bad).ok,false);
 const missing=structuredClone(restored);missing.commands[1].sketch='missing';
 assert.equal(replay(missing).ok,false);
 const wrong=structuredClone(restored);wrong.commands[0].constraints.push({id:'another',kind:'length',line:'bottom',value:25});
 assert.equal(replay(wrong).ok,false);
});

test('blank, drawn, extruded and resized documents have separate history entries',async()=>{
 const {blankCadDocument,drawCadRectangle,extrudeCad,editCad}=await import(root+'workspace-cad-document.mjs');
 const {Model3dHistory}=await import(root+'workspace-model3d.mjs');
 const {writeModel3dSession,readModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 const blank=blankCadDocument(),history=new Model3dHistory(blank);
 assert.throws(()=>drawCadRectangle(blank,[2,3],[2,8]));
 const drawn=drawCadRectangle(blank,[3,4],[-17,-6]),solid=extrudeCad(drawn,5);
 assert.equal(drawn.commands[0].constraints[0].kind,'fixed');
 const changed=editCad(solid,[['width',25]],5);
 for(const doc of [blank,drawn,solid,changed])assert.deepEqual(readModel3dSession(JSON.parse(writeModel3dSession(doc))).document,doc);
 for(const doc of [drawn,solid,changed])assert.ok(history.record(doc));
 for(const doc of [solid,drawn,blank])assert.deepEqual(history.undo(),doc);
 for(const doc of [drawn,solid,changed])assert.deepEqual(history.redo(),doc);
});

test('native replay keeps the picked corner and drawing direction across sketch edits',
 {skip:!process.env.OPENPHYSICS_CAD_WORKER},async()=>{
 const {spawnSync}=require('node:child_process');
 const {blankCadDocument,drawCadRectangle,extrudeCad,editCad}=await import(root+'workspace-cad-document.mjs');
 function replay(doc){
  const job=spawnSync(process.env.OPENPHYSICS_CAD_WORKER,[],{input:JSON.stringify(doc),encoding:'utf8',timeout:20000});
  assert.equal(job.status,0,job.stderr);const result=JSON.parse(job.stdout);
  assert.ok(result.ok,result.refused);return result;
 }
 const blank={...blankCadDocument(),unit:'m'};assert.equal(replay(blank).stage,'empty');
 const drawn=drawCadRectangle(blank,[.003,.004],[-.017,-.006]);
 const sketch=replay(editCad(drawn,[['width',.025]]));
 assert.equal(sketch.stage,'sketch');assert.equal(sketch.closed_profiles,1);
 assert.equal(sketch.degrees_of_freedom,0);assert.equal(sketch.area_mm2,250);
 assert.deepEqual(sketch.lines_mm[0],[[3,4],[-22,4]]);
 const solid=replay(extrudeCad(editCad(drawn,[['width',.025]]),.005));
 assert.deepEqual(solid.bodies[0].measure.bbox,{min:[-22,-6,0],max:[3,4,5]});
 assert.equal(solid.bodies[0].measure.faces,6);assert.equal(solid.bodies[0].measure.volume,1250);
 const origin=drawCadRectangle(blank,[0,0],[.020,-.010]);
 assert.equal(origin.commands[0].constraints[0].kind,'origin');
 assert.equal(replay(extrudeCad(origin,.005)).bodies[0].measure.volume,1000);
});

test('fixed temperatures resolve from extrusion history after reordering and reversing sketch lines',
 {skip:!process.env.OPENPHYSICS_CAD_WORKER},async()=>{
 const {spawnSync}=require('node:child_process');
 const {drawCadRectangle,blankCadDocument,extrudeCad,setCadTemperature,editCad}=await import(root+'workspace-cad-document.mjs');
 const {writeModel3dSession,readModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 const solid=extrudeCad(drawCadRectangle(blankCadDocument(),[3,4],[-17,-6]),5);
 const sketch=solid.commands[0],extrusion=solid.commands[1];
 sketch.lines[0].id='edge.A';for(const c of sketch.constraints)if(c.line==='bottom')c.line='edge.A';
 const prefix=[extrusion.body,extrusion.id,sketch.id,''].join('/'),side=prefix+'side/edge.A';
 const doc=setCadTemperature(setCadTemperature(solid,side,307),prefix+'end',320);
 function replay(d){
  const job=spawnSync(process.env.OPENPHYSICS_CAD_WORKER,[],{encoding:'utf8',input:JSON.stringify(d)});
  assert.equal(job.status,0,job.stderr);return JSON.parse(job.stdout);
 }
 assert.equal(doc.version,16);
 assert.deepEqual(readModel3dSession(JSON.parse(writeModel3dSession(doc))).document,doc);
 const edited=editCad(doc,[['width',25]],8);
 edited.commands[0].lines.reverse();
 for(const l of edited.commands[0].lines)[l.start,l.end]=[l.end,l.start];
 for(const [d,z,area] of [[doc,5,100],[edited,8,200]]){
  const r=replay(d);assert.ok(r.ok,r.refused);
  assert.deepEqual(r.prescribed_temperature,{[side]:'307 K',[prefix+'end']:'320 K'});
  const table=new Map(r.bodies[0].face_table.map(f=>[f.reference,f]));assert.equal(table.size,6);
  assert.equal(table.get(side).area_mm2,area);assert.equal(table.get(side).kelvin,307);
  assert.ok(Math.abs(table.get(side).centroid_mm[1]-4)<1e-9);
  assert.equal(table.get(prefix+'end').kelvin,320);assert.ok(Math.abs(table.get(prefix+'end').centroid_mm[2]-z)<1e-12);
  assert.equal(table.get(prefix+'start').kelvin,null);
 }
 const bare=setCadTemperature(setCadTemperature(doc,side,null),prefix+'end',null);
 // removing every condition restores the document; next_id stays advanced so no ID is reused
 assert.deepEqual({...bare,next_id:solid.next_id},solid);assert.ok(bare.next_id>solid.next_id);
 assert.equal(setCadTemperature(doc,side,307),doc);
 const bad=(d,msg)=>{const r=replay(d);assert.equal(r.ok,false);assert.match(r.refused,msg);};
 bad(setCadTemperature(doc,prefix+'side/gone',300),/does not resolve/);
 const twice={...doc,conditions:[...doc.conditions,{...doc.conditions[0],id:'bc99'}]};
 assert.deepEqual((({ok,code,path})=>({ok,code,path}))(replay(twice)),{ok:false,code:'CAD_CONDITION_OVERLAP',path:'/conditions/2/faces/0'});
 bad(setCadTemperature(doc,side,0),/between/);
 // the same model as a version 1 file: the commands without the keys that version 5 adds
 const v1Commands=doc.commands.map(({arcs,circles,operation,flip,...c})=>c);
 const legacy={format:'openphysics-cad',version:1,name:doc.name,unit:doc.unit,commands:v1Commands,
  fixed_temperatures:[{face:side,kelvin:307}]};
 bad(legacy,/Invalid CAD boundary condition/);assert.ok(replay({...legacy,version:2}).ok);
 bad({...doc,commands:[]},/requires a solid/);
});

test('CAD heat histories preserve each input and refuse incompatible or incomplete saved results',async()=>{
 const {rectangleDocument,editCad,setCadTemperature}=await import(root+'workspace-cad-document.mjs');
 const {readModel3dSession,writeModel3dSession}=await import(root+'workspace-model3d-session.mjs');
 const {valuesOnlyRecord}=await import(root+'workspace-model3d-recovery.mjs');
 const start='body1/extrude1/sketch1/start',end='body1/extrude1/sketch1/end';
 const five=setCadTemperature(setCadTemperature(rectangleDocument(),start,300),end,320);
 const eight=editCad(five,[],8);
 // a version 1 or 2 record embeds the version 5 document it was made from (cad_document_v6.md
 // section 11): the document of the current version without its empty version 6, 7 and 10 lists
 const asSaved=({files,materials,bodies,interfaces,studies,...doc})=>({...doc,version:5});
 const summary=(doc,L)=>({result:'cad-steady-heat-v1',run:'run-'+L,mesh_key:'a'.repeat(64),document:asSaved(doc),
  settings:{h_mm:2,conductivity:10},mesh:{nodes:8,tetrahedra:6},maps:'not kept',
  values:{centre_k:310,centre_mm:[10,5,L/2],minimum_k:300,maximum_k:320,balance_w:0,outward_w:{[start]:40/L,[end]:-40/L}}});
 const a=summary(five,5),b=summary(eight,8);
 const file=JSON.parse(writeModel3dSession(eight,null,[a,b]));
 assert.equal(file.version,2);assert.deepEqual(readModel3dSession(file).runs,[a,b]);
 assert.deepEqual(valuesOnlyRecord({...a,maps:'kept',field:{},surface:{}}),a);
 const heated={...a,result:'cad-steady-heat-v2',settings:{...a.settings,heat_source_density:8e6},
  values:{...a.values,centre_k:312.4,outward_w:{[start]:12,[end]:-4},generated_w:8}};
 const mixed=JSON.parse(writeModel3dSession(five,null,[a,heated]));
 assert.deepEqual(readModel3dSession(mixed).runs,[a,heated]);
 assert.deepEqual(valuesOnlyRecord({...heated,maps:'kept',field:{},surface:{}}),heated);
 assert.throws(()=>writeModel3dSession(five,null,[{...heated,settings:a.settings}]),/incompatible/);
 assert.throws(()=>writeModel3dSession(five,null,[{...heated,result:a.result}]),/incompatible/);
 assert.throws(()=>readModel3dSession({...file,version:1}),/version 2/);
 assert.throws(()=>readModel3dSession({...file,runs:[{...a,maps:'kept'}]}),/Invalid CAD heat record/);
 assert.throws(()=>writeModel3dSession(eight,null,[{...a,values:{...a.values,outward_w:{[start]:8}}}]),/incompatible/);
});
