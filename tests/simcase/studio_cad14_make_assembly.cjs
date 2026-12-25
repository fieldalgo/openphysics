// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Starting an assembly from a part document (cad_document_v13.md section 8, version 16 sections 18.1 and 27.3): a
// structural study's `bodies` are qualified by the new instance as every other body reference is.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,A;
test.before(async()=>{S=await import(root+'workspace-cad-schema.mjs');A=await import(root+'workspace-cad-assembly.mjs');});
const fixture=()=>S.readCadDocument(JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8')));
/** A part document of the fixture's plate with an elastic material and a structural study of body3 alone. */
function plate(){
 const p=fixture().parts[0];
 return {format:'openphysics-cad',version:S.CAD_DOCUMENT_VERSION,name:'Plate',unit:'mm',next_id:12,files:[],workplanes:[],commands:p.commands,
  materials:[{id:'mat4',name:'Steel',thermal_conductivity:45,young_modulus:2e11,poisson_ratio:0.3}],bodies:[{body:'body3',material:'mat4'}],interfaces:[],
  conditions:[{id:'bc5',kind:'fixed',faces:['body3/extrude2/sketch1/start'],unresolved:[]}],
  studies:[{id:'study6',name:'Load',kind:'structural',bodies:['body3']}]};
}

test('a part whose structural study lists its bodies becomes an assembly, the bodies qualified by the instance',()=>{
 const part=S.validateCadDocument(plate()),before=JSON.stringify(part);
 const doc=A.makeCadAssembly(part);
 assert.equal(JSON.stringify(part),before,'the part document is unchanged');
 assert.deepEqual(doc.instances,[{id:'inst13',part:'partdef12'}]);
 assert.deepEqual(doc.studies,[{id:'study6',name:'Load',kind:'structural',bodies:['inst13:body3']}]);
 assert.deepEqual(doc.bodies,[{body:'inst13:body3',material:'mat4'}]);
 // the study's keys keep their order
 assert.deepEqual(Object.keys(doc.studies[0]),Object.keys(part.studies[0]));
});

test('a study without bodies is unchanged by the conversion',()=>{
 const p=plate();delete p.studies[0].bodies;
 assert.deepEqual(A.makeCadAssembly(S.validateCadDocument(p)).studies,[{id:'study6',name:'Load',kind:'structural'}]);
});
