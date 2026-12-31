// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 16 (cad_document_v16.md sections 4.1 and 11): an import's display `name` and
// `appearance` as Studio's reader takes them, and a saved run that stays current when only they change.
// The same documents read alike in the worker, with the same codes and paths, in
// test_studio_cad_upgrade.py::test_a_version_16_import_name_and_appearance_read_alike.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,M,D;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');M=await import(root+'workspace-cad-materials.mjs');
 D=await import(root+'workspace-cad-sha256.mjs');
});
const TEXT='ISO-10303-21;\r\nHEADER;\r\nENDSEC;\r\nDATA;\r\n#187=MANIFOLD_SOLID_BREP(\'\',#188);\r\nENDSEC;\r\nEND-ISO-10303-21;\r\n';
/** A part document of one import of a hand-written STEP text, with the given extra import keys. */
function imported(extra={},version=16){
 const {sha256,bytes}=D.textDigest(TEXT);
 return {format:'openphysics-cad',version,name:'Bracket',unit:'mm',next_id:5,
  files:[{id:'file1',name:'bracket.step',sha256,bytes,text:TEXT}],workplanes:[],
  commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:187,occurrence:[0,1],...extra}],
  materials:[{id:'mat4',name:'Aluminium',thermal_conductivity:167}],bodies:[{body:'body3',material:'mat4'}],
  interfaces:[],conditions:[],studies:[]};
}
const refusal=(doc,code,path)=>assert.throws(()=>S.readCadDocument(doc),e=>e.code===code&&e.path===path,`${code} at ${path}`);

test('a version 16 import keeps its name and appearance as written; the keys are optional',()=>{
 assert.equal(S.CAD_DOCUMENT_VERSION,17);
 assert.deepEqual(S.CAD_IMPORT_DISPLAY_KEYS,['name','appearance']);
 for(const extra of [{},{name:'Bracket'},{appearance:{color:[0.8,0.5,0.25]}},{name:'x'.repeat(80),appearance:{color:[0,1,1]}}]){
  const doc=imported(extra);
  // read as written, upgraded to the current version by its version only (version 17 section 1)
  assert.equal(JSON.stringify(S.readCadDocument(doc)),JSON.stringify({...doc,version:17}),JSON.stringify(extra));
 }
});

test('a fault in an import name or appearance is refused at its path',()=>{
 const at='/commands/0';
 refusal(imported({name:''}),'CAD_SCHEMA',at+'/name');
 refusal(imported({name:'   '}),'CAD_SCHEMA',at+'/name');
 refusal(imported({name:'x'.repeat(81)}),'CAD_SCHEMA',at+'/name');
 refusal(imported({appearance:{color:[0.5,0.5,0.5],opacity:1}}),'CAD_SCHEMA',at+'/appearance/opacity');
 refusal(imported({appearance:{color:[0.5,0.5]}}),'CAD_SCHEMA',at+'/appearance/color');
 refusal(imported({appearance:{color:[0.5,'0.5',0.5]}}),'CAD_SCHEMA',at+'/appearance/color/1');
 refusal(imported({appearance:{color:[-0.1,0.5,0.5]}}),'CAD_RANGE',at+'/appearance/color/0');
 refusal(imported({appearance:{color:[0.5,0.5,1.5]}}),'CAD_RANGE',at+'/appearance/color/2');
});

test('a version 15 import reads as before and upgrades by its version only; the new keys are unknown there',()=>{
 const v15=imported({},15),read=S.readCadDocument(v15);
 assert.equal(JSON.stringify(read),JSON.stringify({...v15,version:17}));
 assert.equal(v15.version,15,'the input is left unchanged');
 refusal(imported({name:'Bracket'},15),'CAD_SCHEMA','/commands/0/name');
 refusal(imported({appearance:{color:[0.5,0.5,0.5]}},15),'CAD_SCHEMA','/commands/0/appearance');
});

test('renaming or recolouring an import keeps a saved run current (section 4.1: no record reads them)',()=>{
 const record={result:'cad-steady-heat-v4',document:imported(),settings:{h_mm:2}};
 assert.deepEqual(M.runStatus(record,imported(),{h_mm:2}),{current:true,differs:[]});
 const shown=imported({name:'Bracket, left',appearance:{color:[0.9,0.1,0.2]}});
 assert.deepEqual(M.runStatus(record,shown,{h_mm:2}),{current:true,differs:[]});
 assert.deepEqual(M.runStatus({...record,document:shown},imported(),{h_mm:2}),{current:true,differs:[]});
 const moved=imported({name:'Bracket'});moved.commands[0].item=188;
 assert.deepEqual(M.runStatus(record,moved,{h_mm:2}),{current:false,differs:['geometry']},'another solid is other geometry');
});
