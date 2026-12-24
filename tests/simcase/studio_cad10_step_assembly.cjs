// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The assembly Studio builds from a STEP file's listing (cad_document_v16.md section 4.2.2), on the worker's listings of
// the stage 10 files (cad10_step_assembly_listings.json) and on section 4.2.4's size construction (IA12): one part
// definition per product with unplaced imports at its first occurrence, one instance per occurrence with its source
// and placement, one fixed constraint each, the file once; a root product's own solids placed in the file's part
// definition; names cut to 80 characters; the refusals before any part is read (IA3, IA4, IA5, IA12).
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const listings=JSON.parse(fs.readFileSync(path.join(__dirname,'cad10_step_assembly_listings.json'),'utf8')).listings;
const step=name=>fs.readFileSync(path.join(__dirname,'data','cad_step','stage10',name),'utf8');
let B,S;
test.before(async()=>{B=await import(root+'workspace-cad-step-assembly.mjs');S=await import(root+'workspace-cad-schema.mjs');});
const build=name=>B.buildStepAssembly(name,step(name),listings[name]);
const refusal=fn=>{try{fn();}catch(e){return {code:e.code,params:e.params};}assert.fail('not refused');};

test('IA1: one part definition per product, read once unplaced; an instance per occurrence, fixed, with its source',()=>{
 const doc=build('ia1_two_levels.step');
 assert.equal(doc.kind,'assembly');assert.equal(doc.version,16);assert.equal(doc.unit,'mm');assert.equal(doc.name,'ia1_two_levels');
 assert.equal(doc.files.length,1,'the file once');assert.equal(doc.files[0].text,step('ia1_two_levels.step'));
 assert.deepEqual(doc.parts.map(p=>p.name),['pin','block']);
 for(const p of doc.parts){
  assert.deepEqual(p.files,[],'a part definition holds no copy of the file');
  for(const c of p.commands){assert.equal(c.file,doc.files[0].id);assert.equal(c.unplaced,true);assert.equal(Object.keys(c).at(-1),'unplaced','unplaced is written last');}
 }
 assert.deepEqual(doc.instances.map(x=>x.name),['pin_a','pin_b','block_1']);
 for(const x of doc.instances){
  assert.deepEqual(Object.keys(x).slice(0,4),['id','name','part','source'],'source after part, before placement');
  assert.equal(x.source.file,doc.files[0].id);
  assert.equal(doc.constraints.filter(c=>c.kind==='fixed'&&c.instance===x.id).length,1);
 }
 const pin=doc.parts.find(p=>p.name==='pin');
 assert.deepEqual(pin.commands[0].occurrence,doc.instances[0].source.occurrence,'the product read at its first occurrence');
});

test('IA7: a root product\'s own solid stays where the file draws it, in a part definition named after the file',()=>{
 const doc=build('ia7_root_solid.step');
 assert.deepEqual(doc.parts.map(p=>p.name),['ia7_root_solid','post']);
 const own=doc.parts[0],first=doc.instances[0];
 assert.equal(own.commands.some(c=>Object.hasOwn(c,'unplaced')),false,'placed imports');
 assert.equal(first.part,own.id);assert.equal(Object.hasOwn(first,'placement'),false,'at the identity');assert.equal(Object.hasOwn(first,'source'),false);
 assert.equal(doc.constraints.length,2);
});

test('IA11 and IA13: a product at the root and below it, nested levels flattened, repeated instance names kept',()=>{
 const doc=build('ia11_body_and_two_levels.step');
 assert.deepEqual(doc.parts.map(p=>p.name),['frame','peg']);assert.equal(doc.instances.length,5);
 const deep=build('ia13_deep_nesting.step');
 assert.equal(deep.parts.length,3);assert.equal(deep.instances.length,16);
 assert.ok(deep.instances.filter(x=>x.name==='bolt_1').length>1,'two instances may have one name');
 assert.equal(new Set(deep.instances.map(x=>x.id)).size,16,'their IDs differ');
 assert.ok(deep.instances.some(x=>x.source.occurrence.length===4),'depth 4');
});

test('IA6: names cut to 80 characters, an empty usage named after its product, colours on the imports',()=>{
 const doc=build('ia6_names_colours.step');
 assert.deepEqual(doc.instances.map(x=>x.name),['a'.repeat(79)+'가','plain','tag_1','tag_2']);
 const tag=doc.parts.find(p=>p.name==='tag');
 assert.deepEqual(tag.commands[0].appearance,{color:[0.2,0.4,0.6]});
 assert.equal(Object.hasOwn(tag.commands[0],'name'),false,'no import name where the solid\'s is the part definition\'s');
});

test('IA16: an inch file gives an inch document, the translation divided once and not rounded',()=>{
 const doc=build('ia16_inch.step');
 assert.equal(doc.unit,'in');
 assert.deepEqual(doc.instances[1].placement.translation,[2.9999999999999996,0,1]);
 assert.deepEqual(doc.instances[1].placement.rotation,listings['ia16_inch.step'].tree.occurrences[1].placement.rotation);
});

test('IA3 and IA4: a mirrored or scaled placement is refused before any part is read',()=>{
 for(const name of ['ia3a_mirror.step','ia3b_operator_no_axis2.step'])
  assert.deepEqual(refusal(()=>build(name)),{code:'CAD_IMPORT',params:{reason:'placement',occurrence:[0,1],determinant:-1,scale:[1,1,1]}});
 assert.deepEqual(refusal(()=>build('ia4_scale.step')),{code:'CAD_IMPORT',params:{reason:'placement',occurrence:[0,1],determinant:8,scale:[2,2,2]}});
});

test('IA5: over the limits of 64 instances and 32 part definitions',()=>{
 assert.deepEqual(refusal(()=>build('ia5_65_instances.step')),{code:'CAD_IMPORT',params:{reason:'assembly_size',instances:65,instance_limit:64,part_definitions:1,part_definition_limit:32}});
 assert.deepEqual(refusal(()=>build('ia5_33_parts.step')),{code:'CAD_IMPORT',params:{reason:'assembly_size',instances:33,instance_limit:64,part_definitions:33,part_definition_limit:32}});
});

/** IA12's construction: 32 products, 31 of 7 solids placed once and one of 1 solid placed 33 times; every name 80 Hangul
 * characters, every solid coloured, every placement turned and moved. `differ`: each solid's name differs from its part's. */
function ia12(differ){
 const hangul=k=>String.fromCodePoint(0xAC00+k).repeat(80),turn={translation:[123.45678901234567,-987.6543210987654,0.0001234567890123],
  rotation:{axis:[0.5773502691896258,0.5773502691896258,0.5773502691896258],angle:120.00000000000001}};
 const products=[],occurrences=[],solids=[];let item=1;
 for(let k=0;k<32;k++){
  const items=Array.from({length:k<31?7:1},()=>item++);products.push({name:hangul(k),items});
  for(let j=0;j<(k<31?1:33);j++){
   const occurrence=[0,occurrences.length];
   occurrences.push({occurrence,product:k,root:false,name:hangul(100+occurrences.length),placement:turn,determinant:1,scale:[1,1,1]});
   for(const i of items)solids.push({item:i,occurrence,name:differ?hangul(500+i):hangul(k),names:['root',hangul(k)],unit:'mm',color:[0.1234567,0.2345678,0.3456789],closed:true});
  }
 }
 return {tree:{products,occurrences},solids};
}

test('IA12: the document over 128 KiB is refused with CAD_SIZE before any part is read; without import names it is built',()=>{
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n';
 const a=refusal(()=>B.buildStepAssembly('ia12.step',text,ia12(true)));
 assert.equal(a.code,'CAD_SIZE');assert.equal(a.params.limit,131072);assert.ok(a.params.bytes>131072,String(a.params.bytes));
 const doc=B.buildStepAssembly('ia12.step',text,ia12(false));
 assert.equal(doc.parts.length,32);assert.equal(doc.instances.length,64);
 assert.equal(doc.parts.flatMap(p=>p.commands).length,218);
 assert.equal(doc.parts.flatMap(p=>p.commands).some(c=>Object.hasOwn(c,'name')),false);
 assert.ok(S.documentBytes(doc)<=131072);
});

test('a listing without a tree offers no assembly',()=>{
 assert.equal(B.offersAssembly({tree:null,solids:[]}),false);
 assert.equal(B.offersAssembly(listings['ia1_two_levels.step']),true);
});
