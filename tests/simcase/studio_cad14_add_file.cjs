// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Adding a STEP file to an open assembly (cad_document_v16.md section 27), on the worker's listings of the stage 10
// files: a file with a tree appends its part definitions and instances, each fixed; the same file again gives instances of
// the part definitions it already made, set beside along x by 1.1 times the width; a file a part definition holds moves up
// to the assembly when another product of it is added, and is then replaced at the assembly for both; the refusals in
// order, before anything is read; the input is unchanged (so the Undo gives it back byte for byte).
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const listings=JSON.parse(fs.readFileSync(path.join(__dirname,'cad10_step_assembly_listings.json'),'utf8')).listings;
const replaceListings=JSON.parse(fs.readFileSync(path.join(__dirname,'cad10_step_replace_listings.json'),'utf8')).listings;
const step=name=>fs.readFileSync(path.join(__dirname,'data','cad_step','stage10',name),'utf8');
let B,F,S,A,R;
test.before(async()=>{
 B=await import(root+'workspace-cad-step-assembly.mjs');F=await import(root+'workspace-cad-assembly-files.mjs');
 S=await import(root+'workspace-cad-schema.mjs');A=await import(root+'workspace-cad-assembly.mjs');R=await import(root+'workspace-cad-step-replace.mjs');
});
const add=(doc,name,more={})=>F.addCadFile(doc,{name,text:step(name),listing:listings[name],...more});
const refusal=fn=>{try{fn();}catch(e){return {code:e.code,params:e.params};}assert.fail('not refused');};
/** The listing with a bounding box on every solid, `width` mm along x. */
const boxed=(listing,width)=>({...listing,solids:listing.solids.map(s=>({...s,measure:{...(s.measure??{}),bbox:{min:[0,0,0],max:[width,5,5]}}}))});

test('a file with a tree appends its part definitions and instances, each held by fixed; its text is held once',()=>{
 const doc=B.buildStepAssembly('ia1_two_levels.step',step('ia1_two_levels.step'),listings['ia1_two_levels.step']),before=JSON.stringify(doc);
 const out=add(doc,'ia7_root_solid.step');
 assert.equal(JSON.stringify(doc),before,'the input is unchanged');
 const d=out.doc;
 assert.deepEqual(d.files.map(f=>f.name),['ia1_two_levels.step','ia7_root_solid.step']);
 assert.deepEqual(d.parts.map(p=>p.name),['pin','block','ia7_root_solid','post']);
 assert.deepEqual(out.parts,d.parts.slice(2).map(p=>p.id));
 assert.equal(d.instances.length,doc.instances.length+out.instances.length);
 for(const id of out.instances)assert.equal(d.constraints.filter(c=>c.kind==='fixed'&&c.instance===id).length,1,id);
 assert.deepEqual(out.notice.fixed,out.instances);
 const ids=[...d.parts.map(p=>p.id),...d.instances.map(x=>x.id),...d.constraints.map(c=>c.id),...d.files.map(f=>f.id)];
 assert.equal(new Set(ids).size,ids.length,'every ID new');
 assert.ok(ids.every(id=>Number(id.replace(/\D+/g,''))<d.next_id));
 for(const p of d.parts.slice(2))for(const c of p.commands)assert.equal(c.file,d.files[1].id);
});

test('the same file again: instances of its part definitions, beside the ones they would stand on, the file not added',()=>{
 const doc=B.buildStepAssembly('ia1_two_levels.step',step('ia1_two_levels.step'),listings['ia1_two_levels.step']);
 const out=F.addCadFile(doc,{name:'ia1_two_levels.step',text:step('ia1_two_levels.step'),listing:boxed(listings['ia1_two_levels.step'],20)});
 assert.equal(out.doc.files.length,1);assert.deepEqual(out.parts,[]);
 assert.equal(out.instances.length,doc.instances.length);
 for(const [k,id] of out.instances.entries()){
  const x=out.doc.instances.find(y=>y.id===id),was=doc.instances[k];
  assert.equal(x.part,was.part,'the same part definition');
  const t=x.placement.translation,t0=was.placement?.translation??[0,0,0];
  assert.ok(Math.abs(t[0]-t0[0]-22)<1e-9&&t[1]===t0[1]&&t[2]===t0[2],`${id} set 1.1 × 20 mm along x`);
 }
 assert.deepEqual(out.notice.beside.map(b=>[b.of,b.distance]),doc.instances.map(x=>[x.id,22]));
 // without a width the instances stand where the file places them, and none is said to be beside
 const bare=add(doc,'ia1_two_levels.step');
 assert.deepEqual(bare.notice.beside,[]);
});

test('a file a part definition holds moves up when another product of it is added, and is replaced at the assembly for both',()=>{
 const ia1=step('ia1_two_levels.step'),{bytes,sha256}=S.fileDigest(ia1);
 // a part imported from IA1's block solid, made into an assembly: the file stays in the part definition
 const part=S.validateCadDocument({format:'openphysics-cad',version:16,name:'Block',unit:'mm',next_id:10,files:[{id:'file1',name:'ia1_two_levels.step',sha256,bytes,text:ia1}],
  workplanes:[],commands:[{op:'import',id:'import2',file:'file1',body:'body3',item:396,occurrence:[0,1],surfaces:'analytic'}],
  materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
 const doc=A.makeCadAssembly(part);
 assert.equal(Object.hasOwn(doc,'files'),false);assert.equal(doc.parts[0].files.length,1);
 const out=add(doc,'ia1_two_levels.step');
 assert.deepEqual(out.doc.files.map(f=>f.id),['file1'],'moved up, its ID kept');
 assert.deepEqual(out.doc.parts[0].files,[],'no longer in the part definition');
 assert.deepEqual(out.doc.parts[0].commands,doc.parts[0].commands,'the part\'s import unchanged');
 assert.ok(out.parts.length>=1&&out.doc.parts.slice(1).every(p=>p.commands.every(c=>c.file==='file1')));
 // replacing the file afterwards goes through the assembly (section 4.3) and reaches both definitions
 const next=R.replaceCadAssemblyFile(out.doc,'file1',{name:'ia1_replaced.step',text:'ia1_replaced.step: the replacing text',
  listed:{before:replaceListings['ia1_two_levels.step'],after:replaceListings['ia1_replaced.step']}});
 assert.equal(next.files[0].name,'ia1_replaced.step');
 assert.ok(next.parts.every(p=>p.commands.filter(c=>c.op==='import').every(c=>c.file==='file1')));
});

test('refused in order before anything is read, the document unchanged',()=>{
 const doc=B.buildStepAssembly('ia1_two_levels.step',step('ia1_two_levels.step'),listings['ia1_two_levels.step']),before=JSON.stringify(doc);
 assert.equal(refusal(()=>add(doc,'ia3a_mirror.step')).params.reason,'placement');
 const big='x'.repeat(10485760);
 assert.deepEqual(refusal(()=>F.addCadFile(doc,{name:'big.step',text:big,listing:listings['ia7_root_solid.step']})),
  {code:'CAD_IMPORT',params:{reason:'size',bytes:doc.files[0].bytes+10485760,limit:10485760}});
 const many=refusal(()=>add(doc,'ia5_65_instances.step'));
 assert.equal(many.code,'CAD_IMPORT');assert.equal(many.params.reason,'assembly_size');
 assert.equal(many.params.instances,doc.instances.length+65,'counted after the add');
 assert.equal(JSON.stringify(doc),before);
 const {kind,...partLike}=doc;
 assert.equal(refusal(()=>F.addCadFile(partLike,{name:'a',text:'a',listing:null})).code,'CAD_SCHEMA','a document that is not an assembly is refused');
});
