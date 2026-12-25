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

test('the same file a third time goes past the second copy, to the next free place, and the notice says how far',()=>{
 const doc=B.buildStepAssembly('ia1_two_levels.step',step('ia1_two_levels.step'),listings['ia1_two_levels.step']);
 const again=d=>F.addCadFile(d,{name:'ia1_two_levels.step',text:step('ia1_two_levels.step'),listing:boxed(listings['ia1_two_levels.step'],20)});
 const second=again(doc),third=again(second.doc);
 assert.deepEqual(third.notice.beside.map(b=>[b.of,b.distance]),doc.instances.map(x=>[x.id,44]));
 for(const [k,id] of third.instances.entries()){
  const t=third.doc.instances.find(y=>y.id===id).placement.translation,t0=doc.instances[k].placement?.translation??[0,0,0];
  assert.ok(Math.abs(t[0]-t0[0]-44)<1e-9&&t[1]===t0[1]&&t[2]===t0[2],`${id} set 2 × 1.1 × 20 mm along x`);
 }
 const key=x=>x.part+' '+JSON.stringify(x.placement?.translation??[0,0,0]);
 const keys=third.doc.instances.map(key);
 assert.equal(new Set(keys).size,keys.length,'no instance stands exactly on another of its part definition');
 const t=F.addFileNotice('ia1_two_levels.step',third);
 assert.ok(t.en.includes('is set 44 mm beside'),t.en);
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

test('the notice says what was added, that fixed holds a place only, the instances set beside and the enclosures',()=>{
 const doc=B.buildStepAssembly('ia1_two_levels.step',step('ia1_two_levels.step'),listings['ia1_two_levels.step']);
 const out=F.addCadFile(doc,{name:'ia1_two_levels.step',text:step('ia1_two_levels.step'),listing:boxed(listings['ia1_two_levels.step'],20)});
 const t=F.addFileNotice('ia1_two_levels.step',out),first=doc.instances[0],next=out.doc.instances.find(x=>x.id===out.instances[0]);
 assert.ok(t.en.startsWith('Added ia1_two_levels.step to the assembly: 0 part definitions and 3 instances. Each new instance is held by a fixed constraint where the file places it; a fixed constraint holds its place and is no structural support.'),t.en);
 assert.ok(t.en.includes(`${next.name} (${next.id}) is set 22 mm beside ${first.name} (${first.id}) along x: the file would put it exactly on it.`),t.en);
 assert.ok(t.ko.startsWith('ia1_two_levels.step을(를) 조립체에 더했습니다: 부품 정의 0개와 인스턴스 3개. 새 인스턴스는 각각 파일이 놓은 자리에 고정 구속으로 붙잡혀 있습니다. 고정 구속은 자리를 붙잡을 뿐 구조 해석의 지지가 아닙니다.'),t.ko);
 assert.ok(t.ko.includes(`${next.name} (${next.id})은(는) 파일대로라면 ${first.name} (${first.id})에 정확히 겹치므로, x 방향으로 22 mm 옆에 두었습니다.`),t.ko);
 // an assembly holding an enclosure names it: the added parts stand outside it
 const fenced={...out,notice:{...out.notice,beside:[],enclosures:[{part:doc.parts[1].id,feature:'enclosure9'}]}};
 const e=F.addFileNotice('ia1_two_levels.step',fenced);
 assert.ok(e.en.endsWith(`The enclosure enclosure9 of ${doc.parts[1].name} encloses that part only: what was added stands outside it.`),e.en);
 assert.ok(e.ko.endsWith(`${doc.parts[1].name}의 둘러싼 영역 enclosure9은(는) 그 부품만 둘러쌉니다. 더한 것은 그 밖에 있습니다.`),e.ko);
});

test('chosen solids become one part as the part import makes them: name, colour, accepted as read, a repair after its import',()=>{
 const doc=B.buildStepAssembly('ia1_two_levels.step',step('ia1_two_levels.step'),listings['ia1_two_levels.step']);
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n';
 const out=F.addCadFile(doc,{name:'plate.step',text,listing:{solids:[]},solids:[
  {item:12,occurrence:[],name:'Plate',appearance:{color:[1,0,0]},repair:{gap_mm:0.02}},
  {item:30,occurrence:[],accept:'kernel_check'}]});
 const part=out.doc.parts.at(-1);
 assert.equal(part.name,'plate');
 assert.deepEqual(part.commands,[
  {op:'import',id:'import1',file:out.doc.files.at(-1).id,body:'body2',item:12,occurrence:[],surfaces:'analytic',name:'Plate',appearance:{color:[1,0,0]}},
  {op:'repair',id:'repair3',body:'body2',gap_mm:0.02},
  {op:'import',id:'import4',file:out.doc.files.at(-1).id,body:'body5',item:30,occurrence:[],surfaces:'analytic',accept:'kernel_check'}]);
 assert.equal(part.next_id,6);
});

test('more than 256 bodies over all instances, and a document over 128 KiB, are refused after the add is counted',()=>{
 const doc=B.buildStepAssembly('ia1_two_levels.step',step('ia1_two_levels.step'),listings['ia1_two_levels.step']),before=JSON.stringify(doc);
 const text='ISO-10303-21;\nEND-ISO-10303-21;\n';
 const many=Array.from({length:255},(_,k)=>({item:100+k,occurrence:[]}));
 // IA1 has 3 bodies; 255 more make 258
 assert.deepEqual(refusal(()=>F.addCadFile(doc,{name:'many.step',text,listing:{solids:[]},solids:many})),
  {code:'CAD_ASSEMBLY_LIMIT',params:{reason:'bodies',count:258,limit:256}});
 assert.equal(S.cadAssemblyBodies(F.addCadFile(doc,{name:'many.step',text,listing:{solids:[]},solids:many.slice(0,253)}).doc).length,256,'256 bodies are allowed');
 // a valid document just under 128 KiB without the files' text (part definition padded with 64-point sketches) passes the
 // limit with the add
 const sketch=(j,m=64)=>({op:'sketch',id:`sketch${100+j}`,plane:'XY',points:Array.from({length:m},(_,k)=>({id:`s${j}p${k}`,xy:[j+k/1000,1.234567]})),
  lines:[],arcs:[],circles:[],constraints:[]});
 const padded=(n,m=0)=>({...doc,parts:doc.parts.map((p,i)=>i?p:{...p,next_id:1000,commands:[...p.commands,...Array.from({length:n},(_,j)=>sketch(j)),...(m?[sketch(n,m)]:[])]})});
 let n=1;while(S.documentBytes(padded(n+1))<S.CAD_DOCUMENT_LIMIT)n++;
 let m=1;while(S.documentBytes(padded(n,m+1))<S.CAD_DOCUMENT_LIMIT-300)m++;
 const big=S.validateCadDocument(padded(n,m));
 assert.ok(S.documentBytes(big)<S.CAD_DOCUMENT_LIMIT);
 const r=refusal(()=>F.addCadFile(big,{name:'one.step',text,listing:{solids:[]},solids:many.slice(0,3)}));
 assert.equal(r.code,'CAD_SIZE');assert.equal(r.params.limit,S.CAD_DOCUMENT_LIMIT);assert.ok(r.params.bytes>S.CAD_DOCUMENT_LIMIT,JSON.stringify(r.params));
 assert.equal(JSON.stringify(doc),before);
});
