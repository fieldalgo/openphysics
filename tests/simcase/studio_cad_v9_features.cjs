// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 9 editing (docs/packages/simcase/cad_document_v9.md sections 3-5): adding and
// editing sweeps and lofts in the writers' key order, the sketches they use as dependents and as part
// of a deletion, the unit change of a helix's pitch, the words of their faces, and their change
// records. The worker's steps for these commands are another track's; here the documents are checked
// by the reader alone.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,F,D,C,B;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');F=await import(root+'workspace-cad-features.mjs');
 D=await import(root+'workspace-cad-document.mjs');C=await import(root+'workspace-cad-changes.mjs');
 B=await import(root+'workspace-cad-boundaries.mjs');
});
const text=doc=>JSON.stringify(doc);
const refused=(fn,code,path,params)=>assert.throws(fn,e=>{
 assert.ok(e instanceof S.CadDocumentError,e.message);
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path,params});return true;});
/** The example of cad_document_v9.md section 1, as the page writes it: a tube swept along a run and a
 * bend (sweep3), a wire along a helix (sweep7), a fin lofted through two sections (loft12) and a
 * vase through three (loft19). */
function example(){
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v9.md'),'utf8');
 return S.readCadDocument(JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]));
}
/** The example without its conditions and physics lists, so that features can be deleted freely. */
const bare=()=>({...example(),materials:[],bodies:[],conditions:[]});
const circle=(id,point,x,r=1)=>({op:'sketch',id,plane:'XY',points:[{id:point,xy:[x,0]}],lines:[],arcs:[],
 circles:[{id:'o'+id,center:point,r}],constraints:[]});
const helix={axis:{plane:'wp5',axis:'normal',flip:false},pitch:4,turns:3,hand:'right'};

test('sweeps and lofts are added in the writers\' key order with IDs from next_id',()=>{
 const doc=bare(),before=text(doc);
 let d=F.addCommands(doc,[circle('sketch30','q30',200),circle('sketch31','q31',220)]);
 const sweep=F.addFeature(d,{path:{hand:'left',turns:2,pitch:5,axis:{flip:true,axis:'normal',plane:'XY'}},sketch:'sketch30',op:'sweep'});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.equal(sweep.id,'sweep32');
 assert.equal(text(sweep.doc.commands.at(-1)),
  '{"op":"sweep","id":"sweep32","sketch":"sketch30","body":"body33","operation":"new","path":{"axis":{"plane":"XY","axis":"normal","flip":true},"pitch":5,"turns":2,"hand":"left"}}');
 const loft=F.addFeature(d,{sections:[{sketch:'sketch30'},{sketch:'sketch31'}],op:'loft'});
 assert.deepEqual(loft.doc.commands.at(-1),{op:'loft',id:'loft32',body:'body33',operation:'new',sections:[{sketch:'sketch30'},{sketch:'sketch31'}]});
 assert.equal(F.CAD_COMMAND_PREFIXES.sweep,'sweep');assert.equal(F.CAD_COMMAND_PREFIXES.loft,'loft');
 // the reader's refusals reach the operation: a sketch used twice, a path that is not one chain
 refused(()=>F.addFeature(d,{op:'loft',sections:[{sketch:'sketch30'},{sketch:'sketch2'}]}),'CAD_SKETCH_REUSED','/commands/14');
 refused(()=>F.addFeature(d,{op:'sweep',sketch:'sketch30',path:{sketch:'sketch31'}}),'CAD_SWEEP','/commands/14/path',{reason:'path',cause:'circle',curve:'osketch31'});
 // a sweep that joins an earlier body makes none
 const join=F.addFeature(d,{op:'sweep',sketch:'sketch30',body:'body4',operation:'join',path:helix}).doc;
 assert.deepEqual(join.commands.at(-1),{op:'sweep',id:'sweep32',sketch:'sketch30',body:'body4',operation:'join',path:helix});
 // the contract's example is rebuilt from a blank document with the same bytes
 assert.equal(text(F.rebuildFromBlank(example())),text({...example(),conditions:[]}));
});

test('every field of a sweep or loft is editable, body and operation included',()=>{
 const doc=bare();
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.sweep,['sketch','body','operation','path']);
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.loft,['body','operation','sections']);
 // a path sketch switched to a helix, keys in the writers' order
 const helical=F.editFeature(doc,'sweep3',{path:{turns:2,hand:'right',axis:{flip:false,plane:'wp5',axis:'normal'},pitch:7}});
 assert.equal(text(helical.commands[2].path),'{"axis":{"plane":"wp5","axis":"normal","flip":false},"pitch":7,"turns":2,"hand":"right"}');
 // the body and the operation, as an extrusion's
 assert.equal(F.editFeature(doc,'loft12',{body:'body40'}).commands[7].body,'body40');
 assert.equal(F.editFeature(doc,'loft12',{operation:'join',body:'body4'}).commands[7].operation,'join');
 // sections reordered or replaced; a sketch named twice is refused
 assert.deepEqual(F.editFeature(doc,'loft19',{sections:[{sketch:'sketch16'},{sketch:'sketch18'},{sketch:'sketch17'}]}).commands[11].sections.map(s=>s.sketch),
  ['sketch16','sketch18','sketch17']);
 refused(()=>F.editFeature(doc,'loft19',{sections:[{sketch:'sketch16'},{sketch:'sketch16'}]}),'CAD_SCHEMA','/commands/11/sections');
 refused(()=>F.editFeature(doc,'sweep7',{path:{...helix,turns:25}}),'CAD_RANGE','/commands/4/path/turns');
});

test('the sketches a sweep or loft uses are its dependents and go with it',()=>{
 const doc=bare();
 assert.deepEqual(F.featureSketches(doc.commands[2]),['sketch2','sketch1']);
 assert.deepEqual(F.featureSketches(doc.commands[11]),['sketch16','sketch17','sketch18']);
 // deleting one of those sketches alone is refused with the feature
 refused(()=>F.deleteFeature(doc,'sketch1'),'CAD_FEATURE_IN_USE','/commands/0',{dependents:['sweep3']});
 refused(()=>F.deleteFeature(doc,'sketch17'),'CAD_FEATURE_IN_USE','/commands/9',{dependents:['loft19']});
 // deleting the feature deletes every sketch it uses, and nothing else
 const noTube=F.deleteFeature(doc,'sweep3');
 assert.deepEqual(noTube.commands.map(c=>c.id),doc.commands.map(c=>c.id).filter(id=>!['sketch1','sketch2','sweep3'].includes(id)));
 const noVase=F.deleteFeature(doc,'loft19');
 assert.deepEqual(noVase.commands.map(c=>c.id),doc.commands.slice(0,8).map(c=>c.id));
 // a workplane that a helix's axis names; a face that a later command names
 assert.deepEqual(F.featureDependents(doc,'wp5'),['sweep7']);
 refused(()=>F.deleteFeature(doc,'wp5'),'CAD_FEATURE_IN_USE','/workplanes/0',{dependents:['sweep7']});
 const drafted=F.addFeature(doc,{op:'draft',body:'body13',angle:2,neutral:'XY',flip:false,faces:['body13/loft12/sketch10/side/base-2']}).doc;
 assert.deepEqual(F.featureDependents(drafted,'loft12'),['draft21']);
});

test('a unit change scales a helix\'s pitch, not its turns',()=>{
 const doc=bare(),cm=D.changeCadUnit(doc,'cm');
 assert.equal(cm.commands[4].path.pitch,0.4);assert.equal(cm.commands[4].path.turns,3);
 assert.deepEqual(cm.commands[2].path,{sketch:'sketch1'});
 assert.ok(S.validateCadDocument(cm));
 assert.equal(text(D.changeCadUnit(cm,'mm')),text(doc));
});

test('sweep and loft faces have words in both languages',()=>{
 const doc=example(),en=e=>e,ko=(e,k)=>k;
 const cases=[
  ['body4/sweep3/sketch2/side/outer','Sweep wall · outer','스윕 벽 · outer'],
  ['body4/sweep3/sketch2/start','Sweep start','스윕 시작면'],
  ['body4/sweep3/sketch2/end','Sweep end','스윕 끝면'],
  ['body13/loft12/sketch10/side/base-2','Loft wall · base-2','로프트 벽 · base-2'],
  ['body20/loft19/sketch16/start','Loft start','로프트 시작면'],
  ['body20/loft19/sketch16/end','Loft end','로프트 끝면']];
 for(const [ref,e,k] of cases){assert.equal(B.cadFaceLabel(ref,en,doc),e,ref);assert.equal(B.cadFaceLabel(ref,ko,doc),k,ref);}
 // the op decides: a sweep whose ID has no prefix
 const plain=structuredClone(doc);plain.commands[2].id='tube';
 assert.equal(B.cadFaceLabel('body4/tube/sketch2/side/outer',en,plain),'Sweep wall · outer');
});

/** The record items that name `ref` among their parents. */
const itemOf=(record,ref)=>record.filter(i=>i.from.includes(ref));
const faces=(prefix,names)=>names.map(n=>prefix+n);

test('change records: a sweep keeps its faces through path edits and ends them with a new profile',()=>{
 const before=bare(),tube='body4/sweep3/sketch2/';
 // the path moved or reshaped, or switched to a helix: every wall group, cap and condition stays
 const reshaped=structuredClone(before);reshaped.commands[0].constraints.find(r=>r.id==='run').value=25;
 assert.deepEqual(C.changeRecord(before,reshaped),[]);
 assert.deepEqual(C.changeRecord(before,F.editFeature(before,'sweep3',{path:helix})),[]);
 assert.deepEqual(C.changeRecord(before,F.editFeature(before,'sweep7',{path:{...helix,pitch:6,turns:2}})),[]);
 // another profile sketch ends every face of the sweep, caps included (the new sketch is placed
 // before the sweep, as the reader requires)
 const other=structuredClone(before);other.commands.splice(0,0,circle('sketch30','q30',0,3));other.next_id=31;
 const record=C.changeRecord(other,F.editFeature(other,'sweep3',{sketch:'sketch30'}));
 for(const ref of faces(tube,['start','end','side/outer','side/inner']))assert.deepEqual(itemOf(record,ref),[{from:[ref],to:[]}],ref);
});

test('change records: a loft keeps its caps and ends its walls when its other sections change',()=>{
 const before=bare(),fin='body13/loft12/sketch10/',vase='body20/loft19/sketch16/';
 const ends=(record,ref)=>assert.deepEqual(itemOf(record,ref),[{from:[ref],to:[]}],ref);
 // the second section becomes a circle: one curve instead of four, so every wall ends; the caps stay
 const round=structuredClone(before);
 Object.assign(round.commands[6],{points:[{id:'g1',xy:[105,1]}],lines:[],circles:[{id:'tip',center:'g1',r:0.5}],constraints:[]});
 const record=C.changeRecord(before,round);
 for(const k of [1,2,3,4])ends(record,fin+'side/base-'+k);
 assert.deepEqual(itemOf(record,fin+'start'),[]);assert.deepEqual(itemOf(record,fin+'end'),[]);
 // reordering the other sections, or editing their dimensions, keeps every reference
 assert.deepEqual(C.changeRecord(before,F.editFeature(before,'loft19',{sections:[{sketch:'sketch16'},{sketch:'sketch18'},{sketch:'sketch17'}]})),[]);
 const wider=structuredClone(before);wider.commands[9].constraints.find(r=>r.id==='r-neck').value=3;
 assert.deepEqual(C.changeRecord(before,wider),[]);
 // a section removed ends the walls
 const short=C.changeRecord(before,F.editFeature(before,'loft19',{sections:[{sketch:'sketch16'},{sketch:'sketch18'}]}));
 ends(short,vase+'side/foot');assert.deepEqual(itemOf(short,vase+'start'),[]);
 // another first section ends every face, caps included
 const first=C.changeRecord(before,F.editFeature(before,'loft19',{sections:[{sketch:'sketch17'},{sketch:'sketch16'},{sketch:'sketch18'}]}));
 for(const ref of faces(vase,['start','end','side/foot']))ends(first,ref);
});

test('with replay tables, a sweep\'s or loft\'s sources belong to the feature',()=>{
 // the worker's sources <feature>/<sketch>/<kind>/<curve> (section 5) are the feature's: when the
 // feature ends (its operation changes), its faces end once, by the document rules
 const before=bare(),after=F.editFeature(before,'loft12',{operation:'cut',body:'body4'});
 const table=[{index:0,reference:'body13/loft12/sketch10/side/base-1',sources:['loft12/sketch10/line/base-1']},
  {index:1,reference:'body13/loft12/sketch10/start',sources:['loft12/cap/start']}];
 const record=C.changeRecord(before,after,{beforeTable:table,afterTable:[]});
 for(const ref of table.map(f=>f.reference))assert.deepEqual(itemOf(record,ref),[{from:[ref],to:[]}],ref);
});
