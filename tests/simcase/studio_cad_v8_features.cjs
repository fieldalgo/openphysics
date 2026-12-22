// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 8 editing (docs/packages/simcase/cad_document_v8.md sections 3-5): adding and
// editing shells, patterns and drafts in the writers' key order, the dependents that patterns, named
// faces and named workplanes make, the unit change of the new lengths, the words of copy and inner-wall
// faces, and the copy rule of change records. The worker's steps for these commands are another
// track's; here the documents are checked by the reader alone.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,F,D,C,B,H;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');F=await import(root+'workspace-cad-features.mjs');
 D=await import(root+'workspace-cad-document.mjs');C=await import(root+'workspace-cad-changes.mjs');
 B=await import(root+'workspace-cad-boundaries.mjs');H=await import(root+'workspace-model3d.mjs');
});
const text=doc=>JSON.stringify(doc);
const refused=(fn,code,path,params)=>assert.throws(fn,e=>{
 assert.ok(e instanceof S.CadDocumentError,e.message);
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path,params});return true;});
/** The example of cad_document_v8.md section 1, as the page writes it. */
function example(){
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v8.md'),'utf8');
 return JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]);
}
const rectangle=(id,plane,[x,y],[w,h],names)=>({op:'sketch',id,plane,
 points:[[x,y],[x+w,y],[x+w,y+h],[x,y+h]].map((xy,i)=>({id:names[i],xy})),
 lines:[0,1,2,3].map(i=>({id:names[4+i],start:names[i],end:names[(i+1)%4]})),arcs:[],circles:[],constraints:[]});
/** A 40 × 20 × 4 plate (body3) with a 4 × 4 × 10 boss (extrude5, join) repeated twice along x every
 * 10 mm (pattern6), the whole body shelled to 0.5 mm walls open at the plate's bottom (shell7). */
function bossPlate(){
 return S.validateCadDocument({format:'openphysics-cad',version:16,name:'Bosses',unit:'mm',next_id:8,files:[],workplanes:[],
  commands:[rectangle('sketch1','XY',[0,0],[40,20],['a','b','c','d','bottom','right','top','left']),
   {op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:4,flip:false},
   rectangle('sketch4','XY',[5,8],[4,4],['e','f','g','h','l1','l2','l3','l4']),
   {op:'extrude',id:'extrude5',sketch:'sketch4',body:'body3',operation:'join',depth:10,flip:false},
   {op:'pattern',id:'pattern6',body:'body3',features:['extrude5'],kind:'linear',direction:{plane:'XY',axis:'x',flip:false},spacing:10,count:3},
   {op:'shell',id:'shell7',body:'body3',thickness:0.5,open:['body3/extrude2/sketch1/start']}],
  materials:[],bodies:[],interfaces:[],conditions:[],studies:[]});
}

test('shells, patterns and drafts are added in the writers\' key order with IDs from next_id',()=>{
 const doc=bossPlate(),before=text(doc);
 // keys given out of order, a direction's too, are written in the order of section 4 and section 3
 const linear=F.addFeature(doc,{count:2,spacing:3,direction:{flip:true,axis:'y',plane:'XY'},kind:'linear',features:['extrude5'],body:'body3',op:'pattern'});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.equal(linear.id,'pattern8');
 assert.equal(text(linear.doc.commands.at(-1)),
  '{"op":"pattern","id":"pattern8","body":"body3","features":["extrude5"],"kind":"linear","direction":{"plane":"XY","axis":"y","flip":true},"spacing":3,"count":2}');
 const circular=F.addFeature(doc,{op:'pattern',body:'body3',kind:'circular',count:4,angle:360,
  axis:{flip:false,face:'body3/extrude5/sketch4/side/l1'},features:['extrude5']});
 assert.deepEqual(Object.keys(circular.doc.commands.at(-1)),['op','id','body','features','kind','axis','angle','count']);
 assert.deepEqual(Object.keys(circular.doc.commands.at(-1).axis),['face','flip']);
 const mirror=F.addFeature(doc,{op:'pattern',kind:'mirror',plane:'YZ',features:['extrude5'],body:'body3'});
 assert.deepEqual(mirror.doc.commands.at(-1),{op:'pattern',id:'pattern8',body:'body3',features:['extrude5'],kind:'mirror',plane:'YZ'});
 const draft=F.addFeature(doc,{op:'draft',faces:['body3/pattern6/1/extrude5/sketch4/side/l2'],flip:false,neutral:'XY',angle:3,body:'body3'});
 assert.deepEqual(Object.keys(draft.doc.commands.at(-1)),['op','id','body','angle','neutral','flip','faces']);
 assert.equal(draft.id,'draft8');
 const shell=F.addFeature(doc,{op:'shell',open:['body3/extrude2/sketch1/end'],thickness:1,body:'body3'});
 assert.deepEqual(shell.doc.commands.at(-1),{op:'shell',id:'shell8',body:'body3',thickness:1,open:['body3/extrude2/sketch1/end']});
 assert.equal(F.CAD_COMMAND_PREFIXES.pattern,'pattern');assert.equal(F.CAD_COMMAND_PREFIXES.shell,'shell');assert.equal(F.CAD_COMMAND_PREFIXES.draft,'draft');
 // a key of another kind is refused by the reader, at its path
 refused(()=>F.addFeature(doc,{op:'pattern',kind:'mirror',plane:'YZ',count:2,features:['extrude5'],body:'body3'}),'CAD_SCHEMA','/commands/6/count');
 // the reader's refusals reach the operation: a new extrusion cannot be repeated
 refused(()=>F.addFeature(doc,{op:'pattern',kind:'mirror',plane:'YZ',features:['extrude2'],body:'body3'}),'CAD_PATTERN','/commands/6',
  {reason:'feature',feature:'extrude2',cause:'new'});
 // the contract's example is rebuilt from a blank document with the same bytes (conditions are not
 // features: rebuildFromBlank leaves them to the caller)
 assert.equal(text(F.rebuildFromBlank(example())),text({...example(),version:16,conditions:[],studies:[]}));
});

test('every field but body and kind is editable; edits that break a pattern are refused',()=>{
 const doc=bossPlate();
 const edited=F.editFeature(doc,'pattern6',{spacing:12,count:2,direction:{flip:true,plane:'XY',axis:'x'}});
 assert.deepEqual(edited.commands[4],{op:'pattern',id:'pattern6',body:'body3',features:['extrude5'],kind:'linear',
  direction:{plane:'XY',axis:'x',flip:true},spacing:12,count:2});
 assert.deepEqual(F.CAD_FEATURE_PARAMETERS.pattern,['features','direction','spacing','axis','angle','count','plane']);
 for(const key of ['body','kind'])refused(()=>F.editFeature(doc,'pattern6',{[key]:'x'}),'CAD_SCHEMA','/commands/4/'+key);
 refused(()=>F.editFeature(doc,'shell7',{body:'body9'}),'CAD_SCHEMA','/commands/5/body');
 assert.equal(F.editFeature(doc,'shell7',{thickness:2,open:['body3/extrude2/sketch1/end']}).commands[5].thickness,2);
 // a patterned feature made new, or moved to or after its pattern, is refused (section 4)
 refused(()=>F.editFeature(doc,'extrude5',{operation:'new',body:'body8'}),'CAD_PATTERN','/commands/4',{reason:'feature',feature:'extrude5',cause:'new'});
 refused(()=>F.moveFeature(doc,'extrude5',4),'CAD_FEATURE_ORDER','/commands/3');
 refused(()=>F.editFeature(doc,'pattern6',{count:65}),'CAD_RANGE','/commands/4/count');
});

test('patterns, named faces and named workplanes are dependents',()=>{
 const doc=bossPlate();
 // the pattern repeats extrude5; the shell opens a face of extrude2
 assert.deepEqual(F.featureDependents(doc,'extrude5'),['pattern6']);
 assert.deepEqual(F.featureDependents(doc,'extrude2'),['extrude5','pattern6','shell7']);
 refused(()=>F.deleteFeature(doc,'extrude5'),'CAD_FEATURE_IN_USE','/commands/3',{dependents:['pattern6']});
 // a draft's faces, a direction's face and a neutral plane on a workplane
 let d=F.addWorkplane(doc,{id:'wp8',on_face:'body3/extrude2/sketch1/end',offset:0}).doc;
 d=F.addFeature(d,{op:'draft',body:'body3',angle:2,neutral:'wp8',flip:false,faces:['body3/extrude5/sketch4/side/l3']}).doc;
 d=F.addFeature(d,{op:'pattern',body:'body3',features:['extrude5'],kind:'circular',axis:{face:'body3/extrude5/sketch4/side/l1',flip:false},angle:90,count:2}).doc;
 assert.deepEqual(F.featureDependents(d,'extrude5'),['pattern6','draft9','pattern10']);
 assert.deepEqual(F.featureDependents(d,'wp8'),['draft9']);
 refused(()=>F.deleteFeature(d,'wp8'),'CAD_FEATURE_IN_USE','/workplanes/0',{dependents:['draft9']});
 refused(()=>F.deleteWorkplane(d,'wp8'),'CAD_FEATURE_IN_USE','/workplanes/0',{dependents:['draft9']});
 // the face the workplane lies on keeps extrude2 in use, through the workplane
 assert.ok(F.featureDependents(d,'extrude2').includes('wp8'));
 // a workplane nothing names is deleted; a mirror plane is a dependent too
 const spare=F.addWorkplane(doc,{id:'wp8',origin:[0,0,0],x_axis:[1,0,0],normal:[0,0,1]}).doc;
 assert.deepEqual(F.deleteWorkplane(spare,'wp8').workplanes,[]);
 const mirrored=F.addFeature(spare,{op:'pattern',body:'body3',features:['extrude5'],kind:'mirror',plane:'wp8'}).doc;
 assert.deepEqual(F.featureDependents(mirrored,'wp8'),['pattern9']);
 assert.throws(()=>F.deleteWorkplane(doc,'wp9'),e=>e.code==='CAD_ID_UNKNOWN');
});

test('a unit change scales shell thicknesses and pattern spacings, not angles or counts',()=>{
 let doc=bossPlate();
 doc=F.addFeature(doc,{op:'draft',body:'body3',angle:2.5,neutral:'XY',flip:false,faces:['body3/extrude5/sketch4/side/l3']}).doc;
 const cm=D.changeCadUnit(doc,'cm');
 assert.equal(cm.commands[4].spacing,1);assert.equal(cm.commands[4].count,3);
 assert.equal(cm.commands[5].thickness,0.05);assert.equal(cm.commands[6].angle,2.5);
 assert.ok(S.validateCadDocument(cm));
 assert.equal(text(D.changeCadUnit(cm,'mm')),text(doc));
});

test('copy and inner-wall faces have words in both languages',()=>{
 const doc=bossPlate(),en=e=>e,ko=(e,k)=>k;
 const cases=[
  ['body3/pattern6/2/extrude5/sketch4/side/l1','Side · l1 · copy 2','옆면 · l1 · 사본 2'],
  ['body3/pattern6/1/extrude5/sketch4/end','Extrusion end · copy 1','돌출 끝면 · 사본 1'],
  ['body3/shell7/inner/extrude2/sketch1/side/top','Inner wall · Side · top','안쪽 벽 · 옆면 · top'],
  ['body3/shell7/inner/pattern6/2/extrude5/sketch4/end','Inner wall · Extrusion end · copy 2','안쪽 벽 · 돌출 끝면 · 사본 2']];
 for(const [ref,e,k] of cases){assert.equal(B.cadFaceLabel(ref,en,doc),e,ref);assert.equal(B.cadFaceLabel(ref,ko,doc),k,ref);}
 // the op of the command decides, not the shape of the ID: an ID without a prefix
 const plain=structuredClone(doc);plain.commands[4].id='fins';
 assert.equal(B.cadFaceLabel('body3/fins/2/extrude5/sketch4/end',en,plain),'Extrusion end · copy 2');
 assert.equal(B.cadFaceLabel('body3/fins/2/extrude5/sketch4/end',en,doc),'body3/fins/2/extrude5/sketch4/end');
 // an unknown tail is shown as written
 assert.equal(B.cadFaceLabel('body3/pattern6/2/nowhere/x/y',en,doc),'body3/pattern6/2/nowhere/x/y');
});

/** The record items that name `ref` among their parents. */
const itemOf=(record,ref)=>record.filter(i=>i.from.includes(ref));

test('change records repeat each item for the copies and the inner walls (section 5)',()=>{
 const before=bossPlate(),boss='body3/extrude5/sketch4/side/';
 // splitting a side of the original boss splits the same side of every copy and of the inner walls
 const after=S.validateCadDocument({...before,next_id:11,commands:[...before.commands,{op:'split_side',id:'split8',line:'l1',children:['part9','part10']}]});
 const record=C.changeRecord(before,after);
 const parts=prefix=>[prefix+'part10',prefix+'part9'];
 assert.deepEqual(itemOf(record,boss+'l1'),[{from:[boss+'l1'],to:parts(boss)}]);
 for(const k of [1,2]){
  const copy=`body3/pattern6/${k}/extrude5/sketch4/side/`;
  assert.deepEqual(itemOf(record,copy+'l1'),[{from:[copy+'l1'],to:parts(copy)}],'copy '+k);
  const inner=`body3/shell7/inner/pattern6/${k}/extrude5/sketch4/side/`;
  assert.deepEqual(itemOf(record,inner+'l1'),[{from:[inner+'l1'],to:parts(inner)}],'inner wall of copy '+k);
 }
 assert.deepEqual(itemOf(record,'body3/shell7/inner/'+'extrude5/sketch4/side/l1'),
  [{from:['body3/shell7/inner/extrude5/sketch4/side/l1'],to:parts('body3/shell7/inner/extrude5/sketch4/side/')}]);
 // nothing names a copy that does not exist
 assert.ok(!JSON.stringify(record).includes('pattern6/3/'));
 // a condition on a copy follows its own copy, never the original's
 const withCondition={...before,next_id:12,conditions:[{id:'bc11',kind:'fixed_temperature',kelvin:300,faces:['body3/pattern6/2/extrude5/sketch4/side/l1'],unresolved:[]}]};
 const moved={...after,next_id:12,conditions:withCondition.conditions};
 const out=C.changeRecord(withCondition,moved);
 assert.deepEqual(itemOf(out,'body3/pattern6/2/extrude5/sketch4/side/l1')[0].to,parts('body3/pattern6/2/extrude5/sketch4/side/'));
});

test('change records end the copies and inner walls that an edit removes (section 5)',()=>{
 const before=bossPlate(),ends=(record,ref)=>assert.deepEqual(itemOf(record,ref),[{from:[ref],to:[]}],ref);
 // lowering the count ends the last copy's faces; the other copies and their conditions stay
 const lower=C.changeRecord(before,F.editFeature(before,'pattern6',{count:2}));
 for(const face of ['start','end','side/l1','side/l4'])ends(lower,`body3/pattern6/2/extrude5/sketch4/${face}`);
 ends(lower,'body3/shell7/inner/pattern6/2/extrude5/sketch4/end');
 assert.ok(!JSON.stringify(lower).includes('pattern6/1/'),'copy 1 is kept');
 // editing the spacing or the direction keeps every copy: no item
 assert.deepEqual(C.changeRecord(before,F.editFeature(before,'pattern6',{spacing:11,direction:{plane:'XY',axis:'y',flip:true}})),[]);
 // raising the count adds copies, with no item
 assert.deepEqual(C.changeRecord(before,F.editFeature(before,'pattern6',{count:4})),[]);
 // a face added to the open faces ends with its inner wall; a thickness edit keeps the walls
 const open=C.changeRecord(before,F.editFeature(before,'shell7',{open:['body3/extrude2/sketch1/start','body3/extrude5/sketch4/end']}));
 ends(open,'body3/extrude5/sketch4/end');ends(open,'body3/shell7/inner/extrude5/sketch4/end');
 assert.deepEqual(C.changeRecord(before,F.editFeature(before,'shell7',{thickness:1})),[]);
 // a shell deleted ends every inner wall, copies' included
 const unshelled=C.changeRecord(before,F.deleteFeature(before,'shell7'));
 ends(unshelled,'body3/shell7/inner/extrude2/sketch1/side/top');ends(unshelled,'body3/shell7/inner/pattern6/1/extrude5/sketch4/side/l2');
 assert.ok(!JSON.stringify(unshelled).includes('"body3/extrude2/sketch1/side/top"'),'outer faces are kept');
 // a pattern deleted ends its copies
 const unpatterned=C.changeRecord(before,F.deleteFeature(F.deleteFeature(before,'shell7'),'pattern6'));
 ends(unpatterned,'body3/pattern6/1/extrude5/sketch4/end');ends(unpatterned,'body3/pattern6/2/extrude5/sketch4/side/l3');
});

test('with replay tables, an ended feature ends its copies and their inner walls',()=>{
 // the worker's tables give copy and inner-wall sources under their pattern and shell (section 5);
 // a source of a copy belongs to the original feature, so when that feature ends (here its operation
 // changes) the document rules end the copies' faces, each in one item
 const before=bossPlate(),after=S.validateCadDocument({...before,commands:before.commands.map(c=>c.id==='extrude5'?{...c,operation:'cut'}:c)});
 const table=[{index:0,reference:'body3/pattern6/1/extrude5/sketch4/end',sources:['pattern6/1/extrude5/cap/end']},
  {index:1,reference:'body3/shell7/inner/pattern6/1/extrude5/sketch4/end',sources:['shell7/inner/pattern6/1/extrude5/cap/end']}];
 const record=C.changeRecord(before,after,{beforeTable:table,afterTable:[]});
 for(const ref of table.map(f=>f.reference))assert.deepEqual(itemOf(record,ref),[{from:[ref],to:[]}],ref);
});
