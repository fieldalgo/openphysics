// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D Y6b: boundary names in the model's own style, the highlight of the open node, and
// selection lists from picked faces (physics draft §4.1, check PX2).
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card1=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const card2=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-via-slab-3d.json'),'utf8'));
// the views are the server's recorded check answers (studio_session_fixtures/model3d-check-*.json, written by
// `python tests/simcase/model3d_check_answers.py`; test_studio_model3d_check_fixtures.py asserts they equal the server's
// current answers), not hand-written faces
const answer=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures',`model3d-check-${name}.json`),'utf8')).answer;
const VIEW1=answer('card1').display;

test('Y6b-2: a filled boundary name follows the model\'s style: its tag when the model names boundaries by tag and the tag is the face\'s alone',()=>{
 const f=id=>VIEW1.faces.find(x=>x.id===id),ids=d=>d.geometry.components[Object.keys(d.geometry.components)[0]].features.map(x=>x.name);
 assert.equal(M.styledBoundaryName(f(5),card1(),VIEW1,ids(card1())),'z1','card 1 holds z0: the top is z1');
 const plain=card1();plain.physics.heat.prescribed_temperature={'stack.sub.bottom':'300 K'};
 assert.equal(M.styledBoundaryName(f(5),plain,VIEW1,ids(plain)),'stack.top.top','no tag-named boundary: the latest feature\'s name');
 assert.equal(M.styledBoundaryName(f(4),card1(),VIEW1,ids(card1())),'via.z1','no tag on the face: its own name');
 assert.equal(M.styledBoundaryName(f(6),card1(),VIEW1,ids(card1())),'stack.sub.domain.x0','x0 names three faces: not the face alone');
 // card 2 as the server displays it: the z1 tag spans faces 6 and 7, so no face takes it alone; face 7 is named by its own name
 const view2=answer('card2').display;
 assert.equal(M.styledBoundaryName(view2.faces.find(x=>x.id===7),card2(),view2,ids(card2())),'via.top','card 2 (z0 and z1 held): z1 is not face 7\'s alone');
});

test('Y6b-1: the faces a node\'s boundary names, from the check\'s display: a name, a tag, a selection and an any-list',()=>{
 const view={faces:[{id:0,tag:'z0',names:['domain.z0','stack.sub.bottom']},{id:5,tag:'z1',names:['domain.z1','stack.top.top']},
  {id:6,tag:'x0',names:['stack.sub.domain.x0']},{id:7,tag:'x0',names:['stack.oxide.domain.x0']}]};
 const doc=card1();doc.geometry.components.stack3d.selections={top:{boundary:'stack.top.top'},two:{boundary:{any:['z0','stack.sub.domain.x0']}}};
 assert.deepEqual(M.boundaryFaces(view,doc,'z0'),[0],'a tag');
 assert.deepEqual(M.boundaryFaces(view,doc,'x0'),[6,7],'a tag on several faces');
 assert.deepEqual(M.boundaryFaces(view,doc,'stack.top.top'),[5],'a name');
 assert.deepEqual(M.boundaryFaces(view,doc,'top'),[5],'a selection');
 assert.deepEqual(M.boundaryFaces(view,doc,'two'),[0,6],'an any-list');
 assert.deepEqual(M.nodeBoundary('heat:fixed:z0'),'z0');
 assert.deepEqual(M.nodeBoundary('selection:top'),'top');
 assert.equal(M.nodeBoundary('mesh'),null);
 // the tree: a node per selection under Form result, with its face count
 const rows=M.treeRows(doc,{ok:true,regions:[],display:view},null,{estimateText:()=>'',meshBlocked:()=>null});
 const sel=rows.filter(r=>r.key.startsWith('selection:')).map(r=>[r.key,r.label,r.note]);
 assert.deepEqual(sel,[['selection:top','top','1 face'],['selection:two','two','2 faces']]);
});

// ---- Y6b: selection lists from picked faces (§4.1, PX2) ----
// card 1's faces as its check displays them (meshloom route); card 2's (builder route)
const V1=answer('card1').display;      // card 1, meshloom route
const V2=answer('card2').display;      // card 2, builder route
const ids1=d=>d.geometry.components.stack3d.features.map(x=>x.name);
const ids2=d=>Object.values(d.geometry.components)[0].features.map(x=>x.name);
const pt=d=>d.physics.heat.prescribed_temperature;
const sels=d=>Object.values(d.geometry.components)[0].selections;
// the lone layers document (card 1 without its via and heat source): the extrude route
const loneDoc=()=>{const d=card1(),c=d.geometry.components.stack3d;c.features=c.features.filter(f=>f.type==='layers');delete d.physics.heat.heat_source_density;return d;};
const VE=answer('lone-layers').display;

test('Y6b (1) meshloom: a second face turns the key into an any-selection fixed_temperature_N with one key on it, in place',()=>{
 const r=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));
 assert.deepEqual(sels(r.doc),{fixed_temperature_1:{boundary:{any:['z0','stack.sub.domain.x0']}}});
 assert.deepEqual(pt(r.doc),{fixed_temperature_1:'300 K'});
 assert.equal(r.key,'fixed_temperature_1');
});
test('Y6b (2) meshloom: further faces extend the any-list; the tree row counts its faces',()=>{
 let r=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));
 r=M.addFaceToFixed(r.doc,'meshloom',r.key,20,V1,ids1(r.doc));
 assert.deepEqual(sels(r.doc).fixed_temperature_1.boundary.any,['z0','stack.sub.domain.x0','stack.oxide.domain.y1']);
 const row=M.treeRows(r.doc,{ok:true,regions:[],display:V1,mesh:{ok:true,estimate:{route:'meshloom'}}},null,{estimateText:()=>'',meshBlocked:()=>null}).find(x=>x.key==='heat:fixed:fixed_temperature_1');
 assert.deepEqual([row.label,row.note],['Fixed temperature 1','3 faces · 300 K']);
 assert.deepEqual(M.fixedFeatures(r.doc,'meshloom',V1).map(f=>[f.key,f.faces]),[['fixed_temperature_1',[0,6,20]]]);
});
test('Y6b (3) meshloom: back to one face restores the plain key and removes the selection',()=>{
 let r=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));
 r=M.removeFaceFromFixed(r.doc,'meshloom',r.key,'z0');
 assert.deepEqual(pt(r.doc),{'stack.sub.domain.x0':'300 K'});
 assert.equal(sels(r.doc),undefined);
 assert.equal(r.key,'stack.sub.domain.x0');
});
test('Y6b (4) builder: one key per face with the same value, next to the feature\'s keys, shown as one feature',()=>{
 let r=M.addFaceToFixed(card2(),'builder','z0',0,V2,ids2(card2()));
 r=M.addFaceToFixed(r.doc,'builder',r.key,3,V2,ids2(r.doc));
 assert.deepEqual(Object.entries(pt(r.doc)),[['z0','300 K'],['x0','300 K'],['y1','300 K'],['z1','301 K']]);
 assert.equal(sels(r.doc),undefined,'no selection on the builder route');
 const rows=M.treeRows(r.doc,{ok:true,route:'builder',regions:[],display:V2,mesh:{ok:true,estimate:{route:'builder'}}},null,{estimateText:()=>'',meshBlocked:()=>null}).filter(x=>x.key.startsWith('heat:fixed:'));
 assert.deepEqual(rows.map(x=>[x.key,x.label,x.note]),[['heat:fixed:z0','Fixed temperature 1','4 faces · 300 K'],['heat:fixed:z1','Fixed temperature 2','z1 · 301 K']]);
});
test('Y6b (5) extrude: the same, one key per face, named by its side (the route\'s tags left, right, bottom, top, z0, z1)',()=>{
 const lone=()=>{const d=loneDoc();pt(d).z1='301 K';return d;};
 let r=M.addFaceToFixed(lone(),'extrude','z0',4,VE,ids1(lone()));      // an x0 face: the side left
 r=M.addFaceToFixed(r.doc,'extrude',r.key,13,VE,ids1(lone()));      // a y1 face: the side top
 assert.deepEqual(Object.entries(pt(r.doc)),[['z0','300 K'],['left','300 K'],['top','300 K'],['z1','301 K']]);
 assert.deepEqual(M.fixedFeatures(r.doc,'extrude',VE).map(f=>[f.key,f.keys,f.faces]),[['z0',['z0','left','top'],[0,4,5,6,13,14,15]],['z1',['z1'],[3]]]);
 assert.throws(()=>M.addFaceToFixed(lone(),'extrude','z0',1,VE,ids1(lone())),      // the oxide's bottom, inside
  {message:'On the extrude route a fixed temperature takes a domain side; face 1 is not on one.'});
});
test('Y6b (6) builder and extrude: Remove drops the face\'s key; the value and Delete apply to every key of the feature',()=>{
 let r=M.addFaceToFixed(card2(),'builder','z0',0,V2,ids2(card2()));
 r=M.addFaceToFixed(r.doc,'builder',r.key,3,V2,ids2(r.doc));
 const less=M.removeFaceFromFixed(r.doc,'builder','z0','z0');
 assert.deepEqual(Object.entries(pt(less.doc)),[['x0','300 K'],['y1','300 K'],['z1','301 K']]);
 assert.equal(less.key,'x0','the feature is named by its first key');
 const warm=M.setFixedFeatureValue(r.doc,'builder','z0','310');
 assert.deepEqual(Object.entries(pt(warm)),[['z0','310 K'],['x0','310 K'],['y1','310 K'],['z1','301 K']]);
 assert.deepEqual(pt(M.removeFixedFeature(r.doc,'builder','z0')),{z1:'301 K'});
 // meshloom: Delete takes the feature's selection too
 const m=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));
 const gone=M.removeFixedFeature(m.doc,'meshloom',m.key);
 assert.deepEqual([pt(gone),sels(gone)],[{},undefined]);
});
test('Y6b (7) grouping on builder and extrude is by equal value (no feature id in the format); meshloom keeps one feature per key',()=>{
 const d=card2();pt(d).z1='300 K';
 assert.deepEqual(M.fixedFeatures(d,'builder',V2).map(f=>f.keys),[['z0','z1']],'two features added separately with equal values show as one');
 assert.deepEqual(M.fixedFeatures(d,'meshloom',V2).map(f=>f.keys),[['z0'],['z1']]);
 // the route is the check answer's (the run's own choice); the page makes no guess from the feature types
 assert.equal(M.answeredRoute(answer('lone-layers')),'extrude');
 assert.equal(M.answeredRoute(answer('card1')),'meshloom');
 assert.equal(M.answeredRoute(answer('card2')),'builder');
});
test('Y6b (8) a face already in a feature is refused, with the feature\'s name',()=>{
 assert.throws(()=>M.addFaceToFixed(card1(),'meshloom','z0',0,V1,ids1(card1())),{message:'Face 0 is already in Fixed temperature 1.'});
 const d=card2();
 assert.throws(()=>M.addFaceToFixed(d,'builder','z0',7,V2,ids2(d)),{message:'Face 7 is already in Fixed temperature 2.'});
 assert.throws(()=>M.addFaceToFixed(card1(),'meshloom','z0',1,V1,ids1(card1())),{message:'No single name selects face 1 alone.'});
});
test('Y6b PX2 helper: Add picked face on a selection builds {"boundary": {"any": [...]}}; Remove back to one restores the plain boundary',()=>{
 const d=card1();d.geometry.components.stack3d.selections={lid:{boundary:'stack.top.top'}};
 let s=M.addFaceToSelection(d,'lid',6,V1,ids1(d));
 s=M.addFaceToSelection(s,'lid',9,V1,ids1(s));
 assert.deepEqual(sels(s).lid,{boundary:{any:['stack.top.top','stack.sub.domain.x0','via.x0']}});
 assert.throws(()=>M.addFaceToSelection(s,'lid',5,V1,ids1(s)),{message:'Face 5 is already in lid.'});
 s=M.removeFromSelection(M.removeFromSelection(s,'lid','via.x0'),'lid','stack.top.top');
 assert.deepEqual(sels(s).lid,{boundary:'stack.sub.domain.x0'});
});

test('Y6b-3: on the extrude route the fill is the face\'s side (left, right, bottom, top, z0, z1), the only names the route takes',()=>{
 const lone=card1();lone.geometry.components.stack3d.features=lone.geometry.components.stack3d.features.filter(f=>f.type==='layers');
 const f=id=>VE.faces.find(x=>x.id===id);
 assert.equal(M.styledBoundaryName(f(4),lone,VE,ids1(lone),'extrude'),'left','an x0 face: its side');
 assert.equal(M.styledBoundaryName(f(14),lone,VE,ids1(lone),'extrude'),'top','a y1 face');
 assert.equal(M.styledBoundaryName(f(3),lone,VE,ids1(lone),'extrude'),'z1');
 assert.equal(M.styledBoundaryName(f(1),lone,VE,ids1(lone),'extrude'),null,'not on a side: no name the route takes');
 assert.equal(M.styledBoundaryName(V1.faces.find(x=>x.id===6),card1(),V1,ids1(card1()),'meshloom'),'stack.sub.domain.x0','other routes as before');
});

// ---- Y6b-4: a named selection's faces are the server's (check.selections[].entries) ----
test('Y6b-4: a named selection lights, counts, lists and refuses by the server\'s entries; the client\'s own resolution only without one',()=>{
 const doc=card1();doc.geometry.components.stack3d.selections={lid:{boundary:'stack.top.top'}};
 // the server's recorded answer for this document (model3d-check-card1-lid.json)
 const check={...answer('card1-lid'),regions:[]};
 assert.deepEqual(M.boundaryFaces(V1,doc,'lid'),[5],'the client alone');
 assert.deepEqual(M.resolvedFaces(V1,doc,check,'lid'),[5],'the server\'s entries');
 assert.deepEqual(M.resolvedFaces(V1,doc,{...check,selections:[]},'lid'),[5],'no entry: the client\'s');
 assert.deepEqual(M.resolvedFaces(V1,doc,check,'z0'),[0],'a plain key: the server\'s boundary_keys');
 const W={estimateText:()=>'',meshBlocked:()=>null};
 assert.equal(M.treeRows(doc,check,null,W).find(r=>r.key==='selection:lid').note,'1 face');
 // a fixed temperature on a fixed_temperature_N selection: its faces and the duplicate refusal follow the server
 let r=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));
 assert.deepEqual([sels(r.doc).fixed_temperature_1,pt(r.doc)],[{boundary:{any:['z0','stack.sub.domain.x0']}},{fixed_temperature_1:'300 K'}],
  'the document recorded as model3d-check-card1-fixed1.json');
 const c2={...answer('card1-fixed1'),regions:[]};
 assert.deepEqual(M.fixedFeatures(r.doc,'meshloom',V1,c2)[0].faces,[0,6]);
 assert.equal(M.treeRows(r.doc,c2,null,W).find(x=>x.key==='heat:fixed:fixed_temperature_1').note,'2 faces · 300 K');
 assert.throws(()=>M.addFaceToFixed(r.doc,'meshloom',r.key,6,V1,ids1(r.doc),c2),{message:'Face 6 is already in Fixed temperature 1.'});
 assert.throws(()=>M.addFaceToSelection(doc,'lid',5,V1,ids1(doc),check),{message:'Face 5 is already in lid.'});
 // while a check is running, no count the page cannot back: the selection row has no note; the feature shows its value only
 const busy=M.treeRows(r.doc,c2,null,W,{checking:true});
 assert.equal(M.treeRows(doc,check,null,W,{checking:true}).find(x=>x.key==='selection:lid').note,'');
 assert.equal(busy.find(x=>x.key==='heat:fixed:fixed_temperature_1').note,'300 K');
});

// ---- a fixed temperature's generated selection is edited only through its feature ----
test('a generated selection (a fixed_temperature_N a key uses) cannot be added to, removed from or deleted apart from its feature',()=>{
 let r=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));      // Fixed temperature 1 on fixed_temperature_1
 const words='fixed_temperature_1 belongs to Fixed temperature 1; add or remove its faces there.';
 assert.equal(M.selectionLock(r.doc,'fixed_temperature_1'),words);
 assert.throws(()=>M.addFaceToSelection(r.doc,'fixed_temperature_1',20,V1,ids1(r.doc)),{message:words});
 assert.throws(()=>M.removeFromSelection(r.doc,'fixed_temperature_1','z0'),{message:words});
 // a user's own selection, even one named like it but used by no key, stays editable
 const d=card1();d.geometry.components.stack3d.selections={fixed_temperature_9:{boundary:'z0'},lid:{boundary:'stack.top.top'}};
 assert.equal(M.selectionLock(d,'fixed_temperature_9'),null);assert.equal(M.selectionLock(d,'lid'),null);
});

// ---- a generated name is an identity: never renumbered ----
test('a new feature\'s generated name is fixed_temperature_N: N is the feature\'s number when that name is unused, otherwise one more than the largest number in use; deleting a feature renames nothing',()=>{
 // two features of two faces: fixed_temperature_1 (z0 + x0 side face 6), fixed_temperature_2 (z1 + face 13)
 let d=card1();pt(d).z1='300 K';
 let r=M.addFaceToFixed(d,'meshloom','z0',6,V1,ids1(d));d=r.doc;
 r=M.addFaceToFixed(d,'meshloom','z1',13,V1,ids1(d));d=r.doc;
 assert.deepEqual(Object.keys(pt(d)),['fixed_temperature_1','fixed_temperature_2']);
 const kept=JSON.stringify(sels(d).fixed_temperature_2);
 d=M.removeFixedFeature(d,'meshloom','fixed_temperature_1');
 assert.deepEqual(Object.keys(pt(d)),['fixed_temperature_2'],'not renumbered');
 assert.equal(JSON.stringify(sels(d).fixed_temperature_2),kept,'its entry untouched');
 pt(d).z0='300 K';
 r=M.addFaceToFixed(d,'meshloom','z0',20,V1,ids1(d));
 assert.equal(r.key,'fixed_temperature_3','fixed_temperature_2 (the feature\'s number) is in use: one more than the largest number in use, never _2_2 and never 1');
 assert.deepEqual(M.fixedFeatures(r.doc,'meshloom',V1).map(f=>[f.n,f.key]),[[1,'fixed_temperature_2'],[2,'fixed_temperature_3']],'labels stay positional');
 // the commonest case: the name is unused, so N is the feature's number
 d=card1();pt(d).z1='300 K';
 assert.equal(M.addFaceToFixed(d,'meshloom','z1',13,V1,ids1(d)).key,'fixed_temperature_2','Fixed temperature 2 is fixed_temperature_2');
});
test('results name a generated key\'s feature in that run\'s document; a plain key is as before',()=>{
 let d=card1();pt(d).z1='300 K';
 let r=M.addFaceToFixed(d,'meshloom','z1',13,V1,ids1(d));d=M.removeFixedFeature(r.doc,'meshloom','z0');
 const values={...JSON.parse(JSON.stringify(require(path.join(__dirname,'studio_session_fixtures','model3d-run-record.json')).values)),
  heat_rate_by_selection:{z0:{value:-4,unit:'W'},fixed_temperature_7:{value:4,unit:'W'}}};
 const doc=JSON.parse(JSON.stringify(d));doc.physics.heat.prescribed_temperature={z0:'300 K',fixed_temperature_7:'300 K'};
 doc.geometry.components.stack3d.selections={fixed_temperature_7:{boundary:{any:['z1','stack.top.domain.x1']}}};
 const labels=M.valuesRows(values,'um',{document:doc}).map(x=>x[0]);
 assert.ok(labels.includes('Heat rate through z0'));
 assert.ok(labels.includes('Heat rate through Fixed temperature 2 (fixed_temperature_7)'),labels.join(' | '));
 assert.ok(M.valuesRows(values,'um').map(x=>x[0]).includes('Heat rate through fixed_temperature_7'),'without the document: the key');
});

// ---- any selector the server takes; region selections; the 3D component by name ----
test('a selection of any selector form counts the server\'s faces; a region selection lights no face; the 3D component is the one named',()=>{
 const doc=card1();doc.geometry.components.stack3d.selections={around:{boundary:{of:'via'}},cu:{region:{material:'Cu'}},mixed:{boundary:{any:['z0',{of:'via'}]}}};
 const check={...answer('card1-selector-forms'),regions:[]};      // the server's recorded answer for this document
 const notes=Object.fromEntries(M.treeRows(doc,check,null,{estimateText:()=>'',meshBlocked:()=>null}).filter(r=>r.key.startsWith('selection:')).map(r=>[r.label,r.note]));
 assert.deepEqual(notes,{around:'6 faces',cu:'region',mixed:'7 faces'});
 assert.deepEqual(M.resolvedFaces(V1,doc,check,'cu'),[],'a region selection names no face');
 assert.equal(M.listedNames(doc.geometry.components.stack3d.selections.mixed),null,'not a list of names: no per-name list');
 assert.deepEqual(M.listedNames({boundary:{any:['z0','z1']}}),['z0','z1']);assert.deepEqual(M.listedNames({boundary:'z0'}),['z0']);
 assert.throws(()=>M.addFaceToSelection(doc,'around',5,V1,ids1(doc),check),{message:'Add picked face takes a boundary selection of names; around is not one.'});
 // a 2D component first: the helpers read and write the 3D one
 const two=card1();two.geometry.components={fp:{dimension:'2d',length_unit:'um',domain:{xmin:0,xmax:1,ymin:0,ymax:1},features:[]},...two.geometry.components};
 two.geometry.components.stack3d.selections={lid:{boundary:'stack.top.top'}};
 assert.deepEqual(M.boundaryFaces(V1,two,'lid'),[5]);
 const r=M.addFaceToFixed(two,'meshloom','z0',6,V1,ids1(two));
 assert.ok(r.doc.geometry.components.stack3d.selections.fixed_temperature_1&&!r.doc.geometry.components.fp.selections,'written into the 3D component');
});

// ---- boundary keys: the server resolves each written key; the page compares it with the picked face ----
test('boundary keys: a plain key\'s faces are the server\'s (check.boundary_keys); a refused selection has none',()=>{
 // card 2 (builder route) with lid = {boundary: domain.z1}: the server's recorded answer (model3d-check-card2-selection.json)
 const doc=card2();Object.values(doc.geometry.components).find(c=>c.dimension==='3d').selections={lid:{boundary:'domain.z1'}};
 const check={...answer('card2-selection'),regions:[]};
 assert.deepEqual(M.resolvedFaces(V2,doc,check,'z0'),[4,5],'the server\'s faces for the key');
 assert.deepEqual(M.resolvedFaces(V2,doc,check,'lid'),[],'a selection the route refuses names no face');
 assert.deepEqual(M.resolvedFaces(V2,doc,{display:V2},'z0'),[4,5],'no answer yet: the page\'s own');
 assert.equal(M.treeRows(doc,check,null,{estimateText:()=>'',meshBlocked:()=>null}).find(r=>r.key==='heat:fixed:z0').note,'z0 · 300 K');
});
test('boundary keys: the written name must cover exactly what the edit means, or the edit is refused in words',()=>{
 assert.equal(M.writtenFacesProblem({name:'z1',faceId:5,expected:[5],server:[5]}),null);
 assert.equal(M.writtenFacesProblem({name:'x1',faceId:13,expected:[13],server:[11,12,13]}),
  'The name x1 written for face 13 covers faces 11, 12, 13 on the server, not face 13 alone; nothing was changed.');
 assert.equal(M.writtenFacesProblem({name:'q',faceId:2,expected:[2],server:[]}),
  'The name q written for face 2 covers no face on the server, not face 2 alone; nothing was changed.');
 assert.equal(M.writtenFacesProblem({name:'x1',faceId:13,expected:[0,13],server:[0,11,12,13],feature:2}),
  'Adding face 13 to Fixed temperature 2 would also take faces 11, 12; nothing was changed.');
 assert.equal(M.sideText('left',[4,5,6],'x0'),'left covers faces 4, 5, 6 (the x0 side).');
});

// ---- a face is placed in a fixed temperature only on the route the current document's check answer names ----
test('the route: the current document\'s check answer names it, also when the estimate is refused; none before that answer',()=>{
 const refused=answer('lone-layers-refused');
 assert.equal(refused.mesh.ok,false,'the recorded answer refuses the element size');
 assert.equal(M.answeredRoute(refused),'extrude','the route is answered all the same');
 assert.equal(M.faceRouteProblem(M.answeredRoute(refused)),null);
 assert.equal(M.answeredRoute(refused,true),null,'a check is running: the answer is for an earlier document');
 assert.equal(M.answeredRoute(refused,false,{ok:false,refused:'cannot be formed'}),null,'the current document is refused');
 assert.equal(M.answeredRoute(null),null);
 assert.equal(M.faceRouteProblem(null),'Wait for the check to answer, then use the face.');
 assert.equal(M.faceRouteProblem(null,{checking:true,refused:null}),'Wait for the check to answer, then use the face.');
 assert.equal(M.faceRouteProblem(null,{checking:false,refused:{ok:false}}),'The geometry is refused (see Messages): fix it, then use the face.',
  'the answer has come: the words say what blocks the face, not to wait');
 assert.equal(M.faceRouteProblem(null,{checking:true,refused:{ok:false}}),'Wait for the check to answer, then use the face.','a new check runs');
});
test('the extrude route groups by the answered route: z0, left and top are one feature, and Delete removes all three',()=>{
 const rec=JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures','model3d-check-lone-layers-refused.json'),'utf8'));
 const doc=loneDoc();doc.mesh.element_size='0.5 um';
 doc.physics.heat.prescribed_temperature={z0:'300 K',left:'300 K',top:'300 K',z1:'310 K'};
 const ans={...rec.answer,regions:[]},route=M.answeredRoute(ans); // the recording keeps no region list
 const rows=M.treeRows(doc,ans,null,{estimateText:()=>'',meshBlocked:()=>null}).filter(x=>x.key.startsWith('heat:fixed:'));
 assert.deepEqual(rows.map(x=>[x.key,x.label]),[['heat:fixed:z0','Fixed temperature 1'],['heat:fixed:z1','Fixed temperature 2']]);
 assert.deepEqual(M.fixedFeatures(doc,route,ans.display,ans).map(f=>f.keys),[['z0','left','top'],['z1']]);
 assert.deepEqual(pt(M.removeFixedFeature(doc,route,'z0')),{z1:'310 K'});
 // while a check of this document runs, the route is not known: each key is listed as written, as its own row
 const waiting=M.treeRows(doc,ans,null,{estimateText:()=>'',meshBlocked:()=>null},{checking:true}).filter(x=>x.key.startsWith('heat:fixed:'));
 assert.deepEqual(waiting.map(x=>x.key),['heat:fixed:z0','heat:fixed:left','heat:fixed:top','heat:fixed:z1']);
});

// ---- one fixed temperature per face: Use for → Fixed temperature and Add fixed temperature refuse a key on a face that
// a fixed temperature already holds, in the words Add picked face uses; the faces are the server's answer for the edit ----
test('one fixed temperature per face: a new key on a face already in a fixed temperature is refused, whichever way it is added',()=>{
 const a=answer('card1-fixed-overlap');      // the edited document: both keys below, and z1, added
 const built=card1(),comp=built.geometry.components.stack3d;
 comp.selections={...(comp.selections||{}),fixed_temperature_2:{boundary:{any:['stack.sub.domain.x0','stack.top.domain.x1']}}};
 built.physics.heat.prescribed_temperature={z0:'300 K',fixed_temperature_2:'310 K'};
 assert.equal(M.fixedOwnerProblem(built,'stack.sub.domain.x0',a),'Face 6 is already in Fixed temperature 2.','Use for on face 6');
 assert.equal(M.fixedOwnerProblem(built,'stack.top.domain.x1',a),'Face 13 is already in Fixed temperature 2.','Add fixed temperature by name');
 assert.equal(M.fixedOwnerProblem(built,'z0',a),'Face 0 is already in Fixed temperature 1.','a key the document already has');
 assert.equal(M.fixedOwnerProblem(built,'z1',a),null,'face 5 is free');
 assert.equal(M.fixedOwnerProblem(built,'nowhere',a),null,'a name the answer gives no faces for is left to the run');
 // the words are Add picked face's
 const fe=M.fixedFeatures(built,'meshloom',a.display,a).find(f=>f.key==='z0');
 assert.throws(()=>M.addFaceToFixed(built,'meshloom','z0',6,a.display,ids1(built),a),{message:'Face 6 is already in Fixed temperature 2.'});
 assert.deepEqual(fe.faces,[0]);
 // the extrude route: a side already held is refused; the route is the answer's
 const r=answer('lone-layers-refused'),lone=loneDoc();lone.mesh.element_size='0.5 um';
 lone.physics.heat.prescribed_temperature={z0:'300 K',left:'300 K',top:'300 K',z1:'310 K'};
 const held=structuredClone(lone);delete held.physics.heat.prescribed_temperature.left;
 assert.equal(M.fixedOwnerProblem(held,'left',{...r,boundary_keys:r.boundary_keys}),null,'left is free before it is added');
 assert.equal(M.fixedOwnerProblem(lone,'z1',r),'Face 3 is already in Fixed temperature 2.');
});

// ---- a selection named fixed_temperature_K that a prescribed-temperature key names belongs to that fixed temperature,
// whatever its selector's form: locked on its own page, deleted with the feature; a plain name is edited as a one-entry
// list; a form the page cannot edit is shown read-only, as the server resolves it ----
const withFixed2=selector=>{const d=card1(),c=d.geometry.components.stack3d;
 c.selections={...(c.selections||{}),fixed_temperature_2:{boundary:selector}};
 d.physics.heat.prescribed_temperature={z0:'300 K',fixed_temperature_2:'310 K'};return d;};
const LOCK2='fixed_temperature_2 belongs to Fixed temperature 2; add or remove its faces there.';
test('the lock is by name and reference: a plain name is a one-entry list, edited and deleted with its feature',()=>{
 const doc=withFixed2('stack.top.domain.x1'),a=answer('card1-fixed-plain');
 assert.equal(M.selectionLock(doc,'fixed_temperature_2'),LOCK2);
 const f=M.fixedFeatures(doc,'meshloom',a.display,a).find(x=>x.key==='fixed_temperature_2');
 assert.deepEqual([f.n,f.names,f.selection,f.faces,f.readOnly],[2,['stack.top.domain.x1'],'fixed_temperature_2',[13],false]);
 const r=M.addFaceToFixed(doc,'meshloom','fixed_temperature_2',6,a.display,ids1(doc),a);
 assert.equal(r.key,'fixed_temperature_2');
 assert.deepEqual(sels(r.doc).fixed_temperature_2,{boundary:{any:['stack.top.domain.x1','stack.sub.domain.x0']}});
 assert.deepEqual(pt(r.doc),{z0:'300 K',fixed_temperature_2:'310 K'});
 assert.throws(()=>M.removeFaceFromFixed(doc,'meshloom','fixed_temperature_2','stack.top.domain.x1'),
  {message:'Fixed temperature 2 keeps at least one face; Delete removes it.'});
 const gone=M.removeFixedFeature(doc,'meshloom','fixed_temperature_2');
 assert.deepEqual(pt(gone),{z0:'300 K'});
 assert.equal(sels(gone)?.fixed_temperature_2,undefined,'Delete removes the key and its selection');
 // a selection of that name that no key names is the user's own
 const free=withFixed2('stack.top.domain.x1');delete free.physics.heat.prescribed_temperature.fixed_temperature_2;
 assert.equal(M.selectionLock(free,'fixed_temperature_2'),null);
});
test('the lock is by name and reference: a form the page cannot edit is read-only, its faces the server\'s, and deleted with its feature',()=>{
 const doc=withFixed2({provenance:'stack.top.domain.x1'}),a=answer('card1-fixed-other');
 assert.equal(M.selectionLock(doc,'fixed_temperature_2'),LOCK2);
 const f=M.fixedFeatures(doc,'meshloom',a.display,a).find(x=>x.key==='fixed_temperature_2');
 assert.deepEqual([f.n,f.selection,f.faces,f.readOnly],[2,'fixed_temperature_2',[13],true]);
 const words='fixed_temperature_2 is written in a form this page does not edit; it is shown as the server resolves it.';
 assert.equal(M.fixedReadOnlyText('fixed_temperature_2'),words);
 assert.throws(()=>M.addFaceToFixed(doc,'meshloom','fixed_temperature_2',6,a.display,ids1(doc),a),{message:words});
 assert.throws(()=>M.removeFaceFromFixed(doc,'meshloom','fixed_temperature_2','fixed_temperature_2'),{message:words});
 assert.throws(()=>M.addFaceToSelection(doc,'fixed_temperature_2',6,a.display,ids1(doc),a),{message:LOCK2});
 const gone=M.removeFixedFeature(doc,'meshloom','fixed_temperature_2');
 assert.deepEqual(pt(gone),{z0:'300 K'});
 assert.equal(sels(gone)?.fixed_temperature_2,undefined);
});

// ---- an edit that waited for the server is written only over the model it was built from ----
test('the commit guard: an edit built from an earlier model is not written, and the words say what was not done',()=>{
 const built=card1(),same=built,changed=structuredClone(built);
 assert.equal(M.staleEdit(built,same,'nothing was written.'),null,'the same model: written');
 assert.equal(M.staleEdit(built,changed,'nothing was written.'),'The model changed while the check ran; nothing was written.');
 assert.equal(M.staleEdit(built,changed,M.SELECTION_NOT_MADE),'The model changed while the check ran; no selection was made. Use the face again.');
 assert.equal(M.staleEdit(built,structuredClone(built),'x'),'The model changed while the check ran; x','an equal copy is another model: the page keeps one object per edit');
});

// ---- an open page follows its feature after an edit, Undo or Redo: a Fixed temperature, and a generated selection's page ----
test('an open generated selection follows its feature when Undo removes it; a Fixed temperature follows its key; no route, no move',()=>{
 const a=answer('card1'),d0=card1();      // z0 alone
 const d1=card1(),c=d1.geometry.components.stack3d;      // Add picked face 6 on z0: fixed_temperature_1 = {any: [z0, stack.sub.domain.x0]}
 c.selections={...(c.selections||{}),fixed_temperature_1:{boundary:{any:['z0','stack.sub.domain.x0']}}};
 d1.physics.heat.prescribed_temperature={fixed_temperature_1:'300 K'};
 const open=M.followedNode('selection:fixed_temperature_1',d1,'meshloom',a.display,a,[]);
 assert.deepEqual(open,{selection:'selection:fixed_temperature_1',names:['z0','stack.sub.domain.x0']},'open: it remembers its feature\'s names');
 assert.deepEqual(M.followedNode('selection:fixed_temperature_1',d0,'meshloom',a.display,a,open.names),{selection:'heat:fixed:z0',names:['z0']},
  'Undo: the selection is gone; the page opens the feature that holds one of those names');
 assert.deepEqual(M.followedNode('selection:lid',d0,'meshloom',a.display,a,[]),{selection:'form',names:[]},'a selection of the user\'s own that is gone: Form result');
 // a Fixed temperature follows its key: Redo turns z0 into fixed_temperature_1
 const f=M.followedNode('heat:fixed:z0',d0,'meshloom',a.display,a,[]);
 assert.deepEqual(f,{selection:'heat:fixed:z0',names:['z0']});
 assert.deepEqual(M.followedNode('heat:fixed:z0',d1,'meshloom',a.display,a,f.names),{selection:'heat:fixed:fixed_temperature_1',names:['z0','stack.sub.domain.x0']});
 assert.deepEqual(M.followedNode('heat:fixed:gone',d0,'meshloom',a.display,a,['nowhere']),{selection:'heat',names:['nowhere']});
 // while the current document has no check answer, the route is not known: the page stays where it is
 assert.deepEqual(M.followedNode('selection:fixed_temperature_1',d0,null,a.display,a,open.names),{selection:'selection:fixed_temperature_1',names:open.names});
});

// ---- on the builder and extrude routes a named selection shows the server's refusal words, not a count of 0 faces ----
test('a named selection on a route that takes none: the tree note and the page say the server\'s words',()=>{
 const W={estimateText:()=>'',meshBlocked:()=>null};
 for(const [rec,make,words] of [['card2-selection',card2,'the builder route takes no selections'],
  ['lone-layers-selection',loneDoc,'the extrude route takes no selections']]){
  const a={...answer(rec),regions:[]},doc=make();
  Object.values(doc.geometry.components).find(c=>c.dimension==='3d').selections={lid:{boundary:'domain.z1'}};
  assert.equal(M.selectionRefusal(a,'lid'),words,rec);
  assert.equal(M.treeRows(doc,a,null,W).find(r=>r.key==='selection:lid').note,words,rec);
 }
 const a1=answer('card1');
 assert.equal(M.selectionRefusal(a1,'stack.top.top'),null,'no such selection: nothing to say');
 assert.equal(M.selectionRefusal(null,'lid'),null);
});

// ---- the two "current" predicates: a face is lit or picked on the kept mesh, and on the shown run, only when it is of the
// current geometry ----
test('the kept mesh is current when the check meshes the same key; the shown run when its geometry equals the model\'s',async()=>{
 const X=await import(STATIC+'workspace-model3d-session.mjs');
 const view={key:'k1'};
 assert.equal(X.meshIsCurrent(view,{ok:true,mesh:{ok:true,key:'k1'}}),true);
 assert.equal(X.meshIsCurrent(view,{ok:true,mesh:{ok:true,key:'k2'}}),false,'another mesh key: an earlier geometry or mesh block');
 assert.equal(X.meshIsCurrent(view,{ok:true,mesh:{ok:false,refused:'too fine'}}),false,'the current document does not mesh');
 assert.equal(X.meshIsCurrent(null,{ok:true,mesh:{ok:true,key:'k1'}}),false,'no mesh kept');
 assert.equal(X.meshIsCurrent(view,null),false,'no answer for the current document');
 const doc=card1(),rec={document:card1()};
 assert.equal(X.runIsCurrent(rec,doc),true);
 const hotter=card1();hotter.physics.heat.prescribed_temperature.z0='310 K';
 assert.equal(X.runIsCurrent(rec,hotter),true,'the geometry is the same: a heat edit keeps the faces');
 const reordered=card1();reordered.geometry=Object.fromEntries(Object.entries(reordered.geometry).reverse());
 assert.equal(X.runIsCurrent(rec,reordered),true,'compared canonically: key order does not count');
 const thinner=card1();thinner.geometry.parameters.t_ox.value=5;
 assert.equal(X.runIsCurrent(rec,thinner),false,'another geometry');
 assert.equal(X.runIsCurrent(null,doc),false,'no run shown');
});

// ---- a selection a fixed-temperature key names belongs to that fixed temperature, whatever its name ----
const withLid=(lid,prescribed)=>{const d=card1(),c=d.geometry.components.stack3d;
 c.selections={...(c.selections||{}),lid:{boundary:lid}};d.physics.heat.prescribed_temperature=prescribed;return d;};
test('a selection the user named is its fixed temperature\'s when a key names it: locked on its own page, edited under one fixed temperature per face',()=>{
 // (a) lid = stack.top.domain.x1 at 310 K beside stack.sub.domain.x0 at 305 K (face 6)
 const a=answer('card1-lid-fixed'),doc=withLid('stack.top.domain.x1',{z0:'300 K','stack.sub.domain.x0':'305 K',lid:'310 K'});
 const lock='lid belongs to Fixed temperature 3; add or remove its faces there.';
 assert.equal(M.selectionLock(doc,'lid'),lock);
 assert.throws(()=>M.addFaceToSelection(doc,'lid',6,a.display,ids1(doc),a),{message:lock},'the selection page adds nothing');
 const f=M.fixedFeatures(doc,'meshloom',a.display,a).find(x=>x.key==='lid');
 assert.deepEqual([f.n,f.selection,f.names,f.faces],[3,'lid',['stack.top.domain.x1'],[13]]);
 assert.throws(()=>M.addFaceToFixed(doc,'meshloom','lid',6,a.display,ids1(doc),a),{message:'Face 6 is already in Fixed temperature 2.'});
 const r=M.addFaceToFixed(doc,'meshloom','lid',12,a.display,ids1(doc),a);
 assert.deepEqual([r.key,sels(r.doc).lid],['lid',{boundary:{any:['stack.top.domain.x1','stack.oxide.domain.x1']}}],'a free face is added to lid itself');
 // (b) lid = {any: [stack.top.domain.x1, stack.oxide.domain.x1]} at 310 K: locked; Delete of the feature removes key and selection
 const b=answer('card1-lid-list'),doc2=withLid({any:['stack.top.domain.x1','stack.oxide.domain.x1']},{z0:'300 K',lid:'310 K'});
 assert.equal(M.selectionLock(doc2,'lid'),'lid belongs to Fixed temperature 2; add or remove its faces there.');
 assert.deepEqual(M.fixedFeatures(doc2,'meshloom',b.display,b).find(x=>x.key==='lid').faces,[12,13]);
 const gone=M.removeFixedFeature(doc2,'meshloom','lid');
 assert.deepEqual([pt(gone),sels(gone)?.lid],[{z0:'300 K'},undefined]);
 // a selection no key names stays the user's own
 assert.equal(M.selectionLock(withLid('stack.top.domain.x1',{z0:'300 K'}),'lid'),null);
});

// ---- the Fixed temperature page without a route: it keeps the key's Temperature and says what holds the rest back ----
test('the Fixed temperature page\'s words without a route: a running check, or a refused geometry; none once answered',()=>{
 assert.equal(M.fixedWaitText({checking:false,refused:null}),null,'answered: the page is whole');
 assert.equal(M.fixedWaitText({checking:true,refused:null}),'The check is running: adding or removing faces and Delete wait for its answer.');
 assert.equal(M.fixedWaitText({checking:false,refused:{ok:false,refused:'unknown key'}}),
  'The geometry is refused (see Messages): fix it, then add or remove faces or delete this fixed temperature.');
 assert.equal(M.fixedWaitText({checking:true,refused:{ok:false,refused:'unknown key'}}),
  'The check is running: adding or removing faces and Delete wait for its answer.','a new check of a refused model is running');
 // the Temperature edits the keys the page shows, grouped as the last answered route grouped them
 const d=loneDoc();d.physics.heat.prescribed_temperature={z0:'300 K',left:'300 K',z1:'310 K'};
 assert.deepEqual(pt(M.setFixedFeatureValue(d,'extrude','z0','305')),{z0:'305 K',left:'305 K',z1:'310 K'});
 assert.deepEqual(pt(M.setFixedFeatureValue(d,null,'z0','305')),{z0:'305 K',left:'300 K',z1:'310 K'},'no route ever answered: the open key only');
});

// ---- every selection reachable from a fixed-temperature key through selection names is that feature's; a selection
// that anything still names is not deleted ----
const withSels=(selections,prescribed,more={})=>{const d=card1(),c=d.geometry.components.stack3d;c.selections=selections;
 d.physics.heat={...d.physics.heat,prescribed_temperature:prescribed,...more};return d;};
test('the lock follows selection names from a key, through chains and cycles',()=>{
 const pt3={z0:'300 K','stack.sub.domain.x0':'305 K',lid:'310 K'};
 const chain=withSels({lid:{boundary:'inner'},inner:{boundary:'stack.top.domain.x1'}},pt3);
 assert.equal(M.selectionLock(chain,'lid'),'lid belongs to Fixed temperature 3; add or remove its faces there.');
 assert.equal(M.selectionLock(chain,'inner'),'inner belongs to Fixed temperature 3 (through lid); add or remove its faces there.');
 assert.throws(()=>M.addFaceToSelection(chain,'inner',6,V1,ids1(chain)),{message:'inner belongs to Fixed temperature 3 (through lid); add or remove its faces there.'});
 // a chain of three, nested in other forms
 const three=withSels({lid:{boundary:{any:['a','z1']}},a:{boundary:{any:[{of:'b'}]}},b:{region:{material:'Cu'}},free:{boundary:'z1'}},pt3);
 assert.match(M.selectionLock(three,'b'),/^b belongs to Fixed temperature 3 \(through lid\)/);
 assert.equal(M.selectionLock(three,'free'),null,'a selection no key reaches is the user\'s own');
 // a cycle ends
 const cycle=withSels({lid:{boundary:{any:['loop','z1']}},loop:{boundary:{any:['lid']}}},pt3);
 assert.match(M.selectionLock(cycle,'loop'),/^loop belongs to Fixed temperature 3 \(through lid\)/);
 assert.equal(M.selectionLock(cycle,'lid'),'lid belongs to Fixed temperature 3; add or remove its faces there.');
});
test('a selection that anything still names is not deleted; the words name what uses it',()=>{
 const doc=withSels({lid:{boundary:'inner'},inner:{boundary:'stack.top.domain.x1'},free:{boundary:'z1'}},{z0:'300 K',lid:'310 K'});
 assert.equal(M.deleteSelectionProblem(doc,'inner'),'inner is used by selection lid; remove that use first.');
 assert.equal(M.deleteSelectionProblem(doc,'lid'),'lid is used by physics.heat.prescribed_temperature.lid; remove that use first.');
 assert.equal(M.deleteSelectionProblem(doc,'free'),null);
 // a use is a key of a boundary-name map of the heat entry: prescribed_temperature, inward_heat_flux or convection
 const other=withSels({side:{boundary:'stack.top.domain.x1'},top:{boundary:'z1'}},{z0:'300 K'},{convection:{side:{h:'10 W/(m^2 K)',T_inf:'300 K'}},inward_heat_flux:{top:'5 W/m^2'}});
 assert.equal(M.deleteSelectionProblem(other,'side'),'side is used by physics.heat.convection.side; remove that use first.');
 assert.equal(M.deleteSelectionProblem(other,'top'),'top is used by physics.heat.inward_heat_flux.top; remove that use first.');
 const two=withSels({x:{boundary:'z1'},y:{boundary:'x'},w:{boundary:{any:['x','z0']}}},{x:'300 K'},{inward_heat_flux:{x:'1 W/m^2'}});
 assert.equal(M.deleteSelectionProblem(two,'x'),'x is used by selection y, selection w, physics.heat.prescribed_temperature.x and physics.heat.inward_heat_flux.x; remove those uses first.');
 // a region-keyed map is not a use: a selection named like a region key may be deleted (the server asks for it gone)
 const via=withSels({via:{boundary:'via.z1'}},{z0:'300 K'},{heat_source_density:{via:'1e12 W/m^3'}});
 assert.equal(M.deleteSelectionProblem(via,'via'),null);
 const cu=withSels({Cu:{boundary:'via.z1'}},{z0:'300 K'},{heat_source_density:{Cu:'1e12 W/m^3'}});
 assert.equal(M.deleteSelectionProblem(cu,'Cu'),null);
 // a value elsewhere in physics equal to the name is not a use either
 const typed=withSels({'thermal.steady3d':{boundary:'z1'}},{z0:'300 K'});
 assert.equal(M.deleteSelectionProblem(typed,'thermal.steady3d'),null);
 // the Fixed temperature page's own Delete keeps a selection another selection still names
 const kept=M.removeFixedFeature(withSels({lid:{boundary:'stack.top.domain.x1'},outer:{boundary:'lid'}},{z0:'300 K',lid:'310 K'}),'meshloom','lid');
 assert.deepEqual([pt(kept),Object.keys(sels(kept))],[{z0:'300 K'},['lid','outer']]);
});
test('the owner of a selection reached through another is the feature of the key, and back to one face keeps a selection still named',()=>{
 const chain=withSels({lid:{boundary:'inner'},inner:{boundary:'stack.top.domain.x1'}},{z0:'300 K',lid:'310 K'});
 const o=M.selectionOwner(chain,'inner');
 assert.deepEqual([o.n,o.key,o.selection],[2,'lid','lid'],'Open Fixed temperature 2 opens the key lid');
 assert.equal(M.selectionOwner(chain,'z0'),null);
 const two=withSels({fixed_temperature_1:{boundary:{any:['z0','stack.sub.domain.x0']}},outer:{boundary:'fixed_temperature_1'}},{fixed_temperature_1:'300 K'});
 const r=M.removeFaceFromFixed(two,'meshloom','fixed_temperature_1','stack.sub.domain.x0');
 assert.deepEqual([r.key,pt(r.doc),Object.keys(sels(r.doc))],['z0',{z0:'300 K'},['fixed_temperature_1','outer']],'outer still names it: it stays');
});

// ---- a remembered route counts only for the document and route-deciding inputs it answered ----
test('the route basis is the 3D component\'s name and its features\' types; a remembered route holds only on the same basis',()=>{
 const c1=card1(),c2=card2();
 assert.equal(M.routeBasis(c1),JSON.stringify(['stack3d',['layers','box']]));
 const memo1={route:'meshloom',basis:M.routeBasis(c1)},memo2={route:'builder',basis:M.routeBasis(c2)};
 assert.equal(M.rememberedRoute(memo1,c1),'meshloom');
 assert.equal(M.rememberedRoute(memo1,c2),null,'another document');
 assert.equal(M.rememberedRoute(memo2,c1),null);
 assert.equal(M.rememberedRoute(null,c1),null);
 // what does not decide the route keeps it: a temperature, a length, a parameter, the mesh, an unknown key on a feature
 const same=card1();same.physics.heat.prescribed_temperature.z0='310 K';same.geometry.components.stack3d.features[1].xmax=150;
 same.geometry.parameters.t_ox.value=5;same.mesh.element_size='40 um';same.geometry.components.stack3d.features[1].x=-1e6;
 assert.equal(M.rememberedRoute(memo1,same),'meshloom');
 // what decides it drops it: a feature added, deleted or of another type, its order, the component's name
 const added=card1();added.geometry.components.stack3d.features.push({name:'b2',type:'box',xmin:0,xmax:1,ymin:0,ymax:1,zmin:0,zmax:1,material:'Cu'});
 const lone=loneDoc(),typed=card1();typed.geometry.components.stack3d.features[1].type='cylinder';
 const moved=card1();moved.geometry.components.stack3d.features.reverse();
 const renamed=card1();renamed.geometry.components={other:renamed.geometry.components.stack3d};
 for(const [what,d] of [['added',added],['deleted (lone layers)',lone],['another type',typed],['reordered',moved],['renamed',renamed]])
  assert.equal(M.rememberedRoute(memo1,d),null,what);
});
test('the Fixed temperature page without a route groups only by a route remembered for this basis, else sets the open key alone and says so',()=>{
 const ONE='Only z0 is set here; the fixed temperature\'s other keys, if any, appear when the check answers.';
 // (1) card 1 answered (meshloom), card 2 open with z0 and x0 at 300 K: no remembered route; z0 alone, said
 const c2=card2();c2.physics.heat.prescribed_temperature={z0:'300 K',x0:'300 K',z1:'301 K'};
 const memo1={route:'meshloom',basis:M.routeBasis(card1())};
 const p1=M.fixedPageWithoutRoute(c2,'z0',memo1,{checking:true});
 assert.deepEqual([p1.route,p1.keys,p1.names,p1.oneKey],[null,['z0'],['z0'],ONE]);
 assert.deepEqual(pt(M.setFixedFeatureValue(c2,p1.route,'z0','310')),{z0:'310 K',x0:'300 K',z1:'301 K'});
 // the same page with card 2's own remembered route groups z0 and x0, and sets both
 const memo2={route:'builder',basis:M.routeBasis(card2())};
 const own=M.fixedPageWithoutRoute(c2,'z0',memo2,{checking:true});
 assert.deepEqual([own.route,own.keys,own.oneKey],['builder',['z0','x0'],null]);
 assert.deepEqual(pt(M.setFixedFeatureValue(c2,own.route,'z0','310')),{z0:'310 K',x0:'310 K',z1:'301 K'});
 // (2) card 2 answered (builder), card 1 open with z0 and z1 at 300 K: z1 is another feature on its route; only z0
 const c1=card1();c1.physics.heat.prescribed_temperature={z0:'300 K',z1:'300 K'};
 const p2=M.fixedPageWithoutRoute(c1,'z0',memo2,{checking:true});
 assert.deepEqual([p2.names,p2.oneKey],[['z0'],ONE]);
 assert.deepEqual(pt(M.setFixedFeatureValue(c1,p2.route,'z0','320')),{z0:'320 K',z1:'300 K'});
 // (4) card 1 answered, card 2 refused (an unknown key on its first feature): only z0, with the refusal's words
 const bad=card2();bad.physics.heat.prescribed_temperature={z0:'300 K',x0:'300 K',z1:'301 K'};Object.values(bad.geometry.components)[0].features[0].q=1;
 const p4=M.fixedPageWithoutRoute(bad,'z0',memo1,{refused:{ok:false,refused:'unknown key'}});
 assert.deepEqual([p4.keys,p4.oneKey,p4.words],[['z0'],ONE,'The geometry is refused (see Messages): fix it, then add or remove faces or delete this fixed temperature.']);
 assert.deepEqual(pt(M.setFixedFeatureValue(bad,p4.route,'z0','330')),{z0:'330 K',x0:'300 K',z1:'301 K'});
});

// ---- a face already in two fixed temperatures is said; a name the user gave is what the tree row shows ----
test('a face in two fixed temperatures is named with both; the tree shows a selection name the user gave',()=>{
 const a={...answer('card1-face-twice'),regions:[]};
 const doc=withSels({lid:{boundary:{any:['stack.sub.domain.x0','stack.top.domain.x1']}}},{z0:'300 K',lid:'310 K','stack.sub.domain.x0':'320 K'});
 assert.deepEqual(M.facesInTwo(doc,'meshloom',a.display,a),['Face 6 is in Fixed temperature 2 and Fixed temperature 3; a face takes one fixed temperature: remove it from one of them.']);
 assert.deepEqual(M.facesInTwo(card1(),'meshloom',V1,answer('card1')),[]);
 assert.deepEqual(M.facesInTwo(doc,null,a.display,a),[],'no route: not said');
 const W={estimateText:()=>'',meshBlocked:()=>null};
 const lid={...answer('card1-lid-fixed'),regions:[]},named=withSels({lid:{boundary:'stack.top.domain.x1'}},{z0:'300 K','stack.sub.domain.x0':'305 K',lid:'310 K'});
 assert.equal(M.treeRows(named,lid,null,W).find(r=>r.key==='heat:fixed:lid').note,'lid · 310 K','the name the user gave');
 const gen={...answer('card1-fixed-plain'),regions:[]},g=withSels({fixed_temperature_2:{boundary:'stack.top.domain.x1'}},{z0:'300 K',fixed_temperature_2:'310 K'});
 assert.equal(M.treeRows(g,gen,null,W).find(r=>r.key==='heat:fixed:fixed_temperature_2').note,'stack.top.domain.x1 · 310 K','a generated name keeps its entry');
});

// ---- a component that takes no selections (any cylinder or sphere): one key per face, as on the builder route ----
test('a general cylinder takes no selections: a second fixed-temperature face writes a key, not a selection',()=>{
 const a={...answer('general-cylinder'),regions:[]};
 const doc=card2();doc.geometry.components.c.features[0].zmax=0.6;doc.physics.heat.prescribed_temperature={z0:'300 K'};
 assert.deepEqual([a.route,a.selections_taken],['meshloom',false],'the recorded check answer');
 assert.equal(M.takesSelections(a),false);
 const route=M.editRoute(M.answeredRoute(a),a);
 assert.equal(route,'builder','edited by the builder rule: one key per face');
 const r=M.addFaceToFixed(doc,route,'z0',2,a.display,ids2(doc),a);      // face 2: the domain's x0 side, on Fixed temperature 1
 assert.deepEqual(pt(r.doc),{z0:'300 K',x0:'300 K'});
 assert.equal(sels(r.doc),undefined,'no selection written');
 assert.deepEqual(M.fixedFeatures(r.doc,route,a.display,a).map(f=>f.keys),[['z0','x0']]);
 // a component that takes selections keeps its route and rule
 assert.equal(M.takesSelections(answer('card1')),true);
 assert.equal(M.editRoute('meshloom',answer('card1')),'meshloom');
 assert.equal(M.editRoute('extrude',answer('lone-layers')),'extrude');
 assert.equal(M.editRoute(null,null),null);
 assert.equal(M.NO_SELECTIONS,'A component with cylinders or spheres takes no selections yet.');
});
