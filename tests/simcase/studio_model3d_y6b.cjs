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
// the faces of card 1's check display that matter here (ids, tags and alone-names as the server gives them)
const VIEW1={faces:[{id:0,tag:'z0',alone:['domain.z0','stack.sub.bottom']},{id:5,tag:'z1',alone:['domain.z1','stack.top.top']},
 {id:6,tag:'x0',alone:['stack.sub.domain.x0']},{id:7,tag:'x0',alone:['stack.oxide.domain.x0']},{id:30,tag:null,alone:['via.z1']}]};

test('Y6b-2: a filled boundary name follows the model\'s style: its tag when the model names boundaries by tag and the tag is the face\'s alone',()=>{
 const f=id=>VIEW1.faces.find(x=>x.id===id),ids=d=>d.geometry.components[Object.keys(d.geometry.components)[0]].features.map(x=>x.name);
 assert.equal(M.styledBoundaryName(f(5),card1(),VIEW1,ids(card1())),'z1','card 1 holds z0: the top is z1');
 const plain=card1();plain.physics.heat.prescribed_temperature={'stack.sub.bottom':'300 K'};
 assert.equal(M.styledBoundaryName(f(5),plain,VIEW1,ids(plain)),'stack.top.top','no tag-named boundary: the latest feature\'s name');
 assert.equal(M.styledBoundaryName(f(30),card1(),VIEW1,ids(card1())),'via.z1','no tag on the face: its own name');
 assert.equal(M.styledBoundaryName(f(6),card1(),VIEW1,ids(card1())),'stack.sub.domain.x0','x0 names three faces: not the face alone');
 const view2={faces:[{id:1,tag:'z1',alone:['domain.z1']}]};
 assert.equal(M.styledBoundaryName(view2.faces[0],card2(),view2,ids(card2())),'z1','card 2 (z0 and z1 held)');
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
const F1=[[0,'z0',['domain.z0','stack.sub.bottom']],[1,null,[]],[5,'z1',['domain.z1','stack.top.top']],[6,'x0',['stack.sub.domain.x0']],[7,'x0',['stack.oxide.domain.x0']],
 [11,'x1',['stack.sub.domain.x1']],[12,'x1',['stack.oxide.domain.x1']],[13,'x1',['stack.top.domain.x1']],
 [19,'y1',['stack.sub.domain.y1']],[20,'y1',['stack.oxide.domain.y1']],[21,'y1',['stack.top.domain.y1']],[30,null,['via.x0']]];
const V1={faces:F1.map(([id,tag,alone])=>({id,tag,alone,names:[...(tag?[`domain.${tag}`]:[]),...alone]}))};
const V2={faces:[[0,'x0',['domain.x0']],[3,'y1',['domain.y1']],[4,'z0',[]],[5,'z0',['via.bottom']],[6,'z1',[]],[7,'z1',['via.top']]]
 .map(([id,tag,alone])=>({id,tag,alone,names:[`domain.${tag}`,...alone]}))};
const ids1=d=>d.geometry.components.stack3d.features.map(x=>x.name);
const ids2=d=>Object.values(d.geometry.components)[0].features.map(x=>x.name);
const pt=d=>d.physics.heat.prescribed_temperature;
const sels=d=>Object.values(d.geometry.components)[0].selections;
// a hand-written document of the extrude route (one extruded profile in a box domain)
const extrudeDoc=()=>({format:'openphysics-geometry',version:1,geometry:{components:{e:{dimension:'3d',length_unit:'um',
 domain:{xmin:0,xmax:10,ymin:0,ymax:10,zmin:0,zmax:2},features:[{name:'slab',type:'extrude',zmin:0,zmax:2,material:'Si',profile:{type:'rect',x:0,y:0,w:10,h:10}}]}}},
 materials:{Si:{thermal_conductivity:'148 W/(m K)'}},physics:{heat:{type:'thermal.steady3d',prescribed_temperature:{z0:'300 K',z1:'301 K'}}}});
const VE={faces:[[0,'x0',['domain.x0']],[1,'y1',['domain.y1']],[2,'z0',['domain.z0']],[3,'z1',['domain.z1']]].map(([id,tag,alone])=>({id,tag,alone,names:alone}))};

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
 const rows=M.treeRows(r.doc,{ok:true,regions:[],display:V2,mesh:{ok:true,estimate:{route:'builder'}}},null,{estimateText:()=>'',meshBlocked:()=>null}).filter(x=>x.key.startsWith('heat:fixed:'));
 assert.deepEqual(rows.map(x=>[x.key,x.label,x.note]),[['heat:fixed:z0','Fixed temperature 1','4 faces · 300 K'],['heat:fixed:z1','Fixed temperature 2','z1 · 301 K']]);
});
test('Y6b (5) extrude: the same, one key per face, named by its side (the route\'s tags left, right, bottom, top, z0, z1)',()=>{
 let r=M.addFaceToFixed(extrudeDoc(),'extrude','z0',0,VE,['slab']);
 r=M.addFaceToFixed(r.doc,'extrude',r.key,1,VE,['slab']);
 assert.deepEqual(Object.entries(pt(r.doc)),[['z0','300 K'],['left','300 K'],['top','300 K'],['z1','301 K']]);
 assert.deepEqual(M.fixedFeatures(r.doc,'extrude',VE).map(f=>[f.key,f.keys,f.faces]),[['z0',['z0','left','top'],[0,1,2]],['z1',['z1'],[3]]]);
 assert.throws(()=>M.addFaceToFixed(extrudeDoc(),'extrude','z0',9,{faces:[...VE.faces,{id:9,tag:null,alone:['slab.inner'],names:['slab.inner']}]},['slab']),
  {message:'On the extrude route a fixed temperature takes a domain side; face 9 is not on one.'});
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
 assert.equal(M.routeOf(d,{mesh:{ok:true,estimate:{route:'builder'}}}),'builder');
 assert.equal(M.routeOf(extrudeDoc(),null),'extrude','without an estimate: from the features');
 assert.equal(M.routeOf(card1(),null),'meshloom');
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
 s=M.addFaceToSelection(s,'lid',30,V1,ids1(s));
 assert.deepEqual(sels(s).lid,{boundary:{any:['stack.top.top','stack.sub.domain.x0','via.x0']}});
 assert.throws(()=>M.addFaceToSelection(s,'lid',5,V1,ids1(s)),{message:'Face 5 is already in lid.'});
 s=M.removeFromSelection(M.removeFromSelection(s,'lid','via.x0'),'lid','stack.top.top');
 assert.deepEqual(sels(s).lid,{boundary:'stack.sub.domain.x0'});
});

test('Y6b-3: on the extrude route the fill is the face\'s side (left, right, bottom, top, z0, z1), the only names the route takes',()=>{
 const lone=card1();lone.geometry.components.stack3d.features=lone.geometry.components.stack3d.features.filter(f=>f.type==='layers');
 const f=id=>V1.faces.find(x=>x.id===id);
 assert.equal(M.styledBoundaryName(f(6),lone,V1,ids1(lone),'extrude'),'left','an x0 face: its side');
 assert.equal(M.styledBoundaryName(f(20),lone,V1,ids1(lone),'extrude'),'top','a y1 face');
 assert.equal(M.styledBoundaryName(f(5),lone,V1,ids1(lone),'extrude'),'z1');
 assert.equal(M.styledBoundaryName(f(1),lone,V1,ids1(lone),'extrude'),null,'not on a side: no name the route takes');
 assert.equal(M.styledBoundaryName(f(6),card1(),V1,ids1(card1()),'meshloom'),'stack.sub.domain.x0','other routes as before');
});

// ---- Y6b-4: a named selection's faces are the server's (check.selections[].entries) ----
test('Y6b-4: a named selection lights, counts, lists and refuses by the server\'s entries; the client\'s own resolution only without one',()=>{
 const doc=card1();doc.geometry.components.stack3d.selections={lid:{boundary:'stack.top.top'}};
 // a hand-made check answer whose entries differ from what the display faces would give (client: [5])
 const check={ok:true,regions:[],display:V1,mesh:{ok:true,estimate:{route:'meshloom'}},selections:[{name:'lid',kind:'boundary',entries:[5,6]}]};
 assert.deepEqual(M.boundaryFaces(V1,doc,'lid'),[5],'the client alone');
 assert.deepEqual(M.resolvedFaces(V1,doc,check,'lid'),[5,6],'the server\'s entries');
 assert.deepEqual(M.resolvedFaces(V1,doc,{...check,selections:[]},'lid'),[5],'no entry: the client\'s');
 assert.deepEqual(M.resolvedFaces(V1,doc,check,'z0'),[0],'a plain key: the client\'s (the check resolves named selections only)');
 const W={estimateText:()=>'',meshBlocked:()=>null};
 assert.equal(M.treeRows(doc,check,null,W).find(r=>r.key==='selection:lid').note,'2 faces');
 // a fixed temperature on a fixed_temperature_N selection: its faces and the duplicate refusal follow the server
 let r=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));
 const c2={...check,selections:[{name:'fixed_temperature_1',kind:'boundary',entries:[0,6,7]}]};
 assert.deepEqual(M.fixedFeatures(r.doc,'meshloom',V1,c2)[0].faces,[0,6,7]);
 assert.equal(M.treeRows(r.doc,c2,null,W).find(x=>x.key==='heat:fixed:fixed_temperature_1').note,'3 faces · 300 K');
 assert.throws(()=>M.addFaceToFixed(r.doc,'meshloom',r.key,7,V1,ids1(r.doc),c2),{message:'Face 7 is already in Fixed temperature 1.'});
 assert.throws(()=>M.addFaceToSelection(doc,'lid',6,V1,ids1(doc),check),{message:'Face 6 is already in lid.'});
 // while a check is running, no count the page cannot back: the selection row has no note; the feature shows its value only
 const busy=M.treeRows(r.doc,c2,null,W,{checking:true});
 assert.equal(M.treeRows(doc,check,null,W,{checking:true}).find(x=>x.key==='selection:lid').note,'');
 assert.equal(busy.find(x=>x.key==='heat:fixed:fixed_temperature_1').note,'300 K');
});

// ---- review F1: a fixed temperature's generated selection is edited only through its feature ----
test('F1: a generated selection (a fixed_temperature_N a key uses) cannot be added to, removed from or deleted apart from its feature',()=>{
 let r=M.addFaceToFixed(card1(),'meshloom','z0',6,V1,ids1(card1()));      // Fixed temperature 1 on fixed_temperature_1
 const words='fixed_temperature_1 belongs to Fixed temperature 1; add or remove its faces there.';
 assert.equal(M.selectionLock(r.doc,'fixed_temperature_1'),words);
 assert.throws(()=>M.addFaceToSelection(r.doc,'fixed_temperature_1',20,V1,ids1(r.doc)),{message:words});
 assert.throws(()=>M.removeFromSelection(r.doc,'fixed_temperature_1','z0'),{message:words});
 // a user's own selection, even one named like it but used by no key, stays editable
 const d=card1();d.geometry.components.stack3d.selections={fixed_temperature_9:{boundary:'z0'},lid:{boundary:'stack.top.top'}};
 assert.equal(M.selectionLock(d,'fixed_temperature_9'),null);assert.equal(M.selectionLock(d,'lid'),null);
});

// ---- review F6: a generated name is an identity: never renumbered; a new one is its position, or the next unused number ----
test('F6: a new feature\'s generated name is fixed_temperature_<position> if free, else the largest in use + 1; deleting a feature renames nothing',()=>{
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
 assert.equal(r.key,'fixed_temperature_3','position 2 is taken: one more than the largest in use, never _2_2 and never 1');
 assert.deepEqual(M.fixedFeatures(r.doc,'meshloom',V1).map(f=>[f.n,f.key]),[[1,'fixed_temperature_2'],[2,'fixed_temperature_3']],'labels stay positional');
 // the commonest case: the name is the feature's position
 d=card1();pt(d).z1='300 K';
 assert.equal(M.addFaceToFixed(d,'meshloom','z1',13,V1,ids1(d)).key,'fixed_temperature_2','Fixed temperature 2 is fixed_temperature_2');
});
test('F6: results name a generated key\'s feature in that run\'s document; a plain key is as before',()=>{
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

// ---- review F2: any selector the server takes; region selections; the 3D component by name ----
test('F2: a selection of any selector form counts the server\'s faces; a region selection lights no face; the 3D component is the one named',()=>{
 const doc=card1();doc.geometry.components.stack3d.selections={around:{boundary:{of:'via'}},cu:{region:{material:'Cu'}},mixed:{boundary:{any:['z0',{of:'via'}]}}};
 const check={ok:true,regions:[],display:V1,mesh:{ok:true,estimate:{route:'meshloom'}},
  selections:[{name:'around',kind:'boundary',entries:[2,4,9,10,17,18]},{name:'cu',kind:'region',entries:[4]},{name:'mixed',kind:'boundary',entries:[0,2,4,9,10,17,18]}]};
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
 const doc=card1();
 const check={ok:true,regions:[],display:V1,boundary_keys:[{key:'z0',faces:[0,1]}],selections:[{name:'lid',kind:'boundary',entries:null,refused:'the builder route takes no selections'}]};
 assert.deepEqual(M.resolvedFaces(V1,doc,check,'z0'),[0,1],'the server\'s faces for the key');
 assert.deepEqual(M.resolvedFaces(V1,doc,check,'lid'),[],'a selection the route refuses names no face');
 assert.deepEqual(M.resolvedFaces(V1,doc,{display:V1},'z0'),[0],'no answer yet: the page\'s own');
 assert.equal(M.treeRows(doc,{...check,mesh:{ok:true,estimate:{route:'meshloom'}}},null,{estimateText:()=>'',meshBlocked:()=>null}).find(r=>r.key==='heat:fixed:z0').note,'z0 · 300 K');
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

// ---- review F3 (interim): a face is placed in a fixed temperature only on the route the server's estimate names ----
test('F3: no check answer yet, or an estimate refused, places no face; the words say which',()=>{
 assert.equal(M.faceRouteProblem(null),'Wait for the check to answer, then use the face.');
 const refusedMesh={ok:true,regions:[],display:V1,mesh:{ok:false,refused:'component \'stack3d\': at least 1252210440 tetrahedra on the extrude route',code:'E-MESH-ESTIMATE'}};
 assert.equal(M.faceRouteProblem(refusedMesh),'The mesh size is refused, so this face\'s name on the mesh route is not known yet; fix the mesh size, then use the face.');
 assert.equal(M.knownRoute(refusedMesh),null,'no guess from the feature types');
 assert.equal(M.faceRouteProblem({ok:true,display:V1,mesh:{ok:true,estimate:{route:'extrude'}}}),null);
 assert.equal(M.knownRoute({ok:true,mesh:{ok:true,estimate:{route:'extrude'}}}),'extrude');
 assert.equal(M.faceRouteProblem({ok:false,refused:'the geometry cannot be formed'}),null,'a refused geometry keeps its own words');
});
