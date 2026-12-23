// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Contract version 16 sections 5 and 6 (stages 8c, 8d): the commands Studio builds for defeature, repair, enclosure
// and cavity, and what their preview shows. The feature replies here are
// fixtures in the contract's shape (a body's `repairs`, `defeatures` and `voids`); no worker was asked.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,K;
test.before(async()=>{P=await import(root+'workspace-cad-prep.mjs');K=await import(root+'workspace-cad-ko.mjs');});
const studio=fn=>{try{fn();}catch(e){return e.studio??e.message;}return null;};

test('defeature: sizes proposed at 0.05 h, at least one size, empty ones left out, keep by reference only',()=>{
 assert.deepEqual(P.proposedDefeatureSizes(2),{holes_mm:0.1,fillets_mm:0.1,chamfers_mm:0.1});
 assert.deepEqual(P.proposedDefeatureSizes(null),{holes_mm:null,fillets_mm:null,chamfers_mm:null});
 assert.deepEqual(P.defeatureSpec({body:'body3',holes_mm:3,fillets_mm:null,chamfers_mm:NaN,keep:['body3/hole4/side','?body3/12','body3/hole4/side']}),
  {op:'defeature',body:'body3',holes_mm:3,keep:['body3/hole4/side']});
 assert.equal(studio(()=>P.defeatureSpec({body:'body3'})),'no_size');
 assert.equal(studio(()=>P.defeatureSpec({body:'body3',holes_mm:0})),'size');
});

test('repair: the gap within (0, 1] mm, heal sizes optional, patch only when on',()=>{
 assert.deepEqual(P.repairSpec({body:'body3',gap_mm:0.05}),{op:'repair',body:'body3',gap_mm:0.05});
 assert.deepEqual(P.repairSpec({body:'body3',gap_mm:1,patch_holes:true,sliver_mm:0}),{op:'repair',body:'body3',gap_mm:1,sliver_mm:0,patch_holes:true});
 assert.equal(studio(()=>P.repairSpec({body:'body3',gap_mm:1.5})),'gap');
 assert.equal(studio(()=>P.repairSpec({body:'body3',gap_mm:0.1,short_edge_mm:-1})),'heal');
});

test('enclosure and cavity: margins by shape, around all or listed, defaults left out, void 1-based on the form',()=>{
 assert.deepEqual(P.enclosureSpec({shape:'box',margin:10}),{op:'enclosure',shape:'box',around:'all',margin:10});
 assert.deepEqual(P.enclosureSpec({shape:'box',around:['body3'],margin:{x:[1,2],y:[3,4],z:[0,5]},subtract:false}),
  {op:'enclosure',shape:'box',around:['body3'],margin:{x:[1,2],y:[3,4],z:[0,5]},subtract:false});
 assert.deepEqual(P.enclosureSpec({shape:'cylinder',margin:{radial:5,axial:[2,2]},axis:'x'}),{op:'enclosure',shape:'cylinder',around:'all',margin:{radial:5,axial:[2,2]},axis:'x'});
 assert.equal(studio(()=>P.enclosureSpec({shape:'sphere',margin:-1})),'margin');
 assert.equal(studio(()=>P.enclosureSpec({shape:'box',around:[],margin:1})),'around');
 assert.deepEqual(P.cavitySpec({from:'body3'}),{op:'cavity',from:'body3'});
 assert.deepEqual(P.cavitySpec({from:'body3',voidNumber:2}),{op:'cavity',from:'body3',void:1});
 assert.equal(studio(()=>P.cavitySpec({from:'body3',voidNumber:0})),'void');
});

const reply=(body,measure,extra={})=>({bodies:[{id:body,measure,...extra}]});
const groups=[{group:0,kind:'hole',size_mm:4,faces:['body3/hole4/side','body3/hole4/bottom'],kept:false},
 {group:1,kind:'fillet',size_mm:1,faces:['?body3/40'],kept:false},{group:2,kind:'chamfer',size_mm:0.5,faces:['body3/chamfer7/face/1'],kept:true}];

test('a defeature preview: measures before and after, groups with keep, confirmation for any removal',()=>{
 const before=reply('body3',{volume:1000,area:700,faces:20}),after=reply('body3',{volume:1012.6,area:690,faces:14},{defeatures:[{id:'defeature9',groups}]});
 const change=P.bodyChange(before,after,'body3');
 assert.deepEqual([change.volume,change.area,change.faces],[[1000,1012.6],[700,690],[20,14]]);
 assert.ok(Math.abs(change.change-0.0142857)<1e-6);
 const rows=P.groupRows(P.featureReply(after,'defeature9'));
 assert.deepEqual(rows.map(r=>[r.group,r.kept,r.keepable,r.words.en]),[[0,false,true,'hole 1 · diameter 4 mm · 2 faces'],[1,false,false,'fillet 2 · radius 1 mm · 1 face'],[2,true,true,'chamfer 3 · width 0.5 mm · 1 face']]);
 assert.equal(rows[0].words.ko,'구멍 1 · 지름 4 mm · 면 2개');
 assert.deepEqual(P.keepAfterToggle({groups},0,true),['body3/hole4/side','body3/hole4/bottom','body3/chamfer7/face/1']);
 assert.deepEqual(P.keepAfterToggle({groups},2,false),[]);
 assert.equal(P.needsConfirmation(change,{op:'defeature',groups}),true);
 // nothing removed and a small change: no confirmation
 assert.equal(P.needsConfirmation({change:0.001},{op:'defeature',groups:[groups[2]]}),false);
 assert.equal(P.needsConfirmation({change:0.02},null),true);
});

test('a repair report: what it did, or that there was nothing to do',()=>{
 const r=reply('body3',{volume:1000,faces:6},{repairs:[{id:'repair5',nothing:false,method:'kernel',repaired:{sewn:4,largest_gap_mm:0.05,patched:1,collapsed_edges:2}}]});
 const f=P.featureReply(r,'repair5');
 assert.deepEqual([f.op,f.body],['repair','body3']);
 assert.deepEqual(P.repairReport(f).map(l=>l.en),['Free-edge pairs sewn: 4','Largest gap closed: 0.05 mm','Holes covered with new faces: 1','Short edges collapsed: 2']);
 assert.equal(P.repairReport({...f,method:'worker'})[0].en,"Covered by the worker's planar patch and stitch");
 assert.equal(P.featureReply(r,'repair9'),null);
 assert.deepEqual([P.voidCount(reply('body3',{},{voids:2}),'body3'),P.voidCount(reply('body3',{}),'body3')],[2,null]);
 assert.match(P.repairReport({id:'repair5',op:'repair',nothing:true,repaired:null})[0].en,/^Nothing to repair: the body was closed and valid\./);
 assert.match(P.repairReport({id:'repair5',op:'repair',repaired:{}})[0].en,/no change/);
 assert.deepEqual(P.repairReport(null),[]);
});

test('the clean-up or region command a candidate adds',()=>{
 const base={commands:[{op:'extrude',id:'extrude2',body:'body3'}]};
 const cand={commands:[...base.commands,{op:'repair',id:'repair4',body:'body3',gap_mm:0.05}]};
 assert.equal(P.changedPrep(base,cand).id,'repair4');
 assert.equal(P.changedPrep(base,base),null);
});

test('the import dialog offers a repair only for an open solid the listing estimates within 1 mm',async()=>{
 const I=await import(root+'workspace-cad-import.mjs');
 assert.deepEqual(I.repairOffer({open_kind:'open_solid',repairable_at_mm:0.04999999999999982}),{gap_mm:0.05,patch_holes:false});
 assert.equal(I.repairOffer({open_kind:'open_solid',repairable_at_mm:2.5}),null);
 assert.equal(I.repairOffer({open_kind:'open_solid',repairable_at_mm:null}),null);
 // a missing flat face (every loop planar): covering it with a new face
 assert.deepEqual(I.repairOffer({open_kind:'open_solid',repairable_at_mm:null,loops:[{edges:4,length_mm:60,planar:true}]}),{gap_mm:0.01,patch_holes:true,holes:1});
 assert.equal(I.repairOffer({open_kind:'open_solid',repairable_at_mm:null,loops:[{edges:4,length_mm:60,planar:false}]}),null);
 assert.equal(I.repairOffer({open_kind:'surface_model',repairable_at_mm:null,loops:null}),null);
 const rows=[{key:'168@0',item:168,occurrence:[0],name:'box',path:['part'],pickable:false,repairWith:{gap_mm:0.01,patch_holes:true},color:null},{key:'9@',item:9,occurrence:[],name:'b',path:[],pickable:false,color:null}];
 assert.deepEqual(I.pickedSelections(rows,new Set(['168@0','9@'])),[{item:168,occurrence:[0],name:'box',repair:{gap_mm:0.01,patch_holes:true}}]);
});

test('with the reader\'s grammar the four commands are added, edited and undone through the history, one entry each',async()=>{
 const F=await import(root+'workspace-cad-features.mjs'),D=await import(root+'workspace-cad-document.mjs');
 const M=await import(root+'workspace-model3d.mjs'),H=await import(root+'workspace-cad-history.mjs'),T=await import(root+'workspace-cad-tree.mjs');
 let doc=D.blankCadDocument('m','mm');
 doc=F.addSketch(doc,{plane:'XY',points:[{id:'p1',xy:[0,0]},{id:'p2',xy:[10,0]},{id:'p3',xy:[10,10]},{id:'p4',xy:[0,10]}],
  lines:[{id:'l1',start:'p1',end:'p2'},{id:'l2',start:'p2',end:'p3'},{id:'l3',start:'p3',end:'p4'},{id:'l4',start:'p4',end:'p1'}]}).doc;
 doc=F.addFeature(doc,{op:'extrude',sketch:doc.commands.at(-1).id,depth:5}).doc;
 const body=doc.commands.at(-1).body,h=new M.Model3dHistory(doc,undefined,H.OPEN_LABEL),ok=async()=>({ok:true});
 const specs=[P.repairSpec({body,gap_mm:0.05}),P.defeatureSpec({body,holes_mm:1}),P.enclosureSpec({shape:'box',margin:5}),P.cavitySpec({from:body})];
 const edits={repair:{gap_mm:0.1,patch_holes:true},defeature:{holes_mm:2,keep:[]},enclosure:{margin:{x:[1,2],y:[3,4],z:[0,5]}},cavity:{void:1}};
 for(const spec of specs){
  const start=h.doc;
  let out=await H.applyCadEdit(h,ok,F.addFeature(h.doc,spec).doc,{label:T.treeLabels.addFeature(spec.op)});
  assert.equal(out.status,'recorded',spec.op);const c=h.doc.commands.at(-1);assert.equal(c.op,spec.op);
  out=await H.applyCadEdit(h,ok,F.editFeature(h.doc,c.id,edits[spec.op]),{label:T.treeLabels.edit(c.id,Object.keys(edits[spec.op]))});
  assert.equal(out.status,'recorded',spec.op);
  for(const [k,v] of Object.entries(edits[spec.op]))assert.deepEqual(h.doc.commands.at(-1)[k],v,`${spec.op} ${k}`);
  h.undo();assert.deepEqual(h.doc.commands.at(-1),c,`${spec.op}: one Undo restores the added command`);
  h.undo();assert.deepEqual(h.doc,start,`${spec.op}: a second Undo removes it`);
 }
 assert.deepEqual(T.treeLabels.addFeature('defeature'),{en:'Add small-feature removal',ko:'작은 형상 지우기 추가'});
 // a worker that does not build the feature yet: the replay is refused and nothing is recorded
 const refused=await H.applyCadEdit(h,async()=>({ok:false,code:'CAD_WORKER',params:{reason:'not_implemented',op:'repair'},path:'/commands/2'}),F.addFeature(h.doc,specs[0]).doc);
 assert.equal(refused.status,'refused');assert.deepEqual(h.doc,doc);
});

test('the groups defeature cannot remove: rows, the references that keep them, an incomplete search',()=>{
 const f=P.failedGroups({reason:'kernel',failed:[{group:0,kind:'hole',size_mm:4,faces:['body3/hole4/side','body3/hole4/bottom'],message:'x'},
  {group:2,kind:'fillet',size_mm:1,faces:['?body3/40'],message:'y'}],complete:false});
 assert.deepEqual([f.rows.map(r=>r.group),f.refs,f.unkeepable,f.complete],[[0,2],['body3/hole4/side','body3/hole4/bottom'],1,false]);
 assert.equal(P.failedGroups({reason:'kernel',failed:[]}).complete,true);
});

test('a repair report with flat patches and an excused tolerance',()=>{
 const lines=P.repairReport({op:'repair',nothing:false,method:'worker',tolerance_excused:true,largest_tolerance_mm:0.2,repaired:{patched:2,planar_patches:1,sewn:3}});
 assert.deepEqual(lines.map(l=>l.en),["Covered by the worker's planar patch and stitch",'Free-edge pairs sewn: 3','Holes covered with new faces: 2 (1 flat)','The tolerance where it was sewn grew to 0.2 mm.']);
 assert.equal(lines.at(-1).ko,'꿰맨 자리의 공차가 0.2 mm로 커졌습니다.');
 assert.equal(P.repairReport({op:'repair',nothing:false,tolerance_excused:false,largest_tolerance_mm:null,repaired:{sewn:1}}).length,1);
});

test('the tree rows of a defeature with a keep list and of a cavity speak as the form does',async()=>{
 const T=await import(root+'workspace-cad-tree.mjs');
 const doc={commands:[]};
 const d={op:'defeature',id:'defeature44',body:'body3',holes_mm:4,keep:['body3/hole15/sketch14/floor/p14','body3/hole15/sketch14/wall/p14']};
 assert.match(T.featureText(doc,d),/ · keeps 2 faces$/);
 assert.match(T.featureText(doc,{...d,keep:['body3/hole15/sketch14/floor/p14']}),/ · keeps 1 face$/);
 // the document's void is 0-based (section 6.2); the form numbers voids from 1, and so does the tree
 assert.equal(T.featureText(doc,{op:'cavity',id:'cavity100',body:'body101',from:'body3',void:0}),'cavity100 · new body101 · void 1 of body3');
 assert.equal(T.featureText(doc,{op:'cavity',id:'cavity100',body:'body101',from:'body3',void:2}),'cavity100 · new body101 · void 3 of body3');
});

test('a repair closed exactly by extending the faces beside the gap says so, and no tolerance line follows',()=>{
 const lines=P.repairReport({op:'repair',nothing:false,method:'extend',tolerance_excused:false,largest_tolerance_mm:1.6e-5,
  repaired:{sewn:4,largest_gap_mm:0.05,patched:0,planar_patches:0}});
 assert.deepEqual(lines.map(l=>l.en),['Closed exactly: the faces beside each gap were extended on their own surfaces until they met, and the tolerance did not grow.',
  'Free-edge pairs sewn: 4','Largest gap closed: 0.05 mm']);
 assert.equal(lines[0].ko,'정확히 닫았습니다. 틈 옆의 면을 제 곡면 위로 늘려 서로 만나게 했고, 공차는 커지지 않았습니다.');
 assert.ok(!lines.some(l=>/tolerance where it was sewn/.test(l.en)));
});
