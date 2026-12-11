// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5c editing in Studio (cad_document_v9.md sections 3 to 5 and 10): the sketches a sweep or
// loft names and the sketches free for a new one, the sweep and loft a set of fields makes (keys in the
// contract's order), the loft's skin shown from its section count, the tree rows that list every sketch
// a feature names, and the preview's lit faces.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let W,T,S;
test.before(async()=>{W=await import(base+'workspace-cad-sweeps.mjs');T=await import(base+'workspace-cad-tree.mjs');S=await import(base+'workspace-cad-shapes.mjs');});

const rect=(id,plane='XY')=>({op:'sketch',id,plane,points:[{id:'a'},{id:'b'},{id:'c'},{id:'d'}],
 lines:[{id:'l1',start:'a',end:'b'},{id:'l2',start:'b',end:'c'},{id:'l3',start:'c',end:'d'},{id:'l4',start:'d',end:'a'}],arcs:[],circles:[],constraints:[]});
const chain={op:'sketch',id:'sketch1',plane:'ZX',points:[{id:'a'},{id:'b'},{id:'c'},{id:'o'}],lines:[{id:'straight',start:'a',end:'b'}],
 arcs:[{id:'bend',center:'o',start:'b',end:'c'}],circles:[],constraints:[]};
const ring={op:'sketch',id:'sketch2',plane:'YZ',points:[{id:'p'}],lines:[],arcs:[],circles:[{id:'outer',center:'p',r:3}],constraints:[]};
const doc={format:'openphysics-cad',version:9,name:'Tube and fin',unit:'mm',next_id:20,files:[],workplanes:[],
 commands:[chain,ring,{op:'sweep',id:'sweep3',sketch:'sketch2',body:'body4',operation:'new',path:{sketch:'sketch1'}},
  rect('sketch5'),rect('sketch7'),rect('sketch8'),
  {op:'loft',id:'loft9',body:'body10',operation:'new',sections:[{sketch:'sketch5'},{sketch:'sketch7'},{sketch:'sketch8'}]},
  rect('sketch11','YZ'),
  {op:'sweep',id:'sweep12',sketch:'sketch11',body:'body13',operation:'new',path:{axis:{plane:'XY',axis:'normal',flip:false},pitch:4,turns:3,hand:'left'}},
  rect('sketch14'),{...chain,id:'sketch15'},rect('sketch16','YZ')],
 materials:[],bodies:[],interfaces:[],conditions:[]};

test('the sketches a feature names, and the sketches free for a new one',()=>{
 assert.deepEqual(W.sketchesOf(doc.commands[2]),[{role:'profile',sketch:'sketch2'},{role:'path',sketch:'sketch1'}]);
 assert.deepEqual(W.sketchesOf(doc.commands[6]).map(s=>[s.role,s.sketch,s.n]),[['section','sketch5',1],['section','sketch7',2],['section','sketch8',3]]);
 assert.deepEqual(W.sketchesOf(doc.commands[8]),[{role:'profile',sketch:'sketch11'}],'a helix names no path sketch');
 assert.deepEqual(W.sketchesOf({op:'extrude',sketch:'s'}),[{role:'profile',sketch:'s'}]);
 assert.deepEqual(W.freeSketches(doc).map(s=>s.id),['sketch14','sketch15','sketch16']);
 assert.equal(W.hasClosedOutline(rect('r')),true);assert.equal(W.hasClosedOutline(ring),true);
 assert.equal(W.hasClosedOutline(chain),false,'an open chain is a path, not a profile');
 assert.equal(W.hasClosedOutline({lines:[{id:'x',start:'a',end:'b',construction:true}],arcs:[],circles:[]}),false);
});

test('a sweep along a path sketch or a helix, keys in the contract order',()=>{
 const along=W.sweepFeatureSpec(doc,'sweep',{sketch:'sketch16',operation:'new',path:{source:'sketch',sketch:'sketch15'}});
 assert.deepEqual(along,{op:'sweep',sketch:'sketch16',operation:'new',path:{sketch:'sketch15'}},'a new body is named by the feature list');
 const cut=W.sweepFeatureSpec(doc,'sweep',{sketch:'sketch16',operation:'cut',body:'body4',path:{source:'sketch',sketch:'sketch15'}});
 assert.deepEqual(Object.keys(cut),['op','sketch','body','operation','path']);
 const helix=W.sweepFeatureSpec(doc,'sweep',{sketch:'sketch16',operation:'new',path:{source:'helix',axis:{source:'plane',plane:'XY',axis:'normal',flip:true},pitch:2,turns:5,hand:'left'}});
 assert.deepEqual(helix.path,{axis:{plane:'XY',axis:'normal',flip:true},pitch:2,turns:5,hand:'left'});
 assert.deepEqual(Object.keys(helix.path),['axis','pitch','turns','hand']);
 const onFace=W.sweepFeatureSpec(doc,'sweep',{sketch:'sketch16',path:{source:'helix',axis:{source:'face',face:'body4/sweep3/sketch2/start'},pitch:2,turns:1,hand:'right'}});
 assert.deepEqual(onFace.path.axis,{face:'body4/sweep3/sketch2/start',flip:false},'a start cap may give an axis');
 const refuse=(f,studio)=>assert.throws(()=>W.sweepFeatureSpec(doc,'sweep',f),e=>e.studio===studio,studio);
 refuse({path:{source:'sketch',sketch:'sketch15'}},'no_profile');
 refuse({sketch:'sketch16',path:{source:'sketch'}},'no_path');
 refuse({sketch:'sketch16',path:{source:'sketch',sketch:'sketch16'}},'same_sketch');
 refuse({sketch:'sketch16',path:{source:'helix',axis:{},pitch:1,turns:1}},'hand');
 refuse({sketch:'sketch16',path:{source:'helix',axis:{},pitch:NaN,turns:1,hand:'right'}},'size');
 refuse({sketch:'sketch16',operation:'join',path:{source:'sketch',sketch:'sketch15'}},'no_body');
 // a wall cannot give the helix's axis (section 5)
 assert.throws(()=>W.sweepFeatureSpec(doc,'sweep',{sketch:'sketch16',path:{source:'helix',axis:{source:'face',face:'body4/sweep3/sketch2/side/outer'},pitch:1,turns:1,hand:'right'}}),
  e=>e.studio==='direction_face'&&e.role==='wall');
 for(const e of ['no_profile','no_path','same_sketch','hand','no_body','size'].map(studio=>({studio})))assert.match(W.sweepSpecText(e).ko,/[가-힣]/);
});

test('a loft through sections in order; its skin is shown from the section count',()=>{
 const loft=W.sweepFeatureSpec(doc,'loft',{sections:['sketch14','sketch16'],operation:'new'});
 assert.deepEqual(loft,{op:'loft',operation:'new',sections:[{sketch:'sketch14'},{sketch:'sketch16'}]});
 assert.deepEqual(Object.keys(W.sweepFeatureSpec(doc,'loft',{sections:['sketch14','sketch16'],operation:'join',body:'body4'})),['op','body','operation','sections']);
 assert.throws(()=>W.sweepFeatureSpec(doc,'loft',{sections:['sketch14']}),e=>e.studio==='few_sections'&&e.count===1);
 assert.throws(()=>W.sweepFeatureSpec(doc,'loft',{sections:Array.from({length:17},(_,i)=>'s'+i)}),e=>e.studio==='many_sections');
 assert.throws(()=>W.sweepFeatureSpec(doc,'loft',{sections:['sketch14','sketch14']}),e=>e.studio==='twice');
 assert.match(W.loftSkin(2).en,/ruled/);assert.match(W.loftSkin(3).en,/smooth \(degree 2/);assert.match(W.loftSkin(5).en,/degree 3/);
});

test('the tree lists every sketch a sweep or loft names and words the features',()=>{
 const rows=T.featureTree(doc);
 assert.deepEqual(rows.map(r=>r.command.id),['sweep3','loft9','sweep12','sketch14','sketch15','sketch16'],'named sketches sit under their feature');
 assert.deepEqual(rows[0].sketches.map(s=>[s.role,s.command.id]),[['profile','sketch2'],['path','sketch1']]);
 assert.deepEqual(rows[1].sketches.map(s=>s.command.id),['sketch5','sketch7','sketch8']);
 assert.equal(rows[0].sketch.id,'sketch2');
 assert.equal(T.featureText(doc,doc.commands[2]),'sweep3 · new body4 · sketch2 along sketch1');
 assert.equal(T.featureText(doc,doc.commands[8]),'sweep12 · new body13 · sketch11 along a left-handed helix · pitch 4 mm · 3 turns');
 assert.equal(T.featureText(doc,doc.commands[6]),'loft9 · new body10 · sketch5 → sketch7 → sketch8 · smooth');
 assert.deepEqual(T.treeLabels.addFeature('loft'),{en:'Add loft',ko:'로프트 추가'});
 assert.equal(T.treeLabels.edit('loft9',['sections']).ko,'loft9 단면 변경');
 for(const op of ['sweep','loft'])assert.ok(T.FEATURE_OPS.includes(op));
 assert.deepEqual(T.FEATURE_PARAMETERS.sweep,['sketch','body','operation','path']);
});

test('a previewed sweep or loft lights its own faces',()=>{
 const reply={display:{faces:[{names:['body4/sweep3/sketch2/side/outer']},{names:['body10/loft9/sketch5/start']},{names:['body4/sweep3/sketch2/start']}]}};
 assert.deepEqual(S.previewFaces(doc,reply,'sweep3'),[0,2]);
 assert.deepEqual(S.previewFaces(doc,reply,'loft9'),[1]);
 const edited={...doc,commands:doc.commands.map(c=>c.id==='loft9'?{...c,sections:[...c.sections].reverse()}:c)};
 assert.equal(S.changedShape(doc,edited).id,'loft9');
});
