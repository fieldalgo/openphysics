// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5b editing in Studio (cad_document_v8.md sections 3 to 5 and 10): the shell, pattern and
// draft a set of fields makes (keys in the contract's order), the features a pattern may repeat, the
// faces that may give a direction, the pattern limit counted before asking, the preview that records
// nothing, and the tree's one-line text.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,T;
test.before(async()=>{S=await import(base+'workspace-cad-shapes.mjs');T=await import(base+'workspace-cad-tree.mjs');});

const doc={format:'openphysics-cad',version:8,name:'Heat sink',unit:'mm',next_id:17,files:[],
 workplanes:[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:0}],
 commands:[{op:'sketch',id:'sketch1',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:4,flip:false},
  {op:'sketch',id:'sketch5',plane:'wp4',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude10',sketch:'sketch5',body:'body3',operation:'join',depth:20,flip:false},
  {op:'pattern',id:'pattern11',body:'body3',features:['extrude10'],kind:'linear',direction:{plane:'XY',axis:'x',flip:false},spacing:8,count:4},
  {op:'draft',id:'draft12',body:'body3',angle:2,neutral:'wp4',flip:false,faces:['body3/extrude10/sketch5/side/pin','body3/pattern11/1/extrude10/sketch5/side/pin']},
  {op:'sketch',id:'sketch13',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude14',sketch:'sketch13',body:'body15',operation:'new',depth:15,flip:false},
  {op:'shell',id:'shell16',body:'body15',thickness:1.5,open:['body15/extrude14/sketch13/end']}],
 materials:[],bodies:[],interfaces:[],conditions:[]};

test('a shell or a draft takes the selected faces of one body, keys in the contract order',()=>{
 const shell=S.shapeFeatureSpec(doc,'shell',{thickness:1.5,faces:['body15/extrude14/sketch13/end']});
 assert.deepEqual(Object.keys(shell),['op','body','thickness','open']);
 assert.deepEqual(shell,{op:'shell',body:'body15',thickness:1.5,open:['body15/extrude14/sketch13/end']});
 const draft=S.shapeFeatureSpec(doc,'draft',{faces:['body3/extrude10/sketch5/side/pin'],neutral:'wp4',angle:2,flip:false});
 assert.deepEqual(Object.keys(draft),['op','body','angle','neutral','flip','faces']);
 // a copy's face, an inner wall and a drafted face may be drafted or opened (section 4)
 assert.equal(S.shapeFeatureSpec(doc,'draft',{faces:['body3/pattern11/2/extrude10/sketch5/side/pin'],neutral:'XY',angle:1}).body,'body3');
 assert.equal(S.shapeFeatureSpec(doc,'shell',{thickness:1,faces:['body15/shell16/inner/extrude14/sketch13/side/l2']}).body,'body15');
 assert.throws(()=>S.shapeFeatureSpec(doc,'shell',{thickness:1,faces:[]}),e=>e.studio==='no_faces');
 assert.throws(()=>S.shapeFeatureSpec(doc,'draft',{faces:['body3/extrude2/sketch1/end','body15/extrude14/sketch13/end'],neutral:'XY',angle:1}),e=>e.studio==='bodies'&&e.bodies.join()==='body3,body15');
 assert.throws(()=>S.shapeFeatureSpec(doc,'shell',{thickness:NaN,faces:['body15/extrude14/sketch13/end']}),e=>e.studio==='size');
});

test('a pattern by kind: direction, axis or plane, with the keys of each kind',()=>{
 const linear=S.shapeFeatureSpec(doc,'pattern',{body:'body3',features:['extrude10'],kind:'linear',direction:{source:'plane',plane:'XY',axis:'y',flip:true},spacing:5,count:3});
 assert.deepEqual(Object.keys(linear),['op','body','features','kind','direction','spacing','count']);
 assert.deepEqual(linear.direction,{plane:'XY',axis:'y',flip:true});
 const circular=S.shapeFeatureSpec(doc,'pattern',{body:'body3',features:['extrude10'],kind:'circular',axis:{source:'face',face:'body3/extrude10/sketch5/end',flip:false},angle:360,count:6});
 assert.deepEqual(Object.keys(circular),['op','body','features','kind','axis','angle','count']);
 assert.deepEqual(circular.axis,{face:'body3/extrude10/sketch5/end',flip:false});
 const mirror=S.shapeFeatureSpec(doc,'pattern',{body:'body3',features:['extrude10'],kind:'mirror',plane:'YZ',count:9,spacing:1});
 assert.deepEqual(mirror,{op:'pattern',body:'body3',features:['extrude10'],kind:'mirror',plane:'YZ'},'a mirror writes no count');
 assert.throws(()=>S.shapeFeatureSpec(doc,'pattern',{body:'body3',features:[],kind:'linear'}),e=>e.studio==='no_features');
 // faces that cannot give a direction are Studio's own refusal, worded before any request
 for(const [face,role] of [['body3/pattern11/1/extrude10/sketch5/side/pin','copy'],['body15/shell16/inner/extrude14/sketch13/side/l2','inner'],['body3/extrude10/sketch5/side/pin','drafted']]){
  assert.throws(()=>S.shapeFeatureSpec(doc,'pattern',{body:'body3',features:['extrude10'],kind:'circular',axis:{source:'face',face},angle:90,count:2}),e=>e.studio==='direction_face'&&e.role===role,role);
  assert.equal(S.directionFace(doc,face),false,role);
  const t=S.shapeSpecText({studio:'direction_face',face,role});assert.ok(t.en.includes(face)&&/[가-힣]/.test(t.ko));
 }
 assert.equal(S.directionFace(doc,'?body3/7'),false,'a face without a reference');
 assert.equal(S.directionFace(doc,'body3/extrude2/sketch1/end'),true);
 assert.throws(()=>S.shapeFeatureSpec(doc,'pattern',{body:'body3',features:['extrude10'],kind:'linear',direction:{source:'face'},spacing:1,count:2}),e=>e.studio==='no_direction_face');
});

test('the pattern limit is counted before asking, without the pattern being edited',()=>{
 assert.equal(S.documentApplications(doc),3);
 assert.equal(S.documentApplications(doc,'pattern11'),0);
 const many={...doc,commands:[...doc.commands,{op:'pattern',id:'p20',body:'body3',features:['extrude10','extrude10b'],kind:'linear',direction:{plane:'XY',axis:'y',flip:false},spacing:1,count:64}]};
 assert.equal(S.documentApplications(many),129);
 const circ=count=>({body:'body3',features:['extrude10','x','y'],kind:'circular',axis:{plane:'XY',axis:'normal'},angle:360,count});
 assert.equal(S.shapeFeatureSpec(many,'pattern',circ(43)).count,43,'129 + 3 × 42 = 255 fits');
 assert.throws(()=>S.shapeFeatureSpec(many,'pattern',circ(44)),e=>e.studio==='limit'&&e.applications===258&&e.limit===256);
 const t=S.shapeSpecText({studio:'limit',applications:300,limit:256});assert.match(t.en,/at most 256 .* would make 300/);
});

test('the features a pattern may repeat, and the planes offered',()=>{
 const more={...doc,commands:[...doc.commands,
  {op:'hole',id:'hole20',sketch:'s',body:'body3',diameter:2,depth:'through'},
  {op:'revolve',id:'rev21',sketch:'s2',body:'body3',operation:'cut',angle:90,axis:'x',flip:false},
  {op:'fillet',id:'fillet22',body:'body3',radius:1,edges:[]}]};
 assert.deepEqual(S.patternableFeatures(more,'body3').map(c=>c.id),['extrude10','hole20','rev21']);
 assert.deepEqual(S.patternableFeatures(more,'body15').map(c=>c.id),[],'a new extrusion is not repeated');
 assert.deepEqual(S.planesOf(doc),['XY','YZ','ZX','wp4']);
 assert.deepEqual(S.bodiesOf(doc),['body3','body15']);
});

test('a preview replays the candidate, records nothing, and is dropped when the document changed',async()=>{
 const asked=[];
 const request=async(route,body)=>{asked.push([route,body.doc.commands.length]);return {ok:true,display:{faces:[{names:['body3/pattern11/1/extrude10/sketch5/end']},{names:['body3/extrude2/sketch1/end']},{names:['body3/pattern11/3/extrude10/sketch5/side/pin']}]}};};
 const out=await S.previewCandidate(request,doc);
 assert.equal(out.status,'shown');assert.deepEqual(asked,[['/api/model3d/cad/replay',9]]);
 assert.deepEqual(S.previewFaces(doc,out.reply,'pattern11'),[0,2],'the copies are lit');
 assert.equal((await S.previewCandidate(request,doc,{current:()=>false})).status,'stale');
 const refused=await S.previewCandidate(async()=>({ok:false,refused:'x',code:'CAD_PATTERN',path:'/commands/4',params:{reason:'disconnected',copy:2,feature:'extrude10'}}),doc);
 assert.deepEqual([refused.status,refused.code,refused.params.copy],['refused','CAD_PATTERN',2]);
 const edited={...doc,commands:doc.commands.map(c=>c.id==='pattern11'?{...c,spacing:9}:c)};
 assert.equal(S.changedShape(doc,edited).id,'pattern11');
 assert.equal(S.changedShape(doc,doc),null);
});

test('the tree words shells, patterns and drafts; every field but body and kind is editable',()=>{
 assert.ok(['shell','pattern','draft'].every(op=>T.FEATURE_OPS.includes(op)));
 for(const op of ['shell','pattern','draft']){assert.ok(!T.FEATURE_PARAMETERS[op].includes('body'));assert.ok(!T.FEATURE_PARAMETERS[op].includes('kind'));}
 const c=id=>doc.commands.find(x=>x.id===id);
 assert.equal(T.featureText(doc,c('pattern11')),'pattern11 · 4 × extrude10 along XY x · 8 mm');
 assert.equal(T.featureText(doc,{...c('pattern11'),kind:'circular',axis:{face:'body3/extrude10/sketch5/side/pin',flip:true},angle:360,count:6}),'pattern11 · 6 × extrude10 about face body3/extrude10/sketch5/side/pin, reversed · 360°');
 assert.equal(T.featureText(doc,{op:'pattern',id:'p1',body:'body3',features:['extrude10'],kind:'mirror',plane:'YZ'}),'p1 · mirror extrude10 in YZ');
 assert.equal(T.featureText(doc,c('draft12')),'draft12 · draft 2 faces of body3 · 2° from wp4');
 assert.equal(T.featureText(doc,c('shell16')),'shell16 · shell body15 · wall 1.5 mm · 1 open face');
 assert.deepEqual(T.treeLabels.addFeature('pattern'),{en:'Add pattern',ko:'패턴 추가'});
 assert.equal(T.treeLabels.edit('shell16',['thickness']).ko,'shell16 두께 변경');
});

test('a pattern copy\'s face, an inner wall or a drafted face is not offered to sketch on',async()=>{
 const P=await import(base+'workspace-cad-plane.mjs'),K=await import(base+'workspace-cad-ko.mjs');
 for(const [face,what] of [['body3/pattern11/2/extrude10/sketch5/end',/pattern copy/],['body15/shell16/inner/extrude14/sketch13/side/l2',/inner wall/],['body3/extrude10/sketch5/side/pin',/drafted face/]]){
  const r=P.faceHostRefusal(doc,{reference:face,surface:'plane'});
  assert.deepEqual(r,{code:'CAD_PLANE_FACE',params:{face}});
  assert.match(K.cadRefusal(r,doc).en,what);
 }
});

test('a plane on a face is a workplane added with its first feature, in one candidate',()=>{
 const asked=[];
 const ops={addWorkplane:(d,plane)=>{asked.push(plane);return {doc:{...d,workplanes:[...d.workplanes,{id:'wp30',...plane}]},id:'wp30'};}};
 const w=S.withFacePlane(ops,doc,'body3/extrude2/sketch1/end');
 assert.equal(w.id,'wp30');assert.deepEqual(asked,[{on_face:'body3/extrude2/sketch1/end',offset:0}]);
 assert.deepEqual(S.planesOf(w.doc).at(-1),'wp30');
 const draft=S.shapeFeatureSpec(w.doc,'draft',{faces:['body3/extrude10/sketch5/side/pin'],neutral:w.id,angle:2});
 assert.equal(draft.neutral,'wp30');
 for(const [face,role] of [['body3/pattern11/1/extrude10/sketch5/end','copy'],['body15/shell16/inner/extrude14/sketch13/side/l2','inner'],['body3/extrude10/sketch5/side/pin','drafted']]){
  assert.throws(()=>S.withFacePlane(ops,doc,face),e=>e.studio==='plane_face'&&e.role===role,role);
  assert.match(S.shapeSpecText({studio:'plane_face',face,role}).en,/cannot hold a plane/);
 }
 assert.throws(()=>S.withFacePlane(ops,doc,null),e=>e.studio==='no_plane_face');
 assert.throws(()=>S.withFacePlane({},doc,'body3/extrude2/sketch1/end'),e=>e.studio==='no_workplanes');
 assert.equal(asked.length,1,'a refused face asks nothing');
});
