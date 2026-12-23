// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 3 Studio editing (cad_document_v5.md sections 4, 5, 9 and 11): the sketcher's editing
// functions and snaps, plane frames, the feature tree, face drags and the English and Korean words of
// refusals and diagnostics. The documents are version 5 fixtures written in the contract's shapes.
// No worker is needed: these check what Studio writes and says, not what the kernel builds.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let S,P,T,K,D,H,STUB;
test.before(async()=>{
 [S,P,T,K,D,H]=await Promise.all(['workspace-cad-sketcher.mjs','workspace-cad-plane.mjs','workspace-cad-tree.mjs',
  'workspace-cad-ko.mjs','workspace-cad-drag.mjs','workspace-cad-history.mjs'].map(f=>import(base+f)));
 ({TREE_OPERATIONS:STUB}=await import('./studio_cad_tree_stub.mjs'));
});

/** A document of the current version (10 since stage 6a; the stage 3 sketcher rules apply unchanged). */
const doc9=(commands,extra={})=>({format:'openphysics-cad',version:16,name:'Part',unit:'mm',next_id:10,files:[],workplanes:[],commands,
 materials:[],bodies:[],interfaces:[],conditions:[],studies:[],...extra});
const sketch=(id,plane,more={})=>({op:'sketch',id,plane,points:[],lines:[],arcs:[],circles:[],constraints:[],...more});
/** The 40 × 20 rectangle of the contract's example, anchored at the origin. */
const rectangle=(id='sketch1',plane='XY',[w,h]=[40,20])=>sketch(id,plane,{
 points:[{id:'a',xy:[0,0]},{id:'b',xy:[w,0]},{id:'c',xy:[w,h]},{id:'d',xy:[0,h]}],
 lines:[{id:'bottom',start:'a',end:'b'},{id:'right',start:'b',end:'c'},{id:'top',start:'c',end:'d'},{id:'left',start:'d',end:'a'}],
 constraints:[{id:'origin',kind:'origin',point:'a'},{id:'align-bottom',kind:'horizontal',line:'bottom'},{id:'align-right',kind:'vertical',line:'right'},
  {id:'align-top',kind:'horizontal',line:'top'},{id:'align-left',kind:'vertical',line:'left'},
  {id:'width',kind:'length',line:'bottom',value:w},{id:'height',kind:'length',line:'right',value:h}]});
const extrude=(id,sk,body,depth,more={})=>({op:'extrude',id,sketch:sk,body,operation:'new',depth,flip:false,...more});
const plate=()=>doc9([rectangle(),extrude('extrude2','sketch1','body3',6)],{next_id:4});
const cylinder=()=>doc9([sketch('sketch1','XY',{points:[{id:'centre',xy:[0,0]}],circles:[{id:'rim',center:'centre',r:5}],
 constraints:[{id:'origin',kind:'origin',point:'centre'},{id:'dia',kind:'diameter',curve:'rim',value:10}]}),extrude('extrude2','sketch1','body3',10)],{next_id:4});
const text=doc=>JSON.stringify(doc);

// ---- sketcher -------------------------------------------------------------------------------------

test('every snap writes its explicit constraint in the same edit; a grid snap writes coordinates only (G10)',()=>{
 const blank=doc9([sketch('sketch1','XY')],{next_id:2}),before=text(blank);
 const grid={kind:'grid'};
 let doc=S.addLine(blank,'sketch1',{xy:[0,0],snap:grid},{xy:[20,0],snap:grid});
 assert.equal(text(blank),before,'the input document is unchanged');
 assert.deepEqual(doc.commands[0].constraints,[],'a grid snap stores no constraint');
 assert.deepEqual(doc.commands[0].points.map(p=>p.xy),[[0,0],[20,0]]);
 const s1=doc.commands[0],solved=new Map();
 // onto a point: coincident between the existing point and the new end
 const onPoint=S.snapPoint(s1,solved,[20.2,0.1],0.5);
 assert.deepEqual(onPoint,{kind:'point',point:'p3',xy:[20,0]});
 // onto the horizontal from the line start
 assert.deepEqual(S.axisSnap([20,0],[20.3,10],0.5),{kind:'vertical',xy:[20,10]});
 const two=S.addLine(doc,'sketch1',{xy:onPoint.xy,snap:onPoint},{xy:[20,10],snap:grid},{axis:'vertical'});
 const added=two.commands[0].constraints;
 assert.deepEqual(added.map(({id,...r})=>r),[{kind:'coincident',points:['p3','p5']},{kind:'vertical',line:'l7'}]);
 assert.equal(two.next_id,10,'IDs come from next_id');
 // onto a midpoint, onto a curve
 const mid=S.snapPoint(two.commands[0],solved,[10.1,0.2],0.5),curve=S.snapPoint(two.commands[0],solved,[5,0.2],0.5);
 assert.deepEqual([mid.kind,mid.line,curve.kind,curve.curve],['midpoint','l4','curve','l4']);
 const three=S.addLine(two,'sketch1',{xy:mid.xy,snap:mid},{xy:curve.xy,snap:curve});
 assert.deepEqual(three.commands[0].constraints.slice(2).map(({id,...r})=>r),
  [{kind:'midpoint',point:'p10',line:'l4'},{kind:'point_on',point:'p11',curve:'l4'}]);
 // the grid step rounds the coordinates and nothing else
 assert.deepEqual(S.snapPoint(sketch('s','XY'),solved,[1.26,-3.74],0.1,0.5),{kind:'grid',xy:[1.5,-3.5]});
});

test('circles, arcs, points, construction and deletion',()=>{
 let doc=doc9([sketch('sketch1','XY')],{next_id:2});
 doc=S.addCircle(doc,'sketch1',{xy:[5,5],snap:{kind:'grid'}},2);
 assert.deepEqual(doc.commands[0].circles,[{id:'circle3',center:'p2',r:2}]);
 doc=S.addArc(doc,'sketch1',{xy:[0,10]},{xy:[2,10]},{xy:[0,17]});
 const arc=doc.commands[0].arcs[0];
 assert.deepEqual(doc.commands[0].points.find(p=>p.id===arc.end).xy,[0,12],'an unsnapped arc end lies on the start radius');
 assert.throws(()=>S.addArc(doc,'sketch1',{xy:[0,0]},{xy:[0,0]},{xy:[1,0]}),e=>e.code==='CAD_RANGE');
 assert.throws(()=>S.addCircle(doc,'sketch1',{xy:[0,0]},0),e=>e.code==='CAD_RANGE');
 doc=S.addPoint(doc,'sketch1',{xy:[9,9],snap:{kind:'grid'}});
 doc=S.setConstruction(doc,'sketch1','circle3',true);
 assert.equal(doc.commands[0].circles[0].construction,true);
 const off=S.setConstruction(doc,'sketch1','circle3',false);
 assert.equal('construction' in off.commands[0].circles[0],false,'false is written by leaving the key out');
 doc=S.addConstraint(doc,'sketch1',{kind:'diameter',curve:'circle3',value:4});
 const gone=S.deleteEntities(doc,'sketch1',['circle3']);
 assert.equal(gone.commands[0].circles.length,0);
 assert.ok(!gone.commands[0].points.some(p=>p.id==='p2'),'the centre goes with its circle');
 assert.ok(gone.commands[0].points.some(p=>p.xy[0]===9),'a lone point stays');
 assert.ok(!gone.commands[0].constraints.some(r=>r.curve==='circle3'),'its dimension goes too');
 assert.throws(()=>S.deleteEntities(doc,'sketch1',['nothing']),e=>e.code==='CAD_ID_UNKNOWN');
});

test('constraints are checked against their kind; one Apply writes several dimensions',()=>{
 const doc=plate();
 assert.throws(()=>S.addConstraint(doc,'sketch1',{kind:'radius',curve:'top',value:3}),e=>e.code==='CAD_ID_UNKNOWN');
 assert.throws(()=>S.addConstraint(doc,'sketch1',{kind:'parallel',lines:['top','top']}),e=>e.code==='CAD_SCHEMA');
 assert.throws(()=>S.addConstraint(doc,'sketch1',{kind:'spin',line:'top'}),e=>e.code==='CAD_SCHEMA');
 const k=S.addConstraint(doc,'sketch1',{kind:'length',line:'top',value:40});
 assert.deepEqual(k.commands[0].constraints.at(-1),{id:'k4',kind:'length',line:'top',value:40});
 assert.deepEqual(S.removeConstraints(k,'sketch1',['k4']).commands,doc.commands);
 const both=S.setDimensions(doc,[['sketch1','width',25],['sketch1','height',12]]);
 assert.deepEqual(S.sketchDimensions(both).map(d=>[d.id,d.value]),[['width',25],['height',12]]);
 assert.throws(()=>S.setDimensions(doc,[['sketch1','align-top',3]]),e=>e.code==='CAD_ID_UNKNOWN');
 assert.equal(S.constraintText({id:'k7',kind:'coordinate',point:'p6',axis:'x',value:20}),'k7 · coordinate p6, x');
 for(const label of Object.values(S.SKETCH_LABELS))assert.ok(label.en&&label.ko&&label.en!==label.ko);
});

// ---- words --------------------------------------------------------------------------------------

test('diagnostics are worded in English and Korean from the reported fields only (G9)',()=>{
 const g1=K.cadDiagnostics({sketch:'sketch1',degrees_of_freedom:1,free:['c','d','left','right','top'],conflicting:[],redundant:[]});
 assert.match(g1.en,/1 degree of freedom left; not yet fixed: c, d, left, right, top/);
 assert.match(g1.ko,/자유도가 1개 남았습니다 · 아직 정해지지 않은 항목: c, d, left, right, top/);
 const g4=K.cadDiagnostics({sketch:'sketch1',degrees_of_freedom:0,free:[],conflicting:['top-length'],redundant:[]});
 assert.match(g4.en,/Conflicting: top-length/);assert.match(g4.ko,/충돌하는 구속: top-length/);
 const g5=K.cadDiagnostics({sketch:'sketch1',degrees_of_freedom:0,free:[],conflicting:[],redundant:['top-length']});
 assert.match(g5.en,/Redundant: top-length/);assert.match(g5.ko,/중복된 구속: top-length/);
 assert.doesNotMatch(g5.en,/Conflicting/);
 assert.equal(K.cadDiagnostics({sketch:'s',degrees_of_freedom:0,free:[],conflicting:[],redundant:[]}).en,'Sketch s is fully constrained.');
 // the panel's diagnostics come from the reply's sketches, an object keyed by sketch ID (section 7)
 assert.deepEqual(S.sketchDiagnostics({sketches:{s:{degrees_of_freedom:2,free:['p'],conflicting:[],redundant:[]}}},'s'),
  {sketch:'s',degrees_of_freedom:2,free:['p'],conflicting:[],redundant:[]});
 assert.equal(S.sketchDiagnostics({},'s'),null);
});

test('every new refusal code has both languages, built from code, params and path',()=>{
 const doc=doc9([rectangle(),extrude('extrude2','sketch1','body3',6),sketch('sketch5','wp4'),{op:'hole',id:'hole7',sketch:'sketch5',body:'body3',diameter:8,depth:'through'}],
  {workplanes:[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:0}]});
 const cases=[
  [{code:'CAD_PLANE_FACE',params:{face:'body3/extrude2/sketch1/side/rim'}},'body3/extrude2/sketch1/side/rim'],
  [{code:'CAD_REF_UNRESOLVED',params:{},path:'/workplanes/0/on_face'},'sketch5'],
  [{code:'CAD_SKETCH_CONSTRAINTS',params:{sketch:'sketch1',degrees_of_freedom:1,free:['c'],conflicting:[],redundant:[]},path:'/commands/1'},'sketch1'],
  [{code:'CAD_SKETCH_REUSED',params:{sketch:'sketch1'},path:'/commands/3'},'sketch1'],
  [{code:'CAD_FEATURE_ORDER',params:{},path:'/commands/3'},'hole7'],
  [{code:'CAD_FEATURE_IN_USE',params:{dependents:['wp4']},path:'/commands/1'},'wp4'],
  [{code:'CAD_REVOLVE',params:{},path:'/commands/1'},'extrude2'],
  [{code:'CAD_HOLE',params:{reason:'apart'},path:'/commands/3'},'hole7'],
  [{code:'CAD_BOOLEAN',params:{reason:'disconnected'},path:'/commands/1'},'extrude2'],
  [{code:'CAD_MESH_UNSUPPORTED',params:{reason:'curved'}},null],
  [{code:'CAD_WORKER',params:{reason:'history'},path:'/commands/3'},'hole7'],
 ];
 for(const [refusal,id] of cases){
  const t=K.cadRefusal(refusal,doc);
  assert.ok(t&&t.en&&t.ko,refusal.code);
  assert.notEqual(t.en,t.ko);
  assert.match(t.ko,/[가-힣]/,refusal.code+' Korean');
  if(id){assert.ok(t.en.includes(id),`${refusal.code} names ${id} in English: ${t.en}`);assert.ok(t.ko.includes(id),`${refusal.code} names ${id} in Korean: ${t.ko}`);}
 }
 // feature IDs are written as they are, never capitalised
 assert.match(K.cadRefusal({code:'CAD_FEATURE_IN_USE',params:{dependents:['wp4']},path:'/commands/1'},doc).en,/^Feature extrude2 is used by wp4\./);
 // reasons pick their words; a meshing refusal is not a model error and keeps no "last valid model"
 assert.match(K.cadRefusal({code:'CAD_BOOLEAN',params:{reason:'empty'}}).ko,/결과가 비게/);
 assert.doesNotMatch(K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{reason:'bodies'}}).en,/last valid model/);
 assert.match(K.cadRefusal({code:'CAD_MESH_UNSUPPORTED',params:{reason:'inner_loop'}}).ko,/구멍이 있는 면/);
 assert.equal(K.cadRefusal({code:'CAD_NOT_A_CODE'}),null,'an unknown code falls back to the worker sentence');
 for(const code of ['CAD_ID_INVALID','CAD_ID_DUPLICATE','CAD_SCHEMA','CAD_UNIT','CAD_VERSION','CAD_RANGE','CAD_ID_UNKNOWN','CAD_PLANE_INVALID','CAD_SKETCH_OPEN','CAD_SKETCH_PROFILE','CAD_EXTRUDE'])
  assert.match(K.cadRefusal({code,params:{},path:'/commands/0'},doc)?.ko??'',/[가-힣]/,code+' has Korean');
 // the server's reasons: CAD_REVOLVE axis, crosses, kernel; CAD_HOLE sketch, apart, kernel
 for(const [code,reason,en,ko] of [['CAD_REVOLVE','axis',/construction line/,/보조선/],['CAD_REVOLVE','crosses',/crosses the axis/,/가로지릅니다/],
   ['CAD_REVOLVE','kernel',/kernel/,/커널/],['CAD_HOLE','sketch',/points only/,/점만/],['CAD_HOLE','apart',/does not meet/,/만나지 않습니다/],['CAD_HOLE','kernel',/kernel/,/커널/]]){
  const t=K.cadRefusal({code,params:{reason}});assert.match(t.en,en,code+' '+reason);assert.match(t.ko,ko,code+' '+reason);
 }
});

// ---- planes ---------------------------------------------------------------------------------------

test('plane frames follow section 4; start caps and revolve end caps are flagged as mirrored (P7, P8)',()=>{
 const close=(a,b)=>assert.ok(a.every((v,i)=>Math.abs(v-b[i])<1e-12),`${a} vs ${b}`);
 assert.deepEqual(P.planeAxes(plate(),'XY'),{x:'+X',y:'+Y',normal:'+Z',mirroredFrom:null,frame:{origin:[0,0,0],x_axis:[1,0,0],y_axis:[0,1,0],normal:[0,0,1]}});
 for(const [name,x,y,n] of [['YZ','+Y','+Z','+X'],['ZX','+Z','+X','+Y']]){const a=P.planeAxes(plate(),name);assert.deepEqual([a.x,a.y,a.normal],[x,y,n]);}
 const on=(face,offset=0,unit='mm')=>({...plate(),unit,workplanes:[{id:'wp4',on_face:face,offset}]});
 // end cap: moved by the depth (in document units) and the offset, along the extrusion direction
 const end=P.planeAxes(on('body3/extrude2/sketch1/end',2),'wp4');
 assert.deepEqual([end.x,end.y,end.normal,end.mirroredFrom],['+X','+Y','+Z',null]);close(end.frame.origin,[0,0,8]);
 close(P.planeFrame(on('body3/extrude2/sketch1/end',2,'cm'),'wp4').origin,[0,0,80]);
 // start cap: outward −Z, so y = normal × x runs toward −Y
 const start=P.planeAxes(on('body3/extrude2/sketch1/start'),'wp4');
 assert.deepEqual([start.x,start.y,start.normal,start.mirroredFrom],['+X','−Y','−Z','sketch1']);
 // a flipped extrusion's end cap faces −Z and is not mirrored against its carried frame
 const flipped={...on('body3/extrude2/sketch1/end'),commands:[rectangle(),extrude('extrude2','sketch1','body3',6,{flip:true})]};
 const fe=P.planeAxes(flipped,'wp4');assert.deepEqual([fe.normal,fe.y],['−Z','−Y']);close(fe.frame.origin,[0,0,-6]);
 // side of a line: origin at the solved start, x along the line, normal outward
 const reply={points_mm:{a:[0,0],b:[40,0],c:[40,20],d:[0,20]}};
 const side=P.planeAxes(on('body3/extrude2/sketch1/side/bottom'),'wp4',reply);
 assert.deepEqual([side.x,side.y,side.normal],['+X','+Z','−Y']);close(side.frame.origin,[0,0,0]);
 const right=P.planeFrame(on('body3/extrude2/sketch1/side/right'),'wp4',reply);close(right.origin,[40,0,0]);close(right.normal,[1,0,0]);
 // revolve end at 90 degrees about sketch y (the P7 fixture): x −Z, normal −X, y mirrored
 const sector=doc9([sketch('sketch1','XY',{points:[{id:'a',xy:[10,0]},{id:'b',xy:[15,0]},{id:'c',xy:[15,8]},{id:'d',xy:[10,8]}],
  lines:[{id:'bottom',start:'a',end:'b'},{id:'outer',start:'b',end:'c'},{id:'top',start:'c',end:'d'},{id:'inner',start:'d',end:'a'}]}),
  {op:'revolve',id:'revolve2',sketch:'sketch1',body:'body3',operation:'new',axis:'y',angle:90,flip:false}],{workplanes:[{id:'wp4',on_face:'body3/revolve2/sketch1/end',offset:0}]});
 const cap=P.planeAxes(sector,'wp4');
 assert.deepEqual([cap.x,cap.normal,cap.mirroredFrom],['−Z','−X','sketch1']);
 const half=structuredClone(sector);half.commands[1].angle=180;
 assert.equal(P.planeAxes(half,'wp4').normal,'+Z');
 const startCap=structuredClone(sector);startCap.workplanes[0].on_face='body3/revolve2/sketch1/start';
 assert.deepEqual([P.planeAxes(startCap,'wp4').normal,P.planeAxes(startCap,'wp4').mirroredFrom],['+Z',null]);
 // an explicit plane with normal −Z (the P4 fixture): y toward −Y
 const down=doc9([rectangle('sketch1','wp4')],{workplanes:[{id:'wp4',origin:[0,0,7.5],x_axis:[1,0,0],normal:[0,0,-1]}]});
 assert.deepEqual(P.planeAxes(down,'wp4').y,'−Y');
});

test('faces that cannot host a sketch are named before anything is written',()=>{
 const doc=cylinder();
 assert.equal(P.faceHostRefusal(doc,{reference:'body3/extrude2/sketch1/end',surface:'plane'}),null);
 assert.deepEqual(P.faceHostRefusal(doc,{reference:'body3/extrude2/sketch1/side/rim',surface:'cylinder'}),{code:'CAD_PLANE_FACE',params:{face:'body3/extrude2/sketch1/side/rim'}});
 assert.deepEqual(P.faceHostRefusal(doc,{reference:null,surface:'plane'}),{code:'CAD_REF_UNRESOLVED',params:{}});
 const holed=doc9([rectangle(),extrude('extrude2','sketch1','body3',6),sketch('sketch5','XY',{points:[{id:'p6',xy:[20,10]}]}),
  {op:'hole',id:'hole7',sketch:'sketch5',body:'body3',diameter:8,depth:3}]);
 assert.equal(P.faceHostRefusal(holed,{reference:'body3/hole7/sketch5/floor/p6',surface:'plane'}),null);
 assert.equal(P.faceHostRefusal(holed,{reference:'body3/hole7/sketch5/wall/p6',surface:'plane'}).code,'CAD_PLANE_FACE');
 const t=K.cadRefusal(P.faceHostRefusal(doc,{reference:'body3/extrude2/sketch1/side/rim',surface:'cylinder'}),doc);
 assert.match(t.en,/cannot host a sketch/);assert.match(t.ko,/스케치를 놓을 수 없습니다/);
});

// ---- the feature tree -------------------------------------------------------------------------------

test('the tree lists commands in order with each sketch under its feature',()=>{
 const doc=doc9([rectangle(),extrude('extrude2','sketch1','body3',6),sketch('sketch5','wp4',{points:[{id:'p6',xy:[20,10]}]}),
  {op:'hole',id:'hole7',sketch:'sketch5',body:'body3',diameter:8,depth:'through'},sketch('sketch8','XY')],
  {workplanes:[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:2}]});
 assert.deepEqual(T.featureTree(doc).map(r=>[r.kind,r.command.id,r.sketch?.id??null]),
  [['extrude','extrude2','sketch1'],['hole','hole7','sketch5'],['sketch','sketch8',null]]);
 assert.equal(T.planeText(doc,'wp4'),'wp4 on body3/extrude2/sketch1/end (+2 mm)');
 assert.equal(T.featureText(doc,doc.commands[3]),'hole7 · body3 · ⌀ 8 mm · through');
});

test('the injected tree operations (test stubs until the document operations land) keep the contract shapes; labels in both languages',()=>{
 const doc=plate();
 const onFace=STUB.addSketch(doc,{onFace:'body3/extrude2/sketch1/end',offset:2});
 assert.deepEqual(onFace.workplanes,[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:2}]);
 assert.deepEqual(onFace.commands.at(-1),{op:'sketch',id:'sketch5',plane:'wp4',points:[],lines:[],arcs:[],circles:[],constraints:[]});
 const cut=STUB.addFeature(onFace,{op:'extrude',sketch:'sketch5',operation:'cut',body:'body3',depth:4,flip:true});
 assert.deepEqual(cut.commands.at(-1),{op:'extrude',id:'extrude6',sketch:'sketch5',body:'body3',operation:'cut',depth:4,flip:true});
 const fresh=STUB.addFeature(onFace,{op:'extrude',sketch:'sketch5',operation:'new',depth:3});
 assert.equal(fresh.commands.at(-1).body,'body7','a new body takes a fresh ID');
 const edited=STUB.editFeature(doc,'extrude2',{depth:9});
 assert.equal(edited.commands[1].depth,9);assert.equal(doc.commands[1].depth,6);
 assert.throws(()=>STUB.editFeature(doc,'extrude2',{sketch:'x'}),e=>e.code==='CAD_SCHEMA');
 assert.deepEqual(STUB.moveFeature(cut,'extrude6',2).commands.map(c=>c.id),['sketch1','extrude2','extrude6','sketch5']);
 assert.deepEqual(STUB.deleteFeature(cut,'extrude6').commands.map(c=>c.id),['sketch1','extrude2'],'a delete takes the feature\'s sketch with it');
 for(const label of [T.treeLabels.addSketch('XY'),T.treeLabels.addFeature('hole'),T.treeLabels.edit('extrude2',['depth']),T.treeLabels.move('hole7',true),T.treeLabels.remove('hole7')]){
  assert.ok(label.en&&label.ko&&label.en!==label.ko);assert.equal(H.koreanLabel(label.en),label.ko);
 }
});

// ---- face drags -------------------------------------------------------------------------------------

const drag=(doc,reference,delta,reply={})=>D.cadPull5({document:doc,reply,word:en=>en},{id:0,names:[reference]}).update(delta);
test('an end cap drag edits only its extrusion depth (D1, D2)',()=>{
 const doc=cylinder(),before=text(doc),edit=drag(doc,'body3/extrude2/sketch1/end',5);
 assert.equal(text(doc),before);
 const expected=structuredClone(doc);expected.commands[1].depth=15;
 assert.deepEqual(edit.value,expected,'only extrude2.depth changes, 10 → 15');
 assert.equal(drag(doc,'body3/extrude2/sketch1/end',0.04).value,null,'a drag under 0.05 mm records nothing');
 // the pocket floor is the end cap of a flipped cut: the drag pulls along −Z
 const pocket=doc9([rectangle(),extrude('extrude2','sketch1','body3',10),rectangle('sketch5','wp4',[10,6]),extrude('extrude6','sketch5','body3',4,{operation:'cut',flip:true})],
  {workplanes:[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:0}]});
 const pull=D.cadPull5({document:pocket,reply:{},word:en=>en},{id:0,names:['body3/extrude6/sketch5/end']});
 assert.deepEqual(pull.normal,[0,0,-1]);
 assert.equal(pull.update(2).value.commands[3].depth,6);
 // lengths are converted from the drag's millimetres to the document unit
 const inches={...cylinder(),unit:'in'};
 assert.equal(drag(inches,'body3/extrude2/sketch1/end',25.4).value.commands[1].depth,11);
});

test('a rectangle side drag edits the one length that sets it (D3), on solved points',()=>{
 const doc=plate(),reply={points_mm:{a:[0,0],b:[40,0],c:[40,20],d:[0,20]}};
 const pull=D.cadPull5({document:doc,reply,word:en=>en},{id:0,names:['body3/extrude2/sketch1/side/right']});
 assert.deepEqual(D.replyFaces({bodies:[{id:'body3',face_table:[{index:0}]},{id:'body4',face_table:[{index:0}]}]}).length,2);
 assert.deepEqual(pull.normal,[1,0,0]);
 const edit=pull.update(-15);
 assert.equal(edit.value.commands[0].constraints.find(r=>r.id==='width').value,25);
 assert.equal(edit.value.commands[1].depth,6);
 assert.equal(D.faceDragTarget(doc,'body3/extrude2/sketch1/side/top').rule.id,'height');
});

test('other faces are not draggable, and the refusal names the dimension to edit (D4)',()=>{
 const slot=doc9([sketch('sketch1','XY',{points:[{id:'c1',xy:[0,0]},{id:'c2',xy:[20,0]},{id:'p1',xy:[0,-5]},{id:'p2',xy:[20,-5]},{id:'p3',xy:[20,5]},{id:'p4',xy:[0,5]}],
  lines:[{id:'bottom',start:'p1',end:'p2'},{id:'top',start:'p3',end:'p4'}],arcs:[{id:'arc-right',center:'c2',start:'p2',end:'p3'},{id:'arc-left',center:'c1',start:'p4',end:'p1'}],
  constraints:[{id:'same-radius',kind:'equal',curves:['arc-right','arc-left']},{id:'radius',kind:'radius',curve:'arc-left',value:5}]}),extrude('extrude2','sketch1','body3',4)]);
 const holed=doc9([rectangle(),extrude('extrude2','sketch1','body3',6),sketch('sketch5','XY',{points:[{id:'p6',xy:[20,10]}]}),{op:'hole',id:'hole7',sketch:'sketch5',body:'body3',diameter:8,depth:'through'}]);
 const sector=doc9([rectangle(),{op:'revolve',id:'revolve2',sketch:'sketch1',body:'body3',operation:'new',axis:'y',angle:90,flip:false}]);
 for(const [doc,face,names] of [[cylinder(),'body3/extrude2/sketch1/start','extrude2 depth'],[cylinder(),'body3/extrude2/sketch1/side/rim','sketch1 dia'],
   [holed,'body3/hole7/sketch5/wall/p6','hole7 diameter'],[sector,'body3/revolve2/sketch1/end','revolve2 angle'],
   [slot,'body3/extrude2/sketch1/side/arc-left','sketch1 radius'],[slot,'body3/extrude2/sketch1/side/arc-right','sketch1 radius'],
   [plate(),'body3/extrude2/sketch1/side/left','sketch1 width']]){
  const before=text(doc);
  assert.throws(()=>drag(doc,face,3),e=>{assert.ok(e.message.includes(names),`${face}: ${e.message}`);return true;});
  assert.equal(text(doc),before,'nothing changes');
  let refusal;try{D.faceDragTarget(doc,face);}catch(e){refusal=e;}
  const words=D.dragRefusalText(refusal.params);
  assert.ok(words.ko.includes(names)&&/[가-힣]/.test(words.ko),words.ko);
 }
});

test('tree edits keep their input conditions; the one transfer path leaves a deleted face\'s condition unresolved',async()=>{
 const {FEATURES}=await import('./studio_cad_tree_stub.mjs');
 const {transferThroughEdit}=await import(base+'workspace-cad-changes.mjs');
 const ops=T.treeOperations(FEATURES);
 const doc={...plate(),conditions:[{id:'bc9',kind:'fixed_temperature',kelvin:320,faces:['body3/extrude2/sketch1/end'],unresolved:[]}]};
 const gone=ops.deleteFeature(doc,'extrude2');
 assert.deepEqual(gone.commands,[]);
 assert.deepEqual(gone.conditions,doc.conditions,'the operation itself moves no condition');
 assert.ok(T.movesGeometry(doc,gone));
 assert.ok(!T.movesGeometry(doc,{...doc,conditions:[]}),'a condition edit does not go through the transfer');
 // the view's call, with the worker's replay of the condition-free document stood in
 const asked=[];
 const moved=await transferThroughEdit(doc,null,gone,d=>{asked.push(d);return {ok:true,bodies:[]};});
 assert.ok(moved.ok);assert.deepEqual(asked[0].conditions,[],'the edit replays without conditions');
 assert.deepEqual(moved.doc.conditions[0].faces,[]);
 assert.deepEqual(moved.doc.conditions[0].unresolved.map(u=>[u.face,u.reason]),[['body3/extrude2/sketch1/end','deleted']]);
 const refused=await transferThroughEdit(doc,null,gone,()=>({ok:false,refused:'x',code:'CAD_REF_UNRESOLVED',path:'/workplanes/0/on_face',params:{}}));
 assert.deepEqual([refused.ok,refused.code,refused.path],[false,'CAD_REF_UNRESOLVED','/workplanes/0/on_face']);
 assert.equal(ops.addSketch(plate(),{plane:'YZ'}).commands.at(-1).plane,'YZ','adds return the document, not {doc, id}');
});

test("the tree's operations from the feature list module: shapes and refusals with path and params",async()=>{
 const features=await import(base+'workspace-cad-features.mjs');
 const ops=T.treeOperations(features);
 const doc=plate(),before=text(doc);
 const onFace=ops.addSketch(doc,{onFace:'body3/extrude2/sketch1/end',offset:2});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.deepEqual(onFace.workplanes.at(-1),{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:2});
 assert.equal(onFace.commands.at(-1).plane,'wp4');
 assert.equal(ops.editFeature(doc,'extrude2',{depth:9}).commands[1].depth,9);
 // deleting the extrusion that a workplane stands on is refused with its dependents (R10)
 assert.throws(()=>ops.deleteFeature(onFace,'extrude2'),e=>e.code==='CAD_FEATURE_IN_USE'&&e.path==='/commands/1'&&e.params.dependents.includes('wp4'));
 assert.throws(()=>ops.moveFeature(doc,'extrude2',0),e=>e.code==='CAD_FEATURE_ORDER');
 const t=K.cadRefusal({code:'CAD_FEATURE_IN_USE',params:{dependents:['wp4']},path:'/commands/1'},onFace);
 assert.match(t.en,/^Feature extrude2 is used by wp4\./);assert.match(t.ko,/wp4/);
});
