// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5b Studio words (cad_document_v8.md sections 3, 4 and 6): every new refusal in English and
// Korean, built from code, params and path only; a kernel message never enters the sentence. Faces of
// pattern copies, inner walls and drafted faces are told apart by the op of the command a reference
// names, never by the shape of an ID.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K,V;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');V=await import(base+'workspace-cad-v8.mjs');});

// the example of cad_document_v8.md section 1, sketches cut short; IDs without the usual prefixes
// where it matters (q11 is the pattern, w16 the shell)
const doc={format:'openphysics-cad',version:8,name:'Heat sink',unit:'mm',next_id:17,files:[],
 workplanes:[{id:'wp4',on_face:'body3/extrude2/sketch1/end',offset:0}],
 commands:[{op:'sketch',id:'sketch1',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:4,flip:false},
  {op:'sketch',id:'sketch5',plane:'wp4',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude10',sketch:'sketch5',body:'body3',operation:'join',depth:20,flip:false},
  {op:'pattern',id:'q11',body:'body3',features:['extrude10'],kind:'linear',direction:{plane:'XY',axis:'x',flip:false},spacing:8,count:4},
  {op:'draft',id:'draft12',body:'body3',angle:2,neutral:'wp4',flip:false,faces:['body3/extrude10/sketch5/side/pin','body3/q11/1/extrude10/sketch5/side/pin']},
  {op:'sketch',id:'sketch13',plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
  {op:'extrude',id:'extrude14',sketch:'sketch13',body:'body15',operation:'new',depth:15,flip:false},
  {op:'shell',id:'w16',body:'body15',thickness:1.5,open:['body15/extrude14/sketch13/end']},
  {op:'pattern',id:'pattern17',body:'body3',features:['extrude10'],kind:'circular',axis:{face:'body3/q11/2/extrude10/sketch5/side/pin',flip:false},angle:360,count:6},
  {op:'pattern',id:'pattern18',body:'body3',features:['extrude10'],kind:'mirror',plane:'YZ'}],
 materials:[],bodies:[],interfaces:[],conditions:[]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const KEPT=/The last valid model is kept\.$/;

test('references are read by the op of the command they name',()=>{
 assert.deepEqual(V.referenceParts(doc,'body3/q11/2/extrude10/sketch5/side/pin'),{body:'body3',feature:'q11',op:'pattern',copy:2,inner:false,tail:'extrude10/sketch5/side/pin'});
 assert.deepEqual(V.referenceParts(doc,'body15/w16/inner/extrude14/sketch13/side/l2'),{body:'body15',feature:'w16',op:'shell',copy:0,inner:true,tail:'extrude14/sketch13/side/l2'});
 assert.equal(V.referenceParts(doc,'body3/extrude2/sketch1/end').op,'extrude');
 // a feature whose ID looks like a pattern's is not one; copy 0 is never written
 const other={commands:[{op:'extrude',id:'pattern1'}]};
 assert.equal(V.referenceParts(other,'body1/pattern1/2/x').copy,0);
 assert.equal(V.referenceParts(doc,'body3/q11/0/extrude10/sketch5/side/pin').copy,0);
 assert.equal(V.faceRole(doc,'body3/q11/3/extrude10/sketch5/side/pin'),'copy');
 assert.equal(V.faceRole(doc,'body15/w16/inner/extrude14/sketch13/side/l2'),'inner');
 assert.equal(V.faceRole(doc,'body3/extrude10/sketch5/side/pin'),'drafted');
 assert.equal(V.faceRole(doc,'body3/extrude2/sketch1/end'),null);
 assert.equal(V.patternApplications(doc.commands[4]),3);
 assert.equal(V.patternApplications(doc.commands[10]),1);
 assert.equal(V.patternApplications({kind:'linear',count:64,features:['a','b']}),126);
});

test('every CAD_SHELL reason has words; too_thick gives no thickness',()=>{
 const message='BRepOffset: bad loop';
 for(const reason of ['too_thick','kernel','body','empty','disconnected']){
  const t=both(K.cadRefusal({code:'CAD_SHELL',params:{reason,message,face:'body3/extrude2/sketch1/end',faces:['body15/extrude14/sketch13/side/l2']},path:'/commands/8'},doc),reason);
  assert.ok(!t.en.includes(message)&&!t.ko.includes(message),`${reason}: the kernel message stays out`);
  assert.match(t.en,KEPT,reason);
 }
 const thick=K.cadRefusal({code:'CAD_SHELL',params:{reason:'too_thick'},path:'/commands/8'},doc);
 assert.match(thick.en,/^Feature w16 leaves no room inside the body/);assert.doesNotMatch(thick.en,/\d+(\.\d+)? mm/);
 assert.match(K.cadRefusal({code:'CAD_SHELL',params:{reason:'kernel',faces:['body15/extrude14/sketch13/side/l2']},path:'/commands/8'},doc).en,/near body15\/extrude14\/sketch13\/side\/l2/);
 assert.doesNotMatch(K.cadRefusal({code:'CAD_SHELL',params:{reason:'kernel'},path:'/commands/8'},doc).en,/near/);
 assert.match(K.cadRefusal({code:'CAD_SHELL',params:{reason:'body',face:'body3/extrude2/sketch1/end'},path:'/commands/8'},doc).en,/^Open face body3\/extrude2\/sketch1\/end is on another body than feature w16/);
});

test('every CAD_PATTERN reason has words: feature causes, the limit, and the copy that fails',()=>{
 const f=c=>both(K.cadRefusal({code:'CAD_PATTERN',params:{reason:'feature',feature:'extrude10',cause:c},path:'/commands/4'},doc),c);
 assert.match(f('kind').en,/^extrude10 cannot be repeated: a pattern repeats extrusions and revolves that join, cut or intersect, and holes\./);
 assert.match(f('new').en,/would make a new body/);
 assert.match(f('body').en,/on another body than the pattern/);
 const limit=both(K.cadRefusal({code:'CAD_PATTERN',params:{reason:'limit',applications:259,limit:256},path:'/commands/9'},doc),'limit');
 assert.match(limit.en,/at most 256 feature copies together, and with feature pattern17 they would make 259\./);
 assert.match(limit.ko,/256개까지/);assert.match(limit.ko,/259개/);
 for(const reason of ['kernel','empty','disconnected']){
  const t=both(K.cadRefusal({code:'CAD_PATTERN',params:{reason,copy:3,feature:'extrude10',message:'BOP failed'},path:'/commands/4'},doc),reason);
  assert.match(t.en,/copy 3 of extrude10/,reason);assert.match(t.ko,/extrude10의 복사본 3/,reason);
  assert.ok(!t.en.includes('BOP failed'));assert.match(t.en,KEPT);
 }
 assert.match(K.cadRefusal({code:'CAD_PATTERN',params:{reason:'disconnected',copy:1,feature:'extrude10'},path:'/commands/4'},doc).en,/a joined copy must touch the body/);
});

test('every CAD_DRAFT reason has words and names the face',()=>{
 const face='body3/extrude10/sketch5/side/pin';
 for(const reason of ['pull','neutral','kernel','body','empty','disconnected']){
  const t=both(K.cadRefusal({code:'CAD_DRAFT',params:{reason,face,message:'draft failed'},path:'/commands/5'},doc),reason);
  assert.ok(!t.en.includes('draft failed'));assert.match(t.en,KEPT,reason);
 }
 assert.match(K.cadRefusal({code:'CAD_DRAFT',params:{reason:'pull',face},path:'/commands/5'},doc).en,/not parallel to the pull direction/);
 assert.match(K.cadRefusal({code:'CAD_DRAFT',params:{reason:'neutral',face},path:'/commands/5'},doc).en,/does not reach the neutral plane.*touches its end/);
 assert.doesNotMatch(K.cadRefusal({code:'CAD_DRAFT',params:{reason:'kernel'},path:'/commands/5'},doc).en,/\(at /);
});

test('faces that cannot name a direction, an axis or a workplane say why',()=>{
 const axis=both(K.cadRefusal({code:'CAD_PLANE_FACE',params:{},path:'/commands/9/axis/face'},doc),'axis copy');
 assert.match(axis.en,/^Face body3\/q11\/2\/extrude10\/sketch5\/side\/pin cannot give the axis of pattern17: it is a face of a pattern copy/);
 const plain={...doc,commands:doc.commands.map((c,i)=>i===9?{...c,axis:{face:'body3/extrude2/sketch1/end',flip:false}}:c)};
 assert.match(K.cadRefusal({code:'CAD_PLANE_FACE',params:{},path:'/commands/9/axis/face'},plain).en,/a planar face has none/);
 const dir={...doc,commands:doc.commands.map((c,i)=>i===4?{...c,direction:{face:'body15/w16/inner/extrude14/sketch13/side/l2',flip:false}}:c)};
 assert.match(K.cadRefusal({code:'CAD_PLANE_FACE',params:{},path:'/commands/4/direction/face'},dir).en,/cannot give the direction of q11: it is a shell's inner wall/);
 const wp={...doc,workplanes:[{id:'wp4',on_face:'body3/extrude10/sketch5/side/pin',offset:0}]};
 const t=both(K.cadRefusal({code:'CAD_PLANE_FACE',params:{},path:'/workplanes/0/on_face'},wp),'drafted workplane');
 assert.match(t.en,/cannot host a sketch \(workplane wp4\): it is a drafted face/);
 // a version 7 face keeps its version 7 words
 assert.match(K.cadRefusal({code:'CAD_PLANE_FACE',params:{},path:'/workplanes/0/on_face'},doc).en,/only planar extrusion caps and sides/);
});

test('paths of version 8 fields name the field and its command; ranges by op',()=>{
 assert.match(K.cadRefusal({code:'CAD_REF_UNRESOLVED',params:{},path:'/commands/5/faces/1'},doc).en,/\(face body3\/q11\/1\/extrude10\/sketch5\/side\/pin of draft12\)/);
 assert.match(K.cadRefusal({code:'CAD_ID_UNKNOWN',params:{},path:'/commands/5/neutral'},doc).en,/\(the neutral plane of draft12\)/);
 assert.match(K.cadRefusal({code:'CAD_ID_UNKNOWN',params:{},path:'/commands/10/plane'},doc).ko,/pattern18의 대칭 평면/);
 assert.match(K.cadRefusal({code:'CAD_SCHEMA',params:{},path:'/commands/8/open/0'},doc).en,/open face body15\/extrude14\/sketch13\/end of w16/);
 const r=(path,re)=>{const t=both(K.cadRefusal({code:'CAD_RANGE',params:{},path},doc),path);assert.match(t.en,re,path);};
 r('/commands/5/angle',/draft angle is outside its range \(feature draft12\): 0\.1–45 degrees/);
 r('/commands/9/angle',/angle is outside its range \(feature pattern17\): 1–360 degrees/);
 r('/commands/4/count',/from 2 to 64, the original included/);
 r('/commands/4/spacing',/spacing/);r('/commands/8/thickness',/wall thickness/);
});

test('the server sentence of a version 8 heat request has its Korean line',()=>{
 for(const v of [6,7,8])assert.equal(K.korean(`A version ${v} document carries its own materials and heat sources.`),`버전 ${v} 문서는 재료와 열원을 문서 안에 담습니다.`);
});
