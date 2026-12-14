// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5c Studio words (cad_document_v9.md sections 3 to 7): every new refusal in English and
// Korean, built from code, params and path only; a kernel message never enters the sentence. Sweep and
// loft walls and a sweep's end cap cannot hold a plane or a direction, told apart by the op of the
// command a reference names.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let K,V,P;
test.before(async()=>{K=await import(base+'workspace-cad-ko.mjs');V=await import(base+'workspace-cad-v8.mjs');P=await import(base+'workspace-cad-plane.mjs');});

const sk=(id,plane='XY')=>({op:'sketch',id,plane,points:[],lines:[],arcs:[],circles:[],constraints:[]});
const doc={format:'openphysics-cad',version:9,name:'Tube and fin',unit:'mm',next_id:12,files:[],workplanes:[],
 commands:[sk('sketch1','ZX'),sk('sketch2','YZ'),
  {op:'sweep',id:'sweep3',sketch:'sketch2',body:'body4',operation:'new',path:{sketch:'sketch1'}},
  sk('sketch5'),sk('sketch7'),
  {op:'loft',id:'loft8',body:'body9',operation:'new',sections:[{sketch:'sketch5'},{sketch:'sketch7'}]},
  sk('sketch9','YZ'),
  {op:'sweep',id:'q10',sketch:'sketch9',body:'body11',operation:'new',path:{axis:{plane:'XY',axis:'normal',flip:false},pitch:4,turns:3,hand:'left'}}],
 materials:[],bodies:[],interfaces:[],conditions:[]};
const both=(t,what)=>{assert.ok(t&&t.en&&t.ko,what);assert.notEqual(t.en,t.ko,what);assert.match(t.ko,/[가-힣]/,what);return t;};
const KEPT=/The last valid model is kept\.$/;
const R=(code,params,path,d=doc)=>K.cadRefusal({code,params,path},d);

test('every CAD_SWEEP path cause names the path sketch and what is wrong with it',()=>{
 const words={empty:/no line or arc/,circle:/holds a circle \(c4\)/,branch:/three or more curves meet at point b/,closed:/it is closed/,several:/more than one chain/};
 for(const [cause,re] of Object.entries(words)){
  const t=both(R('CAD_SWEEP',{reason:'path',cause,curve:'c4',point:'b'},'/commands/2/path'),cause);
  assert.match(t.en,/^Sweep sweep3 cannot use sketch sketch1 as a path: /,cause);assert.match(t.en,re,cause);assert.match(t.en,KEPT);
 }
 assert.match(R('CAD_SWEEP',{reason:'path',cause:'branch',point:'b'},'/commands/2/path').ko,/점 b에서 곡선 셋 이상/);
});

test('corner, start and helix refusals carry their numbers; the kernel message stays out',()=>{
 const corner=both(R('CAD_SWEEP',{reason:'corner',point:'b',angle:12.5},'/commands/2/path'),'corner');
 assert.match(corner.en,/at point b two path curves meet at 12\.5 degrees\. Make them tangent/);
 for(const cause of ['off_plane','both_ends','not_perpendicular']){
  const t=both(R('CAD_SWEEP',{reason:'start',cause,angle:3.25},'/commands/2/sketch'),cause);assert.match(t.en,/^Sweep sweep3 cannot start: /);
 }
 assert.match(R('CAD_SWEEP',{reason:'start',cause:'not_perpendicular',angle:3.25},'/commands/2/sketch').en,/off by 3\.25 degrees\); Studio does not move it/);
 assert.match(R('CAD_SWEEP',{reason:'start',cause:'both_ends'},'/commands/2/sketch').en,/both ends of the path lie in the profile's plane, and the plane is perpendicular to the path at both, so its start is not known/,'cad_document_v9.md section 3 (amended)');
 for(const cause of ['plane','axis','hole','overlap'])
  assert.match(both(R('CAD_SWEEP',{reason:'helix',cause,pitch:2,extent:3},'/commands/7/path'),cause).en,/^Sweep q10 cannot follow its helix: /);
 assert.match(R('CAD_SWEEP',{reason:'helix',cause:'overlap',pitch:2,extent:3},'/commands/7/path').en,/the pitch 2 mm is below the profile's extent along the axis \(3 mm\)\. Use a larger pitch/);
 assert.match(R('CAD_SWEEP',{reason:'helix',cause:'overlap',pitch:0.2,extent:0.3},'/commands/7/path',{...doc,unit:'cm'}).en,/pitch 0\.2 cm .* \(0\.3 cm\)/,'lengths in the document unit');
 const fold=both(R('CAD_SWEEP',{reason:'self_intersection',curve:'bend',radius:2,extent:3},'/commands/2'),'fold');
 assert.match(fold.en,/the bend bend has a radius of 2 mm, and the profile reaches 3 mm toward its centre/);
 assert.match(R('CAD_SWEEP',{reason:'self_intersection',message:'BOP'},'/commands/2').en,/would meet itself/);
 for(const reason of ['kernel','empty','disconnected']){
  const t=both(R('CAD_SWEEP',{reason,message:'sweep_with failed'},'/commands/2'),reason);
  assert.ok(!t.en.includes('sweep_with failed'));assert.match(t.en,KEPT);
 }
});

test('every CAD_LOFT reason has words; a section refusal names its sketch',()=>{
 for(const cause of ['none','several','hole']){
  const t=both(R('CAD_LOFT',{reason:'section',sketch:'sketch7',cause},'/commands/5/sections/1'),cause);
  assert.match(t.en,/^Sketch sketch7 cannot be a section of loft8: /,cause);
 }
 assert.match(R('CAD_LOFT',{reason:'order'},'/commands/5').en,/^Loft loft8 is refused: its sections do not follow one another/);
 for(const reason of ['kernel','empty','disconnected']){
  const t=both(R('CAD_LOFT',{reason,message:'T-156'},'/commands/5'),reason);assert.ok(!t.en.includes('T-156'));assert.match(t.en,KEPT);
 }
 // the path subjects of version 9
 assert.match(R('CAD_ID_UNKNOWN',{},'/commands/5/sections/1/sketch').en,/\(section 2 \(sketch7\) of loft8\)/);
 assert.match(R('CAD_SCHEMA',{},'/commands/7/path').en,/\(the helix of q10\)/);
 assert.match(R('CAD_SCHEMA',{},'/commands/2/path').ko,/sweep3의 경로 sketch1/);
});

test('mesh limits give the estimate and the limit when the reply has them',()=>{
 // estimate and limit count the curved faces times their pattern applications (version 9 section 7),
 // not seconds; the mesh size does not change that count, so no size advice
 const time=both(R('CAD_MESH_LIMIT',{reason:'time',estimate:576,limit:400}),'time');
 assert.equal(time.en,'Meshing this model would take too long: it has about 576 curved faces to sample after its patterns, more than the 400 a mesh may take. Use fewer pattern copies or holes.');
 assert.equal(time.ko,'이 모델의 메시를 만드는 데 너무 오래 걸립니다. 패턴을 적용한 뒤 나눌 곡면이 약 576개로, 메시가 받을 수 있는 400개를 넘습니다. 패턴 복사본이나 구멍 수를 줄이세요.');
 const elements=both(R('CAD_MESH_LIMIT',{reason:'elements',estimate:2450000,limit:2000000}),'elements');
 assert.match(elements.en,/\(about 2,450,000 tetrahedra, limit 2,000,000\)/);assert.match(elements.ko,/사면체 약 2,450,000개, 한도 2,000,000개/);
 assert.equal(R('CAD_MESH_LIMIT',{}).en,'The mesh would exceed the element limit. Use a larger size, or larger body and face mesh sizes.','an older reply without numbers');
 const angle=both(R('CAD_MESH_QUALITY',{reason:'angle',face:'body4/sweep3/sketch2/side/outer',min_angle_deg:9.891}),'angle');
 assert.match(angle.en,/face body4\/sweep3\/sketch2\/side\/outer has a triangle with an angle of 9\.891 degrees, below 15/);
});

test('helix pitch and turns ranges are worded by op',()=>{
 assert.match(both(R('CAD_RANGE',{},'/commands/7/path/pitch'),'pitch').en,/helix pitch is outside its range \(the helix of q10\): 0\.001–1,000 mm/);
 assert.match(both(R('CAD_RANGE',{},'/commands/7/path/turns'),'turns').en,/number of helix turns is outside its range \(the helix of q10\): 0\.1–20/);
});

test('sweep and loft walls and a sweep\'s end cap hold no plane or direction; their start caps may',()=>{
 const role=ref=>V.faceRole(doc,ref);
 assert.equal(role('body4/sweep3/sketch2/side/outer'),'wall');
 assert.equal(role('body9/loft8/sketch5/side/l1'),'wall');
 assert.equal(role('body4/sweep3/sketch2/end'),'swept_end');
 assert.equal(role('body4/sweep3/sketch2/start'),null);
 assert.equal(role('body9/loft8/sketch5/end'),null,'a loft cap lies in its section plane');
 for(const [face,re] of [['body4/sweep3/sketch2/side/outer',/wall of a sweep or a loft/],['body4/sweep3/sketch2/end',/sweep's end cap/]]){
  const r=P.faceHostRefusal(doc,{reference:face,surface:'plane'});
  assert.deepEqual(r,{code:'CAD_PLANE_FACE',params:{face}});
  assert.match(both(K.cadRefusal(r,doc),face).en,re);
 }
 // a feature named like a sweep but made by an extrusion is read by its op
 const ext={commands:[{op:'extrude',id:'sweep1'}]};
 assert.equal(V.faceRole(ext,'body2/sweep1/sketch3/side/l1'),null);
});
