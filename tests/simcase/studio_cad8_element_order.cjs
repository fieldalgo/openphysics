// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Second-order elements in Studio (cad_document_v16.md section 15, draft): what the study editor says of a study at
// element_order 2 (its unknowns on the current mesh, the measured cost of the direct solver, its curved faces with
// conditions), what the results say (element means; a run at second order), and the words of CAD_ELEMENT_ORDER for
// the run cases of the shared fixture (cad_v16_element_order.json).
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const fixture=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v16_element_order.json'),'utf8'));
let O,K;
test.before(async()=>{O=await import(root+'workspace-cad-element-order.mjs');K=await import(root+'workspace-cad-ko.mjs');});

test('the unknowns at each order: three per node, the edges from Euler\'s relation',()=>{
 // the shared fixture's plate meshed at 3 mm: 122 nodes, 315 tetrahedra, 216 boundary triangles; the server's run
 // at order 2 added 544 edge nodes, which Euler's relation gives exactly for one body
 assert.deepEqual(O.orderUnknowns({nodes:122,tetrahedra:315,triangles:216},'structural'),{first:366,second:3*(122+544),heat:null,about:true});
 assert.equal(O.orderUnknowns(null,'structural'),null);
 assert.deepEqual(O.orderUnknowns({nodes:1000,tetrahedra:5000},'structural'),{first:3000,second:21000,heat:null,about:true});
 assert.deepEqual(O.orderUnknowns({nodes:1000,tetrahedra:5000},'thermo_structural').heat,{first:1000,second:7000});
});

test('a study at second order says what it costs on the current mesh, or that the mesh gives the count; nothing at first order',()=>{
 const doc={conditions:[]},study={id:'study1',kind:'structural',element_order:2};
 assert.deepEqual(O.orderNotes(doc,{...study,element_order:undefined},null,{nodes:10,tetrahedra:20}).map(n=>n.key),['bending']);
 const [cost]=O.orderNotes(doc,study,null,{nodes:3831,tetrahedra:16891});
 assert.equal(cost.key,'cost');
 assert.match(cost.en,/^At second order each tetrahedron gains a node at the middle of each edge: on the current mesh about 73,659 unknowns instead of 11,493\. The direct solver's time and memory grow much faster than the count: a solve of about 70,000 second-order unknowns took 283 s and 4\.8 GB\. Above 76,000 unknowns only the iterative solver runs, and it can fail to converge\.$/);
 assert.match(cost.ko,/^2차에서는 사면체의 모든 모서리 가운데에 절점이 더해집니다\. 지금 메시에서 미지수는 11,493개 대신 약 73,659개입니다\./);
 assert.equal(O.orderNotes(doc,study,null,{nodes:5000,tetrahedra:20000})[0].key,'cost-over');
 assert.equal(O.orderNotes(doc,study,null,null)[0].key,'cost-mesh');
 assert.match(O.orderNotes(doc,{...study,kind:'thermo_structural'},null,{nodes:1000,tetrahedra:5000})[0].en,/, and the heat solve about 7,000 instead of 1,000\./);
});

test('curved faces that carry conditions are named at second order; flat ones are not',()=>{
 const reply={bodies:[{id:'body3',face_table:[{reference:'body3/e2/s1/end',surface:'plane'},{reference:'body3/h4/s3/wall/p1',surface:'cylinder'},{reference:'body3/f6/round',surface:'torus'}]}]};
 const doc={conditions:[{id:'bc1',kind:'fixed',faces:['body3/e2/s1/end']},{id:'bc2',kind:'pressure',pascal:1e6,faces:['body3/h4/s3/wall/p1','body3/f6/round']}]};
 assert.deepEqual(O.curvedConditionFaces(doc,reply),['body3/h4/s3/wall/p1','body3/f6/round']);
 const notes=O.orderNotes(doc,{kind:'structural',element_order:2},reply,null);
 assert.equal(notes[1].key,'curved');
 assert.equal(notes[1].en,'Curved faces carry conditions (body3/h4/s3/wall/p1, body3/f6/round). At second order the elements\' faces stay flat, as at first order, so near these faces the stress converges no faster than the mesh follows the surface: refine the mesh there rather than rely on the order.');
 assert.equal(O.orderNotes({conditions:[doc.conditions[0]]},{kind:'structural',element_order:2},reply,null).length,1);
});

test('the results: element means at either order, and a run at second order',()=>{
 assert.match(O.ELEMENT_MEANS.en,/^Stresses are each tetrahedron's mean, and the largest listed is the largest mean: not a peak at a point or a node\./);
 assert.match(O.ELEMENT_MEANS.ko,/^응력은 사면체마다의 평균이며/);
 // how far a listed stress may be from a peak: said of a first-order run and of the nodal value, with what was measured
 const first=O.stressReadingText({mesh:{nodes:100}},false),straight=O.stressReadingText({mesh:{element_order:2}},false),curved=O.stressReadingText({mesh:{element_order:2}},true);
 assert.deepEqual(first,{en:`${O.ELEMENT_MEANS.en} To read a peak stress, use second order with curved edges. Measured on one test part, a stepped bar with fillets of 1 to 10 mm: in its fillets first-order elements gave 9 to 32 % less than a fine reference solve at the default curve tolerance.`,
  ko:`${O.ELEMENT_MEANS.ko} 최대 응력은 휘어진 2차 요소로 보세요. 시험 부품 하나(필렛 1~10 mm의 계단형 막대)에서 잰 값으로, 그 필렛에서 1차 요소의 값은 기본 곡선 허용오차에서 정밀한 기준 해보다 9~32 % 낮았습니다.`});
 assert.deepEqual(straight,O.ELEMENT_MEANS);
 assert.deepEqual(curved,{en:`${O.NODAL_MEANS.en} For a peak stress in a fillet, set Curve tolerance (mm, optional) to at most 0.012 times the fillet's radius: 0.012 mm for a radius of 1 mm. That cuts its quarter turn into 6 pieces or more. On a part with many small fillets this tolerance for the whole model can be refused (too many elements, or a face that cannot be cut so finely): then use it on a model cut down to the region of interest, or accept fewer pieces. Measured on one test part, a stepped bar with fillets of 1 to 10 mm: in its fillets the nodal value was within 2 % of a fine reference solve with 6 pieces or more, and 2 to 31 % low with 2.`,
  ko:`${O.NODAL_MEANS.ko} 필렛의 최대 응력은 곡선 허용오차 (mm, 선택)를 필렛 반지름의 0.012배 이하로 넣어 읽으세요. 반지름 1 mm이면 0.012 mm입니다. 그러면 90도가 6조각 이상으로 나뉩니다. 작은 필렛이 많은 부품에서는 모델 전체에 이 허용오차를 주면 거부될 수 있습니다(요소가 너무 많거나, 그렇게 잘게 나눌 수 없는 면이 있음). 그때는 관심 영역만 남긴 모델에 쓰거나, 더 적은 조각을 받아들이세요. 시험 부품 하나(필렛 1~10 mm의 계단형 막대)에서 잰 값으로, 그 필렛에서 절점 값은 6조각 이상이면 정밀한 기준 해와 2 % 안이었고, 2조각이면 2~31 % 낮았습니다.`});
 // the advice reads first and the measured figure last; the curved advice is the imported-part guide's sentence
 const guide=require('node:fs').readFileSync(require('node:path').join(__dirname,'../../docs/packages/simcase/cad_imported_part_guide.md'),'utf8').replace(/\s+/g,' ');
 assert.ok(guide.includes("to at most 0.012 times the fillet's radius: 0.012 mm for a radius of 1 mm. That cuts its quarter turn into 6 pieces or more."));
 const guideKo=require('node:fs').readFileSync(require('node:path').join(__dirname,'../../docs/locales/ko/pages/packages/simcase/cad_imported_part_guide.md'),'utf8').replace(/\s+/g,' ');
 assert.ok(guideKo.includes('필렛 반지름의 0.012배 이하로 넣으십시오. 반지름 1 mm이면 0.012 mm입니다. 그러면 90도가 6조각 이상으로 나뉩니다.'));
 assert.equal(O.recordOrderText({mesh:{nodes:100,tetrahedra:400}}),null);
 assert.deepEqual(O.recordOrderText({mesh:{nodes:3831,tetrahedra:16891,element_order:2,quadratic_nodes:20722}}),
  {en:'Solved at second order: ten-node tetrahedra, 20,722 edge nodes added to the mesh\'s 3,831.',ko:'2차로 풀었습니다: 10절점 사면체, 메시의 절점 3,831개에 모서리 절점 20,722개를 더함.'});
});

test('every refused run case of the shared fixture is worded in English and Korean, by its reason',()=>{
 const refused=fixture.run.filter(c=>c.expect);
 assert.equal(refused.length,4);
 for(const c of refused){
  const doc={...fixture.base,...(c.materials?{materials:c.materials}:{}),studies:c.studies};
  const t=K.cadRefusal({code:c.expect.code,params:c.expect.params,path:c.expect.path},doc);
  const st=doc.studies[Number(c.expect.path.split('/')[2])];
  assert.ok(t.en.startsWith(`Study ${st.id} (${st.name}) cannot be solved at second order`),t.en);
  assert.ok(t.ko.startsWith(`스터디 ${st.id}(${st.name}): `),t.ko);
  assert.ok(!/last valid model/.test(t.en),t.en);
  const r=c.expect.params.reason;
  if(r==='heat_study')assert.match(t.en,/comes from study study17 \(Warming\), which is solved at first order.*Temperature from: Steady heat of the thermal conditions/);
  if(r==='tables')assert.match(t.en,/body body3 has a material whose (Young's modulus|thermal expansion coefficient) is a table against temperature/);
  if(r==='meshes')assert.match(t.en,/its heat and its structure are on different meshes/);
 }
 assert.match(K.cadRefusal({code:'CAD_ELEMENT_ORDER',params:{reason:'heat_study',element_order:2},path:'/studies/0/element_order'},{studies:[{id:'study1',name:'S',kind:'thermo_structural'}]}).en,/thermoelastic heat needs a transient heat study.*clear Thermoelastic heat/);
});
