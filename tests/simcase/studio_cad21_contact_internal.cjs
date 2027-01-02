'use strict';
// The refusal CAD_STRUCTURE reason internal, params {reason, pair}: the contact solve's own check of the worker's
// surface failed (such as a face whose outward direction points into its body). Studio says it is a fault in
// OpenPhysics with the pair named, in English and Korean; without a pair it keeps the general words.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';

test('an internal contact check names the pair and says it is a fault in OpenPhysics, in English and Korean',async()=>{
 const W=await import(root+'workspace-cad-ko.mjs');
 const R=(params,doc=null)=>W.cadRefusal({code:'CAD_STRUCTURE',params,path:''},doc);
 const r=R({reason:'internal',pair:'~body3|body8'});
 assert.equal(r.en,'An internal check of the contact solve failed for the pair in contact body3 · body8: this is a fault in OpenPhysics, not in the model, and nothing was solved. Please report it with the model file.');
 assert.equal(r.ko,'접촉 쌍 body3 · body8에서 접촉 풀이의 내부 검사가 실패했습니다. 모델이 아니라 OpenPhysics의 결함이며, 아무것도 풀지 않았습니다. 모델 파일과 함께 알려 주세요.');
 const asm={kind:'assembly',instances:[{id:'inst4',name:'Base'},{id:'inst5',name:'Lid'}]};
 assert.match(R({reason:'internal',pair:'~inst4:body3|inst5:body3'},asm).en,/for the pair in contact Base \(inst4:body3\) · Lid \(inst5:body3\):/);
 const general=R({reason:'no_such_reason'});
 for(const params of [{reason:'internal'},{reason:'internal',pair:7},{reason:'internal',pair:'body3'}])
  assert.deepEqual(R(params),general,JSON.stringify(params));
});
