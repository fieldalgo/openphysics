'use strict';
// Stage 14 (cad_document_v16.md section 9): a change refused CAD_REF_UNRESOLVED with the conditions whose faces it
// removes is worded from params.conditions, and Studio can take those faces out of their conditions in one edit.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,K,U;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');K=await import(root+'workspace-cad-ko.mjs');U=await import(root+'workspace-cad-unresolved.mjs');
});
const A='body3/extrude2/sketch1/',B='body6/extrude5/sketch4/';
function rectangle(id,[x,y],[w,h]){
 const p=['a','b','c','d'].map(k=>id+k),l=['b','r','t','l'].map(k=>id+'_'+k);
 return {op:'sketch',id,plane:'XY',points:[[x,y],[x+w,y],[x+w,y+h],[x,y+h]].map((xy,i)=>({id:p[i],xy})),
  lines:l.map((lid,i)=>({id:lid,start:p[i],end:p[(i+1)%4]})),arcs:[],circles:[],
  constraints:[{id:id+'_f',kind:'fixed',point:p[0]},{id:id+'_h1',kind:'horizontal',line:l[0]},{id:id+'_v1',kind:'vertical',line:l[1]},
   {id:id+'_h2',kind:'horizontal',line:l[2]},{id:id+'_v2',kind:'vertical',line:l[3]},
   {id:id+'_w',kind:'length',line:l[0],value:w},{id:id+'_hh',kind:'length',line:l[1],value:h}]};
}
const blocks=()=>({format:'openphysics-cad',version:16,name:'Two blocks',unit:'mm',next_id:20,files:[],workplanes:[],
 commands:[rectangle('sketch1',[0,0],[20,10]),{op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:5,flip:false},
  rectangle('sketch4',[20,0],[20,10]),{op:'extrude',id:'extrude5',sketch:'sketch4',body:'body6',operation:'new',depth:5,flip:false}],
 materials:[],bodies:[],interfaces:[],
 conditions:[{id:'bc7',kind:'convection',coefficient:10,ambient_kelvin:293,faces:[A+'start',A+'end',B+'start'],unresolved:[]},
  {id:'bc8',kind:'fixed_temperature',kelvin:300,faces:[B+'end'],unresolved:[]},
  {id:'bc9',kind:'force',fx:0,fy:-100,fz:0,faces:[A+'side/sketch1_b',A+'side/sketch1_t'],unresolved:[]}],studies:[]});
const refusal=conditions=>({code:'CAD_REF_UNRESOLVED',path:null,params:{conditions}});

test('the refusal names each condition and how many of its faces the change removes, in English and Korean',()=>{
 const doc=S.validateCadDocument(blocks());
 const t=K.cadRefusal(refusal([{id:'bc7',faces:[A+'start',A+'end']},{id:'bc8',faces:[B+'end']}]),doc);
 assert.equal(t.en,'This change removes 3 faces that conditions use: 2 of convection (bc7), 1 of fixed temperature (bc8). Change it so that these faces stay, or take them out of the conditions first.');
 assert.equal(t.ko,'이 변경은 조건이 쓰는 면 3개를 없앱니다: 대류(bc7) 2개, 고정 온도(bc8) 1개. 이 면들이 남도록 변경을 바꾸거나, 먼저 조건에서 빼세요.');
 const one=K.cadRefusal(refusal([{id:'bc7',faces:[B+'start']}]),doc);
 assert.match(one.en,/^This change removes 1 face that a condition uses: 1 of convection \(bc7\)\./);
 // without the conditions, or with a malformed entry, the words are those of before
 for(const params of [{},{conditions:[]},{conditions:[{id:'bc7',faces:[]}]},{conditions:[{id:7,faces:['x']}]}])
  assert.match(K.cadRefusal({code:'CAD_REF_UNRESOLVED',path:null,params},doc).en,/has no unique name/);
 // a refusal with a path is a command's reference, not a condition's
 assert.equal(U.unresolvedOf({...refusal([{id:'bc7',faces:[A+'start']}]),path:'/commands/1/edges/0/faces/0'},doc),null);
});

test('taking the faces out keeps every other face and condition, and refuses a condition left with none',()=>{
 const doc=S.validateCadDocument(blocks()),before=JSON.stringify(doc);
 const list=U.unresolvedOf(refusal([{id:'bc7',faces:[A+'start',B+'start']}]),doc);
 assert.deepEqual(list,[{id:'bc7',kind:'convection',faces:[A+'start',B+'start'],total:3}]);
 const out=U.takeOutUnresolved(doc,list);
 assert.equal(JSON.stringify(doc),before,'the input is unchanged');
 assert.deepEqual(out.doc.conditions.map(c=>[c.id,c.faces]),[['bc7',[A+'end']],['bc8',[B+'end']],['bc9',[A+'side/sketch1_b',A+'side/sketch1_t']]]);
 assert.equal(out.doc.next_id,doc.next_id);
 const empty=U.unresolvedOf(refusal([{id:'bc7',faces:[A+'start']},{id:'bc8',faces:[B+'end']}]),doc);
 assert.deepEqual(U.takeOutUnresolved(doc,empty),{empty:['bc8']});
 const notes=U.unresolvedNotes(empty,doc);
 assert.deepEqual(notes.empty,['bc8']);
 assert.equal(notes.notes[0].en,'They cannot be taken out: bc8 would have no face left. Delete it or give it other faces first, or change the edit so that the faces stay.');
 assert.equal(notes.notes[0].ko,'면을 뺄 수 없습니다: bc8에 남는 면이 없게 됩니다. 먼저 지우거나 다른 면을 주거나, 면이 남도록 편집을 바꾸세요.');
});

test('a force says that its whole total falls on its remaining faces; the label names how many faces left',()=>{
 const doc=S.validateCadDocument(blocks());
 const list=U.unresolvedOf(refusal([{id:'bc9',faces:[A+'side/sketch1_b']}]),doc);
 const {notes,empty}=U.unresolvedNotes(list,doc);
 assert.deepEqual(empty,[]);
 assert.deepEqual(notes.map(n=>[n.key,n.en,n.ko]),[['total','bc9 is a force, a total over its faces: taken out, its whole total falls on its remaining 1 face.',
  'bc9은(는) 면 전체에 걸리는 합력이므로, 면을 빼면 그 합력 전부가 남은 면 1개에 걸립니다.']]);
 assert.deepEqual(U.takeOutUnresolved(doc,list).doc.conditions[2],{id:'bc9',kind:'force',fx:0,fy:-100,fz:0,faces:[A+'side/sketch1_t'],unresolved:[]});
 const label=U.takeOutLabel({en:'Edit defeature4 fillet_max_mm',ko:'defeature4 필렛 변경'},13);
 assert.deepEqual({...label},{en:'Edit defeature4 fillet_max_mm, taking 13 faces out of conditions',ko:'defeature4 필렛 변경, 조건에서 면 13개 빼기'});
 assert.deepEqual(U.unresolvedFaces([{faces:['a','b']},{faces:['b','c']}]),['a','b','c']);
});
