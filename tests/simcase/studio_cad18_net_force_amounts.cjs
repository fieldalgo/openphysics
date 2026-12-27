// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v16.md section 16: a pressure on round faces counted by its net force (`amounts.net_force`): the line
// follows the pressure's own line, gives the force meant and the meshed one, how far it turned, and the two forces'
// difference as a share of the force meant (`off_of` "asked") or of the pressure times the area ("gross"); the remedy
// leaves out curved elements for a run already solved with them; a force not known, or within 1 %, says nothing.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let A;
test.before(async()=>{A=await import(root+'workspace-cad-amounts.mjs');});
const doc={conditions:[{id:'bc5',kind:'heat_flux'},{id:'bc7',kind:'pressure'},{id:'bc8',kind:'pressure'},{id:'bc9',kind:'pressure'}]};
const net=(f={})=>({quantity:'force_n',asked:400,applied:412,off:15.2,gross:2000,differs:true,
 asked_vector:[0,0,-400],applied_vector:[0,412*Math.sin(1.2*Math.PI/180),-412*Math.cos(1.2*Math.PI/180)],off_of:'asked',faces:['body3/revolve2/sketch1/side/c1'],...f});
const amounts={conditions:{bc5:{quantity:'heat_w',asked:10,applied:9.749,differs:true},bc7:{quantity:'force_n',asked:100,applied:97.4,differs:true}},
 net_force:{bc8:net(),bc7:net()}};

test('a net force line follows its pressure\'s line; a pressure on round faces only comes after the conditions',()=>{
 const lines=A.amountLines(amounts,doc);
 assert.deepEqual(lines.map(l=>[l.kind,l.id]),[['condition','bc5'],['condition','bc7'],['net_force','bc7'],['net_force','bc8']]);
 assert.equal(lines[2].en,'bc7 (pressure): on its round faces the mesh pushes with a net 412 N where 400 N was meant, turned by 1.2°; the two forces differ by 15.2 N (3.8 % of the force meant). A smaller curve tolerance for the mesh, or curved elements, make it smaller.');
 assert.equal(lines[2].ko,'bc7(압력): 둥근 면에서 메시가 미는 합력은 412 N, 뜻한 합력은 400 N이고 방향이 1.2° 틀어졌습니다. 두 힘의 차이는 15.2 N(뜻한 힘의 3.8 %)입니다. 메시의 곡선 허용 오차를 줄이거나 곡선 요소를 쓰면 줄어듭니다.');
 assert.deepEqual(lines[3].faces,['body3/revolve2/sketch1/side/c1']);
 assert.equal(lines[3].off_of,'asked');
});

test('a pressure whose condition entry does not differ still has its net force line, in the conditions\' order',()=>{
 const lines=A.amountLines({conditions:{bc7:{quantity:'force_n',asked:100,applied:100.2,differs:false},bc5:amounts.conditions.bc5},net_force:{bc7:net()}},doc);
 assert.deepEqual(lines.map(l=>[l.kind,l.id]),[['net_force','bc7'],['condition','bc5']]);
});

test('the share of the pressure times the area where the force meant is small; a small share keeps one digit',()=>{
 const [l]=A.amountLines({net_force:{bc9:net({asked:20,applied:20.9,off:1.1,off_of:'gross',asked_vector:[0,0,-20],applied_vector:[0,0,-20.9]})}},doc);
 assert.equal(l.en,'bc9 (pressure): on its round faces the mesh pushes with a net 20.9 N where 20.0 N was meant; the two forces differ by 1.10 N (0.06 % of the pressure times the area). A smaller curve tolerance for the mesh, or curved elements, make it smaller.');
 assert.equal(l.ko,'bc9(압력): 둥근 면에서 메시가 미는 합력은 20.9 N, 뜻한 합력은 20.0 N입니다. 두 힘의 차이는 1.10 N(압력×넓이의 0.06 %)입니다. 메시의 곡선 허용 오차를 줄이거나 곡선 요소를 쓰면 줄어듭니다.');
});

test('a turn alone: the same size, a different direction, and the line says how far it turned',()=>{
 const [l]=A.amountLines({net_force:{bc8:net({applied:400,off:400*2*Math.sin(Math.PI/180),applied_vector:[0,400*Math.sin(2*Math.PI/180),-400*Math.cos(2*Math.PI/180)]})}},doc);
 assert.match(l.en,/a net 400 N where 400 N was meant, turned by 2\.0°; the two forces differ by 13\.96 N \(3\.5 % of the force meant\)/);
 assert.doesNotMatch(l.en,/more|less/);
});

test('no angle where the force meant is zero, or the vectors are missing',()=>{
 const zero=A.amountLines({net_force:{bc8:net({asked:0,off:3,off_of:'gross',asked_vector:[0,0,0],applied_vector:[0,0,-3],applied:3})}},doc)[0];
 assert.equal(zero.angle,null);assert.doesNotMatch(zero.en,/turned/);assert.doesNotMatch(zero.ko,/틀어/);
 const none=A.amountLines({net_force:{bc8:net({asked_vector:undefined})}},doc)[0];
 assert.equal(none.angle,null);assert.doesNotMatch(none.en,/turned/);
});

test('a run already solved with curved elements is offered only the smaller curve tolerance',()=>{
 const l=A.amountLines({net_force:{bc8:net()}},doc,{curved:true})[0];
 assert.match(l.en,/\. A smaller curve tolerance for the mesh makes it smaller\.$/);
 assert.match(l.ko,/\. 메시의 곡선 허용 오차를 줄이면 줄어듭니다\.$/);
});

test('nothing said: within 1 %, a force not known (reason), or an entry missing its numbers',()=>{
 for(const e of [net({differs:false}),{quantity:'force_n',asked:null,applied:412,off:null,gross:2000,differs:null,reason:'no_exact',faces:[]},
  {quantity:'force_n',asked:null,applied:412,off:null,gross:2000,differs:null,reason:'partly_covered'},net({off_of:undefined}),net({off:null})])
  assert.deepEqual(A.amountLines({net_force:{bc8:e}},doc),[]);
});

test('the list marks a net force line apart and reads curved elements from the record\'s field',()=>{
 const node=tag=>({tag,dataset:{},hidden:false,textContent:'',kids:[],replaceChildren(...k){this.kids=k;},append(...k){this.kids.push(...k);}});
 global.document={createElement:node};
 try{
  const record={document:doc,field:{edge_nodes_m:'AAAA'}};
  A.keepAmounts(record,{net_force:{bc8:net()}});
  const host=node('div');const list=A.mountAmounts(host,record,{word:(en)=>en});
  assert.equal(list.hidden,false);assert.equal(list.kids.length,1);
  assert.deepEqual(list.kids[0].dataset,{netForce:'bc8'});
  assert.match(list.kids[0].textContent,/makes it smaller\.$/);
 }finally{delete global.document;}
});
