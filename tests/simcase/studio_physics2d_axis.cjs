// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The flow page on an axisymmetric component whose domain starts at r = 0 (the shipped pipe): its left side is the
// symmetry axis, which the mesh tags axis and which is no boundary name of the component. Its row is written as the
// axis, and a velocity or traction on it is refused in named words before the document changes. The other sides, and
// the left side of a planar component or of an annulus, take their conditions as before.
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),{join}=require('node:path');
const folder=join(__dirname,'../../packages/simcase/src/simcase/studio/static');
let F;
test.before(async()=>{F=await import(join(folder,'workspace-physics2d-flow.mjs'));});
const examples=()=>JSON.parse(fs.readFileSync(join(folder,'physics2d-examples.json'),'utf8'));
const pipe=()=>examples().find(x=>x.name==='flow_pipe_axisymmetric').document;
const post=()=>examples().find(x=>x.name==='flow_channel_post').document;
const h={esc:s=>String(s),input:(n,l,v)=>`<input name="${n}" value="${v}">`,select:(n)=>`<select name="${n}"></select>`,form:(a,l,b)=>`<form ${a}>${b}</form>`,refusedAt:()=>''};

test('the axis row is written as the axis',()=>{
 const row=F.treeRows(pipe()).find(r=>r[0]==='boundaries.left');
 assert.deepEqual(row,['boundaries.left',`${F.W.axis}: left`,F.W.axis_text]);
 assert.match(F.settingsOf(pipe(),'boundaries.left',h),/data-flow-axis="left"/);
 assert.doesNotMatch(F.settingsOf(pipe(),'boundaries.right',h),/data-flow-axis/);
});

test('a velocity or a traction on the axis is refused, naming it, and the document is unchanged',()=>{
 for(const name of ['left','axis'])for(const [condition,value] of [['velocity',['0 m/s','1 mm/s']],['traction',['0 Pa','0 Pa']]]){
  const doc=pipe(),before=JSON.stringify(doc);
  assert.throws(()=>F.setBoundary(doc,name,{condition,value}),e=>e.message.startsWith(`${name} is the symmetry axis r = 0`)&&/not one of its boundary names/.test(e.message),`${name} ${condition}`);
  assert.equal(JSON.stringify(doc),before);
 }
});

test('the axis left stress-free is the document as it is; the other sides still take their conditions',()=>{
 assert.equal(JSON.stringify(F.setBoundary(pipe(),'left',{condition:'free',value:['','']})),JSON.stringify(pipe()));
 assert.deepEqual(F.setBoundary(pipe(),'right',{condition:'velocity',value:['0 mm/s','0.5 mm/s']}).physics.flow.prescribed_velocity.right,['0 mm/s','0.5 mm/s']);
 assert.deepEqual(F.setBoundary(pipe(),'top',{condition:'traction',value:['0 Pa','10 Pa']}).physics.flow.traction.top,['0 Pa','10 Pa']);
});

test('the left side of a planar component, and of an annulus, is a boundary',()=>{
 assert.deepEqual(F.setBoundary(post(),'left',{condition:'velocity',value:['1 mm/s','0 m/s']}).physics[Object.keys(post().physics)[0]].prescribed_velocity.left,['1 mm/s','0 m/s']);
 const ring=pipe();Object.values(ring.geometry.components)[0].domain.xmin=0.5;
 assert.equal(F.isAxis(ring,'left'),false);
 assert.deepEqual(F.setBoundary(ring,'left',{condition:'velocity',value:['0 mm/s','0 mm/s']}).physics.flow.prescribed_velocity.left,['0 mm/s','0 mm/s']);
 assert.equal(F.treeRows(ring).find(r=>r[0]==='boundaries.left')[1],`${F.W.boundaries}: left`);
});

test('the English and Korean words have the same keys, the new ones in Hangul',()=>{
 assert.deepEqual(Object.keys(F.STRINGS.en).sort(),Object.keys(F.STRINGS.ko).sort());
 for(const k of ['axis','axis_text','on_axis'])assert.match(F.STRINGS.ko[k],/[\uac00-\ud7a3]/,k);
 assert.equal(F.STRINGS.ko.on_axis.includes('{name}'),true);
});
