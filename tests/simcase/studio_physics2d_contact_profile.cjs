// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, contact surfaces (pre-registered 2026-12-23, S11 and S12; addition 2 of the
// approval): record.contact gives each pair's slave nodes in surface order, chain after chain, and per step their
// pressure, gap, tangential traction (with friction), state and pairing. The profile is one curve per chain against
// the arc length from the chain's first node, never joined across a gap; each node's mark is a shape (open a hollow
// circle, frictionless contact a filled circle, stick a square, slip a triangle, unpaired a cross, counted apart);
// the profile's largest pressure is the pair's own number; each step shows its own values.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,V;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');V=await import(root+'workspace-physics2d-view.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
// six nodes on y = 0 (x = 0, 1, 2 and 5, 6, 7: two chains with a gap between 2 and 5) and two above; node ids are not
// in surface order (the first chain is 4, 0, 2), as the kind gives the slave nodes sorted by id
const X=[1,0, 5,0, 2,0, 6,0, 0,0, 7,0, 0,1, 7,1];
const ORDER=[4,0,2, 1,3,5];
function values(pressure,state,paired,tangential){
 return {pressure:b64(Float64Array,pressure),gap:b64(Float64Array,pressure.map(p=>p>0?0:1e-6)),state:b64(Uint8Array,state),
  paired:b64(Uint8Array,paired),...(tangential?{tangential:b64(Float64Array,tangential)}:{})};
}
function record(friction=true){
 const step0=values([0,1e6,2e6,0,0,0],[0,1,1,0,0,0],[1,1,1,1,1,0],friction?[0,1e5,-2e5,0,0,0]:null);
 const step1=values([3e6,4e6,1e6,5e5,0,0],friction?[2,1,1,2,0,0]:[1,1,1,1,0,0],[1,1,1,1,1,0],friction?[3e5,1e5,0,-1e5,0,0]:null);
 return {result:P.RECORD,run:'p2d-test',adapter:'contact-test',kind:'test.contact2d',document:{physics:{s:{type:'test.contact2d'}}},
  mesh:{nodes:b64(Float64Array,X),node_count:8,triangles:b64(Uint32Array,[4,0,6, 0,2,6, 1,3,7, 3,5,7]),triangle_count:4,boundary:{}},
  fields:[{name:'u',title:'|u|',unit:'m',where:'nodes',values:b64(Float32Array,[0,0,0,0,0,0,0,0]),scale:1}],default_field:'u',vector:null,values:[],
  contact:{units:{pressure:'Pa',gap:'m'},pairs:[{name:'top',friction,nodes:b64(Uint32Array,ORDER),chains:[3,3],values:step1}]},
  path:{points:[{index:1,load_factor:0.5},{index:2,load_factor:1}]},steps:{contact:[[step0],[step1]]},history:null};
}

test('S11: one curve per chain, in surface order, against the arc length from each chain\'s first node',()=>{
 const r=P.checkRecord(record()),pr=P.profileOf(r,'top');
 assert.equal(pr.chains.length,2);
 assert.deepEqual(pr.chains[0].points.map(p=>p.node),[4,0,2]);              // surface order, not node-id order
 assert.deepEqual(pr.chains[0].points.map(p=>p.s),[0,1,2]);
 assert.deepEqual(pr.chains[1].points.map(p=>p.s),[0,1,2]);                // the gap 2 → 5 is not joined
 assert.deepEqual(pr.chains[0].points.map(p=>p.pressure),[3e6,4e6,1e6]);
 assert.equal(pr.maxPressure,4e6);
 const svg=V.profileSvg(pr);
 assert.equal((svg.match(/data-p2d-profile-pressure/g)||[]).length,2);      // two polylines, not one
 assert.equal((svg.match(/data-p2d-profile-traction/g)||[]).length,2);
 assert.match(svg,/largest contact pressure 4000000 Pa/);
});

test('S12: marks are shapes; stick, slip, open and unpaired are told apart and counted',()=>{
 const r=record(),pr=P.profileOf(r,'top');
 assert.deepEqual(pr.chains.flatMap(c=>c.points.map(p=>p.mark)),['slip','stick','stick','slip','open','unpaired']);
 assert.deepEqual(pr.counts,{open:1,contact:0,stick:2,slip:2,unpaired:1});
 assert.equal(P.marksLegend(r,'top'),'top: open 1, stick 2, slip 2, unpaired 1');
 const svg=V.profileSvg(pr);
 for(const [mark,n] of [['slip',2],['stick',2],['open',1],['unpaired',1]])assert.equal((svg.match(new RegExp(`data-p2d-mark="${mark}"`,'g'))||[]).length,n,mark);
 assert.equal(P.MARK_SHAPES.stick,'filled square');assert.equal(P.MARK_SHAPES.unpaired,'cross');
 const plain=record(false),q=P.profileOf(plain,'top');
 assert.deepEqual(q.counts,{open:1,contact:4,stick:0,slip:0,unpaired:1});
 assert.equal(P.marksLegend(plain,'top'),'top: open 1, in contact 4, unpaired 1');
 assert.equal(q.chains[0].points[0].traction,undefined);
});

test('S11/S12: each step shows its own values and marks; the map marks sit at x + s·u',()=>{
 const r=record(),first=P.profileOf(P.atInstant(r,0),'top');
 assert.deepEqual(first.chains[0].points.map(p=>p.pressure),[0,1e6,2e6]);
 assert.equal(first.maxPressure,2e6);
 assert.deepEqual(first.chains.flatMap(c=>c.points.map(p=>p.mark)),['open','stick','stick','open','open','unpaired']);
 const marks=P.marksOf(P.atInstant(r,1),0);
 assert.equal(marks.length,6);assert.deepEqual(marks[0].at,[0,0]);assert.equal(marks[0].node,4);
});

test('S11: a malformed contact block is refused; a record without it is as before',()=>{
 const bad=record();bad.contact.pairs[0].chains=[3,2];
 assert.throws(()=>P.checkRecord(bad),/chains' node counts, which add up to them/);
 const short=record();short.contact.pairs[0].values.gap=b64(Float64Array,[0,0]);
 assert.throws(()=>P.checkRecord(short),/gives gap at each of its 6 nodes/);
 const nf=record();delete nf.contact.pairs[0].values.tangential;
 assert.throws(()=>P.checkRecord(nf),/gives tangential at each of its 6 nodes/);
 const plain=record();delete plain.contact;delete plain.steps;
 assert.deepEqual(P.marksOf(plain,1),[]);
 assert.throws(()=>P.profileOf(plain,'top'),/No contact pair "top"/);
});

test('S12 (review): a state or a pairing outside its values is refused at the check, not when drawn',()=>{
 const slip=record(false);slip.contact.pairs[0].values=values([0,0,0,0,0,0],[2,0,0,0,0,0],[1,1,1,1,1,0]);
 assert.throws(()=>P.checkRecord(slip),/state as 0 \(open\) or 1 \(in contact\)/);
 const odd=record();odd.contact.pairs[0].values=values([0,0,0,0,0,0],[3,0,0,0,0,0],[1,1,1,1,1,0],[0,0,0,0,0,0]);
 assert.throws(()=>P.checkRecord(odd),/or 1 \(stick\) or 2 \(slip\)/);
 const pair=record();pair.contact.pairs[0].values=values([0,0,0,0,0,0],[0,0,0,0,0,0],[2,1,1,1,1,0],[0,0,0,0,0,0]);
 assert.throws(()=>P.checkRecord(pair),/paired \(1\) or not \(0\)/);
 P.checkRecord(record());P.checkRecord(record(false));
});
