// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 7c (docs/packages/simcase/cad_stage7c.md sections 1.2 and 1.3): matching the contact patches
// of two worker replies and the status of each pair, on replies written by hand. Each tolerance of
// section 1.2 is tested just inside and just outside its edge. The replies from the worker are tested in
// studio_cad_7c_contacts.cjs.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let A,S;
test.before(async()=>{A=await import(root+'workspace-cad-assembly.mjs');S=await import(root+'workspace-cad-schema.mjs');});

/** A reply of two boxes of diagonal `d` mm and the given pairs: [[a, b, [patch...]]]. */
const box=(id,d)=>({id,measure:{bbox:{min:[0,0,0],max:[d/Math.sqrt(3),d/Math.sqrt(3),d/Math.sqrt(3)]}}});
function reply(pairs,{d=100,bodies=null}={}){
 const ids=bodies??[...new Set(pairs.flatMap(([a,b])=>[a,b]))];
 return {ok:true,protocol:10,bodies:ids.map(id=>box(id,d)),
  contacts:pairs.map(([a,b,patches])=>({bodies:[a,b],tag:`~${a}|${b}`,area_mm2:patches.reduce((s,p)=>s+p.area_mm2,0),faces:[],patches}))};
}
const patch=(c=[0,0,0],n=[0,0,1],area=100,surface='plane')=>({area_mm2:area,centroid_mm:c,normal:n,surface});
const status=rows=>rows.map(r=>[r.before,r.after,r.status]);

test('the tolerances are the starting values of section 1.2',()=>{
 assert.deepEqual({...A.CAD_CONTACT_MATCH},{centroid_rel:1e-3,centroid_mm:1e-3,normal_rad:1e-3,area_ratio:2});
});

test('kept: the same IDs over a matching patch; remapped: a body ID changed',()=>{
 const before=reply([['i1:b1','i2:b1',[patch()]]]);
 assert.deepEqual(status(A.cadContactMatch(before,reply([['i1:b1','i2:b1',[patch()]]]))),[['~i1:b1|i2:b1','~i1:b1|i2:b1','kept']]);
 assert.deepEqual(status(A.cadContactMatch(before,reply([['i1:b1','i2:b7',[patch()]]]))),[['~i1:b1|i2:b1','~i1:b1|i2:b7','remapped']]);
});

test('centroid: inside and outside max(1e-3 d, 1e-3 mm)',()=>{
 const before=reply([['i1:b1','i2:b1',[patch()]]],{d:100});
 // d = 100 mm: 0.1 mm
 const at=(x,d)=>status(A.cadContactMatch(before,reply([['i1:b1','i2:b1',[patch([x,0,0])]]],{d})))[0][2];
 assert.equal(at(0.1*(1-1e-9),100),'kept');
 assert.equal(at(0.1*(1+1e-6),100),'changed');
 // d = 0.5 mm: the floor of 1e-3 mm applies
 assert.equal(at(1e-3*(1-1e-9),0.5),'kept');
 assert.equal(at(1e-3*(1+1e-6),0.5),'changed');
});

test('d is the larger diagonal of the two bodies after the change',()=>{
 const before=reply([['i1:b1','i2:b1',[patch()]]]);
 const after=reply([['i1:b1','i2:b1',[patch([0.15,0,0])]]]);
 after.bodies[0]=box('i1:b1',200);
 assert.equal(A.cadContactMatch(before,after)[0].status,'kept');
 after.bodies[0]=box('i1:b1',100);
 assert.equal(A.cadContactMatch(before,after)[0].status,'changed');
});

test('normal: inside and outside 1e-3 rad, and opposite when the body order flips',()=>{
 const before=reply([['i1:b1','i2:b1',[patch()]]]);
 const turned=t=>[Math.sin(t),0,Math.cos(t)];
 const at=t=>A.cadContactMatch(before,reply([['i1:b1','i2:b1',[patch([0,0,0],turned(t))]]]))[0].status;
 assert.equal(at(1e-3*(1-1e-6)),'kept');
 assert.equal(at(1e-3*(1+1e-6)),'changed');
 // the order flipped (i2 first): the normal is outward from i2, opposite
 const flip=t=>A.cadContactMatch(before,reply([['i2:b1','i1:b1',[patch([0,0,0],turned(Math.PI+t))]]]))[0].status;
 assert.equal(flip(1e-3*(1-1e-6)),'kept');
 assert.equal(flip(1e-3*(1+1e-6)),'changed');
 // flipped order with the same normal is another contact
 assert.equal(A.cadContactMatch(before,reply([['i2:b1','i1:b1',[patch()]]]))[0].status,'changed');
});

test('area: inside and outside a factor of 2 either way',()=>{
 const before=reply([['i1:b1','i2:b1',[patch([0,0,0],[0,0,1],100)]]]);
 const at=a=>A.cadContactMatch(before,reply([['i1:b1','i2:b1',[patch([0,0,0],[0,0,1],a)]]]))[0].status;
 assert.equal(at(200),'kept');assert.equal(at(200*(1+1e-9)),'changed');
 assert.equal(at(50),'kept');assert.equal(at(50*(1-1e-9)),'changed');
});

test('a cylinder patch matches its axis up to sign; a patch with no normal skips the normal',()=>{
 const cyl=(n,c=[0,0,0])=>patch(c,n,100,'cylinder');
 const before=reply([['i1:b1','i2:b1',[cyl([0,0,1])]]]);
 assert.equal(A.cadContactMatch(before,reply([['i1:b1','i2:b1',[cyl([0,0,-1])]]]))[0].status,'kept');
 const t=1e-3*(1+1e-6);
 assert.equal(A.cadContactMatch(before,reply([['i1:b1','i2:b1',[cyl([Math.sin(t),0,-Math.cos(t)])]]]))[0].status,'changed');
 const other=n=>patch([0,0,0],n,100,'other');
 const none=reply([['i1:b1','i2:b1',[other(null)]]]);
 assert.equal(A.cadContactMatch(none,reply([['i1:b1','i2:b1',[other(null)]]]))[0].status,'kept');
 assert.equal(A.cadContactMatch(none,reply([['i1:b1','i2:b1',[other([0,0,1])]]]))[0].status,'changed');
 // the other four criteria still apply to it
 assert.equal(A.cadContactMatch(none,reply([['i1:b1','i2:b1',[patch([0,0,0],null,201,'other')]]]))[0].status,'changed');
});

test('surface kind and instances must agree',()=>{
 const before=reply([['i1:b1','i2:b1',[patch()]]]);
 assert.equal(A.cadContactMatch(before,reply([['i1:b1','i2:b1',[patch([0,0,0],[0,0,1],100,'cylinder')]]]))[0].status,'changed');
 assert.deepEqual(status(A.cadContactMatch(before,reply([['i1:b1','i3:b1',[patch()]]]))),
  [[null,'~i1:b1|i3:b1','appeared'],['~i1:b1|i2:b1',null,'gone']]);
});

test('ambiguous: two candidate patches after, nothing matched',()=>{
 // RC4's shape: two symmetric patches, each within the centroid tolerance of the one before
 const before=reply([['i1:b1','i2:b1',[patch([0,0,0])]]],{d:1000});
 const after=reply([['i1:b1','i2:b1',[patch([-0.4,0,0])]],['i1:b1','i2:b2',[patch([0.4,0,0])]]],{d:1000});
 assert.deepEqual(status(A.cadContactMatch(before,after)),
  [['~i1:b1|i2:b1','~i1:b1|i2:b1','ambiguous'],['~i1:b1|i2:b1','~i1:b1|i2:b2','ambiguous']]);
 // two before, one after
 assert.deepEqual(status(A.cadContactMatch(after,before)),
  [['~i1:b1|i2:b1','~i1:b1|i2:b1','ambiguous'],['~i1:b1|i2:b2',null,'ambiguous']]);
});

test('a pair over several patches carries over only when every patch matches into one pair',()=>{
 const two=[patch([-10,0,0]),patch([10,0,0])];
 const before=reply([['i1:b1','i2:b1',two]]);
 assert.equal(A.cadContactMatch(before,reply([['i1:b1','i2:b9',two]]))[0].status,'remapped');
 // one patch left: the same IDs touch over a different set of patches
 assert.equal(A.cadContactMatch(before,reply([['i1:b1','i2:b1',[two[0]]]]))[0].status,'changed');
 // the two patches split over two new pairs: neither carries the pair
 assert.deepEqual(status(A.cadContactMatch(before,reply([['i1:b1','i2:b8',[two[0]]],['i1:b1','i2:b9',[two[1]]]]))),
  [['~i1:b1|i2:b1','~i1:b1|i2:b8','ambiguous'],['~i1:b1|i2:b1','~i1:b1|i2:b9','ambiguous']]);
});

test('scope: only the pairs of the instances the change concerns',()=>{
 const pairs=[['i1:b1','i2:b1',[patch()]],['i3:b1','i4:b1',[patch([50,0,0])]]];
 const rows=A.cadContactMatch(reply(pairs),reply(pairs),{scope:new Set(['i2'])});
 assert.deepEqual(status(rows),[['~i1:b1|i2:b1','~i1:b1|i2:b1','kept']]);
});

test('a reply of an earlier protocol matches by body IDs alone (version 13)',()=>{
 const old=r=>({...r,contacts:r.contacts.map(({patches,...c})=>c)});
 const before=old(reply([['i1:b1','i2:b1',[patch()]]])),after=old(reply([['i1:b1','i2:b1',[patch([5,0,0])]],['i1:b1','i3:b1',[patch()]]]));
 assert.deepEqual(status(A.cadContactMatch(before,after)),[['~i1:b1|i2:b1','~i1:b1|i2:b1','kept'],[null,'~i1:b1|i3:b1','appeared']]);
});

// ---- section 1.3 applied to a document (applyCadContactMatch) -------------------------------------------
const fs=require('node:fs'),path=require('node:path');
// the version 13 fixture read as the current version (readCadDocument upgrades it where the current one is newer)
const fixture=()=>S.readCadDocument(JSON.parse(fs.readFileSync(path.join(__dirname,'cad_v13_assembly.json'),'utf8')));
/** The fixture with partdef20: partdef1 whose body is body9 instead of body3. */
function withRenamedPart(){
 const doc=fixture(),p=doc.parts.find(x=>x.id==='partdef1');
 doc.parts.push({...JSON.parse(JSON.stringify(p).replaceAll('"body3"','"body9"')),id:'partdef20',name:'Renamed'});
 return doc;
}

test('remapped: a separated entry is rewritten to the new body IDs in the same step, and the notice lists it as carried, not dropped',async()=>{
 const P=await import(root+'workspace-cad-physics.mjs');
 const before=withRenamedPart(),S=await import(root+'workspace-cad-schema.mjs');S.validateCadDocument(before);
 assert.deepEqual(before.interfaces,[{bodies:['inst4:body3','inst5:body3'],state:'separated'}]);
 // version 13 alone drops the entry: inst5 has no body3 any more
 const replaced=A.replaceCadInstancePart(before,'inst5','partdef20');
 assert.deepEqual(replaced.interfaces,[]);
 const p=patch([5,5,10],[0,0,1],100);
 const replyBefore=reply([['inst4:body3','inst5:body3',[p]]]),replyAfter=reply([['inst4:body3','inst5:body9',[p]]]);
 const {doc,contacts}=A.applyCadContactMatch(before,replaced,replyBefore,replyAfter,{scope:new Set(['inst5'])});
 assert.deepEqual(doc.interfaces,[{bodies:['inst4:body3','inst5:body9'],state:'separated'}]);
 assert.deepEqual(contacts,[{before:'~inst4:body3|inst5:body3',after:'~inst4:body3|inst5:body9',status:'remapped',state:'separated',
  area_before_mm2:100,area_after_mm2:100}]);
 assert.deepEqual(P.cadOperationNotice(doc).contacts,contacts);
 // version 13 listed the entry as dropped; it was carried to the new IDs, so the notice no longer does
 assert.deepEqual(P.cadOperationNotice(replaced).interfaces,[['inst4:body3','inst5:body3']]);
 assert.equal(P.cadOperationNotice(doc).interfaces,undefined,'the remapped entry is not among the dropped interfaces');
});

test('an entry dropped for good (gone, its old body ID no longer exists) stays in the notice\'s interfaces',async()=>{
 const P=await import(root+'workspace-cad-physics.mjs');
 const before=withRenamedPart(),replaced=A.replaceCadInstancePart(before,'inst5','partdef20');
 const {doc,contacts}=A.applyCadContactMatch(before,replaced,reply([['inst4:body3','inst5:body3',[patch([5,5,10],[0,0,1],100)]]]),reply([]),{scope:new Set(['inst5'])});
 assert.deepEqual(contacts.map(c=>[c.before,c.after,c.status,c.state]),[['~inst4:body3|inst5:body3',null,'gone','none']]);
 assert.deepEqual(doc.interfaces,[]);
 assert.deepEqual(P.cadOperationNotice(doc).interfaces,[['inst4:body3','inst5:body3']]);
});

test('ambiguous and changed carry nothing; a bonded pair is listed with its state',()=>{
 const doc=fixture();
 const p=patch([5,5,10],[0,0,1],100,'plane');
 // the same two IDs over a cylinder now: changed, the entry stays as it is (separated)
 let r=A.applyCadContactMatch(doc,doc,reply([['inst4:body3','inst5:body3',[p]]]),reply([['inst4:body3','inst5:body3',[patch([5,5,10],[0,0,1],100,'cylinder')]]]));
 assert.deepEqual(r.contacts.map(c=>[c.status,c.state]),[['changed','separated']]);
 assert.deepEqual(r.doc.interfaces,doc.interfaces);
 // a bonded pair kept
 r=A.applyCadContactMatch(doc,doc,reply([['inst3:body3','inst4:body3',[p]]]),reply([['inst3:body3','inst4:body3',[p]]]));
 assert.deepEqual(r.contacts.map(c=>[c.status,c.state]),[['kept','bonded']]);
 // a pair that no longer touches: gone, state none
 r=A.applyCadContactMatch(doc,doc,reply([['inst4:body3','inst5:body3',[p]]]),reply([]));
 assert.deepEqual(r.contacts.map(c=>[c.before,c.after,c.status,c.state]),[['~inst4:body3|inst5:body3',null,'gone','none']]);
});

test('cadContactFlags: on a reopen an entry whose bodies do not touch is inert, state none',()=>{
 const doc=fixture();
 assert.deepEqual(A.cadContactFlags(doc,reply([])),[{contact:'~inst4:body3|inst5:body3',status:'inert',state:'none'}]);
 assert.deepEqual(A.cadContactFlags(doc,reply([['inst5:body3','inst4:body3',[patch()]]])),[]);
});
