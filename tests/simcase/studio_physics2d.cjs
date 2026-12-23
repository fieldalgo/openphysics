// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page modules without a server: K9 (words), F7 (stale results), A (an adapter of the test's own
// through the page shell unchanged: field map and colour bar, probe, boundary table, session Save → Open → Save;
// arrows and streamlines refuse a scalar field in named words), K1 (a setter leaves its input alone), the history
// plot. The numeric checks (S1–S4, F2) are in test_studio_physics2d.py through studio_physics2d_runner.mjs.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,F,Z,S,V;
test.before(async()=>{
 P=await import(root+'workspace-physics2d.mjs');F=await import(root+'workspace-physics2d-flow.mjs');
 Z=await import(root+'workspace-physics2d-solids.mjs');
 S=await import(root+'workspace-physics2d-session.mjs');V=await import(root+'workspace-physics2d-view.mjs');
});
const hangul=/[\uac00-\ud7a3]/;
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
const SCALAR={id:'scalar-test',title:'A scalar test field',types:['test.scalar2d'],kindWords:k=>k,examplesUrl:'/none',
 treeRows:()=>[['type','Type','test.scalar2d']],rowOfPath:()=>'type',settingsOf:()=> '',bindSettingsOf:()=>{},checkLines:()=>[],newType:d=>d};
function scalarRecord(){
 // the unit square in two triangles; f = 2 x + y at the nodes
 const nodes=[0,0,1,0,1,1,0,1],f=[0,2,3,1];
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',
  document:{openphysics:'0.3',physics:{s:{type:'test.scalar2d',a:2}}},document_sha256:'0'.repeat(64),seconds:0.01,
  mesh:{nodes:b64(Float64Array,nodes),node_count:4,triangles:b64(Uint32Array,[0,1,2,0,2,3]),triangle_count:2,
   boundary:{south:b64(Uint32Array,[0,1]),east:b64(Uint32Array,[1,2]),north:b64(Uint32Array,[2,3]),west:b64(Uint32Array,[3,0])},
   coordinates:['x','y'],axisymmetric:false},
  fields:[{name:'f',title:'f',unit:'1',where:'nodes',values:b64(Float32Array,f)}],default_field:'f',vector:null,
  values:[['a',2,null],['Largest f',3,'1']],boundary:{columns:[{key:'mean',title:'mean of f',unit:'1'}],
   rows:[{name:'east',mean:2.5},{name:'north',mean:2},{name:'south',mean:1},{name:'west',mean:0.5}],depth:null},balance:null,history:null};
}

test('K9: the shell and the adapters have English and Korean words with equal keys, the Korean in Hangul',()=>{
 for(const strings of [P.STRINGS,F.STRINGS,Z.STRINGS]){
  for(const [k,v] of Object.entries(strings.en))assert.deepEqual((v.match(/\{\w+\}/g)??[]).sort(),(strings.ko[k].match(/\{\w+\}/g)??[]).sort(),k);
  assert.deepEqual(Object.keys(strings.ko).sort(),Object.keys(strings.en).sort());
  for(const [k,v] of Object.entries(strings.ko))if(!/^[a-z]$/.test(strings.en[k]))assert.match(v,hangul,k);
 }
});

test('F7: a record is labelled out of date after any edit, and current for its own document',()=>{
 const doc=JSON.parse(JSON.stringify(scalarRecord().document)),r=scalarRecord();
 assert.equal(P.staleLabel(r,doc,1),'Run 1 matches the model');
 const reordered={physics:{s:{a:2,type:'test.scalar2d'}},openphysics:'0.3'};
 assert.equal(P.matches(r,reordered),true,'the key order is not an edit');
 doc.physics.s.a=3;
 assert.equal(P.staleLabel(r,doc,1),'Run 1 does not match the model');
 assert.equal(P.matches(null,doc),false);
});

test('A: an adapter of the test\'s own runs through the page shell unchanged',()=>{
 P.registerAdapter(SCALAR);
 const r=P.checkRecord(scalarRecord());
 assert.equal(P.adapterFor(r.document).id,'scalar-test');
 const model=P.fieldModel(r,'f');
 assert.deepEqual([model.min,model.max,model.unit],[0,3,'1']);
 const v=P.fieldAt(r,'f',[0.5,0.25]);assert.ok(Math.abs(v-1.25)<1e-12,v);
 assert.equal(P.probeText(r,'f',[0.5,0.25]),'f = 1.25 1 at x = 0.5 m, y = 0.25 m');
 assert.equal(P.probeText(r,'f',[2,2]),'Outside the mesh.');
 assert.deepEqual(P.boundaryTable(r),{head:['Boundary','mean of f (1)'],rows:[['east','2.5'],['north','2'],['south','1'],['west','0.5']],depth:null,note:''});
 assert.equal(P.balanceText(r),'');assert.equal(P.historyOf(r),null);
 assert.deepEqual(P.valueRows(r),[['a','2'],['Largest f','3 1']]);
 const tr=P.makeTransform(P.meshOf(r).domain,100,100);
 assert.throws(()=>P.arrowsOf(r,tr),/This record has no vector field; arrows and streamlines need one \(f are scalar fields\)\./);
 assert.throws(()=>P.streamline(r,[0.5,0.5]),/arrows and streamlines need one/);
 const image={width:100,height:100,data:new Uint8ClampedArray(40000)};
 assert.ok(P.paintField(image,r,'f',tr)>5000);
 const text=S.writePhysics2dSession(r.document,[r]),back=S.readPhysics2dSession(JSON.parse(text));
 assert.deepEqual(back.runs,[r]);assert.equal(S.writePhysics2dSession(back.document,back.runs),text);
});

test('K5: a session of a type no adapter runs is refused in its own words; a newer one names its version',()=>{
 const r=scalarRecord();r.kind='test.other';
 assert.throws(()=>S.writePhysics2dSession(scalarRecord().document,[r]),/holds a test\.other record, which this Studio does not run/);
 assert.throws(()=>S.readPhysics2dSession({format:'openphysics-studio-session',version:2,application:'physics2d',document:{}}),/version 2, newer than this Studio reads \(version 1\)/);
 assert.throws(()=>S.readPhysics2dSession({format:'openphysics-studio-session',version:1,application:'physics2d',document:{},extra:1}),/Unknown key|no document|does not run/);
});

test('K1: a setter returns a new document and leaves its input as it was',()=>{
 const doc={openphysics:'0.3',geometry:{version:1,components:{c:{dimension:'2d',domain:{xmin:0,xmax:1,ymin:0,ymax:1}}}},
  materials:{w:{dynamic_viscosity:'1e-3 Pa s'}},physics:{flow:{type:'flow.stokes2d',prescribed_velocity:{top:['1 mm/s','0 mm/s'],bottom:['0 mm/s','0 mm/s']}}},mesh:{element_size:'0.1 mm'}};
 const before=JSON.stringify(doc);
 const out=F.setBoundary(F.setViscosity(doc,'w','2e-3 Pa s'),'left',{condition:'traction',value:['0 Pa','0 Pa']});
 assert.equal(JSON.stringify(doc),before);
 assert.equal(out.materials.w.dynamic_viscosity,'2e-3 Pa s');assert.deepEqual(out.physics.flow.traction,{left:['0 Pa','0 Pa']});
 assert.deepEqual(Object.keys(F.moveBoundary(doc,'bottom',-1).physics.flow.prescribed_velocity),['bottom','top']);
 assert.throws(()=>F.setType(doc,'flow.stokes3d'),/The flow types are flow\.stokes2d and flow\.navier_stokes2d\./);
 assert.equal(JSON.stringify(doc),before);
 assert.deepEqual(F.treeRows(doc).map(r=>r[0]),['type','materials.w','boundaries.top','boundaries.bottom','boundaries.left','boundaries.right','body_force','element_size']);
});

test('the convergence history is drawn on a log axis with every step named',()=>{
 const svg=V.historySvg({title:'Nonlinear residual (normalized)',log:true,points:[[1,0.5],[2,1e-3],[3,1e-11]]});
 assert.match(svg,/aria-label="Nonlinear residual \(normalized\): 1: 0\.5, 2: 0\.001, 3: 1e-11"/);
 assert.match(svg,/>1e-11</);assert.match(svg,/>1e0</);
 assert.equal((svg.match(/<circle /g)||[]).length,3);
});
