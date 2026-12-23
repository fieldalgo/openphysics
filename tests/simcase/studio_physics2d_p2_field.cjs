// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, S17 (pre-registered 2026-12-23, the boundary-layer acoustics page): a scalar field
// with `interpolation: 'p2'` gives its values at the vertices and then at the midpoints of the mesh's `edges` (the
// kind's p2_nodes_then_edge_midpoints). It is drawn on each triangle's four sub-triangles, exact at the six nodes and
// linear between them, and the probe reads the same sub-triangle. The record check refuses a P2 field without the
// mesh's edges or of the wrong length; a field without interpolation reads as before.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
// one triangle (0,0) (1,0) (0,1); edges 0–1, 1–2, 0–2; the field x² is exactly P2
const X2=[0,1,0,0.25,0.25,0];
function record(field={},mesh={}){
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1]),node_count:3,triangles:b64(Uint32Array,[0,1,2]),triangle_count:1,boundary:{},
   edges:b64(Uint32Array,[0,1,1,2,0,2]),edge_count:3,...mesh},
  fields:[{name:'p',title:'|p|',unit:'Pa',where:'nodes',interpolation:'p2',values:b64(Float32Array,X2),...field}],default_field:'p',vector:null,values:[]};
}

test('S17: exact at the six nodes, linear on the sub-triangle between them',()=>{
 const r=record();assert.ok(P.checkRecord(r));
 const at=p=>P.fieldAt(r,'p',p);
 for(const [p,v] of [[[0,0],0],[[1,0],1],[[0,1],0],[[0.5,0],0.25],[[0.5,0.5],0.25],[[0,0.5],0]])assert.ok(Math.abs(at(p)-v)<1e-7,`${p}: ${at(p)}`);
 assert.ok(Math.abs(at([0.25,0])-0.125)<1e-7);          // the corner sub-triangle at (0,0): halfway to the midpoint
 assert.ok(Math.abs(at([0.25,0.25])-0.125)<1e-7);       // the middle sub-triangle's centroid side
 assert.ok(Math.abs(at([0.75,0.1])-0.625)<1e-7);          // the corner at (1,0): 1·0.5 + 0.25·0.3 + 0.25·0.2
 const m=P.fieldModel(r,'p');assert.deepEqual([m.min,m.max],[0,1]);
 assert.match(P.probeText(r,'p',[0.5,0]),/^\|p\| = 0\.25 Pa at x = 0\.5 m, y = 0 m$/);
});

test('S17: the painted values are the same sub-triangle values',()=>{
 const r=record(),tr=P.makeTransform({xmin:0,xmax:1,ymin:0,ymax:1},20,20,{margin:0});
 const image={width:20,height:20,data:new Uint8ClampedArray(20*20*4)},sample=new Float64Array(400);
 P.paintField(image,r,'p',tr,{sample});
 let checked=0;
 for(let py=0;py<20;py++)for(let px=0;px<20;px++){const s=sample[py*20+px];if(!s&&s!==0)continue;
  const w=tr.toWorld([px+0.5,py+0.5]),v=P.fieldAt(r,'p',w);if(v===null)continue;
  assert.ok(Math.abs(s-v)<1e-6,`${px},${py}: ${s} vs ${v}`);checked++;}
 assert.ok(checked>100);
});

test('S17: a P2 field needs the mesh edges and its length; a P1 field reads as before',()=>{
 assert.throws(()=>P.checkRecord(record({},{edges:undefined,edge_count:undefined})),/is a P2 field at the nodes and edge midpoints of the mesh's edges/);
 assert.throws(()=>P.checkRecord(record({values:b64(Float32Array,[0,1,0])})),/field p has 3 values, not 6\./);
 assert.throws(()=>P.checkRecord(record({interpolation:'p3'})),/is a P2 field/);
 const p1=record({interpolation:undefined,values:b64(Float32Array,[0,1,0])});
 assert.ok(P.checkRecord(p1));
 assert.ok(Math.abs(P.fieldAt(p1,'p',[0.5,0])-0.5)<1e-7);
});
