// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A sloped side of an extrude in the 3D view (slice E1 of the Studio 3D builder): the display answers
// it with axis null, shape "sloped" and its normal. The view's pure helpers take it as it is: its
// words in the names panel, its shade, a pick through it, a section through it and the hint of an
// interior face.
const test=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let V,M;
test.before(async()=>{V=await import(STATIC+'model3d-model.mjs');M=await import(STATIC+'workspace-model3d.mjs');});
// the right side of X2's trapezoid: from (7, 2) to (6, 5) mm, z 0 to 1, as the display answers it
const n=[-3/Math.sqrt(10),-1/Math.sqrt(10),0];
const sloped={id:7,axis:null,at:null,shape:'sloped',normal:n,names:['pad.right'],alone:['pad.right'],minus:['background'],plus:['pad'],exterior:false,tag:null,area:Math.sqrt(10),first_triangle:0,triangle_count:2};
const view={unit:'mm',faces:[sloped]};
// metres from the domain centre (5, 5, 1.25) mm
const positions=new Float32Array([2e-3,-3e-3,-1.25e-3, 1e-3,0,-1.25e-3, 1e-3,0,-0.25e-3, 2e-3,-3e-3,-0.25e-3]);
const indices=new Uint32Array([0,1,2, 0,2,3]),owner=new Uint32Array([0,0]);

test('the names panel says "sloped" for a sloped side, with its area and sides',()=>{
 assert.equal(V.shapeOf(sloped),'sloped');
 assert.deepEqual(V.faceLines(view,sloped),{title:'Face 7 · sloped',detail:'area 3.16228 mm² · interior',sides:'background | pad',names:['pad.right']});
 assert.equal(M.interiorHint(sloped),'Interior face: hide pad, the region on one side of it, with Regions in the view toolbar to see it.');
 assert.equal(M.interiorHint({...sloped,exterior:true}),null);
 // the axis faces keep their words
 assert.equal(M.interiorHint({axis:'x',plus:['via'],exterior:false}),'Interior face: hide via, the region on its +x side, with Regions in the view toolbar to see it.');
 assert.equal(M.boundaryNameFor(sloped,['pad']),'pad.right');
});

test('a sloped side has one shade: every vertex normal is the face\'s, and the mesh views use the shade of no axis',()=>{
 assert.equal(V.SHADE[sloped.axis],0.85);
 const shade=V.curvedShade(n);
 assert.ok(shade>0.55&&shade<=1);
 assert.equal(V.curvedShade(n.map(x=>-x)),shade,'either winding gives the same shade');
});

test('a ray through a sloped side picks it; a section keeps the part on its side of the plane',()=>{
 // from outside the trapezoid, along -normal... towards the side's middle (1.5, -1.5, -0.75) mm
 const mid=[1.5e-3,-1.5e-3,-0.75e-3],origin=mid.map((c,i)=>c-n[i]*5e-3),ray={origin,direction:n};
 const hit=V.pick(ray,positions,indices,owner,new Set([0]));
 assert.equal(hit.face,0);
 for(let i=0;i<3;i++)assert.ok(Math.abs(hit.point[i]-mid[i])<1e-9);
 assert.equal(V.pick(ray,positions,indices,owner,new Set()),null,'a hidden face is not picked');
 // a section x <= 1.2 mm from the centre keeps the hit only if the point is on the kept side
 assert.equal(V.pick(ray,positions,indices,owner,new Set([0]),{axis:0,at:1.2e-3}),null);
 assert.equal(V.pick(ray,positions,indices,owner,new Set([0]),{axis:0,at:1.8e-3}).face,0);
});
