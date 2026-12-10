// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 5a edge picking (cad_document_v7.md sections 6 and 10) from a protocol 6 display fixture:
// edges with both faces, which edges Studio offers, the nearest edge on screen, and selections of
// face pairs. A display face without a reference has no name; a seam bounds one face on both sides.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let E;
test.before(async()=>{E=await import(base+'workspace-cad-edges.mjs');});

// a box with a through hole: faces 0 top, 1 side, 2 hole wall (a closed face with a seam), 3 a face
// without a reference (split by a later feature)
const faces=[{id:0,names:['body3/import2/face/31']},{id:1,names:['body3/import2/face/58']},
 {id:2,names:['body3/import2/face/102']},{id:3,names:[]}];
const N=0xFFFFFFFF;
// edges: 0 top|side (two segments), 1 top|hole rim, 2 the hole's seam given as the same face twice,
// 3 side|unnamed, 4 the seam as the worker gives it: [wall, 2^32 - 1]
const arrays={edgeFaces:Uint32Array.from([0,1, 0,2, 2,2, 1,3, 2,N]),edgeFirst:Uint32Array.from([0,2,3,4,5]),segments:6};
// segment end points: edge 0 runs along x at y = 0 (two pieces), edge 1 at y = 10, the others far away
const positions=Float32Array.from([0,0,0, 5,0,0,  5,0,0, 10,0,0,  0,10,0, 10,10,0,  50,50,0, 50,60,0,  80,0,0, 90,0,0,  0,90,0, 10,90,0]);
const project=(x,y)=>[x,y];

test('each drawn edge keeps both faces, its references and its segments',()=>{
 const edges=E.displayEdges(arrays,faces);
 assert.equal(edges.length,5);
 assert.deepEqual(edges[0],{index:0,faces:[0,1],references:['body3/import2/face/31','body3/import2/face/58'],first:0,end:2,pickable:true,reason:null,unnamed:null});
 assert.deepEqual(edges.map(e=>[e.reason,e.pickable]),[[null,true],[null,true],['seam',false],['unnamed',false],['seam',false]]);
 assert.equal(edges[3].unnamed,3,'names the face without a reference');
 assert.deepEqual([edges[4].faces,edges[5]],[[2,null],undefined]);
});

test('Studio says why an edge cannot be picked, in both languages',()=>{
 const edges=E.displayEdges(arrays,faces);
 assert.equal(E.edgeRefusal(edges[0]),null);
 assert.match(E.edgeRefusal(edges[2]).en,/seam of one closed face/);assert.match(E.edgeRefusal(edges[2]).ko,/이음선/);
 assert.match(E.edgeRefusal(edges[3]).en,/^Face 3 on one side of this edge has no reference/);assert.match(E.edgeRefusal(edges[3]).ko,/면 3에 참조가 없어/);
 assert.match(E.edgeRefusal(edges[4]).en,/seam of one closed face/);
});

test('the nearest edge on screen within the pick distance, over all its segments',()=>{
 const edges=E.displayEdges(arrays,faces);
 assert.equal(E.nearestEdge(edges,positions,project,[7,2]).index,0,'the second segment of edge 0');
 assert.equal(E.nearestEdge(edges,positions,project,[3,8]).index,1);
 assert.equal(E.nearestEdge(edges,positions,project,[3,5]).index,0,'equally near two edges: the lower index');
 assert.equal(E.nearestEdge(edges,positions,project,[3,30]),null,'nothing within 6 px');
 assert.equal(E.nearestEdge(edges,positions,project,[3,30],25).index,1,'a wider pick distance');
 assert.equal(E.nearestEdge(edges,positions,(x,y)=>y===0?null:[x,y],[7,2]),null,'segments not drawn are not picked');
});

test('a selection holds face pairs; the same pair in either order is one edge, and names a chain',()=>{
 const edges=E.displayEdges(arrays,faces);
 let sel=E.toggleEdge([],edges[0]);
 assert.deepEqual(sel,[['body3/import2/face/31','body3/import2/face/58']]);
 sel=E.toggleEdge(sel,edges[1]);assert.equal(sel.length,2);
 sel=E.toggleEdge(sel,{...edges[0],references:['body3/import2/face/58','body3/import2/face/31']});
 assert.deepEqual(sel,[['body3/import2/face/31','body3/import2/face/102']],'toggled off in the other order');
 // a chain: two drawn edges between the same two faces (a hole rim written as two half-arcs)
 const chain=E.displayEdges({edgeFaces:Uint32Array.from([0,2,2,0]),edgeFirst:Uint32Array.from([0,1]),segments:2},faces);
 assert.deepEqual(E.edgesOfPair(chain,['body3/import2/face/102','body3/import2/face/31']).map(e=>e.index),[0,1]);
});

test('the 3D view draws a segment when either face of its edge is shown (protocol 6 per edge, else per segment)',async()=>{
 const V=await import(base+'model3d-model.mjs');
 // two edges: [wall, top] over segments 0-1, the seam [wall, 2^32 - 1] over segment 2
 const per=V.segmentFaces(Uint32Array.from([4,7, 4,N]),Uint32Array.from([0,2]),3);
 assert.deepEqual([...per],[4,7, 4,7, 4,N]);
 // an older display: one face per segment
 assert.deepEqual([...V.segmentFaces(Uint32Array.from([3,5]),null,2)],[3,N, 5,N]);
});

test('an edge between two faces of one face group is not offered: one reference on both sides',()=>{
 // faces 0 and 1 are the two bands of one STEP face (section 5); face 2 is a plane
 const group=[{id:0,names:['body3/import2/face/102']},{id:1,names:['body3/import2/face/102']},{id:2,names:['body3/import2/face/75']}];
 const edges=E.displayEdges({edgeFaces:Uint32Array.from([0,1, 0,2]),edgeFirst:Uint32Array.from([0,1]),segments:2},group);
 assert.deepEqual(edges.map(e=>[e.reason,e.pickable]),[['group',false],[null,true]]);
 assert.match(E.edgeRefusal(edges[0]).en,/^Both sides of this edge belong to body3\/import2\/face\/102/);
 assert.match(E.edgeRefusal(edges[0]).ko,/여러 조각/);
});
