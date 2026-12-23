// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The repair offer of a handed-over solid names its failing tests short, by class and number, in both languages; the
// kernel's full messages stay in the row's check note. Walking the customer's path, the Korean offer for NIST FTC-11
// (AP242 e2) carried the kernel's English messages in full.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let I;
test.before(async()=>{I=await import(base+'workspace-cad-import.mjs');});

test('kernel tests by class and number, a class once, in the order first named',()=>{
 const ftc11=['SmBrep::Test #0 Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol','SmBrep::Test #1 Bad Gap: Vertex/Face gap across Edgeuse start larger than tol',
  'SmBrep::Test #2 Bad Gap: Edge/Vertex gap across Edgeuse end larger than tol','SmBrep::Test #0 Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol'];
 assert.equal(I.checkNames(ftc11),'SmBrep::Test #0, #1, #2');
 assert.equal(I.checkNames(['SmSurface::Test #5 Bad Surf Pole Approximation: Surface is close to singular','SmSurfOfRevolution::Test #10 Dist U: Bad GenCurve']),'SmSurface::Test #5; SmSurfOfRevolution::Test #10');
 assert.equal(I.checkNames(['smlib']),'smlib','a check of another form as it is');
 assert.equal(I.checkNames([]),'');
 assert.equal(I.checkNames(null),'');
});
