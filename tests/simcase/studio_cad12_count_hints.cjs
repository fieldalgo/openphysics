// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What lowers a count (cad_document_v16.md sections 21 and 21.4), worded by one rule wherever a count is given: the
// count before meshing names a size the server counted within the limit at the margin, or the curve tolerance where
// curved surfaces set the count; "may still exceed" takes the same hint and says meshing tells; the mesher's own cap
// and the memory refusal carry the count's keys and are worded as the elements refusal is. No size is named that the
// server did not count.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');});
const count=o=>({ok:true,limit:600000,margin:1.86,whole:true,h_mm:46.8,curve_tolerance_mm:0.1,...o});
const curved={tetrahedra:630405,volume_tetrahedra:1077,graded_share:0.59};
const TOL=' A larger curve tolerance does help, for example 0.2 mm, twice the present 0.1 mm; small fillets then get fewer pieces, so a peak stress in them reads lower.';

test('the rule: curved surfaces that set the count get the tolerance; thin walls and the volume term do not',()=>{
 const c=K.countHint({...curved,h_mm:46.8,curve_tolerance_mm:0.1});
 assert.ok(c.held&&c.tolerance);assert.equal(c.tolerance[0],TOL);
 // a thin plate: twice its volume term, but a share under TOLERANCE_SHARE
 assert.deepEqual(K.countHint({tetrahedra:688276,volume_tetrahedra:84000,graded_share:0.007,h_mm:3,curve_tolerance_mm:0.1}),{held:null,tolerance:null});
 // the volume term sets the count
 assert.deepEqual(K.countHint({tetrahedra:255412,volume_tetrahedra:200000,graded_share:0.3,h_mm:8.3,curve_tolerance_mm:0.1}),{held:null,tolerance:null});
 // twice the tolerance above the target size: up to the target size
 assert.match(K.countHint({...curved,h_mm:0.15,curve_tolerance_mm:0.1}).tolerance[0],/, up to the target size \(now 0\.1 mm\);/);
});

test('a count over the limit names the size the server counted, with a button value',()=>{
 const t=K.cadMeshCount(count({estimate:11531219,whole:false,h_mm:2,tetrahedra:11531219,volume_tetrahedra:11531219,graded_share:0.001,
  suggested_h_mm:8.3,suggested_estimate:255412}));
 assert.equal(t.verdict,'refused');assert.equal(t.suggest,8.3);
 assert.equal(t.en,'At 2 mm, curve tolerance 0.1 mm: counted at least 11,531,219 tetrahedra, over the limit of 600,000. The mesh would be refused. Try 8.3 mm: counted about 255,412 tetrahedra there, within the limit even at the safety factor 1.86.');
 assert.equal(t.ko,'2 mm, 곡선 허용오차 0.1 mm에서: 사면체를 적어도 11,531,219개로 세어 한도 600,000개를 넘습니다. 메시는 거부됩니다. 8.3 mm로 해 보세요: 그 크기에서 사면체를 약 255,412개로 세며, 안전 배수 1.86을 곱해도 한도 안입니다.');
});

test('over the limit with curved surfaces setting it: the tolerance, and no size',()=>{
 const t=K.cadMeshCount(count({estimate:630405,...curved}));
 assert.equal(t.verdict,'refused');assert.equal(t.suggest,undefined);
 assert.ok(t.en.endsWith(`The mesh would be refused. Small features (holes, fillets, thin walls) make the mesh fine: at the target size alone it would have about 1,077 tetrahedra, with them about 630,405, so a larger mesh size changes little.${TOL}`));
 assert.ok(!/Try \d/.test(t.en));
 // neither a size nor the tolerance where the server found no size and the rule names none
 assert.ok(K.cadMeshCount(count({estimate:700000,tetrahedra:700000,volume_tetrahedra:600000,graded_share:0.1})).en.endsWith('The mesh would be refused.'));
});

test('may still exceed: the same hint, and that meshing tells',()=>{
 const t=K.cadMeshCount(count({estimate:496000,h_mm:26,tetrahedra:496000,volume_tetrahedra:1500,graded_share:0.6}));
 assert.equal(t.verdict,'maybe');
 assert.ok(t.en.endsWith(`about 922,560, over the limit.${TOL} Generating the mesh tells for sure.`));
 assert.ok(t.ko.endsWith('메시를 만들어 보면 확실히 알 수 있습니다.'));
 const v=K.cadMeshCount(count({estimate:400000,h_mm:5,tetrahedra:400000,volume_tetrahedra:380000,graded_share:0.05}));
 assert.ok(v.en.endsWith('about 744,000, over the limit. A larger mesh size lowers the count. Generating the mesh tells for sure.'));
 assert.ok(v.ko.endsWith('곱하면 약 744,000개로 한도를 넘습니다. 메시 크기를 키우면 셈이 줄어듭니다. 메시를 만들어 보면 확실히 알 수 있습니다.'));
 // without the counts, no remedy is named
 assert.ok(K.cadMeshCount({ok:true,limit:600000,margin:1.86,estimate:400000}).en.endsWith('about 744,000, over the limit. Generating the mesh tells for sure.'));
});

test('the mesher\'s own cap: what passed, what was counted, and the same remedy',()=>{
 const p={reason:'elements',after_meshing:true,estimate:480001,limit:600000,whole:true,h_mm:20,curve_tolerance_mm:0.1,tetrahedra:480001,volume_tetrahedra:1000,graded_share:0.71};
 const t=K.cadRefusal({code:'CAD_MESH_LIMIT',params:p});
 assert.equal(t.en,`The mesh exceeded the element limit (limit 600,000 tetrahedra; about 480,001 were counted before meshing). Small features (holes, fillets, thin walls) make the mesh fine: at the target size alone it would have about 1,000 tetrahedra, with them about 480,001, so a larger mesh size changes little.${TOL} Or remove small features (Clean-up and regions › Remove small features).`);
 assert.match(t.ko,/^메시가 요소 한도를 넘었습니다\(한도 600,000개\. 메시 전에는 사면체를 약 480,001개로 셌습니다\)\./);
 // the volume term set it: a larger size
 const v=K.cadRefusal({code:'CAD_MESH_LIMIT',params:{...p,volume_tetrahedra:400000,graded_share:0.1}});
 assert.equal(v.en,'The mesh exceeded the element limit (limit 600,000 tetrahedra; about 480,001 were counted before meshing). Use a larger size, or larger body and face mesh sizes.');
 // an old cap without params keeps its plain words
 assert.equal(K.cadRefusal({code:'CAD_MESH_LIMIT',params:{}}).en,'The mesh would exceed the element limit. Use a larger size, or larger body and face mesh sizes.');
});

// batch 17: the memory refusals end with where the limit comes from
const LIMIT=' By default the limit follows this computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_MEMORY_LIMIT_MB changes it.';
test('the memory refusal: the same rule on the count it carries',()=>{
 const p={reason:'memory',estimate:10025,limit:8192,whole:true,h_mm:26,curve_tolerance_mm:0.1,tetrahedra:504000,volume_tetrahedra:1100,graded_share:0.6};
 const t=K.cadRefusal({code:'CAD_MESH_LIMIT',params:p});
 assert.ok(t.en.startsWith('Solving this model would need more memory than the server allows for one run (about 10,025 MB, limit 8,192 MB). Small features'));
 assert.ok(t.en.endsWith(`${TOL} Or remove small features (Clean-up and regions › Remove small features).${LIMIT}`));
 assert.ok(!t.en.includes('Use a larger size'));
 const v=K.cadRefusal({code:'CAD_MESH_LIMIT',params:{...p,volume_tetrahedra:400000,graded_share:0.1}});
 assert.equal(v.en,'Solving this model would need more memory than the server allows for one run (about 10,025 MB, limit 8,192 MB). Use a larger size, or larger body and face mesh sizes. By default the limit follows this computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_MEMORY_LIMIT_MB changes it.');
 // without the counts (an older server): as before
 assert.equal(K.cadRefusal({code:'CAD_MESH_LIMIT',params:{reason:'memory',estimate:10025,limit:8192}}).en,
  'Solving this model would need more memory than the server allows for one run (about 10,025 MB, limit 8,192 MB). Use a larger size, or larger body and face mesh sizes. By default the limit follows this computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_MEMORY_LIMIT_MB changes it.');
});

test('the count\'s longest wait in the status bar takes in the search for a size',async()=>{
 const T=await import(root+'workspace-cad-task.mjs');
 assert.equal(T.cadTaskLimit('count',0),80);assert.equal(T.cadTaskLimit('replay',0),60);
 // the server's own figure (cad_mesh.SEARCH_S)
 const server=require('node:fs').readFileSync(require('node:path').join(__dirname,'../../packages/simcase/src/simcase/studio/cad_mesh.py'),'utf8');
 assert.ok(server.includes(`SEARCH_S = ${T.SEARCH_S}.0`));
 assert.match(T.cadTaskLine('count',{},12.4,T.cadTaskLimit('count',0)).en,/up to 80 s for this model/);
});
