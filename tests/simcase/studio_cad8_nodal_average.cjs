// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Why a von Mises map's top colour is below the table's largest value: the table gives the largest tetrahedron mean,
// the colours average the tetrahedra around each surface node (version 11 section 8). On NIST CTC-01 (AP203 rd) the
// walk's map topped at 16.18 MPa while the table said 40.12 MPa. The record here is the server's (one body under
// tension and two separated bodies, cad_structure_records.json); the map's top is taken from its own surface.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const records=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_structure_records.json'),'utf8')).records,record=records.structural_tension;
let S;
test.before(async()=>{S=await import(root+'workspace-cad-structure-results.mjs');});

test('a map whose top is below the table\'s largest says why, with both values; one that reaches it says nothing',()=>{
 const v=S.structureValues(record),peak=Math.max(...Object.values(v.bodies).map(b=>b.max_von_mises_pa));
 const top=S.structureSurface(record,'von_mises').temperature_max.value;
 assert.ok(top<=peak*(1+1e-9),'the nodal average never exceeds the largest tetrahedron mean');
 const below=S.nodalAverageText(record,null,peak/2);
 assert.equal(below.en,`The table's largest von Mises stress, ${S.stressText(peak)}, is one tetrahedron's mean; the colours average the tetrahedra around each surface node, which spreads such a peak, so their top is lower (${S.stressText(peak/2)}).`);
 assert.match(below.ko,/^표의 최대 폰 미제스 응력 .+은\(는\) 사면체 하나의 평균입니다\./);
 assert.equal(S.nodalAverageText(record,null,peak),null);
 assert.equal(S.nodalAverageText(record,null,NaN),null);
 // the bodies shown: a body left out does not set the table's value the note quotes
 const two=records.thermo_separated_overlap,w=S.structureValues(two);
 const [a,b]=Object.keys(w.bodies),lower=w.bodies[a].max_von_mises_pa<=w.bodies[b].max_von_mises_pa?a:b,higher=lower===a?b:a;
 const shownOnly=S.nodalAverageText(two,[lower],w.bodies[lower].max_von_mises_pa/2)?.en??'';
 assert.ok(shownOnly.includes(S.stressText(w.bodies[lower].max_von_mises_pa)),shownOnly);
 if(w.bodies[higher].max_von_mises_pa>w.bodies[lower].max_von_mises_pa)assert.ok(!shownOnly.includes(S.stressText(w.bodies[higher].max_von_mises_pa)));
});
