// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A region name that two regions share (a box named SiO2 beside a layer of SiO2: the engine reads heat_source_density
// SiO2 in both) keeps what each region had when an edit parts them (workspace-model3d.mjs):
// (1) the box renamed: its per-region values (REGION_MAPS) are given to the new name too, with the same value, and
//     the notice says so in English and Korean; the layer keeps SiO2 (solved: 0.540 W before and after, where the
//     rename alone gave 0.396 W);
// (2) the layer's material changed to a new region name: the same split (0.540 W; without it 0.144 W);
// (3) the layer's material changed to another region's name, or void: no split (it would change that region),
//     and the notice says the values no longer reach the layer;
// (4) a value the new name already has stays, and a region string (a conductor's region) is told, not split;
// (5) a name that no other region shares renames as before, with no notice; one Undo restores the document;
// (6) a layer's material change splits only the values that do not belong to the material: material_axes,
//     narrow_ducts and porous_regions stay with the old material and the notice says so (copied to another material
//     the server refused them: porous_regions.gas2 E-CONTRACT, narrow_ducts E-PROPERTY-MISSING, material_axes of an
//     isotropic material E-CONTRACT); a box renamed keeps its material, so there they are split.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let M,H,L;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');H=await import(STATIC+'workspace-model3d-history.mjs');
 L=await import(STATIC+'workspace-model3d-ko.mjs');});
// card 1 with a box named SiO2 (material SiO2) on the oxide, and the heat source on SiO2
const shared=()=>{const d=JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
 d.geometry.components.stack3d.features.push({name:'SiO2',type:'box',xmin:20,xmax:60,ymin:20,ymax:60,zmin:'500 + t_ox',zmax:600,material:'SiO2'});
 d.physics.heat.heat_source_density={SiO2:'1e12 W/m^3'};delete d.mesh.controls;return d;};
const box=d=>d.geometry.components.stack3d.features.findIndex(f=>f.name==='SiO2');
const rename=(d,to)=>M.editField(d,{key:`features[${box(d)}].name`,kind:'name'},to);
const oxide=(d,m)=>M.editField(d,{key:'features[0].layers[1].material',kind:'material'},m);

test('(1) the renamed box keeps its heat source under its new name, the layer under SiO2',()=>{
 const d=shared(),r=rename(d,'pad');
 assert.deepEqual(r.doc.physics.heat.heat_source_density,{SiO2:'1e12 W/m^3',pad:'1e12 W/m^3'});
 assert.equal(r.notice,'SiO2 renamed pad; Undo restores it. heat_source_density of SiO2 now also names pad, with the same value: SiO2 named pad and another region together.');
 assert.equal(L.model3dKorean(r.notice),'SiO2의 이름을 pad(으)로 바꿨습니다. 실행 취소로 복원할 수 있습니다. heat_source_density의 SiO2 값을 pad에도 같은 값으로 주었습니다: SiO2은(는) pad과(와) 다른 영역을 함께 가리켰습니다.');
});

test('(2) the layer moved to a new region name keeps its heat source there',()=>{
 const r=oxide(shared(),'Cu');
 assert.deepEqual(r.doc.physics.heat.heat_source_density,{SiO2:'1e12 W/m^3',Cu:'1e12 W/m^3'});
 assert.equal(r.notice,'stack.oxide is Cu now; Undo restores it. heat_source_density of SiO2 now also names Cu, with the same value: SiO2 named the layer oxide and another region together.');
 assert.match(L.model3dKorean(r.notice),/층 oxide과\(와\) 다른 영역을 함께 가리켰습니다\.$/);
});

test('(3) a layer merged into another region, or made void, takes no split and the notice says so',()=>{
 const si=oxide(shared(),'Si');
 assert.deepEqual(si.doc.physics.heat.heat_source_density,{SiO2:'1e12 W/m^3'});        // Si's own region keeps none
 assert.equal(si.notice,"stack.oxide is Si now; Undo restores it. heat_source_density of SiO2 no longer reaches the layer oxide: Si is another region's name, and giving it those values would change that region.");
 assert.equal(L.model3dKorean(si.notice),'stack.oxide의 재료를 Si(으)로 바꿨습니다. 실행 취소로 복원할 수 있습니다. heat_source_density의 SiO2 값은 이제 층 oxide에 닿지 않습니다: Si은(는) 다른 영역의 이름이라, 그 값을 주면 그 영역이 바뀝니다.');
 const none=oxide(shared(),'');
 assert.equal(none.notice,'stack.oxide is void now; Undo restores it. heat_source_density of SiO2 no longer reaches the layer oxide: a void layer takes none.');
 assert.equal(L.model3dKorean(none.notice),'stack.oxide을(를) 빈 공간(void)으로 바꿨습니다. 실행 취소로 복원할 수 있습니다. heat_source_density의 SiO2 값은 이제 층 oxide에 닿지 않습니다: 빈 층은 받지 않습니다.');
});

test('(4) a value the new name has stays; a region string is told, not split',()=>{
 const d=shared();d.physics.heat.heat_source_density.pad='5e11 W/m^3';
 const r=rename(d,'pad');
 assert.deepEqual(r.doc.physics.heat.heat_source_density,{SiO2:'1e12 W/m^3',pad:'5e11 W/m^3'});
 assert.match(r.notice,/ heat_source_density pad already had a value of pad, kept as it was: pad does not take the values of SiO2\.$/);
 const c=shared();c.physics.heat.conductors={inner:{region:'SiO2'}};
 const t=rename(c,'pad');
 assert.equal(t.doc.physics.heat.conductors.inner.region,'SiO2');
 assert.match(t.notice,/ heat\.conductors\.inner\.region still names SiO2, which no longer holds pad: change it if pad belongs there\.$/);
 assert.match(L.model3dKorean(t.notice),/heat\.conductors\.inner\.region은\(는\) 아직 SiO2을\(를\) 가리키며/);
});

test('(5) a name no other region shares renames as before; one Undo restores the document to the character',()=>{
 const d=shared();d.geometry.components.stack3d.features[0].layers[1].material='Si';   // the box alone is SiO2 now
 const r=rename(d,'pad');
 assert.deepEqual(r.doc.physics.heat.heat_source_density,{pad:'1e12 W/m^3'});assert.equal(r.notice,undefined);
 const e=shared(),before=JSON.stringify(e),h=new H.Model3dHistory(e);
 h.record(rename(e,'pad').doc);h.undo();assert.equal(h.text,before);assert.equal(JSON.stringify(e),before);
});

test("(6) a material change leaves the material's own values with the old material; a rename splits them",()=>{
 const d=shared(),e=d.physics.heat;
 e.material_axes={SiO2:{one:[1,0,0],two:[0,1,0]}};e.narrow_ducts={SiO2:{cross_section:'slit',size:'10 um'}};e.porous_regions={SiO2:{gas:'air'}};
 const r=oxide(d,'Cu'),o=r.doc.physics.heat;
 assert.deepEqual(o.heat_source_density,{SiO2:'1e12 W/m^3',Cu:'1e12 W/m^3'});
 for(const k of ['material_axes','narrow_ducts','porous_regions'])assert.deepEqual(Object.keys(o[k]),['SiO2'],k);
 assert.match(r.notice,/ material_axes, narrow_ducts and porous_regions of SiO2 belong to SiO2's material and no longer reach the layer oxide, which is Cu now\.$/);
 assert.match(L.model3dKorean(r.notice),/material_axes, narrow_ducts, porous_regions의 SiO2 값은 SiO2의 재료에 속하므로, 이제 Cu인 층 oxide에는 닿지 않습니다\.$/);
 const n=rename(d,'pad').doc.physics.heat;                                 // the box keeps SiO2 as its material
 for(const k of ['material_axes','narrow_ducts','porous_regions'])assert.deepEqual(Object.keys(n[k]),['SiO2','pad'],k);
});
