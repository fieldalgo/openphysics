// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A page keeps what the document says: applying a form in which nothing was changed is no edit, and a value is edited in
// the unit it is written in. Every page and every kind is pressed in a browser by tools/studio_browser/apply_browser.mjs.
const test=require('node:test');const assert=require('node:assert/strict');const fs=require('node:fs');const path=require('node:path');
const DIR='../../packages/simcase/src/simcase/studio/static/workspace-',source=n=>fs.readFileSync(path.join(__dirname,`${DIR}${n}.mjs`),'utf8');
const field=(name,value,drawn=value)=>({name,type:'text',value,defaultValue:drawn});
const options=(name,drawn,selected)=>{const o=['a','b'].map(v=>({defaultSelected:v===drawn,selected:v===selected}));return {name,type:'select-one',options:o,selectedIndex:o.findIndex(x=>x.selected)};};
test('a form is unchanged while every field holds what was drawn',async()=>{
 const {unchangedForm,unchangedFields}=await import(DIR+'form.mjs');
 const box=(checked,drawn)=>({name:'c',type:'checkbox',checked,defaultChecked:drawn}),button={name:'',type:'submit',value:'x',defaultValue:'y'};
 for(const [elements,same] of [[[field('x','2 GHz'),button],true],[[field('x','2 GHz'),field('y','3','2')],false],[[options('s','b','b')],true],[[options('s','b','a')],false],
  [[options('s',null,'a')],true],[[options('s',null,'b')],false],[[box(true,true)],true],[[box(false,true)],false]]){
  assert.equal(unchangedForm({elements}),same);assert.equal(unchangedFields({querySelectorAll:()=>elements}),same);}
});
test('every form that writes over values asks first whether anything was changed',()=>{
 for(const page of ['magnetics2d-view','shell-view','physics2d-flow','physics2d-solids','physics2d-actuation'])
  assert.match(source(page),/f\.onsubmit=ev=>\{ev\.preventDefault\(\);if\(!unchangedForm\(f\)\)fn\(/,page);
 const view=source('model3d-view');for(const form of ['times','win','at','body','f'])assert.ok(view.includes(`unchangedForm(${form})`),form);
 assert.match(source('multiphysics-view'),/if\(JSON\.stringify\(getPath\(path\)\)===JSON\.stringify\(value\)\)\{ctx\.render\(\);return;\}/);
});
test('3D explicit dynamics: a value the document does not have is an empty field with a sample, and setting it empty is no edit',()=>{
 const view=source('model3d-view');
 assert.match(view,/return v===undefined\?'':explicitVectorText\(v\);/);assert.match(view,/bfNow===undefined\?'':explicitVectorText\(/);
 for(const sample of ['1 m/s, 0 m/s, 0 m/s','0 mm, 0 mm, 0 mm','0 N/m^3, 0 N/m^3, -76500 N/m^3'])assert.ok(!view.includes(`undefined?'${sample}'`),sample);
 assert.match(view,/\['iv','id','bf'\]\.includes\(f\.dataset\.m3ExForm\)&&unchangedForm\(f\)\)return;/);
});
test('3D fields take the unit a value is written in, check its range in SI and keep the text',async()=>{
 const [M,T,S,J]=await Promise.all(['','-transient','-stress','-joule'].map(n=>import(`${DIR}model3d${n}.mjs`)));
 const doc={openphysics:'0.3',geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',domain:{},features:[]}}},materials:{cu:{}},physics:{heat:{type:'joule.steady3d',prescribed_electric_potential:{}}},mesh:{element_size:'1 mm'}};
 assert.equal(M.setFixedTemperature(doc,'z0','-40 degC').physics.heat.prescribed_temperature.z0,'-40 degC');
 assert.equal(M.setFixedTemperature(doc,'z0','300').physics.heat.prescribed_temperature.z0,'300 K');
 assert.throws(()=>M.setFixedTemperature(doc,'z0','-273 degC'),/Fixed temperature must be between 1–2000 K|1.*2000/);
 assert.equal(M.setHeatSource(doc,'die','2 W/mm^3').physics.heat.heat_source_density.die,'2 W/mm^3');
 assert.throws(()=>M.setHeatSource(doc,'die','2 W/um^3'),/1e15/);
 assert.equal(J.setPotential(doc,'z0','5 mV').physics.heat.prescribed_electric_potential.z0,'5 mV');
 assert.equal(J.setElectricalConductivity(doc,'cu','58 MS/m').materials.cu.electrical_conductivity,'58 MS/m');
 assert.equal(S.setExpansionCoefficient(doc,'cu','17 um/(m K)').materials.cu.linear_expansion_coefficient,'17 um/(m K)');
 const heat={...doc,physics:{heat:{type:'thermal.transient3d'}}};
 assert.equal(T.setInitialTemperature(heat,'25 degC').physics.heat.initial_temperature,'25 degC');
 assert.equal(T.setHeatCapacity(heat,'cu','3.45 J/(cm^3 K)').materials.cu.volumetric_heat_capacity,'3.45 J/(cm^3 K)');
 assert.throws(()=>T.setHeatCapacity(heat,'cu','3.45 J/(m^3 K)'),/3\.45 J\/\(m³ K\); Studio takes/);
 const size=M.parseLength('0.5 cm','mm',{positive:true,meshSize:true});assert.deepEqual(size,{value:'0.5 cm',si:0.005});
 assert.equal(M.parseLength('0.5 cm','mm').problem,'cm is not a length unit (m, mm, um, nm).');       // the geometry takes four
});
test('times that are not equal steps stand in the list; a page shows them and Set times keeps them',async()=>{
 const T=await import(DIR+'model3d-transient.mjs'),doc=(unit,values)=>({physics:{heat:{type:'thermal.transient3d'}},study:{type:'transient',time:{unit,values}}});
 assert.equal(T.unevenTimesText(doc('min',[0,2,10])),'0 min, 2 min, 10 min');
 assert.deepEqual(T.timesOf(T.setTimesList(doc('min',[0,2,10]),'0 min, 2 min, 10 min')),[0,120,600]);
 for(const even of [[0,1,2,3],[0,0.1,0.2,0.30000000000000004],[1,2],[]])assert.equal(T.unevenTimesText(doc('ms',even)),'');
});
test('2D flow shows vectors written as {unit, values}, and an edit of one component keeps the other',async()=>{
 const F=await import(DIR+'physics2d-flow.mjs');
 const doc={geometry:{components:{c:{dimension:'2d'}}},materials:{},physics:{flow:{type:F.STOKES,prescribed_velocity:{left:{unit:'mm/s',values:[1,0]}},traction:{right:{unit:'GPa',values:[0,2]}},body_force_density:{unit:'kN/m^3',values:[0,-9.8]}}},mesh:{element_size:'500 um'}};
 assert.deepEqual(F.conditionOf(doc,'left').value,['1 mm/s','0 mm/s']);assert.deepEqual(F.conditionOf(doc,'right').value,['0 GPa','2 GPa']);
 assert.ok(F.treeRows(doc).some(([k,,t])=>k==='body_force'&&t==='(0 kN/m^3, -9.8 kN/m^3)'));
 assert.deepEqual(F.setBoundary(doc,'right',{condition:'traction',value:['0 GPa','3 GPa']}).physics.flow.traction.right,['0 GPa','3 GPa']);
 assert.equal(F.setElementSize(doc,'400 um').mesh.element_size,'400 um');
});
test('a coil page takes a temperature below 0 degC and refuses one below absolute zero',async()=>{
 const V=await import(DIR+'model3d-wave.mjs');
 const doc={openphysics:'0.3',geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',domain:{},features:[]}}},materials:{},physics:{h:{type:'em.induction_heating3d'}}};
 const set=raw=>V.setCondition(doc,'prescribed_temperature','z0',raw);
 assert.equal(Object.values(set('-20 degC').physics)[0].prescribed_temperature.z0,'-20 degC');
 assert.throws(()=>set('-300 degC'),/above absolute zero/);
});
