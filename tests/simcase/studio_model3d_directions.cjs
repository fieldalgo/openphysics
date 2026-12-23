// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Material axes, orthotropic records and conductivities of three values on the 3D page
// (workspace-model3d-directions.mjs), registered before the implementation (2026-12-23): H2, an edit changes its own key
// only; H5, a session gives the edited document back; H8, faults in the inputs; and the pages. The document reader's and
// the solver's side is test_studio_directions.py.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let D,M,E,S,T,V,J,O,U;
before(async()=>{[D,M,E,S,T,V,J,O,U]=await Promise.all(['-directions','','-moisture-edit','-session','-structure','-stress','-joule','-modes','-wave'].map(n=>import(`${STATIC}workspace-model3d${n}.mjs`)));});
const freeze=x=>{if(x&&typeof x==='object'){Object.values(x).forEach(freeze);Object.freeze(x);}return x;};
const REGIONS=[{name:'ply_0',material:'cfrp'},{name:'ply_90',material:'cfrp'},{name:'pad',material:'steel'},{name:'gap',material:null,void:true}];
/** A thermal stress model of an orthotropic laminate on steel, with keys the page does not know. */
const laminate=()=>freeze({openphysics:'0.3',name:'laminate',geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',domain:{xmin:0,xmax:1,ymin:0,ymax:1,zmin:0,zmax:1.5},background:{material:null},
  features:[{name:'stack',type:'layers',z0:0,layers:[{name:'a',thickness:0.5,material:'steel',region:'pad'},{name:'b',thickness:0.5,material:'cfrp',region:'ply_0'},{name:'c',thickness:0.5,material:'cfrp',region:'ply_90'}]}]}}},
 materials:{cfrp:{thermal_conductivity:['5 W/(m K)','0.7 W/(m K)','0.7 W/(m K)'],note:'kept',orthotropic:{youngs_modulus:['140 GPa','10 GPa','10 GPa'],poisson_ratio:[0.3,0.3,0.45],
   shear_modulus:['5 GPa','5 GPa','3.4 GPa'],linear_expansion_coefficient:['0.5 ppm/K','30 ppm/K','30 ppm/K']}},
  steel:{thermal_conductivity:'50 W/(m K)',youngs_modulus:'200 GPa',poisson_ratio:0.3,linear_expansion_coefficient:'12 ppm/K',source:'kept'}},
 physics:{heat:{type:'mechanics.thermoelastic3d',prescribed_temperature:{z0:'300 K'},supports:{z0:'fixed'},stress_free_temperature:'400 K',material_axes:{ply_90:{axis_1:[0,1,0],axis_2:[-1,0,0]}},unknown:{kept:1}}},
 study:{type:'single'},mesh:{element_size:'0.5 mm'}});
function changes(a,b,at=''){
 if(a&&b&&typeof a==='object'&&typeof b==='object'&&!Array.isArray(a)&&!Array.isArray(b))
  return [...new Set([...Object.keys(a),...Object.keys(b)])].flatMap(k=>changes(a[k],b[k],at?`${at}.${k}`:k));
 return JSON.stringify(a)===JSON.stringify(b)?[]:[at];
}
const EDITS=()=>[
 [d=>D.setRecordValue(d,'cfrp','youngs_modulus','130, 9, 9 GPa'),['materials.cfrp.orthotropic.youngs_modulus']],
 [d=>D.setRecordValue(d,'cfrp','poisson_ratio','0.28, 0.28, 0.4'),['materials.cfrp.orthotropic.poisson_ratio']],
 [d=>D.setRecordValue(d,'cfrp','shear_modulus','4 GPa, 4000 MPa, 3 GPa'),['materials.cfrp.orthotropic.shear_modulus']],
 [d=>D.setRecordValue(d,'cfrp','linear_expansion_coefficient',''),['materials.cfrp.orthotropic.linear_expansion_coefficient']],
 [d=>D.setOrthotropic(d,'steel',true).doc,['youngs_modulus','poisson_ratio','linear_expansion_coefficient','orthotropic'].map(k=>`materials.steel.${k}`)],
 [d=>D.setOrthotropic(d,'cfrp',false).doc,['materials.cfrp.orthotropic']],
 [d=>D.setAxes(d,'ply_0','1, 1, 0','-1, 1, 0'),['physics.heat.material_axes.ply_0']],
 [d=>D.setTurn(d,'ply_90','45'),['physics.heat.material_axes.ply_90.axis_1','physics.heat.material_axes.ply_90.axis_2']],
 [d=>D.removeAxes(d,'ply_90'),['physics.heat.material_axes']],
 [d=>M.setConductivity(d,'steel','18, 18, 0.35 W/(m K)'),['materials.steel.thermal_conductivity']],
 [d=>M.setConductivity(d,'cfrp','1'),['materials.cfrp.thermal_conductivity']]];

test('H2 and H5: every edit changes its own key, and a session gives the edited document back',()=>{
 const doc=laminate();
 for(const [edit,want] of EDITS()){
  const next=edit(doc);assert.deepEqual(changes(doc,next).sort(),[...want].sort());        // the frozen document is not written to
  assert.deepEqual(S.readModel3dSession(JSON.parse(S.writeModel3dSession(next))).document,next);
 }
 const back=D.removeAxes(D.setTurn(D.removeAxes(doc,'ply_90'),'ply_0','90'),'ply_0');assert.equal(back.physics.heat.material_axes,undefined);
});

test('a turn about z: counterclockwise, exact at the multiples of 90',()=>{
 const at=a=>{const x=D.axesFromAngle(a);return [x.axis_1,x.axis_2];};
 for(const [angle,want] of [[0,[[1,0,0],[0,1,0]]],[90,[[0,1,0],[-1,0,0]]],[180,[[-1,0,0],[0,-1,0]]],[270,[[0,-1,0],[1,0,0]]],[-90,[[0,-1,0],[1,0,0]]],[450,[[0,1,0],[-1,0,0]]]]){
  assert.deepEqual(at(angle),want,String(angle));assert.ok(at(angle).flat().every(x=>!Object.is(x,-0)));
 }
 const [one,two]=at(30);assert.ok(Math.abs(one[0]-Math.sqrt(3)/2)<1e-15&&Math.abs(one[1]-0.5)<1e-15&&Math.abs(two[0]+0.5)<1e-15);   // H8: the sign
 for(const a of [30,-45,12.5,90,179.9])assert.ok(Math.abs(D.angleOf(D.axesFromAngle(a))-a)<1e-6,String(a));
 assert.equal(D.angleOf({axis_1:[1,0,0],axis_2:[0,-1,0]}),null);                           // turned over, not about z
 assert.equal(D.angleOf({axis_1:[1,0,0],axis_2:[0,0,1]}),null);
 for(const [raw,words] of [['',/degrees/],['1 rad',/degrees/],['x',/degrees/]])assert.throws(()=>D.setTurn(laminate(),'ply_0',raw),words);
 assert.deepEqual(D.setTurn(laminate(),'ply_0','90°'),D.setTurn(laminate(),'ply_0','90 deg'));
});

test('an isotropic material made orthotropic is the same one; made isotropic again it has no elastic values',()=>{
 const doc=laminate(),{doc:out,notice}=D.setOrthotropic(doc,'steel',true),o=out.materials.steel.orthotropic;assert.equal(notice,null);
 assert.deepEqual(o.youngs_modulus,['200 GPa','200 GPa','200 GPa']);assert.deepEqual(o.poisson_ratio,[0.3,0.3,0.3]);
 for(const g of o.shear_modulus)assert.ok(/ GPa$/.test(g)&&Math.abs(parseFloat(g)-200/2.6)<1e-12);
 assert.deepEqual(o.linear_expansion_coefficient,['12 ppm/K','12 ppm/K','12 ppm/K']);
 const away=D.setOrthotropic(out,'steel',false);assert.deepEqual(away.doc.materials.steel,{thermal_conductivity:'50 W/(m K)',source:'kept'});assert.match(away.notice,/steel is isotropic now.*Undo/);
 assert.throws(()=>D.setOrthotropic(away.doc,'steel',true),/E and ν first/);
 assert.equal(D.setOrthotropic(doc,'cfrp',true).doc,doc);assert.equal(D.setOrthotropic(doc,'steel',false).doc,doc);
 const modes=O.addModes(doc).doc;assert.throws(()=>D.setOrthotropic(modes,'steel',true),/belong to/);
});

test('three conductivities belong to heat and thermal stress',()=>{
 const doc=laminate(),k=raw=>M.setConductivity(doc,'steel',raw).materials.steel.thermal_conductivity;
 assert.deepEqual(k('18, 18, .35 W/(m·K)'),['18 W/(m K)','18 W/(m K)','0.35 W/(m K)']);assert.deepEqual(k('1, 2, 3'),['1 W/(m K)','2 W/(m K)','3 W/(m K)']);assert.equal(k('7'),'7 W/(m K)');
 for(const [raw,words] of [['1, 2',/or three/],['1, 2, 3, 4',/or three/],['1, 0, 3',/between/],['1, 2 K, 3',/unit/],['1,,3',/or three/]])assert.throws(()=>k(raw),words,raw);
 const joule=J.addElectricCurrents({physics:{heat:{type:'thermal.steady3d'}},materials:{a:{}}}).doc;
 assert.throws(()=>M.setConductivity(joule,'a','1, 2, 3'),/one thermal conductivity/);assert.equal(M.setConductivity(joule,'a','1').materials.a.thermal_conductivity,'1 W/(m K)');
});

test('changing the physics leaves nothing the reader refuses, and the axes with what they still turn',()=>{
 const doc=laminate(),to=(edit,regions=REGIONS)=>E.changedPhysics(doc,edit,regions);
 let out=to(V.removeSolidMechanics(doc));                                                  // heat alone: the conductivity is still turned
 assert.equal(out.doc.materials.cfrp.orthotropic,undefined);assert.deepEqual(out.doc.physics.heat.material_axes,doc.physics.heat.material_axes);
 assert.equal(out.doc.materials.cfrp.thermal_conductivity.length,3);assert.match(out.notice,/Orthotropic values removed/);
 out=to(T.addStructure(doc));                                                              // the stiffness is still turned
 assert.deepEqual(Object.values(out.doc.physics)[0].material_axes,doc.physics.heat.material_axes);assert.ok(out.doc.materials.cfrp.orthotropic);
 assert.equal(out.doc.materials.cfrp.thermal_conductivity,undefined);assert.match(out.notice,/Conductivities of three values removed/);
 for(const next of [O.addModes(doc),U.addWave(doc,'moisture.transient3d')]){
  out=to(next);assert.equal(out.doc.materials.cfrp.orthotropic,undefined);assert.equal(Object.values(out.doc.physics)[0].material_axes,undefined);assert.equal(out.doc.materials.steel.thermal_conductivity,'50 W/(m K)');
 }
 const heat=E.changedPhysics(doc,V.removeSolidMechanics(doc)).doc,joule=E.changedPhysics(heat,J.addElectricCurrents(heat));
 assert.equal(joule.doc.materials.cfrp.thermal_conductivity,undefined);assert.equal(joule.doc.physics.heat.material_axes,undefined);
 // one region turned by its record alone, one by its conductivity: only the second keeps its axes in a heat model
 const mixed=JSON.parse(JSON.stringify(doc));mixed.materials.steel.thermal_conductivity=['1 W/(m K)','2 W/(m K)','3 W/(m K)'];mixed.materials.cfrp.thermal_conductivity='1 W/(m K)';
 mixed.physics.heat.material_axes.pad={axis_1:[0,1,0],axis_2:[-1,0,0]};
 assert.deepEqual(Object.keys(E.changedPhysics(mixed,V.removeSolidMechanics(mixed),REGIONS).doc.physics.heat.material_axes),['pad']);
 assert.equal(E.changedPhysics(doc,{doc:{...doc,physics:undefined},notice:null},REGIONS).doc.materials.cfrp.orthotropic.youngs_modulus.length,3);
});

const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'})[c]);
const field=(key,label,value)=>`[${key}|${esc(label)}|${esc(value)}]`;
test('the pages: the record, the switch and the axes of the regions they turn',()=>{
 const doc=laminate(),record=D.recordFields(doc,'cfrp',{field,esc});
 assert.match(record,/data-m3-orthotropic="cfrp" checked/);assert.ok(record.includes('[cfrp:youngs_modulus|cfrp, E1, E2, E3|140 GPa, 10 GPa, 10 GPa]')&&record.includes('[cfrp:poisson_ratio|cfrp, ν12, ν13, ν23|0.3, 0.3, 0.45]'));
 const plain=D.recordFields(doc,'steel',{field,esc});assert.ok(/data-m3-orthotropic="steel">/.test(plain)&&!plain.includes('['));
 const modes=O.addModes(doc).doc;assert.equal(D.recordFields(modes,'steel',{field,esc}),'');assert.match(D.recordFields(modes,'cfrp',{field,esc}),/checked.*make cfrp isotropic/);
 assert.deepEqual(D.turnableRegions(doc,REGIONS),['ply_0','ply_90']);
 const axes=D.axesSection(doc,REGIONS,{esc});assert.match(axes,/data-m3-axes="ply_90"><fieldset><legend>ply_90: turned 90° about z</);assert.match(axes,/data-m3-axes-remove="ply_90"/);
 assert.ok(!axes.includes('value="pad"')&&!axes.includes('value="gap"')&&axes.includes('<option value="ply_0">'));
 assert.ok(!D.axesSection(doc,REGIONS,{esc},'ply_90').includes('ply_0'));
 assert.equal(D.axesSection(modes,REGIONS,{esc}),'');assert.equal(D.axesSection({materials:{}},[],{esc}),'');
 const row=rows=>rows.find(r=>/material$/.test(r.key)).note;assert.match(row(V.stressRows(doc)),/cfrp: orthotropic; ply_90 turned 90° about z$/);
 const heat=E.changedPhysics(doc,V.removeSolidMechanics(doc)).doc,tree=M.treeRows(heat,null).find(r=>r.key==='heat:k');assert.equal(tree.note,'from Materials; cfrp: along the material axes; ply_90 turned 90° about z');
 assert.deepEqual(Object.keys(D.STRINGS.en),Object.keys(D.STRINGS.ko));assert.ok(Object.values(D.STRINGS.ko).every(Boolean));
});
