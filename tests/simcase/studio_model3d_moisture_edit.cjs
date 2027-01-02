// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The inputs of the 3D page's moisture kinds (workspace-model3d-moisture-edit.mjs), registered before the
// implementation (2026-12-23): E2, an edit changes its own key only; E4, a session gives the edited document back;
// E5, a run is not of an edited model; and the pages. The document reader's side is test_studio_moisture_editing.py.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let E,Q,V,S,M,T,N,D;
before(async()=>{[E,Q,V,S,M,T,N,D]=await Promise.all(['-moisture-edit','-moisture','-wave','-session','','-structure','-nonlinear','-modes'].map(n=>import(`${STATIC}workspace-model3d${n}.mjs`)));});
const freeze=x=>{if(x&&typeof x==='object'){Object.values(x).forEach(freeze);Object.freeze(x);}return x;};
/** A swelling document with everything a file can give, and keys the page does not know. */
const full=(type='mechanics.hygrothermal3d')=>{
 const stress=type==='mechanics.hygrothermal3d';
 return freeze({openphysics:'0.3',name:'package',geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',domain:{xmin:0,xmax:1,ymin:0,ymax:1,zmin:0,zmax:1},background:{material:null},
   features:[{name:'stack',type:'layers',z0:0,layers:[{name:'die',thickness:0.5,material:'die'},{name:'ply',thickness:0.25,material:'cfrp'},{name:'emc',thickness:0.25,material:'emc'}]}]}}},
  materials:{die:{impermeable:true,youngs_modulus:'169 GPa',poisson_ratio:0.28},
   cfrp:{diffusion_coefficient:'1e-12 m^2/s',saturated_moisture_concentration:'4 kg/m^3',hygroscopic_expansion_coefficient:'2e-4 m^3/kg',orthotropic:{youngs_modulus:['140 GPa','10 GPa','10 GPa']}},
   emc:{diffusion_coefficient:'2e-12 m^2/s',saturated_moisture_concentration:'5 kg/m^3',hygroscopic_expansion_coefficient:'3e-4 m^3/kg',youngs_modulus:'24 GPa',poisson_ratio:0.3,note:'kept'}},
  physics:{soak:{type,initial_relative_humidity:'10 %',prescribed_relative_humidity:{z1:'85 %',x1:0.05},
   ...(stress?{supports:{z0:'fixed',left:'roller'},stress_free_relative_humidity:0.1,temperature:'358 K',stress_free_temperature:'448 K',element_order:2,
    material_axes:{ply:{axis_1:[0,1,0],axis_2:[-1,0,0]}}}:{}),unknown_key:{kept:[1,2]}}},
  study:{type:'transient',time:{unit:'h',values:[0,24,48],maximum_step:'1 h',other:'kept'},extra:1},mesh:{element_size:'1 mm'}});
};
/** The paths at which two documents differ. */
function changes(a,b,at=''){
 if(a&&b&&typeof a==='object'&&typeof b==='object'&&!Array.isArray(a)&&!Array.isArray(b))
  return [...new Set([...Object.keys(a),...Object.keys(b)])].flatMap(k=>changes(a[k],b[k],at?`${at}.${k}`:k));
 return JSON.stringify(a)===JSON.stringify(b)?[]:[at];
}

test('E2: every field changes its own key and nothing else',()=>{
 const doc=full(),p='physics.soak.',m='materials.emc.';
 const edits=[
  [()=>E.setMoistureField(doc,'initial','20 %'),[p+'initial_relative_humidity']],
  [()=>E.setMoistureField(doc,'humidity:z1','60 %'),[p+'prescribed_relative_humidity.z1']],
  [()=>E.setHumidity(doc,'y0','0.5'),[p+'prescribed_relative_humidity.y0']],
  [()=>E.setMoistureField(doc,'humidity:x1',''),[p+'prescribed_relative_humidity.x1']],
  [()=>E.setMoistureField(doc,'support:left','fixed'),[p+'supports.left']],
  [()=>E.setMoistureSupport(doc,'y1','roller'),[p+'supports.y1']],
  [()=>E.setMoistureField(doc,'support:left',''),[p+'supports.left']],
  [()=>E.setMoistureField(doc,'sfrh','30 %'),[p+'stress_free_relative_humidity']],
  [()=>E.setMoistureField(doc,'sfrh',''),[p+'stress_free_relative_humidity']],
  [()=>E.setMoistureField(doc,'order','1'),[p+'element_order']],
  [()=>E.setTemperatures(doc,'85 °C','175 degC'),[p+'temperature',p+'stress_free_temperature']],
  [()=>E.setTemperatures(doc,'',''),[p+'temperature',p+'stress_free_temperature']],
  [()=>E.setMoistureField(doc,'mat:emc:diffusion_coefficient','3e-8 cm²/s'),[m+'diffusion_coefficient']],
  [()=>E.setMoistureField(doc,'mat:emc:saturated_moisture_concentration','6 kg/m^3'),[m+'saturated_moisture_concentration']],
  [()=>E.setMoistureField(doc,'mat:emc:hygroscopic_expansion_coefficient','1e-4 m^3/kg'),[m+'hygroscopic_expansion_coefficient']],
  [()=>E.setMoistureField(doc,'mat:emc:youngs_modulus','20 GPa'),[m+'youngs_modulus']],
  [()=>E.setMoistureField(doc,'mat:emc:poisson_ratio','0.35'),[m+'poisson_ratio']],
  [()=>E.setMoistureField(doc,'mat:emc:linear_expansion_coefficient','10 ppm/K'),[m+'linear_expansion_coefficient']],
  [()=>E.setMoistureField(doc,'mat:cfrp:diffusion_coefficient','3e-12 m^2/s'),['materials.cfrp.diffusion_coefficient']],
  [()=>E.setMoistureField(doc,'mat:emc:diffusion_coefficient','3e-12, 2e-12, 1e-12 m^2/s'),[m+'diffusion_coefficient']],
  [()=>E.setMoistureField(doc,'axes:ply',''),[p+'material_axes']],
  [()=>E.setImpermeable(doc,'die',false).doc,['materials.die.impermeable']],
  [()=>E.setStoredRange(doc,'0 h','96 h','4'),['study.time.values']],
  [()=>E.setStoredList(doc,'0, 60, 120 min'),['study.time.unit','study.time.values']],
  [()=>E.setMoistureField(doc,'step','30 min'),['study.time.maximum_step']],
  [()=>E.setMoistureField(doc,'step',''),['study.time.maximum_step']]];
 for(const [edit,want] of edits)assert.deepEqual(changes(doc,edit()),want,want.join());   // the frozen document is not written to
});

test('impermeable removes the values the reader refuses with it, and says so',()=>{
 const doc=full(),{doc:out,notice}=E.setImpermeable(doc,'emc',true);
 assert.deepEqual(out.materials.emc,{youngs_modulus:'24 GPa',poisson_ratio:0.3,note:'kept',impermeable:true});
 assert.match(notice,/^emc takes up no moisture now; its D, C_sat and β were removed\. Undo restores them\.$/);
 assert.equal(E.setImpermeable(E.setImpermeable(doc,'die',false).doc,'die',true).notice,null);
 assert.throws(()=>E.setMoistureField(out,'mat:emc:diffusion_coefficient','1e-12 m^2/s'),/takes up no moisture/);
 assert.throws(()=>E.setMoistureField(doc,'mat:cfrp:youngs_modulus','1 GPa'),/orthotropic; it takes three values each/);
 assert.deepEqual(E.materialFields(out,'emc'),['youngs_modulus','poisson_ratio','linear_expansion_coefficient']);
 assert.deepEqual(E.materialFields(doc,'cfrp'),[...E.MOISTURE_KEYS]);
 assert.deepEqual(E.materialFields(full('moisture.transient3d'),'emc'),E.MOISTURE_KEYS.slice(0,2));
});

test('F10: a diffusion coefficient along three material axes',()=>{
 const doc=full(),set=raw=>E.setMoistureField(doc,'mat:cfrp:diffusion_coefficient',raw).materials.cfrp.diffusion_coefficient;
 assert.deepEqual(set('8e-12, 4e-12, 1e-12 m^2/s'),['8e-12 m^2/s','4e-12 m^2/s','1e-12 m^2/s']);
 assert.deepEqual(set('8e-8 cm²/s, 4e-12 m^2/s, 1e-12 m^2/s'),['8e-8 cm^2/s','4e-12 m^2/s','1e-12 m^2/s']);
 for(const [raw,words] of [['8e-12, 4e-12 m^2/s',/or three/],['1, 2, 3, 4 m^2/s',/or three/],['8e-12,, 1e-12 m^2/s',/or three/],['8e-12, 0, 1e-12 m^2/s',/above zero/],['1, 2, 3',/unit/],['1 m^2/s, 2, 3',/unit/]])assert.throws(()=>set(raw),words,raw);
 const turned=E.setMoistureField(doc,'mat:cfrp:diffusion_coefficient','8e-12, 4e-12, 1e-12 m^2/s');
 const rows=Object.fromEntries(V.waveRows(turned).map(r=>[r.key,r]));
 assert.match(rows['wave:material'].note,/cfrp D \(8e-12 m\^2\/s, 4e-12 m\^2\/s, 1e-12 m\^2\/s\)/);
 assert.ok(E.moisturePage(turned,'materials',options()).includes('|8e-12 m^2/s, 4e-12 m^2/s, 1e-12 m^2/s]'));
 // the axes turn the diffusion too: they stay with the moisture alone, and without a D of three values they go
 const less=V.addWave(turned,Q.MOISTURE).doc;assert.deepEqual(less.physics.soak.material_axes,doc.physics.soak.material_axes);
 assert.equal(V.waveRows(less).filter(r=>r.key==='wave:axes:ply').length,1);
 assert.equal(E.moisturePage(less,'wave:axes:ply',options({axes:r=>`axes of ${r}`})),'axes of ply');
 assert.equal(V.addWave(doc,Q.MOISTURE).doc.physics.soak.material_axes,undefined);
 assert.throws(()=>E.setMoistureField(doc,'axes:ply','1, 0, 0'),/Not a moisture field/);
});

test('a held humidity above the initial one is uptake, below it drying',()=>{
 assert.deepEqual([['10 %','85 %'],['85 %','10 %'],[0.1,'10 %'],['85 %',0],[0,1],[{},1]].map(([a,b])=>E.exposure(a,b)),['uptake','drying','same','drying','uptake',null]);
 const page=E.moisturePage(full(),'wave',options());
 assert.match(page,/data-m3-exposure="z1">z1: takes up moisture</);assert.match(page,/data-m3-exposure="x1">x1: dries</);
});

test('times: days become hours, a time without a unit takes the next one, the limits',()=>{
 const doc=full('moisture.transient3d'),time=d=>[d.study.time.unit,d.study.time.values,d.study.time.maximum_step];
 assert.deepEqual(time(E.setStoredRange(doc,'0','7 d','7')),['h',[0,24,48,72,96,120,144,168],'1 h']);
 assert.deepEqual(time(E.setStoredList(doc,'0 s, 30 min, 2 h')),['h',[0,0.5,2],'1 h']);
 assert.deepEqual(time(E.setLongestStep(doc,'0.5 d')),['h',[0,24,48],'12 h']);
 assert.equal(E.setStoredRange(doc,'0 s','199 s','199').study.time.values.length,200);
 for(const [f,words] of [[()=>E.setStoredRange(doc,'0 s','200 s','200'),/201 times; at most 200/],[()=>E.setStoredList(doc,'0, 1'),/unit/],[()=>E.setStoredList(doc,'0 h,, 1 h'),/separated by commas/],
  [()=>E.setLongestStep(doc,'0 h'),/above zero/],[()=>E.setLongestStep(doc,'5'),/unit/]])assert.throws(f,words);
 const bare={...doc,study:undefined};assert.throws(()=>E.setLongestStep(JSON.parse(JSON.stringify(bare)),'1 h'),/stored times first/);
 assert.deepEqual(E.setStoredList(JSON.parse(JSON.stringify(bare)),'0, 1 h').study,{type:'transient',time:{unit:'h',values:[0,1]}});
});

test('a number typed as .5 or 5. is written as the document reader takes it',()=>{
 for(const [typed,want] of [['.5','0.5'],['5.','5']]){
  const doc=full(),set=(key,raw)=>E.setMoistureField(doc,key,raw);
  assert.equal(set('initial',`${typed} %`).physics.soak.initial_relative_humidity,`${want} %`);
  assert.equal(set('humidity:z1',`${typed} %`).physics.soak.prescribed_relative_humidity.z1,`${want} %`);
  assert.equal(set('mat:emc:diffusion_coefficient',`${typed} m^2/s`).materials.emc.diffusion_coefficient,`${want} m^2/s`);
  assert.equal(set('step',`${typed} h`).study.time.maximum_step,`${want} h`);
 }
});

test('the kinds are added, exchanged and left without values the next kind refuses',()=>{
 const blank={openphysics:'0.3',geometry:full().geometry},added=V.addWave(blank,Q.MOISTURE);
 assert.deepEqual(added,{doc:{...blank,physics:{moisture:{type:Q.MOISTURE,initial_relative_humidity:'0 %'}}},notice:null});
 assert.deepEqual(V.waveRows(added.doc).filter(r=>r.problem).map(r=>r.key),['wave','wave:material','wave:study']);
 const doc=full(),less=V.addWave(doc,Q.MOISTURE),more=V.addWave(less.doc,Q.HYGROTHERMAL);
 assert.deepEqual(less.doc.physics.soak,{type:Q.MOISTURE,initial_relative_humidity:'10 %',prescribed_relative_humidity:{z1:'85 %',x1:0.05}});
 assert.match(less.notice,/Undo restores/);assert.equal(more.notice,null);assert.deepEqual(more.doc.physics.soak,{...less.doc.physics.soak,type:Q.HYGROTHERMAL});
 assert.equal(E.leaveMoisture(doc,less).doc,less.doc);                                     // still a moisture kind: nothing else goes
 // acoustic modes on these solids is refused before the document changes (it meshes fluids only), so it leaves nothing
 assert.throws(()=>V.addWave(doc,V.AMODES),/Acoustic modes \(3D\) meshes fluids only/);
 for(const next of [V.removeWave,T.addStructure,N.addContact]){
  const {doc:out,notice}=E.leaveMoisture(doc,next(doc));
  assert.equal(out.study,undefined);assert.deepEqual(out.materials,{die:{youngs_modulus:'169 GPa',poisson_ratio:0.28},cfrp:{orthotropic:{youngs_modulus:['140 GPa','10 GPa','10 GPa']}},
   emc:{youngs_modulus:'24 GPa',poisson_ratio:0.3,note:'kept'}});assert.match(notice,/Moisture material values and the stored times removed/);
 }
 const other={doc:{physics:{}},notice:'x'};assert.equal(E.leaveMoisture({...blank,physics:{s:{type:'mechanics.elasticity3d'}}},other),other);
});

test('a kind that reads no orthotropic record takes a model without one, and without axes that turn nothing',()=>{
 const doc=full(),moist=E.changedPhysics(doc,V.addWave(doc,Q.MOISTURE));                    // found in review: only the file could mend it
 assert.equal(moist.doc.materials.cfrp.orthotropic,undefined);assert.equal(moist.doc.physics.soak.material_axes,undefined);
 assert.equal(moist.doc.materials.cfrp.diffusion_coefficient,'1e-12 m^2/s');assert.match(moist.notice,/Orthotropic values removed/);
 assert.ok(doc.materials.cfrp.orthotropic);
 const turned=E.setMoistureField(doc,'mat:cfrp:diffusion_coefficient','3, 2, 1 m^2/s'),kept=E.changedPhysics(turned,V.addWave(turned,Q.MOISTURE)).doc;
 assert.deepEqual(kept.physics.soak.material_axes,doc.physics.soak.material_axes);assert.equal(kept.materials.cfrp.orthotropic,undefined);
 assert.ok(E.changedPhysics(doc,T.addStructure(doc)).doc.materials.cfrp.orthotropic);       // Structure reads it
 assert.equal(E.changedPhysics(doc,D.addModes(doc)).doc.materials.cfrp.orthotropic,undefined);
 assert.ok(E.changedPhysics(doc,V.removeWave(doc)).doc.materials.cfrp.orthotropic);         // no physics yet: kept
 const plain=V.addWave({openphysics:'0.3',geometry:doc.geometry},Q.MOISTURE);assert.equal(E.changedPhysics({},plain),plain);
});

test('E4 and E5: a session gives the edited document back, and a run is not of an edited model',()=>{
 const doc=full(),text=S.writeModel3dSession(doc);assert.deepEqual(S.readModel3dSession(JSON.parse(text)).document,doc);
 const run={result:Q.HYGROTHERMAL_RECORD,document:doc};assert.equal(M.keptRunFor(doc,[run]),0);
 for(const [key,raw] of [['initial','20 %'],['humidity:z1','60 %'],['mat:emc:diffusion_coefficient','3e-12 m^2/s'],['step','2 h']]){
  const next=E.setMoistureField(doc,key,raw),written=S.writeModel3dSession(next);
  assert.equal(M.keptRunFor(next,[run]),-1,key);assert.deepEqual(S.readModel3dSession(JSON.parse(written)).document,next);
 }
 assert.equal(M.keptRunFor(E.setStoredList(doc,'0, 24 h'),[run]),-1);
 assert.equal(M.keptRunFor(E.setMoistureField(E.setMoistureField(doc,'initial','20 %'),'initial','10 %'),[run]),0);
});

const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'})[c]);
const options=(extra={})=>({field:(key,label,value)=>`[${key}|${esc(label)}|${esc(value)}]`,esc,words:Q.STRINGS.en,axes:r=>`the material axes of ${r}`,...extra});
test('the pages: a field for every value, the inputs of a record beside them, the warnings beside the times',()=>{
 const doc=full(),page=(node,extra)=>E.moisturePage(doc,node,options(extra));
 for(const key of ['initial','humidity:z1','humidity:x1','sfrh','order'])assert.ok(page('wave').includes(`[${key}|`),key);
 for(const row of V.waveRows(doc))assert.ok(page(row.key).length>20,row.key);               // every tree node has a page
 assert.ok(page('wave').includes('data-m3-wave="moisture.transient3d"')&&E.moisturePage(full('moisture.transient3d'),'wave',options()).includes('data-m3-wave="mechanics.hygrothermal3d"'));
 const materials=page('wave:material');
 assert.equal(materials,page('materials'));assert.ok(materials.includes('data-m3-moisture-impermeable="die" checked'));
 assert.ok(materials.includes('[mat:emc:diffusion_coefficient|emc, diffusion coefficient D (one value, or three along the material axes)|2e-12 m^2/s]')&&!materials.includes('[mat:cfrp:youngs_modulus')&&!materials.includes('[mat:die:diffusion'));
 assert.match(page('wave:material',{record:n=>`record of ${n};`,axes:r=>`axes ${r}`}),/record of cfrp;<\/fieldset>.*axes null$/);
 assert.match(page('study',{warnings:['W-STEP-UNBOUNDED: give <1 h']}),/data-m3-moisture-warning>W-STEP-UNBOUNDED: give &lt;1 h</);
 assert.ok(page('study').includes('name="list" value="0, 24, 48 h"'));   // an uneven list is not lost to the range's steps
 assert.ok(page('study').includes('[step|')&&page('wave:study')===page('study'));
 assert.equal(E.moisturePage({physics:{s:{type:'thermal.steady3d'}}},'wave',options()),null);
 assert.ok(!E.moisturePage(full('moisture.transient3d'),'wave',options()).includes('support'));
 assert.deepEqual(Object.keys(E.STRINGS.en),Object.keys(E.STRINGS.ko));assert.ok(Object.values(E.STRINGS.ko).every(Boolean));
});
