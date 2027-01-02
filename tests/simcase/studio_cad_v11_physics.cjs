// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 11 editing (docs/packages/simcase/cad_document_v11.md sections 3-7 and 10):
// elastic material properties, structural conditions as a category of their own, structural and
// thermo-structural studies, and the part of a document a structural run reads, as operations of
// Studio's workspace-cad-physics.mjs and workspace-cad-heat-record.mjs. Each operation leaves its
// input unchanged, returns its input when it changes nothing, writes keys in the writers' order and is
// checked by the reader.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,P,D,R;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
 D=await import(root+'workspace-cad-document.mjs');R=await import(root+'workspace-cad-heat-record.mjs');
});
const text=doc=>JSON.stringify(doc);
const refused=(fn,code,path,params)=>assert.throws(fn,e=>{
 assert.ok(e instanceof S.CadDocumentError,e.message);
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path,params});return true;});
/** The bracket of cad_document_v11.md section 1, as the page writes it. */
function bracket(){
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v11.md'),'utf8');
 return S.readCadDocument(JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]));
}
const P3='body3/extrude2/sketch1/';
const end=P3+'end',start=P3+'start',left=P3+'side/left',right=P3+'side/right',top=P3+'side/top',bottom=P3+'side/bottom';

test('elastic properties are set and cleared after the version 10 ones, in the writers\' key order',()=>{
 const doc=bracket(),before=text(doc);
 const bare=S.CAD_ELASTIC_PROPERTIES.reduce((d,k)=>P.setMaterialProperty(d,'mat4',k,null),doc);
 assert.equal(text(doc),before,'the input is unchanged');
 assert.deepEqual(bare.materials[0],{id:'mat4',name:'Aluminium',thermal_conductivity:167,density:2700,specific_heat:896});
 // set out of order, written in order, after the version 10 properties
 let back=P.setMaterialProperty(bare,'mat4','thermal_expansion',2.31e-5);
 back=P.setMaterialProperty(P.setMaterialProperty(back,'mat4','young_modulus',6.9e10),'mat4','electrical_conductivity',3.5e7);
 assert.deepEqual(Object.keys(back.materials[0]),['id','name','thermal_conductivity','density','specific_heat',
  'electrical_conductivity','young_modulus','thermal_expansion']);
 assert.equal(P.setMaterialProperty(doc,'mat4','poisson_ratio',0.33),doc,'an unchanged value records nothing');
 refused(()=>P.setMaterialProperty(doc,'mat4','poisson_ratio',0.5),'CAD_RANGE','/materials/0/poisson_ratio',undefined);
 refused(()=>P.setMaterialProperty(doc,'mat4','young_modulus',0),'CAD_RANGE','/materials/0/young_modulus',undefined);
 refused(()=>P.setMaterialProperty(doc,'mat4','ultimate_strength',3.1e8),'CAD_SCHEMA','',{key:'ultimate_strength'});
 // a unit change leaves SI values alone
 assert.deepEqual(D.changeCadUnit(doc,'m').materials,doc.materials);
});

test('structural conditions are a category of their own; a displacement writes the components given',()=>{
 const doc=bracket(),before=text(doc);
 assert.deepEqual(['fixed','displacement','symmetry','pressure','force'].map(S.conditionCategory),Array(5).fill('structural'));
 // a new displacement with one component: undefined and null components are not written
 const one=P.applyCondition(doc,[end],'displacement',{dy:-0.5,dx:undefined,dz:null});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.deepEqual(one.conditions.at(-1),{id:'bc14',kind:'displacement',dy:-0.5,faces:[end],unresolved:[]});
 assert.equal(one.next_id,15);
 // the whole condition takes the new components, in the order dx, dy, dz; the old ones are not kept
 const two=P.applyCondition(one,[end],'displacement',{dz:0,dx:1});
 assert.deepEqual(two.conditions.at(-1),{id:'bc14',kind:'displacement',dx:1,dz:0,faces:[end],unresolved:[]});
 assert.equal(P.applyCondition(two,[end],'displacement',{dx:1,dz:0}),two,'the same components record nothing');
 // extending a condition keeps its ID and takes the value
 const wider=P.applyCondition(one,[end,bottom],'displacement',{dy:-0.5});
 assert.deepEqual(wider.conditions.at(-1),{id:'bc14',kind:'displacement',dy:-0.5,faces:[end,bottom],unresolved:[]});
 refused(()=>P.applyCondition(doc,[end],'displacement',{}),'CAD_SCHEMA','/conditions/5',undefined);
 refused(()=>P.applyCondition(doc,[end],'displacement',{dw:1}),'CAD_SCHEMA','',{key:'dw'});
 refused(()=>P.applyCondition(doc,[end],'pressure',{pa:2e10}),'CAD_RANGE','/conditions/5/pa',undefined);
 // a face held by a support of another kind: applying is refused, replacing moves it; the thermal
 // condition on the same face is another category and stays
 refused(()=>P.applyCondition(doc,[left],'pressure',{pa:1e5}),'CAD_CONDITION_OVERLAP','',{face:left,condition:'bc5',kind:'fixed'});
 const replaced=P.replaceCondition(doc,[left],'pressure',{pa:1e5});
 assert.deepEqual(P.cadOperationNotice(replaced),{left:['bc5']});
 assert.deepEqual(replaced.conditions.map(c=>c.id),['bc6','bc7','bc8','bc9','bc14']);
 assert.deepEqual(replaced.conditions.at(-1),{id:'bc14',kind:'pressure',pa:1e5,faces:[left],unresolved:[]});
 // a face may carry one thermal, one electric, one structural and one mesh size condition
 let all=P.applyCondition(doc,[left],'potential',{volts:1});
 all=P.applyCondition(all,[left],'mesh_size',{size:1});
 assert.deepEqual(all.conditions.filter(c=>c.faces.includes(left)).map(c=>c.kind),['fixed','fixed_temperature','potential','mesh_size']);
 // removing names a category: the support goes, the fixed temperature stays
 const off=P.removeConditionFaces(doc,[left],'structural');
 assert.deepEqual(off.conditions.map(c=>c.id),['bc6','bc7','bc8','bc9']);
 assert.deepEqual(P.removeConditionFaces(doc,[left],'thermal').conditions.map(c=>c.id),['bc5','bc6','bc8','bc9']);
 refused(()=>P.removeConditionFaces(doc,[left],'mechanical'),'CAD_SCHEMA','',{category:'mechanical'});
});

test('a unit change scales prescribed displacements and nothing else of version 11',()=>{
 const doc=P.applyCondition(P.applyCondition(bracket(),[end],'displacement',{dx:0.5,dz:-2}),[bottom],'pressure',{pa:3e5});
 const cm=D.changeCadUnit(doc,'cm');
 assert.deepEqual(cm.conditions.find(c=>c.kind==='displacement'),{id:'bc14',kind:'displacement',dx:0.05,dz:-0.2,faces:[end],unresolved:[]});
 for(const id of ['bc6','bc15'])assert.deepEqual(cm.conditions.find(c=>c.id===id),doc.conditions.find(c=>c.id===id),id);
 assert.deepEqual([cm.materials,cm.studies],[doc.materials,doc.studies]);
 assert.equal(D.changeCadUnit(cm,'mm').conditions.find(c=>c.kind==='displacement').dz,-2);
});

test('structural studies are added and edited; a study a heat names cannot be deleted',()=>{
 const doc=bracket(),before=text(doc);
 // keys in the writers' order whatever the order given
 const added=P.addStudy(doc,{heat:'study12',name:'Second warm-up',reference_kelvin:300,kind:'thermo_structural'});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.equal(added.id,'study14');
 assert.deepEqual(Object.entries(added.doc.studies.at(-1)),
  Object.entries({id:'study14',name:'Second warm-up',kind:'thermo_structural',reference_kelvin:300,heat:'study12'}));
 assert.deepEqual(P.addStudy(doc,{name:'Load',kind:'structural'}).doc.studies.at(-1),{id:'study14',name:'Load',kind:'structural'});
 refused(()=>P.addStudy(doc,{name:'Hot',kind:'thermo_structural'}),'CAD_SCHEMA','/studies/4/reference_kelvin',undefined);
 refused(()=>P.addStudy(doc,{name:'Hot',kind:'thermo_structural',reference_kelvin:300,heat:'study10'}),'CAD_SCHEMA','/studies/4/heat',undefined);
 refused(()=>P.addStudy(doc,{name:'Hot',kind:'thermo_structural',reference_kelvin:300,heat:'study99'}),'CAD_ID_UNKNOWN','/studies/4/heat',undefined);
 // heat is set and cleared; the steady heat of the thermal conditions is the default
 const named=P.editStudy(doc,'study11',{heat:'study12'});
 assert.deepEqual(named.studies[1],{id:'study11',name:'Hot wall',kind:'thermo_structural',reference_kelvin:293.15,heat:'study12'});
 assert.deepEqual(P.editStudy(named,'study11',{heat:null}).studies[1],doc.studies[1]);
 assert.equal(P.editStudy(doc,'study11',{reference_kelvin:293.15}),doc,'an unchanged value records nothing');
 // a kind change keeps id and name and drops what the new kind does not take
 assert.deepEqual(P.editStudy(doc,'study13',{kind:'structural'}).studies[3],{id:'study13',name:'Stress after warm-up',kind:'structural'});
 assert.deepEqual(P.editStudy(doc,'study10',{kind:'thermo_structural',reference_kelvin:300}).studies[0],
  {id:'study10',name:'Tip load',kind:'thermo_structural',reference_kelvin:300});
 refused(()=>P.editStudy(doc,'study10',{kind:'thermo_structural'}),'CAD_SCHEMA','/studies/0/reference_kelvin',undefined);
 refused(()=>P.editStudy(doc,'study12',{reference_kelvin:300}),'CAD_SCHEMA','/studies/2/reference_kelvin',undefined);
 refused(()=>P.editStudy(doc,'study11',{id:'x'}),'CAD_SCHEMA','',{key:'id'});
 // a study a heat names is in use; its dependents are listed in document order
 refused(()=>P.deleteStudy(doc,'study12'),'CAD_FEATURE_IN_USE','/studies/2',{study:'study12',dependents:['study13']});
 refused(()=>P.deleteStudy(named,'study12'),'CAD_FEATURE_IN_USE','/studies/2',{study:'study12',dependents:['study11','study13']});
 // changing a study's kind away from a heat source is refused at the dependent's heat
 refused(()=>P.editStudy(doc,'study12',{kind:'electric'}),'CAD_SCHEMA','/studies/3/heat',undefined);
 const free=P.editStudy(doc,'study13',{heat:null});
 assert.deepEqual(P.deleteStudy(free,'study12').studies.map(x=>x.id),['study10','study11','study13']);
 assert.deepEqual(P.deleteStudy(doc,'study13').studies.map(x=>x.id),['study10','study11','study12']);
});

test('a saved structural run compares only what its study reads',()=>{
 const doc=bracket(),same=(a,b,study)=>assert.equal(text(R.cadRecordView(a,study)),text(R.cadRecordView(b,study)),study);
 const differ=(a,b,study)=>assert.notEqual(text(R.cadRecordView(a,study)),text(R.cadRecordView(b,study)),study);
 const material=(d,k,v)=>P.setMaterialProperty(d,'mat4',k,v);
 // structural: the structural conditions and the elastic properties without thermal expansion
 const view=R.cadRecordView(doc,'study10');
 assert.deepEqual(view.conditions.map(c=>c.id),['bc5','bc6','bc9']);
 assert.deepEqual(view.materials,[{id:'mat4',thermal_conductivity:167,young_modulus:6.9e10,poisson_ratio:0.33}]);
 assert.deepEqual(view.studies,[{id:'study10',kind:'structural'}]);
 same(doc,P.applyCondition(doc,[top],'convection',{coefficient:40,ambient_kelvin:293.15}),'study10');
 same(doc,material(doc,'thermal_expansion',1e-5),'study10');
 same(doc,P.editStudy(doc,'study12',{initial_kelvin:300}),'study10');
 differ(doc,material(doc,'young_modulus',7e10),'study10');
 differ(doc,P.applyCondition(doc,[right],'force',{fx:0,fy:-600,fz:0}),'study10');
 // thermo-structural without heat: also what the steady heat reads (thermal conditions), with
 // thermal expansion; not the transient properties
 const steady=R.cadRecordView(doc,'study11');
 assert.deepEqual(steady.conditions.map(c=>c.id),['bc5','bc6','bc7','bc8','bc9']);
 assert.deepEqual(steady.materials,[{id:'mat4',thermal_conductivity:167,young_modulus:6.9e10,poisson_ratio:0.33,thermal_expansion:2.31e-5}]);
 assert.deepEqual(steady.studies,[{id:'study11',kind:'thermo_structural',reference_kelvin:293.15}]);
 same(doc,material(doc,'density',2800),'study11');
 differ(doc,material(doc,'thermal_expansion',1e-5),'study11');
 differ(doc,P.applyCondition(doc,[top],'convection',{coefficient:40,ambient_kelvin:293.15}),'study11');
 // thermo-structural with heat: the named study is read too, with what it reads
 const warm=R.cadRecordView(doc,'study13');
 assert.deepEqual(warm.studies.map(x=>x.id),['study12','study13']);
 assert.deepEqual(Object.keys(warm.materials[0]),['id','thermal_conductivity','density','specific_heat',...S.CAD_ELASTIC_PROPERTIES]);
 differ(doc,P.editStudy(doc,'study12',{time:{end_s:240,steps:60,save_every:10}}),'study13');
 differ(doc,material(doc,'specific_heat',900),'study13');
 same(doc,P.renameStudy(doc,'study12','Longer warm-up'),'study13');
 same(doc,P.editStudy(doc,'study10',{name:'Other'}),'study13');
 // the heat runs of version 10 do not read the elastic properties or the structural conditions
 for(const study of ['study12',null]){
  same(doc,material(doc,'young_modulus',7e10),study);
  same(doc,P.applyCondition(doc,[right],'force',{fx:0,fy:-600,fz:0}),study);
 }
 // a version 10 document is read as the current version (16) first: a run saved before the upgrade compares as it was
 const {version,...rest}=P.deleteStudy(P.deleteStudy(P.deleteStudy(P.deleteStudy(doc,'study13'),'study11'),'study10'),'study12');
 const v10={...rest,version:10,materials:[{id:'mat4',name:'Aluminium',thermal_conductivity:167,density:2700,specific_heat:896}],
  conditions:rest.conditions.filter(c=>S.conditionCategory(c.kind)!=='structural')};
 const v11=S.readCadDocument(v10);
 same(v10,v11,null);
 assert.equal(v11.version,17);
});

test('a cad-structural-v1 record is read with exactly the fields of section 10',()=>{
 const records=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_structure_records.json'),'utf8')).records;
 const T=records.structural_tension;
 assert.ok(R.isCadStructureType('cad-structural-v1'));assert.ok(!R.isCadStudyType('cad-structural-v1'));
 assert.ok(R.isCadStructuralRecord(T));
 assert.equal(R.isCadStudyRecord(T),false,'not a version 10 study record');
 // the tension bar: the work is F^2 L / (E A); the axial support carries the load
 assert.ok(Math.abs(T.values.load_work_j-1000**2*0.02/(7e10*5e-5))<=1e-12*T.values.load_work_j);
 assert.ok(Math.abs(T.values.reactions_n.bc81[0]+1000)<=1e-9*1000);
 // values only: no field and no surface
 const {field,surface,...rest}=T;
 assert.ok(R.isCadStructuralRecord({...rest,maps:'not kept'}));
 const bad=(change,why)=>{const x=structuredClone(T);change(x);assert.equal(R.isCadStructuralRecord(x),false,why);};
 bad(x=>{x.result='cad-structural-v3';},'another type (v2 is the name of version 13 section 10)');
 bad(x=>{x.colour='red';},'an unknown top-level key');
 bad(x=>{x.versions.analysis_adapter=1;},'the version 10 adapter');
 bad(x=>{delete x.versions.galerkin;},'no solver version');
 bad(x=>{x.document.version=10;},'a version 10 document');
 bad(x=>{x.study='study1';},'a study the document does not hold');
 bad(x=>{x.document.studies[0].kind='electric';},'a study of another kind');
 bad(x=>{delete x.document.materials[0].poisson_ratio;},'a body without its Poisson ratio');
 bad(x=>{delete x.values.reactions_n.bc83;},'a support without its reaction');
 bad(x=>{x.values.reactions_n.bc99=[0,0,0];},'a reaction of no support');
 bad(x=>{x.values.loads_n.bc84[0]=999;},'a force load that is not its condition\'s force');
 bad(x=>{x.values.force_balance_n[0]+=1e-3;},'a balance that is not the sum of its terms');
 bad(x=>{x.values.reactions_n.bc81[0]+=1e-3;x.values.force_balance_n[0]+=1e-3;},'a force balance beyond 10^-9 of the forces');
 bad(x=>{x.values.stress_work_j*=1+1e-6;},'stress work and load work apart');
 bad(x=>{x.values.bodies.body3.strain_energy_j*=1.01;},'a strain energy that is not half the stress work');
 bad(x=>{delete x.values.bodies.body3.strain_energy_j;},'a structural body without its strain energy');
 bad(x=>{x.values.load_time_s=null;},'a load time in a structural study');
 bad(x=>{x.values.overlaps['~body3|body3']={max_overlap_mm:0};},'an overlap of no separated pair');
 bad(x=>{x.values.bodies.body3.min_principal_pa=x.values.bodies.body3.max_principal_pa+1;},'principal stresses out of order');
 const packed=a=>Buffer.from(new Float64Array(a).buffer).toString('base64');
 const f8=b=>{const x=Buffer.from(b,'base64');return Array.from({length:x.length/8},(_,i)=>x.readDoubleLE(8*i));};
 bad(x=>{const p=f8(x.field.principal_stress_pa);[p[0],p[2]]=[p[2],p[0]];x.field.principal_stress_pa=packed(p);},'a tetrahedron\'s principal stresses not decreasing');
 bad(x=>{x.field.von_mises_pa=packed(f8(x.field.von_mises_pa).slice(1));},'a von Mises array one short');
 bad(x=>{delete x.field.displacement_m;},'a field without displacement');
 bad(x=>{x.surface.von_mises_max.value*=1.01;},'a von Mises range that is not the vertex values\' maximum');
 bad(x=>{x.surface.principal_min_min.unit='MPa';},'a range in another unit');
 bad(x=>{x.surface.temperature=x.surface.von_mises;},'a temperature on a structural surface');
 // thermo-structural records: the heat part as version 10 records it, the load at the heat solve's
 // end time, and the values of a uniformly heated plate (dT = 100 K, alpha 2.3e-5 1/K)
 const dT=100,alpha=2.3e-5,E=7e10,nu=0.33,close=(a,b,tol)=>assert.ok(Math.abs(a-b)<=tol*Math.abs(b),a+' vs '+b);
 for(const name of ['thermo_steady_clamped','thermo_steady_free','thermo_transient_free','thermo_separated_overlap'])
  assert.ok(R.isCadStructuralRecord(records[name]),name);
 const free=records.thermo_steady_free.values.structure;
 assert.equal(free.load_time_s,null);
 assert.ok(free.bodies.body3.max_von_mises_pa<=1e-6,'a freely heated plate is stress-free');
 close(free.bodies.body3.max_displacement_mm,alpha*dT*Math.hypot(20,10,5),1e-12);
 // the thermal work scale: the thermal stress E alpha dT / (1 - 2 nu) on the volume strain 3 alpha dT
 close(free.thermal_work_j,1e-6*E*alpha*dT/(1-2*nu)*3*alpha*dT,1e-12);
 assert.ok(Math.abs(free.stress_work_j-free.load_work_j)<=1e-9*free.thermal_work_j);
 const clamped=records.thermo_steady_clamped.values.structure.bodies.body3;
 close(clamped.min_principal_pa,-E*alpha*dT,1e-12);
 close(clamped.max_displacement_mm,alpha*dT*(1+nu)*Math.hypot(10,5),1e-12);
 const warm=records.thermo_transient_free;
 assert.equal(warm.values.structure.load_time_s,2);assert.equal(warm.values.heat.times_s.at(-1),2);
 close(records.thermo_separated_overlap.values.structure.overlaps['~body3|body7'].max_overlap_mm,2*alpha*dT*5,1e-12);
 // a Joule heat study: the record keeps its electric part as version 10's Joule record does; the
 // plate conducts 0.1 V / (L / (sigma A)) = 25 A and makes 2.5 W
 const J=records.thermo_joule_steady;
 assert.ok(R.isCadStructuralRecord(J));
 assert.deepEqual(Object.keys(J.values),['electric','heat','structure']);
 close(J.values.electric.conditions.bc91.a,0.1/(0.02/(1e5*5e-5)),1e-12);
 close(J.values.electric.power_w,0.1**2/(0.02/(1e5*5e-5)),1e-12);
 assert.equal(J.values.structure.load_time_s,null);
 const thermoBad=(name,change,why)=>{const x=structuredClone(records[name]);change(x);assert.equal(R.isCadStructuralRecord(x),false,why);};
 thermoBad('thermo_transient_free',x=>{x.values.structure.load_time_s=1;},'a load time that is not the heat solve\'s end');
 thermoBad('thermo_steady_free',x=>{x.values.structure.load_time_s=0;},'a time on a steady load');
 thermoBad('thermo_steady_free',x=>{delete x.values.structure.thermal_work_j;},'no thermal work scale');
 thermoBad('thermo_steady_free',x=>{x.values.structure.thermal_work_j=0;},'a stress-free run without its thermal scale');
 thermoBad('thermo_steady_free',x=>{x.values.structure.bodies.body3.strain_energy_j=0;},'a strain energy in a thermo-structural study');
 thermoBad('thermo_steady_free',x=>{delete x.document.materials[0].thermal_expansion;},'a body without thermal expansion');
 thermoBad('thermo_steady_free',x=>{delete x.values.heat.balance_w;},'a heat part without its balance');
 thermoBad('thermo_steady_free',x=>{delete x.field.temperature_k;},'no load temperature in the field');
 thermoBad('thermo_joule_steady',x=>{delete x.values.electric;},'a Joule heat study without its electric part');
 thermoBad('thermo_joule_steady',x=>{x.values.electric.power_w*=1.01;},'a Joule power that is not the heat made');
 // separated plates moved rigidly: the work and the reactions are at rounding level, which the
 // relative checks of section 10 refuse for now (section 14, open item); the overlap is recorded
 const S=records.structural_separated_overlap;
 assert.deepEqual(Object.keys(S.values.overlaps),['~body3|body7']);
 assert.ok(Math.abs(S.values.overlaps['~body3|body7'].max_overlap_mm-0.001)<=1e-12);
 assert.equal(R.isCadStructuralRecord(S),false,'a rigid motion: work at rounding level');
});
