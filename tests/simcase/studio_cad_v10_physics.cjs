// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6a physics panels in Studio (cad_document_v10.md sections 4 and 6): a potential is an
// electric condition beside a thermal and a mesh size one on the same face, its value and labels read
// in both languages, and only a version 10 model offers it.
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(base+'workspace-cad-materials.mjs');});

const face='body3/extrude2/sketch1/end';
const doc=version=>({format:'openphysics-cad',version,name:'Bar',unit:'mm',next_id:20,files:[],workplanes:[],commands:[],
 materials:[{id:'mat4',name:'Copper',thermal_conductivity:390}],bodies:[],interfaces:[],
 conditions:[{id:'bc5',kind:'convection',coefficient:10,ambient_kelvin:300,faces:[face],unresolved:[]},
  {id:'bc6',kind:'potential',volts:-12.5,faces:[face],unresolved:[]},
  {id:'bc7',kind:'mesh_size',size:0.5,faces:[face],unresolved:[]}],studies:[]});

test('a face holds one condition of each category; a potential is electric',()=>{
 const d=doc(10),held=M.faceConditions(d,face);
 assert.deepEqual([held.thermal.id,held.electric.id,held.mesh_size.id],['bc5','bc6','bc7']);
 assert.equal(M.categoryOf('potential'),'electric');
 assert.deepEqual(Object.keys(M.faceConditions({...d,version:9},face)),['thermal','mesh_size'],'before version 10 a face has no electric slot');
 assert.equal(M.conditionValue(d.conditions[1]),'−12.5 V');
 assert.deepEqual(M.applyPlan(d,null,[face],'potential'),{others:[],covered:[],unknown:[]},'a thermal condition is no other kind for a potential');
});

test('labels of potential edits and electric removals, in both languages',()=>{
 assert.deepEqual(M.PHYSICS_LABELS.condition('potential',2,false),{en:'Apply potential on 2 faces',ko:'면 2개에 전위 적용'});
 assert.deepEqual(M.PHYSICS_LABELS.removeFaces('electric',1),{en:'Remove 1 face from electric conditions',ko:'면 1개를 전기 조건에서 빼기'});
 assert.deepEqual(M.PHYSICS_LABELS.removeFaces('thermal',2),{en:'Remove 2 faces from thermal conditions',ko:'면 2개를 열 조건에서 빼기'},'as before');
 assert.deepEqual(M.PHYSICS_LABELS.properties('mat4'),{en:'Change properties of mat4',ko:'mat4 속성 변경'});
});

test('the records of version 10 studies are read with exactly the fields of section 10',async()=>{
 const R=await import(root+'workspace-cad-heat-record.mjs');
 const {records}=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_study_records.json'),'utf8'));
 const T=records.transient_heat,E=records.electric,J=records.joule;
 for(const r of [T,E,J])assert.ok(R.isCadStudyRecord(r),r.result);
 assert.deepEqual([T,E,J].map(r=>r.result),['cad-transient-heat-v1','cad-electric-v1','cad-joule-v1']);
 assert.ok(!R.isCadStudyRecord({...T,result:'cad-steady-heat-v3'})&&!R.isCadHeatRecord(T),'not a -v3 record');
 // values only: no field and no surface
 const {field,surface,...bare}=T;
 assert.ok(R.isCadStudyRecord({...bare,maps:'not kept'}));
 const bad=(r,change,why)=>{const x=structuredClone(r);change(x);assert.equal(R.isCadStudyRecord(x),false,why);};
 // the top level, settings, versions and values hold exactly their fields
 bad(T,x=>{x.extra=1;},'an unknown top-level field');
 bad(T,x=>{x.settings.conductivity=10;},'a run conductivity');
 bad(T,x=>{x.versions.heat_adapter=3;},'the heat adapter instead of the analysis adapter');
 bad(T,x=>{x.versions.analysis_adapter=2;},'another analysis adapter');
 bad(T,x=>{x.values.extra=[];},'an unknown value');
 // the document holds the study, of the record's kind
 bad(T,x=>{x.study='study1';},'a study the document does not hold');
 bad(E,x=>{x.result='cad-transient-heat-v1';},'a result of another kind');
 bad(T,x=>{x.document.version=9;delete x.document.studies;},'a version 9 document');
 // one entry per interval or per grid time, and sums and balances that agree with their terms
 bad(T,x=>{x.values.balance_w.pop();},'a balance list one short');
 bad(T,x=>{x.values.times_s[1]+=0.01;},'a time off the grid');
 bad(T,x=>{x.values.balance_w[2]+=1;},'an interval that does not balance');
 bad(T,x=>{const c=Object.keys(x.values.conditions_w)[0];x.values.conditions_w[c][0]+=1;},'a condition that is not the sum of its faces');
 bad(T,x=>{x.values.bodies.body3.stored_j.push(0);},'stored heat at one time too many');
 bad(T,x=>{x.values.bodies.body3.generated_w=1;},'generated heat without a source');
 bad(T,x=>{x.values.level_error_k=-1;},'a negative level error');
 bad(E,x=>{x.values.power_w*=1.01;},'electric power that is not the Joule heat');
 bad(E,x=>{x.values.conditions.bc91.v=0.2;},'a potential other than the condition\'s');
 bad(E,x=>{x.values.conditions.bc91.a+=1;},'a current that is not the sum through its faces');
 bad(E,x=>{x.values.bodies.body3.minimum_v=1;},'a potential range upside down');
 bad(J,x=>{x.values.heat.bodies.body3.generated_w=0;},'a Joule body that generates nothing');
 bad(J,x=>{delete x.values.electric;},'a Joule record without its electric values');
 // the fields: one temperature array per saved time, at the saved times of the grid
 bad(T,x=>{x.field.temperature_k.pop();},'a saved time without its temperature');
 bad(T,x=>{x.field.saved_s[1]=0.125;},'a saved time that is not every save_every-th step');
 bad(T,x=>{x.surface.temperature=x.surface.temperature[0];},'a steady surface for a transient run');
 bad(E,x=>{x.surface.temperature=x.surface.potential;},'a temperature map on an electric run');
 bad(J,x=>{delete x.field.current_density_a_m2;},'a Joule field without current density');
 bad(E,x=>{x.field.conducting_regions=[];},'no conducting region');
 // the study's grid decides the saved times: 4 steps saving every 2nd give t_0, t_2 and t_4
 assert.deepEqual(T.field.saved_s,[T.values.times_s[0],T.values.times_s[2],T.values.times_s[4]]);
 assert.equal(T.field.saved_s.length,S.cadSavedTimes(4,2));
});
