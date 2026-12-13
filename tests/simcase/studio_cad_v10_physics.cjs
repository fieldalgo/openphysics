// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 10 editing (docs/packages/simcase/cad_document_v10.md sections 4-7): material
// properties, electric conditions as a category of their own, and studies, as operations of track A's
// workspace-cad-physics.mjs. Each operation leaves its input unchanged, returns its input when it
// changes nothing, writes keys in the writers' order and is checked by the reader.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let S,P,D;
test.before(async()=>{
 S=await import(root+'workspace-cad-schema.mjs');P=await import(root+'workspace-cad-physics.mjs');
 D=await import(root+'workspace-cad-document.mjs');
});
const text=doc=>JSON.stringify(doc);
const refused=(fn,code,path,params)=>assert.throws(fn,e=>{
 assert.ok(e instanceof S.CadDocumentError,e.message);
 assert.deepEqual({code:e.code,path:e.path,params:e.params},{code,path,params});return true;});
/** The busbar of cad_document_v10.md section 1, as the page writes it. */
function busbar(){
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v10.md'),'utf8');
 return S.readCadDocument(JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]));
}
const end='body3/extrude2/sketch1/end',start='body3/extrude2/sketch1/start',top='body3/extrude2/sketch1/side/top';
const left='body3/extrude2/sketch1/side/left';

test('material properties are set and cleared in the writers\' key order',()=>{
 const doc=busbar(),before=text(doc);
 const bare=['density','specific_heat','electrical_conductivity'].reduce((d,k)=>P.setMaterialProperty(d,'mat4',k,null),doc);
 assert.equal(text(doc),before,'the input is unchanged');
 assert.deepEqual(bare.materials[0],{id:'mat4',name:'Copper',thermal_conductivity:390});
 // set out of order, written in order
 const back=P.setMaterialProperty(P.setMaterialProperty(bare,'mat4','electrical_conductivity',5.8e7),'mat4','density',8940);
 assert.deepEqual(Object.keys(back.materials[0]),['id','name','thermal_conductivity','density','electrical_conductivity']);
 assert.equal(P.setMaterialProperty(doc,'mat4','density',8940),doc,'an unchanged value records nothing');
 assert.equal(P.setMaterialProperty(bare,'mat4','density',null),bare,'clearing an absent property records nothing');
 refused(()=>P.setMaterialProperty(doc,'mat4','density',0),'CAD_RANGE','/materials/0/density',undefined);
 refused(()=>P.setMaterialProperty(doc,'mat4','colour','red'),'CAD_SCHEMA','',{key:'colour'});
 refused(()=>P.setMaterialProperty(doc,'mat9','density',1),'CAD_ID_UNKNOWN','',{material:'mat9'});
 // a unit change leaves SI values alone
 assert.deepEqual(D.changeCadUnit(doc,'m').materials,doc.materials);
});

test('electric conditions are a category of their own',()=>{
 const doc=busbar();
 // a face may carry a thermal and an electric condition: the convection face takes a potential
 const both=P.applyCondition(doc,[top],'potential',{volts:2});
 assert.deepEqual(both.conditions.at(-1),{id:'bc13',kind:'potential',volts:2,faces:[top],unresolved:[]});
 assert.equal(both.next_id,14);
 assert.equal(S.conditionCategory('potential'),'electric');
 // a face in two electric conditions is refused as one in two thermal ones
 refused(()=>P.applyCondition(both,[top,start],'potential',{volts:1}),'CAD_CONDITION_OVERLAP','',{face:start,condition:'bc5',kind:'potential'});
 // the value of a whole condition is changed in place
 const changed=P.applyCondition(doc,[end],'potential',{volts:0.02});
 assert.deepEqual(changed.conditions[1],{id:'bc6',kind:'potential',volts:0.02,faces:[end],unresolved:[]});
 // removing names a category: the potential goes, the convection stays
 const off=P.removeConditionFaces(both,[top],'electric');
 assert.deepEqual(off.conditions.map(c=>c.id),['bc5','bc6','bc7']);
 assert.deepEqual(P.removeConditionFaces(both,[top],'thermal').conditions.find(c=>c.id==='bc7').faces,['body3/extrude2/sketch1/side/bottom']);
 refused(()=>P.removeConditionFaces(doc,[top],'magnetic'),'CAD_SCHEMA','',{category:'magnetic'});
 // a value field of another kind is refused
 refused(()=>P.applyCondition(doc,[left],'potential',{amperes:5}),'CAD_SCHEMA','',{key:'amperes'});
 refused(()=>P.applyCondition(doc,[left],'current',{amperes:5}),'CAD_SCHEMA','',{kind:'current'});
 refused(()=>P.applyCondition(doc,[left],'potential',{volts:2e6}),'CAD_RANGE','/conditions/3/volts',undefined);
 // a unit change leaves volts alone
 assert.deepEqual(D.changeCadUnit(both,'in').conditions.map(c=>c.volts),both.conditions.map(c=>c.volts));
});

test('studies are added, edited and deleted with IDs from next_id and keys in the writers\' order',()=>{
 const doc=busbar(),before=text(doc);
 const added=P.addStudy(doc,{time:{steps:10,end_s:5},initial_kelvin:300,kind:'transient_heat',name:'Pulse'});
 assert.equal(text(doc),before,'the input is unchanged');
 assert.equal(added.id,'study13');assert.equal(added.doc.next_id,14);
 assert.equal(text(added.doc.studies.at(-1)),
  '{"id":"study13","name":"Pulse","kind":"transient_heat","initial_kelvin":300,"time":{"end_s":5,"steps":10}}');
 // a save_every of 1 set by an operation is its default and is not written; another value is
 assert.deepEqual(P.addStudy(doc,{name:'x',kind:'joule',initial_kelvin:300,time:{end_s:1,steps:4,save_every:1}}).doc.studies.at(-1).time,{end_s:1,steps:4});
 assert.deepEqual(P.addStudy(doc,{name:'x',kind:'joule',initial_kelvin:300,time:{end_s:1,steps:4,save_every:2}}).doc.studies.at(-1).time,{end_s:1,steps:4,save_every:2});
 // the reader's refusals reach the operation
 refused(()=>P.addStudy(doc,{name:'x',kind:'joule',time:{end_s:1,steps:4}}),'CAD_SCHEMA','/studies/3');
 refused(()=>P.addStudy(doc,{name:'x',kind:'electric',initial_kelvin:300}),'CAD_SCHEMA','/studies/3/initial_kelvin');
 refused(()=>P.addStudy(doc,{name:'x',kind:'transient_heat',initial_kelvin:300,time:{end_s:1,steps:10001,save_every:100}}),'CAD_RANGE','/studies/3/time/steps');
 refused(()=>P.addStudy(doc,{name:'x',kind:'transient_heat',initial_kelvin:300,time:{end_s:1,steps:800}}),'CAD_RANGE','/studies/3/time/save_every');
 assert.ok(P.addStudy(doc,{name:'x',kind:'transient_heat',initial_kelvin:300,time:{end_s:1,steps:800,save_every:4}}),'800 steps saving 201 times');
 // rename, change the grid, change the kind (the fields the new kind does not take are dropped)
 assert.equal(P.renameStudy(doc,'study8','R').studies[0].name,'R');
 assert.equal(P.renameStudy(doc,'study8','Resistance'),doc,'an unchanged name records nothing');
 const longer=P.editStudy(doc,'study9',{time:{end_s:1200,steps:120,save_every:10}});
 assert.deepEqual(longer.studies[1].time,{end_s:1200,steps:120,save_every:10});
 const steady=P.editStudy(doc,'study9',{initial_kelvin:null,time:null});
 assert.deepEqual(steady.studies[1],{id:'study9',name:'Warm-up',kind:'joule'});
 const electric=P.editStudy(doc,'study10',{kind:'electric'});
 assert.deepEqual(electric.studies[2],{id:'study10',name:'Cool-down',kind:'electric'});
 const heat=P.editStudy(doc,'study8',{kind:'transient_heat',initial_kelvin:290,time:{end_s:10,steps:5}});
 assert.equal(text(heat.studies[0]),'{"id":"study8","name":"Resistance","kind":"transient_heat","initial_kelvin":290,"time":{"end_s":10,"steps":5}}');
 refused(()=>P.editStudy(doc,'study8',{kind:'transient_heat'}),'CAD_SCHEMA','/studies/0/initial_kelvin');
 refused(()=>P.editStudy(doc,'study8',{id:'x'}),'CAD_SCHEMA','',{key:'id'});
 refused(()=>P.editStudy(doc,'study99',{name:'x'}),'CAD_ID_UNKNOWN','',{study:'study99'});
 // deleting is never refused; the IDs of deleted studies are not reused
 const fewer=P.deleteStudy(doc,'study9');
 assert.deepEqual(fewer.studies.map(x=>x.id),['study8','study10']);
 assert.equal(P.addStudy(fewer,{name:'x',kind:'electric'}).id,'study13');
 refused(()=>P.deleteStudy(doc,'study99'),'CAD_ID_UNKNOWN','',{study:'study99'});
 // a unit change leaves studies alone
 assert.deepEqual(D.changeCadUnit(doc,'cm').studies,doc.studies);
});

test('a saved run compares only what its study reads',async()=>{
 const R=await import(root+'workspace-cad-heat-record.mjs');
 const doc=busbar(),view=(d,s)=>JSON.stringify(R.cadRecordView(d,s));
 // the steady heat view: no studies, no electric conditions, no heat capacity or conductivity, no names
 const steady=R.cadRecordView(doc);
 assert.ok(!('studies' in steady)&&!('name' in steady)&&!('next_id' in steady));
 assert.deepEqual(steady.conditions.map(c=>c.id),['bc7']);
 assert.deepEqual(steady.materials,[{id:'mat4',thermal_conductivity:390}]);
 // editing studies, electric conditions or the new properties leaves a steady run current
 const edited=P.setMaterialProperty(P.applyCondition(P.editStudy(P.addStudy(doc,{name:'x',kind:'electric'}).doc,'study9',{name:'y'}),
  ['body3/extrude2/sketch1/side/left'],'potential',{volts:3}),'mat4','density',9000);
 assert.equal(view(edited),view(doc));
 // editing a Joule study leaves a transient heat run current, and the other way around for its own study
 const joule=P.editStudy(doc,'study9',{time:{end_s:300,steps:30}});
 assert.equal(view(joule,'study10'),view(doc,'study10'));
 assert.notEqual(view(joule,'study9'),view(doc,'study9'));
 // a transient heat run ignores the electric conductivity and the potentials; an electric run ignores
 // heat capacity and the thermal conditions; a Joule run reads all of them
 const conductive=P.setMaterialProperty(doc,'mat4','electrical_conductivity',5e7);
 assert.equal(view(conductive,'study10'),view(doc,'study10'));
 assert.notEqual(view(conductive,'study8'),view(doc,'study8'));
 const cooled=P.applyCondition(doc,['body3/extrude2/sketch1/side/top','body3/extrude2/sketch1/side/bottom'],'convection',{coefficient:30,ambient_kelvin:293.15});
 assert.equal(view(cooled,'study8'),view(doc,'study8'));
 assert.notEqual(view(cooled,'study9'),view(doc,'study9'));
 assert.notEqual(view(cooled,'study10'),view(doc,'study10'));
 // a renamed study is the same run; a deleted one is not
 assert.equal(view(P.renameStudy(doc,'study8','z'),'study8'),view(doc,'study8'));
 assert.notEqual(view(P.deleteStudy(doc,'study8'),'study8'),view(doc,'study8'));
 // a run saved from a version 9 document compares as its upgrade
 const {studies,...v9}={...doc,version:9,conditions:doc.conditions.filter(c=>c.kind!=='potential'),
  materials:doc.materials.map(({density,specific_heat,electrical_conductivity,...m})=>m)};
 assert.equal(view(v9),view(doc));
 assert.equal(text(doc),text(busbar()),'the input is unchanged');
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
 // an insulating body bonded to a conductor: the potential is NaN at its own nodes only, its current
 // density 0, every exposed face listed; no current crosses to it, heat does
 const I=records.joule_insulating_bonded;
 assert.ok(R.isCadStudyRecord(I));
 assert.deepEqual([I.field.conducting_regions,I.field.region_names],[['body3'],['body3','body7']]);
 assert.deepEqual([Object.keys(I.values.electric.interfaces),Object.keys(I.values.heat.interfaces)],[[],['~body3|body7']]);
 assert.equal(Object.keys(I.field.boundary_faces).length,10);
 const f8=b=>{const x=Buffer.from(b,'base64');return Array.from({length:x.length/8},(_,i)=>x.readDoubleLE(8*i));};
 const nan=f8(I.field.potential_v).filter(Number.isNaN).length;
 assert.equal(nan,14,'the 14 nodes of the insulating body that do not touch the conductor');
 const packed=a=>Buffer.from(new Float64Array(a).buffer).toString('base64');
 bad(I,x=>{const v=f8(x.field.potential_v).map(p=>Number.isNaN(p)?0:p);x.field.potential_v=packed(v);},'a potential at an insulator\'s own nodes');
 bad(I,x=>{const v=f8(x.field.potential_v);v[v.findIndex(p=>!Number.isNaN(p))]=NaN;x.field.potential_v=packed(v);},'a conducting node without a potential');
 bad(I,x=>{const v=f8(x.field.current_density_a_m2);const t=Buffer.from(x.field.regions,'base64');let k=0;while(t.readUInt32LE(4*k)!==1)k++;
  v[3*k]=1;x.field.current_density_a_m2=packed(v);},'current in an insulating tetrahedron');
 // two conductors bonded in series: the contact carries the current from body3 to body7, each body
 // balances, and the current is V / (L1 / (sigma1 A) + L2 / (sigma2 A)) = 40/3 A
 const B=records.electric_bonded_conductors;
 assert.ok(R.isCadStudyRecord(B));
 const contact=B.values.interfaces['~body3|body7'];
 assert.equal(contact.state,'bonded');assert.ok(Math.abs(contact.a-40/3)<=1e-12*40/3);
 bad(B,x=>{x.values.interfaces['~body3|body7'].a*=-1;},'a contact current against the bodies\' balance');
 bad(B,x=>{x.values.interfaces['~body3|body7'].a=0;},'no current through a bonded contact in series');
 // the study's grid decides the saved times: 4 steps saving every 2nd give t_0, t_2 and t_4
 assert.deepEqual(T.field.saved_s,[T.values.times_s[0],T.values.times_s[2],T.values.times_s[4]]);
 assert.equal(T.field.saved_s.length,S.cadSavedTimes(4,2));
});
