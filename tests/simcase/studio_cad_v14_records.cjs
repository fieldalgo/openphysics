// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 14 section 10, "Records": a Joule run whose conducting bodies take σ from a
// temperature table writes cad-joule-v3, and a thermo_structural run with a table, over a coupled Joule
// heat study or with coupling.thermoelastic over a transient heat study writes cad-structural-v3. The
// records here are the version 10 and 11 fixtures brought to version 14 and given the coupled parts; the
// readers take each under the name its document calls for and no other, and the summary adds
// coupling/iterations and the thermal strain extremes.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let R,M,S;
test.before(async()=>{
 R=await import(root+'workspace-cad-heat-record.mjs');M=await import(root+'workspace-cad-summary.mjs');S=await import(root+'workspace-cad-schema.mjs');
});
const load=(name,key)=>structuredClone(JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records[key]);
const table=x=>({kelvin:[1,5000],values:[x,x]});
/** A record of `name` with its document brought to the current version (16; a record with one mesh is the
 * version 14 record apart from its document's version, version 15 section 10 and version 16 section 11). */
function current(name,key){const r=load(name,key);r.document=S.upgradeCadDocument(r.document);assert.equal(r.document.version,16);return r;}
/** Insert `key` after `after` in `o`, keeping the key order. */
const insertAfter=(o,after,key,value)=>Object.fromEntries(Object.entries(o).flatMap(e=>e[0]===after?[e,[key,value]]:[e]));

/** cad-joule-v3 from the transient Joule fixture (two intervals): σ from a flat table, the history. */
function coupledJoule(){
 const r=current('cad_study_records.json','joule');
 r.document.materials[0].electrical_conductivity=table(1e5);
 r.result='cad-joule-v3';
 r.values=insertAfter(r.values,'heat','coupling',{iterations:[3,2],temperature_change_k:[1e-7,5e-7],conductivity_change_rel:[1e-9,2e-9]});
 // each conducting body's Joule heat per interval, here the same in both (version 14 section 10)
 for(const [b,e] of Object.entries(r.values.electric.bodies))r.values.heat.bodies[b].joule_w=[e.joule_w,e.joule_w];
 return r;
}
/** cad-structural-v3 from the transient thermo-structural fixture (four intervals, saved every second). */
function thermoelastic(){
 const r=current('cad_structure_records.json','thermo_transient_free');
 const study=r.document.studies.find(x=>x.id===r.study);
 study.coupling={thermoelastic:true};
 r.result='cad-structural-v3';
 const n=4;
 for(const b of Object.values(r.values.heat.bodies))b.thermoelastic_w=Array(n).fill(0);
 r.values=insertAfter(r.values,'heat','coupling',{iterations:[2,2,3,1],temperature_change_k:[1e-7,1e-7,1e-8,0],displacement_change_rel:[1e-3,1e-4,1e-5,0]});
 r.values.structure.thermal_strain_min=0;r.values.structure.thermal_strain_max=1e-4;
 const f=r.field,saved=[0,2,4];
 for(const k of ['temperature_k','displacement_m','von_mises_pa','principal_stress_pa'])f[k]=saved.map(()=>f[k]);
 f.saved_s=saved.map(k=>r.values.heat.times_s[k]);
 for(const k of ['temperature','displacement','von_mises','principal_max','principal_min'])r.surface[k]=saved.map(()=>r.surface[k]);
 return r;
}

test('the coupled names are read beside the earlier ones',()=>{
 assert.equal(R.CAD_COUPLED_JOULE_RESULT,'cad-joule-v3');
 assert.equal(R.CAD_COUPLED_STRUCTURE_RESULT,'cad-structural-v3');
 assert.ok(R.isCadStudyType('cad-joule-v3')&&R.isCadStructureType('cad-structural-v3'));
 assert.ok(!R.isCadStudyType('cad-transient-heat-v3')&&!R.isCadStudyType('cad-electric-v3')&&!R.isCadStructureType('cad-structural-v4'));
 assert.equal(R.cadResultName('cad-joule-v3'),'cad-joule-v3');
});

test('a version 14 document without a table keeps the version 13 record',()=>{
 const r=current('cad_study_records.json','joule');
 assert.ok(R.isCadStudyRecord({...r,result:'cad-joule-v2'}));
 assert.equal(R.isCadStudyRecord({...r,result:'cad-joule-v3'}),false);
 const s=current('cad_structure_records.json','thermo_transient_free');
 assert.ok(R.isCadStructuralRecord({...s,result:'cad-structural-v2'}));
 assert.equal(R.isCadStructuralRecord({...s,result:'cad-structural-v3'}),false);
});

test('a Joule run with a conductivity table reads only as cad-joule-v3, with its history',()=>{
 const r=coupledJoule();
 assert.ok(R.isCadStudyRecord(r));
 assert.equal(R.isCadStudyRecord({...r,result:'cad-joule-v2'}),false,'the table calls for v3');
 const without=structuredClone(r);delete without.values.coupling;
 assert.equal(R.isCadStudyRecord(without),false,'v3 holds the coupling');
 const order=structuredClone(r);order.values={coupling:order.values.coupling,electric:order.values.electric,heat:order.values.heat};
 assert.ok(R.isCadStudyRecord(order),'key order of values is not checked by the reader');
 const bad=(change,why)=>{const x=structuredClone(r);change(x.values.coupling,x);assert.equal(R.isCadStudyRecord(x),false,why);};
 bad(c=>{c.iterations=[3];},'one entry per interval');
 bad(c=>{c.temperature_change_k[1]=2e-6;},'within tolerance_k, 1e-6 by default');
 bad(c=>{c.conductivity_change_rel[0]=1e-7;},'within 1e-8 for σ');
 bad(c=>{c.iterations[0]=51;},'at most the default 50 iterations');
 bad(c=>{c.iterations[0]=0;},'at least one iteration');
 bad(c=>{c.displacement_change_rel=[0,0];},'no displacement change without thermo-elasticity');
 bad(c=>{c.temperature_change_k[0]=-1e-9;},'a change is not negative');
 // the study's own coupling sets the tolerance and the iteration limit
 const tight=structuredClone(r);tight.document.studies[0].coupling={tolerance_k:1e-7,iterations:2};
 assert.equal(R.isCadStudyRecord(tight),false,'3 iterations above a limit of 2 and 5e-7 K above 1e-7 K');
 const loose=structuredClone(r);loose.document.studies[0].coupling={tolerance_k:1e-6,iterations:3};
 assert.ok(R.isCadStudyRecord(loose));
});

test('a transient coupled Joule run balances each interval with that interval\'s Joule heat',()=>{
 const r=coupledJoule(),[b]=Object.keys(r.values.electric.bodies),x=r.values.heat.bodies[b];
 assert.ok(R.isCadStudyRecord(r));
 // a smaller Joule heat in interval 0, matched by the balance of interval 0
 const changed=structuredClone(r),y=changed.values.heat.bodies[b];
 y.joule_w[0]=x.joule_w[0]-0.5;changed.values.heat.balance_w[0]+=0.5;
 assert.ok(R.isCadStudyRecord(changed));
 const bad=(change,why)=>{const z=structuredClone(r);change(z.values.heat.bodies[b],z);assert.equal(R.isCadStudyRecord(z),false,why);};
 bad(h=>{h.joule_w[0]-=0.5;},'the balance takes the interval\'s Joule heat');
 bad(h=>{delete h.joule_w;},'each conducting body has joule_w');
 bad(h=>{h.joule_w=[h.joule_w[0]];},'one entry per interval');
 bad((h,z)=>{h.joule_w[1]+=1;z.values.heat.balance_w[1]-=1;},'the last is the electric part\'s');
 bad(h=>{h.joule_w[0]=-1;},'not negative');
 const keys=structuredClone(r),h=keys.values.heat.bodies[b],w=h.joule_w;delete h.joule_w;
 keys.values.heat.bodies[b]={joule_w:w,...h};
 assert.ok(R.isCadStudyRecord(keys),'the reader checks keys, not their order');
 // an uncoupled transient Joule record has no such list
 const plain=current('cad_study_records.json','joule');
 plain.values.heat.bodies[b].joule_w=[1,1];
 assert.equal(R.isCadStudyRecord({...plain,result:'cad-joule-v2'}),false);
});

test('the summary of a steady history counts its iterations',()=>{
 const r=coupledJoule();
 // the summary reads the coupling part alone: a steady history (one entry per iteration) gives its count
 const c={iterations:3,temperature_change_k:[1,1e-3,1e-7],conductivity_change_rel:[1e-3,1e-6,1e-9]};
 assert.deepEqual(M.cadRecordSummary({...r,values:{...r.values,coupling:c}}).find(([k])=>k==='coupling/iterations'),['coupling/iterations',3]);
});

test('a coupled thermo-elastic run reads only as cad-structural-v3, with its fields per saved time',()=>{
 const r=thermoelastic();
 assert.ok(R.isCadStructuralRecord(r));
 assert.equal(R.isCadStructuralRecord({...r,result:'cad-structural-v2'}),false);
 const notKept=structuredClone(r);notKept.maps='not kept';delete notKept.field;delete notKept.surface;
 assert.ok(R.isCadStructuralRecord(notKept));
 const bad=(change,why)=>{const x=structuredClone(r);change(x);assert.equal(R.isCadStructuralRecord(x),false,why);};
 bad(x=>{delete x.values.coupling;},'the coupling part');
 bad(x=>{delete x.values.coupling.displacement_change_rel;},'the displacement change');
 bad(x=>{x.values.coupling.conductivity_change_rel=[0,0,0,0];},'no σ change without a coupled Joule heat study');
 bad(x=>{delete x.values.structure.thermal_strain_max;},'the thermal strain extremes');
 bad(x=>{x.values.structure.thermal_strain_min=2e-4;},'min above max');
 bad(x=>{for(const b of Object.values(x.values.heat.bodies))delete b.thermoelastic_w;},'the thermoelastic heat');
 bad(x=>{for(const b of Object.values(x.values.heat.bodies))b.thermoelastic_w=[0,0,0];},'one entry per interval');
 bad(x=>{const b=Object.values(x.values.heat.bodies)[0];b.thermoelastic_w[1]=1e3;},'the balance takes the thermoelastic heat');
 bad(x=>{x.field.saved_s=[0,0.5,2];},'the saved times of the heat study');
 bad(x=>{delete x.field.saved_s;},'saved_s is listed');
 bad(x=>{x.field.displacement_m=x.field.displacement_m.slice(1);},'a displacement per saved time');
 bad(x=>{x.field.von_mises_pa=x.field.von_mises_pa[0];},'a list, not one field');
 bad(x=>{x.surface.displacement=x.surface.displacement[0];},'the surface per saved time too');
 bad(x=>{x.surface.principal_min=x.surface.principal_min.slice(1);},'one surface field per saved time');
 bad(x=>{x.surface.von_mises_max.value*=2;},'the ranges span the saved times');
});

test('the thermoelastic heat enters the balance with its sign',()=>{
 const r=thermoelastic();
 const bodies=Object.values(r.values.heat.bodies);
 // a thermoelastic heat q in interval 0 is matched by the same change of balance_w, negated
 const q=r.values.heat.balance_w.map(x=>Math.abs(x))[0]+5;
 bodies[0].thermoelastic_w[0]=q;r.values.heat.balance_w[0]-=q;
 assert.ok(R.isCadStructuralRecord(r));
});

test('a table on the elastic properties alone makes the record v3, without a coupling part',()=>{
 const r=current('cad_structure_records.json','thermo_steady_free');
 r.document.materials[0].young_modulus=table(r.document.materials[0].young_modulus);
 assert.equal(R.isCadStructuralRecord({...r,result:'cad-structural-v2'}),false);
 r.result='cad-structural-v3';
 assert.equal(R.isCadStructuralRecord(r),false,'the thermal strain extremes');
 r.values.structure.thermal_strain_min=0;r.values.structure.thermal_strain_max=0;
 assert.ok(R.isCadStructuralRecord(r));
 const coupled=structuredClone(r);coupled.values=insertAfter(coupled.values,'heat','coupling',{iterations:1,temperature_change_k:[0]});
 assert.equal(R.isCadStructuralRecord(coupled),false,'no coupling part without a loop');
 const summary=M.cadRecordSummary(r);
 assert.deepEqual(summary.slice(-2),[['thermal_strain_min',0],['thermal_strain_max',0]]);
 assert.equal(summary.some(([k])=>k==='coupling/iterations'),false);
});

test('thermo-structural over a coupled Joule heat study carries the Joule history',()=>{
 const r=current('cad_structure_records.json','thermo_joule_steady');
 const heat=r.document.studies.find(x=>x.id===r.document.studies.find(s=>s.id===r.study).heat);
 assert.equal(heat.kind,'joule');assert.equal(heat.time,undefined);
 const mat=r.document.materials.find(m=>Object.hasOwn(m,'electrical_conductivity'));
 mat.electrical_conductivity=table(mat.electrical_conductivity);
 r.result='cad-structural-v3';
 r.values=insertAfter(r.values,'heat','coupling',{iterations:2,temperature_change_k:[0.5,1e-8],conductivity_change_rel:[1e-4,1e-10]});
 r.values.structure.thermal_strain_min=0;r.values.structure.thermal_strain_max=1e-4;
 assert.ok(R.isCadStructuralRecord(r));
 const bad=(change,why)=>{const x=structuredClone(r);change(x.values.coupling);assert.equal(R.isCadStructuralRecord(x),false,why);};
 bad(c=>{c.temperature_change_k[1]=1e-5;},'the last change within tolerance');
 bad(c=>{c.iterations=3;},'one entry per iteration');
 bad(c=>{c.displacement_change_rel=[0,0];},'no displacement change without thermo-elasticity');
 const names=M.cadRecordSummary(r).map(([k])=>k);
 assert.ok(names.indexOf('balance_w')<names.indexOf('coupling/iterations')&&names.indexOf('coupling/iterations')<names.indexOf('max_displacement_mm'));
});

test('summaries add coupling/iterations, the largest per-interval count of a transient run',()=>{
 const j=coupledJoule(),summary=M.cadRecordSummary(j);
 assert.deepEqual(summary.at(-1),['coupling/iterations',3]);
 const {coupling,...rest}=j.values;
 assert.deepEqual(summary.slice(0,-1),M.cadRecordSummary({...j,result:'cad-joule-v2',values:rest}),'the rest is the v2 summary');
 assert.equal(M.cadSummaryUnit('coupling/iterations'),null);
 assert.equal(M.cadSummaryUnit('thermal_strain_max'),null);
 const t=M.cadRecordSummary(thermoelastic());
 assert.deepEqual(t.find(([k])=>k==='coupling/iterations'),['coupling/iterations',3]);
 assert.deepEqual(t.slice(-2),[['thermal_strain_min',0],['thermal_strain_max',1e-4]]);
});

test('a coupled record and an uncoupled one are of different kinds',()=>{
 const j=coupledJoule(),plain=current('cad_study_records.json','joule');
 assert.throws(()=>M.compareCadRecords(plain,j),e=>e.code==='CAD_COMPARE'&&e.params.reason==='kind');
 const other=coupledJoule();other.values.coupling.iterations=[1,1];
 const c=M.compareCadRecords(j,other);
 assert.deepEqual(c.summary.find(x=>x.name==='coupling/iterations'),{name:'coupling/iterations',a:3,b:1,difference:-2});
 const fields=M.compareCadRecords(thermoelastic(),thermoelastic(),{fields:true}).fields;
 assert.equal(fields.displacement_m.length,3,'one difference per saved time');
});

test('a measured cost may hold the size of its factorizations (version 14 section 10)',()=>{
 const r=coupledJoule();
 const base={elapsed_s:3,phases:{mesh:1,electric:1,heat:1},max_rss_mb:512};
 const factors={electric:{count:3,max_nnz:120000,sum_nnz:360000},heat:{count:1,max_nnz:50000,sum_nnz:50000}};
 assert.ok(R.isCadStudyRecord({...r,measured:base}),'without factors, as version 12');
 assert.ok(R.isCadStudyRecord({...r,measured:{...base,factors}}));
 assert.ok(R.isCadStudyRecord({...r,measured:{...base,factors:{}}}),'no phase factored');
 const bad=(f,why)=>assert.equal(R.isCadStudyRecord({...r,measured:{...base,factors:f}}),false,why);
 bad({mesh:{count:1,max_nnz:1,sum_nnz:1}},'a phase that factors nothing');
 bad({heat:{count:0,max_nnz:0,sum_nnz:0}},'at least one factorization');
 bad({heat:{count:2,max_nnz:5,sum_nnz:4}},'the largest at most the sum');
 bad({heat:{count:1,max_nnz:1.5,sum_nnz:2}},'whole entries');
 bad({heat:{count:1,max_nnz:1,sum_nnz:1,rows:3}},'exactly its keys');
 bad([],'an object');
 assert.equal(R.isCadStudyRecord({...r,measured:{...base,factor:factors}}),false,'no other key');
 // the summary and comparison ignore measured
 assert.deepEqual(M.cadRecordSummary({...r,measured:{...base,factors}}),M.cadRecordSummary(r));
});

test('a sweep\'s measured and its points may hold factors',()=>{
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v12.md'),'utf8');
 const doc=JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]),e=load('cad_study_records.json','electric');
 const summary=M.cadRecordSummary(e);
 const good={result:'cad-sweep-v2',run:'r1',document:doc,study:'study8',settings:{h_mm:10},versions:structuredClone(e.versions),
  values:{parameter:structuredClone(doc.studies[1].parameter),points:[
   {value:10,status:'done',mesh_key:e.mesh_key,mesh:{nodes:e.mesh.nodes,tetrahedra:e.mesh.tetrahedra},summary},
   {value:20,status:'refused',code:'CAD_MESH_LIMIT',path:null,params:{reason:'elements',estimate:7e5,limit:6e5}},
   {value:40,status:'done',mesh_key:e.mesh_key,mesh:{nodes:e.mesh.nodes,tetrahedra:e.mesh.tetrahedra},summary},
   {value:80,status:'cancelled'}]}};
 assert.ok(M.isCadSweepRecord(good));
 const point={elapsed_s:1,phases:{electric:1},max_rss_mb:null,factors:{electric:{count:1,max_nnz:10,sum_nnz:10}}};
 assert.ok(M.isCadSweepRecord({...good,measured:{elapsed_s:1,phases:{},max_rss_mb:null,factors:{},points:[point,point,point,point]}}));
 assert.ok(M.isCadSweepRecord({...good,measured:{elapsed_s:1,phases:{},max_rss_mb:null,points:[point,point,point,point]}}));
 assert.equal(M.isCadSweepRecord({...good,measured:{elapsed_s:1,phases:{},max_rss_mb:null,points:[point,point,point,{...point,factors:{electric:{count:1,max_nnz:11,sum_nnz:10}}}]}}),false);
});
