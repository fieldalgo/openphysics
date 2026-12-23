// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The summary of a CAD run record, the comparison of two records, the tables and the sweep record
// (docs/packages/simcase/cad_document_v12.md sections 9 and 10), as Studio's
// workspace-cad-summary.mjs gives them: the reference the server's Python twins are tested against. The
// records are the server's (cad_study_records.json, cad_structure_records.json).
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let M,S;
test.before(async()=>{M=await import(root+'workspace-cad-summary.mjs');S=await import(root+'workspace-cad-schema.mjs');});
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records;
const close=(a,b,tol)=>assert.ok(Math.abs(a-b)<=tol*Math.abs(b),`${a} vs ${b}`);
const names=summary=>summary.map(([name])=>name);

test('each record kind gives its summary names in the contract order',()=>{
 const study=load('cad_study_records.json'),structure=load('cad_structure_records.json');
 assert.deepEqual(names(M.cadRecordSummary(study.electric)),['resistance_ohm','power_w','conditions_a/bc91','conditions_a/bc92',
  'bodies/body3/minimum_v','bodies/body3/maximum_v']);
 assert.deepEqual(names(M.cadRecordSummary(study.transient_heat)),['maximum_k','minimum_k','conditions_w/bc95',
  'bodies/body3/minimum_k','bodies/body3/maximum_k','balance_w']);
 // Joule: the electric part, then the heat part
 const joule=names(M.cadRecordSummary(study.joule));
 assert.deepEqual(joule.slice(0,6),names(M.cadRecordSummary(study.electric)));assert.equal(joule[6],'maximum_k');
 // the insulating body has no potential
 const insulated=names(M.cadRecordSummary(study.joule_insulating_bonded));
 assert.ok(insulated.includes('bodies/body3/minimum_v')&&!insulated.includes('bodies/body7/minimum_v'));
 assert.ok(insulated.includes('interfaces_a/~body3|body7')||!Object.keys(study.joule_insulating_bonded.values.electric.interfaces).length);
 assert.deepEqual(names(M.cadRecordSummary(structure.structural_tension)),['max_displacement_mm','max_von_mises_pa',
  ...['bc81','bc82','bc83'].flatMap(s=>['x','y','z','magnitude'].map(k=>`reactions_n/${s}/${k}`)),'loads_n/bc84/x','loads_n/bc84/y','loads_n/bc84/z',
  'bodies/body3/max_displacement_mm','bodies/body3/max_von_mises_pa','bodies/body3/min_principal_pa','bodies/body3/max_principal_pa','load_work_j']);
 // thermo-structural: the heat part, then the structure; a Joule heat study's electric part first
 const thermo=names(M.cadRecordSummary(structure.thermo_steady_free));
 assert.equal(thermo[0],'maximum_k');assert.ok(thermo.indexOf('balance_w')<thermo.indexOf('max_displacement_mm'));
 assert.ok(!thermo.includes('load_time_s'));
 assert.equal(names(M.cadRecordSummary(structure.thermo_joule_steady))[0],'resistance_ohm');
 assert.ok(names(M.cadRecordSummary(structure.thermo_separated_overlap)).includes('overlaps_mm/~body3|body7'));
});

test('the summary values: the last entry of a transient list, the closed forms, no -0',()=>{
 const study=load('cad_study_records.json'),structure=load('cad_structure_records.json');
 const of=r=>new Map(M.cadRecordSummary(r));
 // the bar conducts: R = L / (sigma A) = 0.02 / (1e5 * 5e-5) = 0.004 Ohm, positive
 close(of(study.electric).get('resistance_ohm'),0.02/(1e5*5e-5),1e-12);
 close(of(study.electric_bonded_conductors).get('resistance_ohm'),0.01/(40/3),1e-12);
 const t=study.transient_heat.values;
 assert.equal(of(study.transient_heat).get('conditions_w/bc95'),t.conditions_w.bc95.at(-1));
 assert.equal(of(study.transient_heat).get('balance_w'),t.balance_w.at(-1));
 assert.equal(of(study.transient_heat).get('bodies/body3/minimum_k'),t.bodies.body3.minimum_k.at(-1));
 // a magnitude is sqrt(x*x + y*y + z*z) in that order
 const [x,y,z]=structure.structural_tension.values.reactions_n.bc81;
 assert.equal(of(structure.structural_tension).get('reactions_n/bc81/magnitude'),Math.sqrt(x*x+y*y+z*z));
 assert.equal(of(structure.structural_tension).get('max_displacement_mm'),structure.structural_tension.values.bodies.body3.max_displacement_mm);
 for(const r of [...Object.values(study),...Object.values(structure)])
  for(const [name,value] of M.cadRecordSummary(r))assert.ok(Number.isFinite(value)&&!Object.is(value,-0),name);
});

test('every summary name has its unit',()=>{
 assert.deepEqual(['conditions_w/bc5','interfaces_a/~a|b','bodies/b_k/maximum_k','bodies/body3/max_von_mises_pa','reactions_n/bc1/magnitude',
  'loads_n/bc2/x','overlaps_mm/~a|b','resistance_ohm','power_w','load_work_j','max_displacement_mm','balance_w','bodies/body3/minimum_v'].map(M.cadSummaryUnit),
  ['W','A','K','Pa','N','N','mm','Ω','W','J','mm','W','V']);
 const structure=load('cad_structure_records.json');
 for(const [name] of M.cadRecordSummary(structure.thermo_joule_steady))assert.notEqual(M.cadSummaryUnit(name),null,name);
});

test('two records of one study compare by their summaries, and by their fields on one mesh',()=>{
 const study=load('cad_study_records.json'),structure=load('cad_structure_records.json');
 const r=structure.structural_tension,same=M.compareCadRecords(r,structuredClone(r),{fields:true});
 assert.ok(same.summary.every(x=>x.difference===0),'a record with itself');
 assert.deepEqual(Object.keys(same.fields),['displacement_m','von_mises_pa','principal_stress_pa']);
 assert.ok(Object.values(same.fields).every(a=>a.every(x=>x===0)));
 // a changed load: the difference is b - a
 const more=structuredClone(r);more.values.load_work_j*=2;
 const row=M.compareCadRecords(r,more).summary.find(x=>x.name==='load_work_j');
 assert.equal(row.difference,r.values.load_work_j);
 // a name in one summary only has no difference
 const fewer=structuredClone(r);delete fewer.values.reactions_n.bc83;
 assert.equal(M.compareCadRecords(r,fewer).summary.find(x=>x.name==='reactions_n/bc83/x').difference,null);
 const refused=(fn,reason)=>assert.throws(fn,e=>{assert.deepEqual([e.code,e.params],['CAD_COMPARE',{reason}]);return true;});
 refused(()=>M.compareCadRecords(study.electric,r),'kind');
 refused(()=>M.compareCadRecords(r,structure.thermo_steady_free),'kind');
 const {field,surface,...bare}=r;
 refused(()=>M.compareCadRecords(r,{...bare,maps:'not kept'},{fields:true}),'maps');
 assert.ok(M.compareCadRecords(r,{...bare,maps:'not kept'}).summary.length,'summaries compare without maps');
 const moved=structuredClone(r);moved.field.nodes_m=structure.thermo_steady_free.field.nodes_m.replace(/^./,c=>c==='A'?'B':'A');
 refused(()=>M.compareCadRecords(r,moved,{fields:true}),'mesh');
});

test('the tables are written byte for byte as the contract says',()=>{
 const study=load('cad_study_records.json');
 const lines=M.cadSummaryCsv(study.electric).split('\n');
 assert.equal(lines[0],'name,value');assert.equal(lines.at(-1),'','one \\n after every row');
 assert.equal(lines[1],'resistance_ohm,'+String(M.cadRecordSummary(study.electric)[0][1]));
 assert.ok(!M.cadSummaryCsv(study.electric).includes('\r'));
 // a tag with a comma or quote is quoted; -0 is 0; integers have no fraction; small numbers keep their exponent
 const r=structuredClone(study.electric);r.values.power_w=-0;
 assert.ok(M.cadSummaryCsv(r).includes('\npower_w,0\n'));
 r.values.power_w=1e-7;assert.ok(M.cadSummaryCsv(r).includes('\npower_w,1e-7\n'));
 r.values.power_w=100;assert.ok(M.cadSummaryCsv(r).includes('\npower_w,100\n'));
 const t=M.cadTimeSeriesCsv(study.transient_heat).split('\n');
 assert.equal(t[0],'time_s,conditions_w/bc95,bodies/body3/minimum_k,bodies/body3/maximum_k,bodies/body3/stored_j');
 assert.equal(t.length,study.transient_heat.values.times_s.length+2);
 assert.ok(t[1].startsWith('0,,'),'no rate before the first interval');
 assert.throws(()=>M.cadTimeSeriesCsv(study.electric),e=>e.code==='CAD_EXPORT');
});

/** A sweep record over the busbar of cad_document_v12.md section 1, its points summarized from the server's
 * electric record (the reader checks the shape, not the physics). */
function sweepRecord(){
 const page=fs.readFileSync(path.join(__dirname,'../../docs/packages/simcase/cad_document_v12.md'),'utf8');
 const doc=JSON.parse(/```json\n([\s\S]*?)\n```/.exec(page)[1]),e=load('cad_study_records.json').electric;
 const summary=M.cadRecordSummary(e);
 return {result:'cad-sweep-v1',run:'r1',document:doc,study:'study8',settings:{h_mm:10},versions:structuredClone(e.versions),
  values:{parameter:structuredClone(doc.studies[1].parameter),points:[
   {value:10,status:'done',mesh_key:e.mesh_key,mesh:{nodes:e.mesh.nodes,tetrahedra:e.mesh.tetrahedra},summary},
   {value:20,status:'refused',code:'CAD_MESH_LIMIT',path:null,params:{reason:'elements',estimate:7e5,limit:6e5}},
   {value:40,status:'done',mesh_key:e.mesh_key,mesh:{nodes:e.mesh.nodes,tetrahedra:e.mesh.tetrahedra},summary},
   {value:80,status:'cancelled'}]}};
}

test('a cad-sweep-v1 record is read with exactly the fields of section 10, and tabled',()=>{
 const good=sweepRecord();
 assert.ok(M.isCadSweepRecord(good));
 assert.ok(M.isCadSweepRecord({...good,result:'cad-sweep-v2'}),'the new name of version 13 section 10, same shape');
 assert.equal(M.isCadSweepRecord({...good,result:'cad-sweep-v3'}),false);
 const measured={elapsed_s:3,phases:{mesh:1,electric:2},max_rss_mb:null};
 assert.ok(M.isCadSweepRecord({...good,measured:{...measured,points:good.values.points.map(()=>measured)}}));
 const bad=(change,why)=>{const x=structuredClone(good);change(x);assert.equal(M.isCadSweepRecord(x),false,why);};
 bad(x=>{x.colour='red';},'an unknown key');
 bad(x=>{x.study='study7';},'a study that is not a sweep');
 bad(x=>{x.document.version=11;},'a version 11 document');
 bad(x=>{x.values.points.pop();},'a point short');
 bad(x=>{x.values.points[0].value=11;},'a value that is not the sweep\'s');
 bad(x=>{x.values.points[3]={value:80,status:'done'};},'a done point without its summary');
 bad(x=>{x.values.points[2]={value:40,status:'cancelled'};x.values.points[3]={...good.values.points[0],value:80};},'a point after a cancelled one');
 bad(x=>{x.values.points.forEach(p=>{for(const k of Object.keys(p))if(k!=='value')delete p[k];p.status='cancelled';});},'every point cancelled');
 bad(x=>{x.values.points[1].code='MESH_LIMIT';},'a code that is not CAD_');
 bad(x=>{x.values.points[0].summary[0][1]=-0;},'a -0 in a summary');
 bad(x=>{x.values.points[0].summary.push(x.values.points[0].summary[0]);},'a name twice');
 bad(x=>{x.values.parameter.constraint='width';},'another parameter');
 bad(x=>{x.measured=measured;},'measured without its points');
 const csv=M.cadSweepCsv(good).split('\n');
 assert.equal(csv[0],'value,status,code,'+names(good.values.points[0].summary).join(','));
 assert.ok(csv[2].startsWith('20,refused,CAD_MESH_LIMIT,'));
 assert.equal(csv[4],'80,cancelled,'+','.repeat(good.values.points[0].summary.length));
 // two sweeps of one parameter compare; of another, not
 assert.deepEqual(M.compareCadRecords(good,good).summary,[]);
 const other=structuredClone(good);other.values.parameter.constraint='width';
 assert.throws(()=>M.compareCadRecords(good,other),e=>e.params.reason==='kind');
});
