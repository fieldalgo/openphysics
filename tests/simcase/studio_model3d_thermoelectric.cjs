// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's thermoelectric documents (workspace-model3d-thermoelectric.mjs), a session with their records, and
// the drawn surfaces. Checks registered before the code: S4 every number shown is the summary's in six digits; S5 the
// figures of merit; S10 an edit changes one value and nothing else; S11 the word tables; S12 sessions. The records
// come from the server's route: test_studio_thermoelectric3d.py writes them to the file named by THERMO_RECORDS.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
// test_studio_thermoelectric3d.py names the folder of the package it imports, which may be an installed one
const STATIC=process.env.STUDIO_STATIC?require('node:url').pathToFileURL(process.env.STUDIO_STATIC+path.sep).href:'../../packages/simcase/src/simcase/studio/static/';
const EXAMPLES=path.join(__dirname,'..','..','examples','simcase');
const example=name=>JSON.parse(fs.readFileSync(path.join(EXAMPLES,`thermoelectric_${name}.json`),'utf8'));
let T,S,M,R;
before(async()=>{
 T=await import(STATIC+'workspace-model3d-thermoelectric.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');
});
const records=process.env.THERMO_RECORDS?JSON.parse(fs.readFileSync(process.env.THERMO_RECORDS,'utf8')):null;
const withRecords=(name,f)=>test(name,{skip:records?false:'needs THERMO_RECORDS'},f);
const text=x=>JSON.stringify(x);
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const u32=b64=>{const b=Buffer.from(b64,'base64');return new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const six=v=>String(Number(Number(v).toPrecision(6)));

test('S11: the two word tables have the same keys, and every Korean entry has Hangul or is a joining sign',()=>{
 const {en,ko}=T.STRINGS;assert.deepEqual(Object.keys(en).sort(),Object.keys(ko).sort());
 for(const [k,v] of Object.entries(ko)){assert.ok(v.length&&en[k].length,k);if(!['and','to'].includes(k))assert.match(v,/[가-힣]/,k);}
});

test('S10: each kind of value is set as typed; nothing else changes, an equal value and Undo give the document back',()=>{
 const contact=example('contact_cooling'),couple=example('couple_cooler'),name=d=>Object.keys(d.physics)[0];
 for(const [doc,group,key,value,at] of [[contact,'inward_current','z0','0.31 A',p=>p.inward_current],
  [contact,'prescribed_electric_potential','z1','2 mV',p=>p.prescribed_electric_potential],
  [couple,'prescribed_temperature','bridge.z1','-5 degC',p=>p.prescribed_temperature],
  [contact,'contact:solder','electrical_contact_conductance','2e4 S/cm^2',p=>p.contact.solder],
  [contact,'contact:solder','thermal_contact_conductance','3 W/(cm^2 K)',p=>p.contact.solder]]){
  const was=text(doc),next=T.setThermoValue(doc,group,key,`  ${value} `),entry=next.physics[name(next)];
  assert.equal(text(doc),was);assert.equal(at(entry)[key],value);
  const back=JSON.parse(text(next));at(back.physics[name(back)])[key]=at(doc.physics[name(doc)])[key];
  assert.equal(text(back),was,`${group} ${key}`);
  assert.equal(T.setThermoValue(next,group,key,value),next);
  const h=new M.Model3dHistory(doc);h.record(next);assert.equal(text(h.undo()),was);
 }
});

test('S10: a value without its unit, a stepped current and an entry that is not there are not set',()=>{
 const doc=example('contact_cooling'),pulse=example('pulse_cooling');
 for(const raw of ['','0.3','A','0.3A','one A','1e8'])assert.throws(()=>T.setThermoValue(doc,'inward_current','z0',raw),e=>e.message===T.STRINGS.en.value_form&&e.ko===T.STRINGS.ko.value_form,raw);
 for(const [d,g,k] of [[pulse,'inward_current','z0'],[doc,'inward_current','z9'],[doc,'convection','z1'],[doc,'contact:none','thermal_contact_conductance'],[doc,'contact:solder','between']])
  assert.throws(()=>T.setThermoValue(d,g,k,'1 A'),/no editable value/);
});

test('the tree: one row per value, the refused one marked; no heat rows',()=>{
 const doc=example('contact_cooling'),rows=M.treeRows(doc,null,null,null);
 assert.deepEqual(rows.filter(r=>r.key.startsWith('te')).map(r=>r.key),['te','te:prescribed_electric_potential:z1','te:inward_current:z0','te:prescribed_temperature:z1','te:contact:solder','te:other'].sort((a,b)=>
  ['te','te:inward_current:z0','te:prescribed_electric_potential:z1','te:prescribed_temperature:z1','te:contact:solder','te:other'].indexOf(a)-['te','te:inward_current:z0','te:prescribed_electric_potential:z1','te:prescribed_temperature:z1','te:contact:solder','te:other'].indexOf(b)));
 assert.ok(!rows.some(r=>r.key.startsWith('heat')));assert.ok(rows.filter(r=>r.key.startsWith('te')).every(r=>/[가-힣]/.test(r.labelKo)));
 const off=p=>({run:{ok:false,refused:'no',path:p}});
 for(const [p,key] of [['physics.cooler.inward_current.z0','te:inward_current:z0'],['physics.cooler.contact.solder.between[1]','te:contact:solder'],['physics.cooler.initial_temperature','te:other'],
  ['materials.p_type.seebeck_coefficient','te']])
  assert.deepEqual(T.thermoRows(doc,off(p)).filter(r=>r.problem).map(r=>r.key),[key],p);
 assert.deepEqual(T.thermoRows(doc).filter(r=>r.problem),[]);
 assert.equal(T.thermoRows({physics:{heat:{type:'thermal.steady3d'}}}).length,0);
});

// a steady run's values as the summary gives them
const values=(heat,power,load)=>({balance:{outward_heat_rate_by_boundary:{cold:{value:-heat,unit:'W'},hot:{value:heat+power,unit:'W'}},
 inward_electric_power:{value:power,unit:'W'},...(load===undefined?{}:{resistor_power:{value:load,unit:'W'}})}});
test('S5: the figure of merit, or why there is none',()=>{
 const cop=T.performance(values(.12,.3),'cold');assert.equal(cop.kind,'cop');assert.ok(Math.abs(cop.value/.4-1)<=1e-12);
 assert.match(cop.definition.en,/heat taken in through the side ÷ electric power in \(cold\): 0\.12 W ÷ 0\.3 W/);assert.match(cop.definition.ko,/\(cold\): 0\.12 W ÷ 0\.3 W/);
 const eff=T.performance(values(.24,-.015,.015),'cold');assert.equal(eff.kind,'efficiency');assert.ok(Math.abs(eff.value/.0625-1)<=1e-12);assert.equal(eff.text.en,'Efficiency = 6.25 %');
 const why=(v,side)=>T.performance(v,side).why?.en;
 assert.equal(why(values(.12,.3),'hot'),T.STRINGS.en.p_no_heat);
 for(const p of [0,1e-11,-1e-11])assert.equal(why(values(.12,p),'cold'),T.STRINGS.en.p_no_power);
 assert.equal(why(values(.24,-.015),'cold'),T.STRINGS.en.p_no_load);
 assert.equal(why(values(.24,-.015,0),'cold'),T.STRINGS.en.p_no_power);
 assert.equal(T.performance(values(.12,.3),'nowhere'),null);
});

withRecords('S5: the examples\' COP and efficiency, from the summary by hand',()=>{
 const c=records.couple_cooler.record.values,g=records.generator_leg.record.values,q=(v,f)=>-v.balance.outward_heat_rate_by_boundary[f].value;
 const cop=T.performance(c,'bridge.z1').value,eff=T.performance(g,'z1').value;
 console.log(`S5 COP ${cop}, efficiency ${eff}`);
 assert.ok(Math.abs(cop/(q(c,'bridge.z1')/c.balance.inward_electric_power.value)-1)<=1e-12);
 assert.ok(Math.abs(eff/(g.balance.resistor_power.value/q(g,'z1'))-1)<=1e-12);
});

withRecords('S4: every number of the page is the command line\'s in six digits, signs kept; a run in time has no figure of merit',()=>{
 const state={field:'temperature',side:'',mode:'run',live:'h3d-000000000000',same:true,unit:'mm',probe:null,lang:'en'};
 for(const [name,{record,expected}] of Object.entries(records)){
  const timed=T.isThermoTimed(record),times=timed?T.thermoTimes(record):[null],b=expected.balance,pick=(q,i)=>i===null?q.value:q.values[i-1];
  for(const i of timed?[1,times.length-1]:[null]){
   const page=T.thermoRunPage(1,record,{...state,i}).replace(/<svg.*?<\/svg>/gs,''),plain=page.replace(/<[^>]*>/g,'|');
   const has=(v,u)=>assert.ok(plain.includes(`|${six(v)} ${u}`),`${name} ${i}: ${six(v)} ${u}`);
   for(const f of Object.keys(b.inward_current)){has(pick(b.inward_current[f],i),'A');has(pick(b.terminal_electric_potential[f],i),'V');}
   for(const q of Object.values(b.outward_heat_rate_by_boundary))has(pick(q,i),'W');
   has(pick(b.inward_electric_power,i),'W');for(const k of ['resistor_power','contact_joule_power','heat_storage_rate'])if(b[k])has(pick(b[k],i),'W');
   for(const c of Object.values(expected.contact??{}))for(const s of Object.values(c.sides))for(const k of ['minimum_temperature','maximum_temperature','mean_temperature'])has(i===null?s[k].value:s[k].values[i],'K');
   has(i===null?expected.maximum_temperature.value:expected.maximum_temperature.values[i],'K');has(i===null?expected.minimum_temperature.value:expected.minimum_temperature.values[i],'K');
   assert.equal(page.includes('data-m3-te-range'),timed);assert.ok(!T.thermoRunPage(1,record,{...state,i,field:'electric_potential'}).includes('data-m3-te-range'));
   assert.equal(page.includes('data-m3-te-side'),!timed);assert.equal(page.includes(T.STRINGS.en.no_performance_time.replace("'",'&#39;')),timed);
   const told=expected.diagnostics.filter(d=>d.severity==='info');      // S8: the notices, folded, with their number
   assert.ok(told.length>0&&page.includes(`<details id="m3-te-notices">`)&&plain.includes(`${T.STRINGS.en.notices} (${told.length})`));
   assert.equal(page.match(/<li>I-/g).length,told.length);const read=page.replace(/&quot;/g,'"').replace(/&#39;/g,"'").replace(/&lt;/g,'<').replace(/&gt;/g,'>').replace(/&amp;/g,'&');
   for(const d of told)assert.ok(read.includes(`<li>${d.code} · ${d.path}: ${d.message}</li>`),d.message);
   for(const k of ['sign_current','sign_heat','sign_power','sign_parts'])assert.ok(page.includes(T.STRINGS.en[k]),k);
   // S11: every English text of the page has its Korean beside it
   for(const m of page.matchAll(/data-cad-ko="([^"]*)"[^>]*>([^<]*)</g))if(/[A-Za-z]{4,}/.test(m[2].replace(/[a-z_]+\.[a-z0-9]+|copper|p_type|solder|leg|other|bridge|pad_[np]/g,'')))assert.match(m[1],/[가-힣]/,m[2]);
  }
 }
});

withRecords('the drawn surface is the record\'s arrays; a contact face is there once per side',()=>{
 const {record,live}=records.contact_cooling,s=record.surface;
 assert.equal(T.thermoSurface(record,'temperature',null).surface,s);
 assert.equal(T.thermoSurface(record,'electric_potential',null).surface.temperature,s.electric_potential);
 const j=T.thermoSurface(record,'current_density_magnitude',null).surface,want=f32(s.current_density_magnitude),got=f32(j.temperature);
 assert.equal(got.length,3*want.length);for(let t=0;t<want.length;t++)assert.ok(got[3*t]===want[t]&&got[3*t+2]===want[t]);
 assert.deepEqual(j.temperature_max,s.current_density_magnitude_max);
 const twin=s.faces.filter(f=>'of' in f);assert.equal(twin.length,1);
 const lit=new Set([...twin[0].plus,...twin[0].minus,...s.faces[twin[0].of].plus,...s.faces[twin[0].of].minus]);assert.equal(lit.size,2);
 assert.ok(u32(s.triangle_faces).includes(twin[0].id));
 const pulse=records.pulse_cooling,n=T.thermoTimes(pulse.record).length;
 assert.ok(T.thermoSurface(pulse.record,'temperature',0).surface&&T.thermoSurface(pulse.record,'temperature',n-1).surface);
 assert.equal(T.thermoSurface(pulse.record,'temperature',3).why.en,T.STRINGS.en.recompute_time);
 assert.equal(T.thermoSurface(pulse.record,'temperature',3,{live:pulse.live.temperature}).surface.temperature,pulse.live.temperature.temperature);
 assert.equal(T.thermoSurface(pulse.record,'electric_potential',3).why.en,T.STRINGS.en.recompute_field);
 assert.equal(T.thermoSurface(pulse.record,'electric_potential',0,{live:pulse.live.electric_potential}).why.en,T.STRINGS.en.no_interval);
 const v=T.thermoSurface(pulse.record,'electric_potential',3,{live:pulse.live.electric_potential}).surface;
 assert.equal(v.temperature,pulse.live.electric_potential.values);assert.deepEqual(v.temperature_max,pulse.live.electric_potential.maximum);
});

withRecords('S12: sessions: write, read, write the same bytes; a changed record is refused; recovery without the map',()=>{
 for(const [name,{record}] of Object.entries(records)){
  const t=S.writeModel3dSession(record.document,null,[record]),back=S.readModel3dSession(JSON.parse(t));
  assert.equal(back.version,2);assert.equal(S.writeModel3dSession(back.document,back.view,back.runs),t,name);
  for(const spoil of [r=>{delete r.surface.temperature;},r=>{r.result='thermoelectric-steady3d-run-v2';},r=>{r.document_sha256='x';},r=>{r.mesh.nodes='<b>';},
   ...(T.isThermoTimed(record)?[r=>{delete r.values.study;},r=>{r.frames=[3,1];}]:[r=>{delete r.surface.heat_flux_magnitude;}])]){
   const bad=JSON.parse(text(record));spoil(bad);assert.equal(S.isRecord(bad,2),false,`${name} ${spoil}`);}
  const small=R.valuesOnlyRecord(record);assert.equal(small.maps,'not kept');assert.ok(S.isRecord(small,2));assert.ok(!('surface' in small));
  assert.equal(small.counts.surface_triangles,record.surface.counts.triangles);assert.equal(small.counts.surface_nodes,record.surface.counts.vertices);
  assert.equal(M.keptRunFor(record.document,[record]),0);
  const page=T.thermoRunPage(1,small,{i:T.isThermoTimed(small)?2:null,field:'temperature',side:'',mode:'run',live:null,same:true,unit:'mm',probe:null,lang:'ko'});
  assert.ok(page.includes(T.STRINGS.ko.recompute_map)&&page.includes('data-m3-run-act="recompute"'));
 }
 assert.throws(()=>S.readModel3dSession({format:'openphysics-studio-session',version:1,application:'model3d',document:example('generator_leg')}),/version 1 model3d session holds no thermoelectric\.steady3d/);
});

test('a text of the document is shown as text',()=>{
 const doc=example('contact_cooling');doc.physics.cooler.inward_current={'<img src=x>':'1 A'};doc.physics.cooler.convection={'<b>':{heat_transfer_coefficient:'<i>',ambient_temperature:'1 K'}};
 for(const s of ['te','te:inward_current:<img src=x>','te:other','materials','study'])assert.doesNotMatch(T.thermoSettings(doc,s),/<img|<i>|<b>/);
});
