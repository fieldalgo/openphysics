// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D magnetics, the time-harmonic types and the core loss: the setters, the tree, the values and maps of a record, its
// session (registered 2026-12-23: G6, G10). The records are studio_session_fixtures/magnetics2d-harmonic.json, written by
// test_studio_magnetics2d_harmonic.py.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const DIR='../../packages/simcase/src/simcase/studio/static/';
const json=(...p)=>JSON.parse(fs.readFileSync(path.join(__dirname,...p),'utf8'));
const example=name=>json('../../examples/simcase',`${name}.json`);
const RECORDS=json('studio_session_fixtures/magnetics2d-harmonic.json');
let M,S;
test.before(async()=>{M=await import(DIR+'workspace-magnetics2d.mjs');S=await import(DIR+'workspace-magnetics2d-session.mjs');});
const row=(rows,label)=>rows.find(r=>r[0]===label)?.[1];
/** The leaves of two trees that differ, as paths. */
function changed(a,b,at=''){
 if(a===b)return [];
 if(a===null||b===null||typeof a!=='object'||typeof b!=='object')return [at];
 return [...new Set([...Object.keys(a),...Object.keys(b)])].flatMap(k=>changed(a[k],b[k],at?`${at}.${k}`:k));
}

test('G6: each setter changes its value and nothing else',()=>{
 const pair=example('eddy_current_busbar_pair'),rod=example('induction_rod_axisymmetric'),[p]=Object.keys(pair.physics),[h]=Object.keys(rod.physics);
 const [a]=Object.keys(pair.physics[p].conductors);
 const cases=[
  [pair,M.setFrequencies(pair,'60 Hz, 2.5 kHz'),`physics.${p}.frequency`,{unit:'Hz',values:[60,2500]}],
  [pair,M.setFrequencies(pair,'60 Hz'),`physics.${p}.frequency`,'60 Hz'],
  [pair,M.setPhasor(pair,a,'3 A','90 deg'),`physics.${p}.conductors.${a}.current`,{amplitude:'3 A',phase:'90 deg'}],
  [pair,M.setPhasor(pair,a,'3 A','0 deg'),`physics.${p}.conductors.${a}.current`,'3 A'],
  [pair,M.setPhasor(pair,a,'',''),`physics.${p}.conductors.${a}.current`,undefined],
  [pair,M.setMaterialValue(pair,'copper','electrical_conductivity','3e7 S/m'),'materials.copper.electrical_conductivity','3e7 S/m'],
  [rod,M.setFrequencies(rod,'20 kHz'),`physics.${h}.frequency`,'20 kHz'],
  [rod,M.setPhasor(rod,'solenoid','5 A','30 deg'),`physics.${h}.coils.solenoid.current`,{amplitude:'5 A',phase:'30 deg'}],
  [rod,M.setMaterialValue(rod,'copper','thermal_conductivity','60 W/(m K)'),'materials.copper.thermal_conductivity','60 W/(m K)'],
  [rod,M.setMaterialValue(rod,'copper','relative_permeability','2'),'materials.copper.relative_permeability',2]];
 for(const [before,after,where,value] of cases){
  assert.ok(changed(before,after).every(k=>k===where||k.startsWith(where+'.')),where);assert.ok(changed(before,after).length,where);
  assert.deepEqual(where.split('.').reduce((t,k)=>t[k],after),value);
  const back=S.readMagnetics2dSession(JSON.parse(S.writeMagnetics2dSession(after)));assert.deepEqual(back.document,after);
 }
});

test('the setters refuse in named words',()=>{
 const pair=example('eddy_current_busbar_pair'),rod=example('induction_rod_axisymmetric'),bars=example('transient_eddy_busbar_pair');
 const [a,b]=Object.keys(Object.values(pair.physics)[0].conductors);
 for(const [act,words] of [
  [()=>M.setFrequencies(pair,''),/Enter the frequency/],[()=>M.setFrequencies(pair,'50 T'),/T is not a unit of the frequency/],
  [()=>M.setFrequencies(pair,'50 Hz, 0.05 kHz'),/listed once/],[()=>M.setFrequencies(pair,'-1 Hz'),/must not be negative/],
  [()=>M.setFrequencies(rod,'1 kHz, 2 kHz'),/one frequency/],[()=>M.setFrequencies(rod,'0 Hz'),/must be positive/],[()=>M.setFrequencies(bars,'1 Hz'),/Only a time-harmonic/],
  [()=>M.setPhasor(rod,'solenoid','',''),/A coil has a current/],[()=>M.setPhasor(bars,'a','1 A','0 deg'),/Only a time-harmonic/],
  [()=>M.setDrive(pair,a,'current',{waveform:'constant',value:'1 A'}),/a peak current and a phase/],[()=>M.setTimes(pair,'1 s',10),/frequencies, not times/],
  [()=>M.setFluxWall(pair,'left','1 Wb/m'),/edited in the document/],[()=>M.setMaterialValue(pair,'copper','thermal_conductivity','1 W/(m K)'),/The screen edits/]])assert.throws(act,{message:words});
 const back=structuredClone(pair),e=Object.values(back.physics)[0];e.return_conductor=b;delete e.conductors[b].current;delete e.prescribed_magnetic_vector_potential;
 assert.throws(()=>M.setPhasor(back,b,'1 A','0 deg'),/is the return conductor/);
 assert.ok(M.treeRows(back).some(r=>r[0]==='return'&&r[2].includes(b)));assert.ok(M.readOnlyRow(back,`conductors.${b}`));
});

test('the tree shows every input; what the page does not edit opens read only',()=>{
 const doc=RECORDS['core loss'].document,rows=M.treeRows(doc).map(r=>r.slice(1).join(': '));
 for(const text of ['2D magnetics: Eddy currents at frequencies','Frequency: 50 Hz, 400 Hz','Materials: laminated: μr 1000','Drives: a: current 200 A (region a)',
  'Drives: b: current 200 A ∠ 60 deg (region b)','Flux walls: left: 0 Wb/m','Core loss: core: steinmetz'])assert.ok(rows.includes(text),text);
 assert.ok(M.readOnlyRow(doc,'core.core').some(([k,v])=>k==='reference core loss density'&&v==='1e4 W/m^3'));
 const rod=M.treeRows(RECORDS.induction.document).map(r=>r.slice(1).join(': '));
 for(const text of ['Frequency: 17469.2 Hz','Materials: copper: μr 1, σ 5.8e7 S/m, k 50 W/(m K)','Drives: solenoid: current 10 A, 1 turns (region winding)','Temperature: right: 300 K'])assert.ok(rod.includes(text),text);
 assert.ok(M.readOnlyRow(RECORDS.induction.document,'prescribed_temperature.right'));
 assert.ok(M.treeRows(RECORDS['transient core loss'].document).some(r=>r[0]==='core_period'&&r[2]==='2.5 ms'));
 assert.equal(M.readOnlyRow(doc,'materials.copper'),null);
});

test('the menu, the maps and the graphs of a record',()=>{
 const r=RECORDS['core loss'],menu=M.menuOf(r);
 assert.deepEqual([menu.axis,menu.note,menu.entries.map(e=>e.label)],['frequency','every frequency keeps its field maps',['50 Hz','400 Hz']]);
 for(const field of Object.keys(r.fields)){                    // each frequency has its own map
  const [low,high]=[0,1].map(k=>Array.from(M.fieldValues(r,field,k)));
  assert.equal(low.length,r.fields[field].where==='nodes'?r.mesh.node_count:r.mesh.triangle_count);assert.notDeepEqual(low,high,field);
 }
 assert.deepEqual(M.seriesOf(r).map(s=>[s.name,s.unit,Object.keys(s.lines)]),[['joule_power_per_depth','W/m',['Joule loss per depth']],['core_loss_per_depth','W/m',['Core loss per depth']],
  ['resistance_per_length','Ohm/m',['a','b']],['inductance_per_length','H/m',['a','b']]]);
 const rod=RECORDS.induction,t=M.fieldModel(rod,'temperature',0);
 assert.equal(M.menuOf(rod).axis,'none');assert.deepEqual(M.seriesOf(rod),[]);assert.equal(t.unit,'K');assert.ok(t.min>=299.99&&t.max<400);
 assert.match(M.fieldNote(rod,'temperature'),/^One way: the temperature does not change/);assert.match(M.fieldNote(rod,'current_density'),/not rms/);
 const bars=RECORDS['transient core loss'],one=M.fieldValues(bars,'core_loss_density',bars.kept[0]);
 assert.deepEqual(one,M.fieldValues(bars,'core_loss_density',bars.kept.at(-1)));assert.ok(Math.max(...one)>0);assert.match(M.fieldNote(bars,'core_loss_density'),/One map for the run/);
});

test('G10: the values give peak currents with the document\'s phase, the frequency chosen, kelvin and the core loss per region',()=>{
 const r=RECORDS['core loss'],low=M.valueRows(r,0),high=M.valueRows(r,1);
 assert.equal(row(low,'Frequency'),'50 Hz');assert.equal(row(high,'Frequency'),'400 Hz');
 assert.match(row(high,'b: Current'),/^200 A ∠ 60 deg · Peak values, not rms\.$/);assert.match(row(high,'a: Current'),/^200 A · Peak/);
 for(const label of ['Joule loss per depth','a: Resistance per length R′','Core loss'])assert.notEqual(row(low,label),row(high,label),label);
 const core=r.values.core_loss.regions.core.core_loss_per_depth.values;
 assert.ok(row(high,'Core loss: core').includes(`, ${M.sig(core[1])} W/m (steinmetz)`));assert.match(row(high,'Core loss'),/Not part of the Joule loss/);
 assert.match(row(high,'a: Skin depth'),/elements per skin depth at the surface, at 400 Hz/);
 const rod=M.valueRows(RECORDS.induction);
 assert.match(row(rod,'Temperature'),/^300 K to 30\d\.\d+ K$|^300 K to 3\d\d(\.\d+)? K$/);assert.match(row(rod,'rod: Joule loss'),/ W$/);assert.match(row(rod,'Heat out'),/ W$/);
 const bars=M.valueRows(RECORDS['transient core loss']);
 assert.match(row(bars,'Core loss window'),/^0\.0025 s to 0\.005 s; its ends differ by .* of the range of B; B differs by .* from the period before/);
});

test('0 Hz says what it is, and a skin depth without end is left out',()=>{
 const r=structuredClone(RECORDS['core loss']),bytes=Buffer.from(r.instants,'base64');bytes.writeDoubleLE(0,0);r.instants=bytes.toString('base64');
 r.values.averages+='; 0 Hz is the limit of a slow sine of that amplitude: a constant current of the same value has twice the loss and energy';
 r.values.skin_depth.regions.a.skin_depth.value=null;
 assert.match(row(M.valueRows(r,0),'0 Hz'),/limit of a slow sine/);assert.equal(row(M.valueRows(r,1),'0 Hz'),undefined);assert.equal(row(M.valueRows(r,0),'a: Skin depth'),undefined);
});

test('a session keeps each record; one without its core loss map is refused',()=>{
 for(const [name,r] of Object.entries(RECORDS)){
  const text=S.writeMagnetics2dSession(r.document,[r]),back=S.readMagnetics2dSession(JSON.parse(text));
  assert.equal(back.version,2);assert.equal(S.writeMagnetics2dSession(back.document,back.runs),text);assert.equal(S.canonicalDigest(back.runs[0]),S.canonicalDigest(r),name);
 }
 for(const name of ['core loss','transient core loss']){const bad=structuredClone(RECORDS[name]);bad.frames.core_loss_density=[];
  assert.throws(()=>S.writeMagnetics2dSession(bad.document,[bad]),/lacks the core_loss_density maps/);}
});
