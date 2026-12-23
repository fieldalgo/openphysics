// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Natural frequencies (M1): the model (workspace-model3d-modes.mjs), a modes run's
// frequency table, each mode's surface, the CSV exports, compare rows and session version 2.
// Pre-registered (fixed before implementation; never loosened): K3 (one entry of type mechanics.modes3d
// with mode_count 6 when added; 0 and 101 refused in the editor in the engine's words), K5 (session
// version 2 with the modes record: write → read → write digests equal), K6 (a mode selector 1..n, the
// frequency table in Hz, the shape drawn at a scale, named "relative", never metres; the shown mode is
// mode i of the record), K7 (frequencies.csv as mode,frequency_Hz,relative_residual; one mode's shape),
// K8 (a modes pair compared by mode index; a mixed pair refused in the guard's words).
// model3d-modes-run-record.json is the /record of Studio's card 1 with Natural frequencies (4 modes;
// studio_structure3d_fixtures.py) through POST /api/model3d/run, run id h3d-00000000a001;
// test_studio_structure3d_fixtures.py checks it is the route's record.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {createHash}=require('node:crypto');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let N,E,S,C,R,M,F;
before(async()=>{
 N=await import(STATIC+'workspace-model3d-modes.mjs');E=await import(STATIC+'workspace-model3d-structure.mjs');
 S=await import(STATIC+'workspace-model3d-session.mjs');C=await import(STATIC+'workspace-model3d-compare.mjs');
 R=await import(STATIC+'workspace-model3d-recovery.mjs');M=await import(STATIC+'workspace-model3d.mjs');
 F=await import(STATIC+'workspace-model3d-fields.mjs');
});
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const record=()=>JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-modes-run-record.json'),'utf8'));
const sha=text=>createHash('sha256').update(text,'utf8').digest('hex');
const f32=b64=>new Float32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);

test('K3: Natural frequencies is one entry with mode_count 6; 0 and 101 are refused in the engine words',()=>{
 const {doc,notice}=N.addModes(card());
 assert.equal(notice,'Heat transfer settings removed; Undo restores them.');
 assert.deepEqual(doc.physics,{solid:{type:'mechanics.modes3d',supports:{},mode_count:6}});
 assert.throws(()=>N.setModeCount(doc,'0'),{message:'physics.solid.mode_count: a search returns at least one mode'});
 assert.throws(()=>N.setModeCount(doc,'101'),{message:'physics.solid.mode_count: at most 100 modes'});
 assert.throws(()=>N.setModeCount(doc,'2.5'),{message:'Enter the mode count as a whole number, such as 6.'});
 assert.throws(()=>N.setModeCount(doc,'six'),{message:'Enter the mode count as a whole number, such as 6.'});
 assert.equal(N.setModeCount(doc,'100').physics.solid.mode_count,100);
 assert.equal(N.setModeCount(doc,' 1 ').physics.solid.mode_count,1);
 assert.throws(()=>E.setTraction(doc,'x1',['1 MPa','0','0']),{message:'A natural frequency search takes no loads.'});
 const d=N.setMassDensity(doc,'Cu','8960 kg/m^3');assert.equal(d.materials.Cu.mass_density,'8960 kg/m^3');
 assert.throws(()=>N.setMassDensity(doc,'Cu','-1'),{message:'The mass density must be positive.'});
 assert.throws(()=>N.setMassDensity(doc,'Cu','1 kg'),{message:'kg is not a unit of mass density (kg/m^3, g/cm^3).'});
 const rows=E.solidRows(N.setModeCount(E.setSolidSupport(doc,'z0','fixed'),'4'));
 assert.deepEqual(rows.map(r=>r.label),['Natural frequencies (3D)','Elastic material and density','Mode count','Fixed 1','Free']);
 assert.equal(rows[2].note,'4');
 const tree=M.treeRows(doc,null,null,null,{runs:[record()]});
 assert.equal(tree.at(-1).label,'Run 1 · Natural frequencies · mode shapes');
});

test('components held by prescribed_displacement are listed, kept by an edit and not edited',()=>{
 const {doc}=N.addModes(card());
 doc.physics.solid={...doc.physics.solid,supports:{},prescribed_displacement:{z0:{x:'0 mm',y:'0 mm',z:'0 mm'},x0:{z:'0 mm',y:'0 mm'}}};
 const rows=E.solidRows(doc),head=rows[0],held=rows.filter(r=>r.key.startsWith('solid:held:'));
 assert.deepEqual([head.note,head.problem],['',false]);
 assert.deepEqual(held.map(r=>[r.label,r.note]),[['Held components','z0 · x, y, z = 0'],['Held components','x0 · y, z = 0']]);
 const edited=E.setSolidSupport(N.setModeCount(doc,'4'),'x1','roller');
 assert.deepEqual(edited.physics.solid.prescribed_displacement,doc.physics.solid.prescribed_displacement);
 const refused={run:{ok:false,path:'physics.solid.prescribed_displacement.x0.y',refused:'-'}};
 assert.deepEqual(E.solidRows(doc,refused).filter(r=>r.problem).map(r=>r.key).filter(k=>k.startsWith('solid:held')),['solid:held:x0']);
 const free={run:{ok:false,path:'physics.solid.prescribed_displacement',refused:'-'}};
 assert.equal(E.solidRows(doc,free)[0].problem,true);
 assert.deepEqual(E.heldComponents(E.addStructure(card()).doc),{});
});

test('K5: session version 2 with the modes document and record; write → read → write digests equal',()=>{
 const r=record(),doc=r.document;
 assert.equal(S.sessionVersion(doc,[r]),2);
 const text=S.writeModel3dSession(doc,null,[r]),read=S.readModel3dSession(JSON.parse(text));
 const again=S.writeModel3dSession(read.document,read.view,read.runs);
 console.log(`K5 modes: ${sha(text)} ${sha(again)} equal ${text===again}`);
 assert.equal(text,again);
 assert.equal(S.canonicalDigest(read.runs[0]),S.canonicalDigest(r));
 const bad=structuredClone(r);delete bad.surface.mode_shapes;
 assert.throws(()=>S.writeModel3dSession(doc,null,[bad]),/^Error: Run 1 of the 3D model is not a /);
 const v=R.valuesOnlyRecord(r);assert.equal(v.maps,'not kept');assert.ok(S.isRecord(v,2));
 assert.equal(v.counts.surface_nodes,f32(r.surface.positions).length/3);
});

test('K6: each mode drawn is mode i of the record, at its scale, in relative units',()=>{
 const r=record(),n=N.modeCountOf(r),s=r.surface,all=f32(s.mode_shapes),rest=f32(s.positions),nodes=rest.length/3;
 assert.equal(n,4);assert.equal(all.length,n*nodes*3);
 for(let m=1;m<=n;m++){
  const phi=all.subarray((m-1)*nodes*3,m*nodes*3),scale=N.modeScale(r,m),view=N.modesSurface(r,m);
  assert.ok(scale>0);
  const pos=f32(view.positions),val=f32(view.temperature);
  for(let k=0;k<rest.length;k++)assert.equal(pos[k],Math.fround(rest[k]+scale*phi[k]));
  for(let i=0;i<nodes;i++)assert.equal(val[i],Math.fround(Math.hypot(phi[3*i],phi[3*i+1],phi[3*i+2])));
  assert.equal(view.mode,m);assert.equal(view.temperature_min.unit,'relative');assert.equal(view.temperature_max.unit,'relative');
  const largest=Math.max(...Array.from({length:nodes},(_,i)=>Math.hypot(phi[3*i],phi[3*i+1],phi[3*i+2])));
  assert.ok(Math.abs(largest/s.mode_shape_max.values[m-1]-1)<1e-6);
  const z=f32(N.modesSurface(r,m,'mode_shape_z').temperature);
  for(let i=0;i<nodes;i++)assert.equal(z[i],phi[3*i+2]);
  assert.match(N.modeText(r,m),new RegExp(`^Mode ${m} · `));
  assert.match(N.modeText(r,m),/relative/);assert.doesNotMatch(N.modeText(r,m),/ m[ ,.)]|metre/);
 }
 assert.throws(()=>N.modeShape(r,0),{message:'mode: 1 to 4'});assert.throws(()=>N.modeShape(r,5),{message:'mode: 1 to 4'});
 for(const q of N.QUANTITIES)assert.equal(q.unit,'relative');
 assert.deepEqual(F.quantitiesOf(r).map(q=>q.field),N.QUANTITIES.map(q=>q.field));
 const rows=N.frequencyRows(r.values);
 assert.deepEqual(rows.map(x=>x[0]),['1','2','3','4']);
 rows.forEach((row,k)=>assert.equal(row[1],N.frequencyText(r.values.frequencies[k].frequency.value)));
 assert.match(rows[0][1],/ (Hz|kHz|MHz|GHz)$/);
 // post hoc (the browser showed "Drawn × 0" for a tiny scale): the scale's words keep its figures
 assert.equal(N.scaleText(33),'33');assert.equal(N.scaleText(1.1e-12),'1.1e-12');assert.equal(N.scaleText(2.5e7),'2.5e+7');
 for(let m=1;m<=4;m++)assert.doesNotMatch(N.modeText(r,m),/Drawn × 0 /);
 assert.equal(N.frequencyText(276952837.168362),'276.953 MHz');assert.equal(N.frequencyText(12619.144125),'12.6191 kHz');
});

test('K7: frequencies.csv and one mode shape CSV from the record',()=>{
 const r=record(),lines=N.frequenciesCsv(r).trim().split('\n');
 assert.equal(lines[0],'mode,frequency_Hz,relative_residual');
 lines.slice(1).forEach((l,k)=>{const [m,f,res]=l.split(',');assert.equal(+m,k+1);
  assert.equal(+f,r.values.frequencies[k].frequency.value);assert.equal(+res,r.values.frequencies[k].relative_residual);});
 const shape=N.modeShapeCsv(r,2).trim().split('\n'),nodes=f32(r.surface.positions).length/3;
 assert.match(shape[0],/^# mode 2: .* Hz; mode shape relative/);
 assert.equal(shape[1],'x_m,y_m,z_m,mode_shape_x,mode_shape_y,mode_shape_z');
 assert.equal(shape.length,nodes+2);
 const phi=f32(r.surface.mode_shapes).subarray(nodes*3,nodes*6);
 assert.equal(+shape[2].split(',')[3],phi[0]);
});

test('K8: a modes pair is compared by mode index; a structure and modes pair is refused',async()=>{
 const a=record(),b=structuredClone(a);b.run='h3d-00000000a002';
 b.values.frequencies=b.values.frequencies.slice(0,3).map(f=>({...f,frequency:{...f.frequency,value:f.frequency.value*1.01}}));
 const rows=N.modesCompareRows(a,b);
 assert.equal(rows.length,5);
 assert.equal(rows[0][0],'Frequency, mode 1');assert.equal(rows[3][2],'—');assert.equal(rows[3][3],'—');
 assert.equal(rows[0][3],`${Number((b.values.frequencies[0].frequency.value-a.values.frequencies[0].frequency.value).toPrecision(6))} Hz`);
 assert.equal(C.pairProblem([a,b],0,1),null);
 const structure=JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-elasticity-run-record.json'),'utf8'));
 assert.equal(C.pairProblem([structure,a],0,1),'Compare takes two runs of one study type; Run 2 is natural frequencies, Run 1 is steady.');
});
