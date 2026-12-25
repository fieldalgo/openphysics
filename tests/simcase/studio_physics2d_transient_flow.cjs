// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Transient 2D flow on the 2D physics page, the flow adapter's page part (workspace-physics2d-flow.mjs), registered
// before the code: K1 the setters write the shipped start-up channel from its geometry byte for byte and refuse in
// named words; K3 each setter and its removal give the document back, the type switch keeps the conditions; K5 a
// time table is shown and kept as written through Save and Open, and not edited; K9 equal English and Korean keys.
// T7 (the slider at each kept instant) is in the Python test through the shell's atInstant on the record fixture.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'../../examples/simcase',name+'.json'),'utf8'));
let F,P,S,V;
test.before(async()=>{
 V=await import(root+'workspace-physics2d-view.mjs');                    // registers the adapters, as the app does
 F=await import(root+'workspace-physics2d-flow.mjs');P=await import(root+'workspace-physics2d.mjs');
 S=await import(root+'workspace-physics2d-session.mjs');
});

test('K1: the setters write the shipped start-up channel from its geometry, byte for byte', ()=>{
 const shipped=load('transient_channel_startup');
 // from its geometry, materials and results with a Stokes entry that names nothing
 const start=JSON.parse(JSON.stringify(shipped));
 start.physics={flow:{type:F.STOKES}};start.study={type:'single'};start.mesh={element_size:'1 m'};
 let d=F.setType(start,F.TRANSIENT);
 for(const side of ['bottom','top'])d=F.setBoundary(d,side,{condition:'velocity',value:['0 m/s','0 m/s']});
 for(const side of ['left','right'])d=F.setBoundary(d,side,{condition:'traction',value:['0 Pa','0 Pa']});
 d=F.setBodyForce(d,['1 N/m^3','0 N/m^3']);d=F.setElementSize(d,'0.25 m');
 d=F.setStudyGrid(d,{start:0,step:0.025,count:100});
 assert.equal(JSON.stringify(d),JSON.stringify(shipped));
});

test('K1: the study grid and the initial velocity refuse in named words, the document unchanged', ()=>{
 const d=load('transient_channel_startup'),before=JSON.stringify(d);
 assert.throws(()=>F.setStudyGrid(d,{start:0,step:0,count:10}),/The step must be above 0 s\./);
 assert.throws(()=>F.setStudyGrid(d,{start:-1,step:0.1,count:10}),/The start must be 0 s or later\./);
 assert.throws(()=>F.setStudyGrid(d,{start:0,step:0.1,count:0}),/The steps are a whole number from 1 to 20000\./);
 assert.throws(()=>F.setStudyGrid(d,{start:0,step:0.1,count:20001}),/The steps are a whole number from 1 to 20000\./);
 assert.throws(()=>F.setStudyGrid(d,{start:0,step:0.1,count:2.5}),/whole number/);
 assert.throws(()=>F.setInitialVelocity(d,['1 Pa','0 m/s']),/is not a unit of the initial velocity/);
 const flat=load('flow_pipe_axisymmetric');
 assert.throws(()=>F.setType(flat,F.TRANSIENT),/Navier–Stokes flow in time is planar/);
 assert.throws(()=>F.setStudyGrid(load('flow_channel_post'),{start:0,step:0.1,count:2}),/Study times belong to/);
 assert.equal(JSON.stringify(d),before);
 const g=F.gridValues({start:0,step:0.1,count:30});
 assert.equal(g.length,31);assert.equal(g[3],0.3);assert.equal(g[30],3);
});

test('K3: each setter and its removal give the document back; the type switch keeps the conditions', ()=>{
 const d=load('transient_channel_startup'),text=JSON.stringify(d);
 assert.equal(JSON.stringify(F.setInitialVelocity(F.setInitialVelocity(d,['0.1 m/s','0 m/s']),null)),text);
 assert.deepEqual(F.setInitialVelocity(d,['0.1 m/s','0 m/s']).physics.flow.initial_velocity,['0.1 m/s','0 m/s']);
 const g=F.gridOf(d);assert.equal(JSON.stringify(F.setStudyGrid(d,g)),text);
 const steady=F.setType(d,F.NAVIER_STOKES),conditions=x=>JSON.stringify({...x.physics.flow,type:undefined,initial_velocity:undefined});
 assert.equal(conditions(steady),conditions(d));assert.deepEqual(steady.study,{type:'single'});
 const back=F.setType(steady,F.TRANSIENT);
 assert.equal(conditions(back),conditions(d));assert.equal(back.study.type,'transient');
 assert.deepEqual(back.study.time.values,F.gridValues(F.DEFAULT_GRID));
 assert.deepEqual(F.treeRows(d).map(r=>r[0]).slice(-2),['initial_velocity','study']);
 assert.equal(F.rowOfPath(d,'study.time.values'),'study');assert.equal(F.rowOfPath(d,'physics.flow.initial_velocity'),'initial_velocity');
 assert.equal(F.rowOfPath(load('flow_channel_post'),'study'),'type');
});

function withTable(){
 const d=load('transient_channel_startup');
 d.physics.flow.prescribed_velocity.top=[{waveform:'table',time:{unit:'s',values:[0,1,2.5]},values:{unit:'m/s',values:[0,1,1]}},'0 m/s'];
 return d;
}

test('K5: a time table is shown and kept as written, not edited; uneven times are shown and kept', ()=>{
 const d=withTable(),text=JSON.stringify(d);
 const row=F.treeRows(d).find(r=>r[0]==='boundaries.top');
 assert.match(row[2],/a time table \(3 points\), kept as written/);
 assert.throws(()=>F.setBoundary(d,'top',{condition:'velocity',value:['1 m/s','0 m/s']}),/a time table \(3 points\)/);
 // an edit elsewhere keeps the table as written
 assert.deepEqual(F.setElementSize(d,'0.2 m').physics.flow.prescribed_velocity.top,d.physics.flow.prescribed_velocity.top);
 // Save and Open
 const saved=S.writePhysics2dSession(d,[]),opened=S.readPhysics2dSession(JSON.parse(saved));
 assert.equal(JSON.stringify(opened.document),text);
 assert.equal(S.writePhysics2dSession(opened.document,[]),saved);
 const uneven=load('transient_channel_startup');uneven.study.time.values=[0,0.1,0.3];
 assert.match(F.treeRows(uneven).at(-1)[2],/uneven times \(3\), kept as written/);
 assert.equal(F.gridOf(uneven).uniform,false);
});

test('an initial velocity with its unit apart, and times by steps, are shown as they would be written in lists', ()=>{
 const list=F.setInitialVelocity(load('transient_channel_startup'),['0.1 m/s','0 m/s']),apart=JSON.parse(JSON.stringify(list));
 apart.physics.flow.initial_velocity={unit:'m/s',values:[0.1,0]};
 apart.study.time={unit:'s',start:0,stop:2.5,steps:100};
 assert.deepEqual(F.treeRows(apart),F.treeRows(list));
 assert.deepEqual(F.gridOf(apart),F.gridOf(list));
});

test('K9: the English and Korean words have the same keys, the Korean in Hangul', ()=>{
 assert.deepEqual(Object.keys(F.STRINGS.en).sort(),Object.keys(F.STRINGS.ko).sort());
 for(const k of ['kind_transient','initial_velocity','study_times','grid_text','uneven','table','no_axisymmetric'])
  assert.match(F.STRINGS.ko[k],/[\uac00-\ud7a3]/,k);
 assert.equal(F.kindWords(F.TRANSIENT),'Navier–Stokes flow in time');
});

test('T7: the slider\'s instant draws that instant of the record fixture', ()=>{
 const rec=JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures','physics2d-transient-startup-run-record.json'),'utf8'));
 // the adapter's record (the route adds its run's keys around it)
 const n=P.instantsOf(rec);assert.equal(n,rec.time.values.length);assert.equal(n,20);
 for(let k=0;k<n;k++){
  const at=P.atInstant(rec,k);
  for(const f of at.fields)assert.equal(f.values,rec.steps.fields[f.name][k],`${f.name} at ${k}`);
  assert.equal(at.vector.values,rec.steps.vector[k]);
  assert.deepEqual(at.boundary.rows,rec.steps.boundary_rows[k]);
  assert.deepEqual(at.values,rec.steps.values[k]);
  assert.match(P.instantText(rec,k),new RegExp(`^t = ${rec.time.values[k]} s \\(instant ${k+1} of ${n}\\)$`));
 }
 // the top level is the last instant, which the slider starts at
 assert.deepEqual(rec.values,rec.steps.values[n-1]);assert.equal(rec.vector.values,rec.steps.vector[n-1]);
 // the history: one series per name over every instant (time[0] included)
 const h=P.historyOf(rec);assert.deepEqual(h.series.map(s=>s.name),['bottom','left','right','top']);
 assert.equal(h.series[0].points.length,21);
 // the histories: the flow rates at every instant, the wall forces and the Newton residual at every step
 const all=P.historiesOf(rec);assert.deepEqual(all.map(x=>x.unit),['m²/s','N/m','1']);
 assert.deepEqual(all[1].series.map(s=>s.name),['bottom x','bottom y','top x','top y']);
 assert.equal(all[1].series[0].points.length,20);assert.equal(all[2].log,true);
});
