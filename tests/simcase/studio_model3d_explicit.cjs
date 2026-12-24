// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's explicit dynamics (mechanics.explicit_dynamics3d) in workspace-model3d-explicit.mjs: the documents the
// setters write, the tree rows, the refusals, the record in a session, the output-time slider and its surfaces, the
// histories, the warnings and the words.
// Checks:
//  X1  Add Explicit dynamics writes physics.solid with an initial velocity of 0 per region and no contact, and a
//      time-dependent study; the tree marks "nothing would move"; Remove gives the document back byte for byte;
//  X2  the drives (a constant, a sine, a table; a factor without a unit) are written as the kind reads them and read
//      back as written; each form writes its entry and Delete removes it byte for byte;
//  X3  the setters refuse a Poisson ratio above 0.45, a component prescribed twice, a support with a motion, a zero
//      normal, a safety factor above 1 and decreasing output times, before the document changes;
//  X4  the slider runs over every output time, the last first, with its words in aria-valuetext; an interpolated
//      output is marked; a kept instant draws from the record (u at scale 1 by default, any other scale labelled),
//      an instant the record does not keep needs a held run;
//  X5  the warnings shown are the record's (the fixture: W-PENETRATION on the contact row); the energy warning's
//      sentence is shown only with the server's hint; the line that their absence is not accuracy is always there;
//      a stopped run's banner gives the kind's words;
//  X6  the values give the run maxima of every output (the summary's) and the impulse; the histories are graphed
//      against every output time; the cost line gives the kind's numbers;
//  X7  version 2 sessions hold the record (write → read → write equal); version 1 refuses it; Compare takes two runs of
//      this kind and refuses a pair with another kind;
//  X8  the English and Korean words have equal key sets, the Korean entries in Hangul;
//  X9  the colour bar names each field of the run and its unit (the contact force in N), never a temperature in K;
//  X10 a cut answer of a field takes the server's unit (|v| in m/s), not a temperature's;
//  X11 the output a run shows is the one chosen for it only while that is one of its own; else its last;
//  X12 a stop is shown as current only while the document is the one that ran; after an edit it is an earlier one's;
//  X13 the contact warnings (sphere size, resolution, step) are shown each with its own id, on the contact row whose
//      path they name or, for the penalty factor, on the step row;
//  X14 J2 plasticity: the material row names the model and its hardening (not "undefined"), W-EXPLICIT-PLASTIC-SHOCK
//      is shown with its own id on the row its path names, D_p is graphed with the energies and the plasticity block
//      is in the values.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const FIXTURES=path.join(__dirname,'studio_session_fixtures');
let X,S,M,C,R;
before(async()=>{
 X=await import(STATIC+'workspace-model3d-explicit.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');
 M=await import(STATIC+'workspace-model3d.mjs');C=await import(STATIC+'workspace-model3d-compare.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');
});
const record=()=>JSON.parse(fs.readFileSync(path.join(FIXTURES,'model3d-explicit-dynamics3d-run-record.json'),'utf8'));
const text=d=>JSON.stringify(d);
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const bare=()=>{const d=record().document;delete d.physics;return d;};

test('X1: Add writes a still body and a time-dependent study; the tree says nothing would move; Remove gives it back',()=>{
 const d=bare();delete d.study;
 const {doc,notice}=X.addExplicit(d,['rubber']);
 assert.equal(notice,null);
 assert.deepEqual(doc.physics,{solid:{type:X.EXPLICIT,initial_velocity:{rubber:['0 m/s','0 m/s','0 m/s']}}});
 assert.equal(doc.study.type,'transient');assert.equal(doc.study.time.values.length,21);
 const top=X.explicitRows(doc)[0];
 assert.equal(top.label,'Explicit dynamics (3D)');assert.equal(top.problem,true);assert.match(top.note,/^nothing would move/);
 assert.equal(X.addExplicit(doc,['rubber']).doc,doc);
 const back=X.removeExplicit(doc);
 assert.equal(back.notice,X.STRINGS.en.removed);
 const again={...d,study:doc.study};assert.equal(text(back.doc),text(again));
 const moving=X.setExplicitValue(doc,'E:rubber','1 MPa');
 assert.equal(X.explicitRows(X.explicitForm(moving,'iv',{region:'rubber',vector:'1 m/s, 0 m/s, 0 m/s'}).doc)[0].problem,false);
});

test('X2: the drives as the kind reads them, and back as written; each form and its Delete',()=>{
 assert.equal(X.parseDrive('2 mm'),'2 mm');
 assert.equal(X.parseDrive('0.5',{factor:true}),0.5);
 assert.deepEqual(X.parseDrive('sine 1 mm, 100 Hz, 0.5 rad'),{waveform:'sine',amplitude:'1 mm',frequency:'100 Hz',phase:'0.5 rad'});
 assert.deepEqual(X.parseDrive('sine 1, 20 kHz',{factor:true}),{waveform:'sine',amplitude:1,frequency:'20 kHz'});
 assert.deepEqual(X.parseDrive('table 0 s = 0 m/s; 5 ms = -1 m/s'),{waveform:'table',time:{unit:'s',values:[0,0.005]},values:{unit:'m/s',values:[0,-1]}});
 assert.deepEqual(X.parseDrive('table 0 s = 0; 2 ms = 1',{factor:true}),{waveform:'table',time:{unit:'s',values:[0,0.002]},values:{values:[0,1]}});
 for(const t of ['2 mm','sine 1 mm, 100 Hz, 0.5 rad','table 0 s = 0 m/s; 0.005 s = -1 m/s'])assert.equal(X.driveText(X.parseDrive(t)),t);
 const doc=record().document,was=text(doc);
 const cases=[['support',{name:'x0',kind:'roller'},'ex:support:x0',['supports','x0'],'roller'],
  ['pv',{name:'x1',x:'table 0 s = 0 m/s; 5 ms = -1 m/s',y:'',z:''},'ex:pv:x1',['prescribed_velocity','x1'],{x:{waveform:'table',time:{unit:'s',values:[0,0.005]},values:{unit:'m/s',values:[0,-1]}}}],
  ['pd',{name:'y1',x:'',y:'sine 1 mm, 100 Hz',z:''},'ex:pd:y1',['prescribed_displacement','y1'],{y:{waveform:'sine',amplitude:'1 mm',frequency:'100 Hz'}}],
  ['iv',{region:'rubber',vector:'1 m/s, 0 m/s, 0 m/s'},'ex:iv:rubber',['initial_velocity','rubber'],['1 m/s','0 m/s','0 m/s']],
  ['tr',{name:'x1',vector:'1000 Pa, 0 Pa, 0 Pa',factor:'sine 1, 100 Hz'},'ex:tr:x1',['traction','x1'],{value:['1000 Pa','0 Pa','0 Pa'],factor:{waveform:'sine',amplitude:1,frequency:'100 Hz'}}],
  ['contact',{name:'ball',boundary:'z1',surface:'sphere',point:'10 mm, 10 mm, 20 mm',radius:'5 mm',mu:'0.3',move:'0 mm, 0 mm, -1 mm',factor:'table 0 s = 0; 4 ms = 1'},'ex:contact:ball',['contact','ball'],
   {boundary:'z1',rigid_sphere:{center:['10 mm','10 mm','20 mm'],radius:'5 mm'},friction_coefficient:0.3,displacement:{value:['0 mm','0 mm','-1 mm'],factor:{waveform:'table',time:{unit:'s',values:[0,0.004]},values:{values:[0,1]}}}}]];
 for(const [kind,f,sel,[key,name],want] of cases){
  const out=X.explicitForm(doc,kind,f);
  assert.equal(out.selection,sel);assert.deepEqual(out.doc.physics.solid[key][name],want,kind);
  assert.ok(X.explicitRows(out.doc).some(r=>r.key===sel),kind);
  assert.equal(text(X.deleteExplicit(out.doc,sel)),was,kind);
 }
 const bf=X.explicitForm(doc,'bf',{vector:'0 N/m^3, 0 N/m^3, -9810 N/m^3',factor:''});
 assert.deepEqual(bf.doc.physics.solid.body_force_density,['0 N/m^3','0 N/m^3','-9810 N/m^3']);
 assert.equal(text(X.deleteExplicit(bf.doc,'ex:bf')),was);
 for(const [k,v,where,want] of [['kappa','0.5','contact_penalty_factor',0.5],['time_step','1e-6 s','time_step','1e-6 s'],['safety_factor','0.5','safety_factor',0.5],
  ['maximum_element_steps','1000000','maximum_element_steps',1000000],['contact_step_limit','0.25','contact_step_limit',0.25],['contact_step_limit','null','contact_step_limit',null],['damping','20 1/s','mass_proportional_damping_coefficient','20 1/s']]){
  const out=X.setExplicitValue(doc,k,v);assert.deepEqual(out.physics.solid[where],want,k);assert.equal(text(X.setExplicitValue(out,k,'')),k==='kappa'?text(X.setExplicitValue(doc,'kappa','')):was);
 }
 assert.equal(text(doc),was);
});

test('X3: the setters refuse in named words before the document changes',()=>{
 const doc=record().document,was=text(doc);
 assert.throws(()=>X.setExplicitValue(doc,'nu:rubber','0.46'),{message:'The Poisson ratio is above −1 and at most 0.45 for explicit dynamics.'});
 const pd=X.explicitForm(doc,'pd',{name:'x1',x:'0 mm',y:'',z:''}).doc;
 assert.throws(()=>X.explicitForm(pd,'pv',{name:'x1',x:'0 m/s',y:'',z:''}),{message:'x1 x is prescribed twice (a displacement and a velocity); give each component one motion.'});
 const held=X.explicitForm(doc,'support',{name:'x0',kind:'fixed'}).doc;
 assert.throws(()=>X.explicitForm(held,'pv',{name:'x0',x:'1 m/s',y:'',z:''}),{message:'x0 also has a support; give that boundary one entry.'});
 assert.throws(()=>X.explicitForm(doc,'contact',{name:'w',boundary:'x0',surface:'plane',point:'0 mm, 0 mm, 0 mm',normal:'0, 0, 0'}),{message:'The normal must not be zero.'});
 assert.throws(()=>X.setExplicitValue(doc,'safety_factor','1.5'),{message:'The safety factor is above 0 and at most 1.'});
 assert.throws(()=>X.setExplicitValue(doc,'contact_step_limit','2'),{message:'The contact step limit is above 0 and below 2, or null for none.'});
 assert.throws(()=>X.setExplicitTimes(doc,{list:'0, 2 ms, 1 ms'}),{message:'Output times increase.'});
 assert.throws(()=>X.parseDrive('table 0 s = 0 m/s; 5 ms = -1 mm/s'),{message:'A table\'s values share one unit.'});
 assert.equal(text(doc),was);
 assert.deepEqual(X.setExplicitTimes(doc,{start:'0 s',stop:'2 ms',steps:'4'}).study,{type:'transient',time:{unit:'s',values:[0,0.0005,0.001,0.0015,0.002]}});
});

test('X4: the slider over every output time, the last first; interpolated outputs marked; kept and not-kept instants',()=>{
 const r=record(),t=X.outputTimes(r),n=t.length;
 assert.equal(n,41);assert.equal(X.lastIndex(r),40);assert.equal(X.keptText(r),'41 of 41 times kept');
 assert.equal(X.timeLabel(r,40),'t = 4 ms (41 of 41)');
 const marked=JSON.parse(JSON.stringify(r));marked.values.history.interpolated[7]=true;
 assert.equal(X.timeLabel(marked,7),'t = 0.7 ms (8 of 41) · interpolated between two steps');
 assert.equal(X.timeLabel(marked,6),'t = 0.6 ms (7 of 41)');
 // the last kept instant at scale 1 is the record's top level
 const s=X.explicitSurface(r,'displacement_magnitude',40),rest=f32(r.surface.positions),u=f32(r.steps.at(-1).displacement);
 const p=f32(s.positions);for(let k=0;k<rest.length;k++)assert.equal(p[k],Math.fround(rest[k]+u[k]));
 const mine=f32(s.temperature),theirs=f32(r.surface.displacement_magnitude),top=Math.max(...theirs);   // |u| of float32 u: within 1e-6 of the largest
 assert.equal(mine.length,theirs.length);for(let k=0;k<mine.length;k++)assert.ok(Math.abs(mine[k]-theirs[k])<=1e-6*top,k);
 const scaled=X.explicitSurface(r,'displacement_z',10,{scale:20}),u10=f32(r.steps[10].displacement),p20=f32(scaled.positions);
 assert.equal(p20[2],Math.fround(rest[2]+20*u10[2]));assert.equal(f32(scaled.temperature)[0],u10[2]);
 assert.equal(X.scaleText(1),'Deformation × 1 (true scale)');assert.equal(X.scaleText(20),'Deformation × 20 (not to scale)');
 // a velocity field, or an instant the record does not keep, needs a held run
 assert.equal(X.explicitSurface(r,'velocity_magnitude',40),null);
 const thin=JSON.parse(JSON.stringify(r));thin.steps=thin.steps.filter(x=>x.index%10===0);
 assert.equal(X.explicitSurface(thin,'displacement_magnitude',7),null);
 const live={values:r.steps[7].displacement_magnitude??r.surface.displacement_magnitude,displacement:r.steps[7].displacement};
 assert.ok(X.explicitSurface(thin,'displacement_magnitude',7,{live}));
 assert.ok(X.quantitiesOf(r).some(q=>q.field==='contact_force_magnitude'));
 const cf=X.explicitSurface(r,'contact_force_magnitude',40);assert.deepEqual([...f32(cf.temperature)],[...f32(r.steps.at(-1).contact_force_magnitude)]);
});

test('X5: the warnings shown are the record\'s, the hint only with the server\'s, the absence line always; the stopped banner',()=>{
 const r=record();
 const rows=X.explicitRows(r.document,null,r),contact=rows.find(x=>x.key==='ex:contact:floor');
 assert.match(contact.note,/W-PENETRATION/);assert.equal(contact.warning.code,'W-PENETRATION');
 assert.ok(!rows.some(x=>x.key==='ex:study-warning'));
 const html=X.warningRows(r);
 assert.match(html,/id="m3-ex-penetration"/);assert.doesNotMatch(html,/m3-ex-hint/);assert.match(html,/id="m3-ex-absence"/);
 const quiet={values:{warnings:[]}};assert.equal(X.warningRows(quiet),`<p class="muted" id="m3-ex-absence">${X.STRINGS.en.absence}</p>`);
 const energy={values:{warnings:[{code:'W-EXPLICIT-ENERGY-BALANCE',path:'physics.solid',message:'m',acknowledged:null,hint:'h'}]}};
 assert.match(X.warningRows(energy),/id="m3-ex-hint">In a contact run with this warning, lower contact_step_limit to 0.35 or 0.25/);
 const ack={values:{warnings:[{code:'W-PENETRATION',path:'p',message:'m',acknowledged:'soft on purpose'}]}};
 assert.match(X.warningRows(ack),/\(acknowledged: soft on purpose\)/);
 assert.equal(X.stoppedBanner({code:'E-SOLVE-STOPPED',message:'physics.run: the run stopped at t = 0.0012 s (the last output reached: 0.0011 s); tetrahedron 7 inverted.'}),
  'The run stopped: physics.run: the run stopped at t = 0.0012 s (the last output reached: 0.0011 s); tetrahedron 7 inverted.');
 assert.equal(X.stoppedBanner({code:'E-DOMAIN',message:'x'}),null);
});

test('X6: the values are of every output; the histories graphed; the cost line in the kind\'s numbers',()=>{
 const r=record(),rows=Object.fromEntries(X.explicitValueRows(r.values));
 assert.equal(rows['Largest |u| (every output)'],`${Number(r.values.maximum_displacement.value.toPrecision(6))} m`);
 assert.match(rows['Momentum change over the run (impulse of every force)'],/^\(.*\) N s$/);
 // B4: the momentum change is the contact's impulse only when nothing else acts; the record names what else does
 assert.equal(rows['Other forces'],undefined);   // without the document the table names nothing else
 const rb=record(),named=Object.fromEntries(X.explicitValueRows(rb.values,rb.document));   // the pressed block: a prescribed velocity
 assert.deepEqual(X.otherForces(rb.document),['prescribed_velocity']);
 assert.equal(named['Other forces'],'Not the contact\'s impulse alone: prescribed velocities act as well.');
 const d=JSON.parse(JSON.stringify(rb.document)),ed=X.explicitOf(d);ed.mass_proportional_damping_coefficient='20 1/s';ed.supports={x0:'fixed'};ed.traction={};
 assert.deepEqual(X.otherForces(d),['supports','prescribed_velocity','mass_proportional_damping_coefficient']);
 const still=JSON.parse(JSON.stringify(rb.document));delete X.explicitOf(still).prescribed_velocity;assert.deepEqual(X.otherForces(still),[]);
 const g=X.historyGraphs(r,40);
 for(const id of ['m3-ex-energy','m3-ex-balance','m3-ex-contact','m3-ex-gap','m3-ex-chatter'])assert.match(g,new RegExp(`id="${id}"`));
 assert.equal(r.values.history.x.values.length,41);
 const e={stable_time_step:7.8e-7,time_step:6.25e-7,automatic:true,steps:960,element_steps:1866240,tetrahedra:1944,seconds:2.6,
  words:'stable step 7.8e-07 s, …; roughly 0.0435 min at 1.4e-06 s per element-step (one thread)',bound:200000000};
 assert.equal(X.costText(e),'1,866,240 element-steps (960 steps of 6.25e-7 s on 1,944 tetrahedra; the stable step 7.8e-7 s, automatic); roughly 0.0435 min at 1.4e-06 s per element-step (one thread)');
 assert.equal(M.solveEstimateText(e),` · ${X.costText(e)}`);
 assert.match(X.costText({...e,time_step:2.63e-7,steps:2280,element_steps:4432320,contact_step_limited:true,contact_step_cap:2.7607e-7}),
  /the stable step 7\.8e-7 s, automatic, set by the contact step cap 2\.761e-7 s\)/);
});

test('X7: version 2 sessions hold the record; version 1 refuses it; Compare takes two runs of this kind only',()=>{
 const r=record(),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
 assert.equal(back.version,2);assert.equal(S.writeModel3dSession(back.document,back.view,back.runs),t);
 assert.ok(S.isRecord(r,2)&&!S.isRecord(r,1));
 const v=R.valuesOnlyRecord(r);assert.equal(v.maps,'not kept');assert.ok(S.isRecord(v,2));assert.equal(v.steps,undefined);
 assert.equal(C.pairProblem([r,r],0,1),null);
 const other={result:'mechanics-elasticity3d-run-v1'};
 assert.equal(C.pairProblem([other,r],0,1),'Compare takes two runs of one study type; Run 2 is explicit dynamics, Run 1 is steady.');
 const rows=X.explicitCompareRows(r,r);assert.ok(rows.every(x=>x[3]==='—'||/^0( |$)/.test(x[3])),JSON.stringify(rows));
});

test('X8: the English and Korean words have equal key sets, the Korean entries in Hangul',()=>{
 const en=X.STRINGS.en,ko=X.STRINGS.ko;
 assert.deepEqual(Object.keys(ko).sort(),Object.keys(en).sort());
 const symbols=new Set(['neo_hookean','mooney_rivlin','ogden','friction','limit','u','v']);
 for(const [k,v] of Object.entries(ko))if(!symbols.has(k))assert.match(v,/[\uac00-\ud7a3]/,k);
});

test('X9: the colour bar names each field of the run and its unit, the contact force in newtons',async()=>{
 const L=await import(STATIC+'workspace-model3d-legend.mjs');
 const r=record(),fields=X.quantitiesOf(r);
 assert.ok(fields.some(q=>q.field==='contact_force_magnitude'));
 // the object the view gives the colour bar: the shown surface, the record's format and its document
 const shown={result:r.result,document:r.document,values:null};
 for(const q of fields){const l=L.legendOf(shown,q.field);
  assert.equal(l.title,q.title,q.field);assert.equal(l.unit,q.unit,q.field);assert.notEqual(l.unit,'K',q.field);}
 assert.equal(L.legendOf(shown,'contact_force_magnitude').unit,'N');
});

test('X10: a cut answer of a field takes the server\'s unit, not a temperature\'s',async()=>{
 const F=await import(STATIC+'workspace-model3d-fields.mjs');
 const values=Buffer.from(new Float32Array([0.5,0.25,0.75]).buffer).toString('base64');
 const cut=F.fieldCut({field:'velocity_magnitude',location:'points',values,minimum:{value:0.25,unit:'m/s'},maximum:{value:0.75,unit:'m/s'},time_index:60});
 assert.deepEqual([cut.temperature_min,cut.temperature_max],[{value:0.25,unit:'m/s'},{value:0.75,unit:'m/s'}]);
 assert.equal(cut.temperature,values);
});

test('X11: the output a run shows is the one chosen for it only while it is one of its own, else its last',()=>{
 const r=record(),last=X.lastIndex(r);assert.ok(last>3);
 assert.equal(X.shownOutput(new Map(),0,r),last);
 assert.equal(X.shownOutput(new Map([[0,2]]),0,r),2);
 // another model's index (26 of a run with fewer outputs), a negative one and a non-integer are not this run's
 for(const k of [last+1,26+last,-1,1.5,NaN])assert.equal(X.shownOutput(new Map([[0,k]]),0,r),last,String(k));
 assert.equal(X.shownOutput(new Map([[1,2]]),0,r),last);
});

test('X12: a stop is current only while the document is the one that ran; after an edit it is an earlier one\'s',()=>{
 const f={code:'E-SOLVE-STOPPED',message:'the run stopped at t = 1 ms: element 4 inverted'};
 assert.deepEqual(X.stopNotice(f,true),{current:'The run stopped: the run stopped at t = 1 ms: element 4 inverted',earlier:null});
 assert.deepEqual(X.stopNotice(f,false),{current:null,earlier:'An earlier version of this model stopped; the model has been edited since: the run stopped at t = 1 ms: element 4 inverted'});
 assert.deepEqual(X.stopNotice({code:'E-CONTRACT',message:'x'},true),{current:null,earlier:null});
 assert.deepEqual(X.stopNotice(null,false),{current:null,earlier:null});
});

test('X13: the contact warnings each with its own id, on the row whose path they name',()=>{
 const r=record(),k=Object.keys(r.document.physics)[0],c=Object.keys(X.explicitOf(r.document).contact)[0];
 r.values.warnings=[{code:'W-CONTACT-SPHERE-SIZE',path:`physics.${k}.contact.${c}.rigid_sphere.radius`,message:'small sphere'},
  {code:'W-CONTACT-RESOLUTION',path:`physics.${k}.contact.${c}.rigid_sphere.radius`,message:'engine sphere'},
  {code:'W-CONTACT-STEP',path:`physics.${k}.contact_penalty_factor`,message:'stiff',acknowledged:'on purpose'},
  {code:'W-CONTACT-STEP',path:`physics.${k}.contact.${c}.displacement`,message:'jump'}];
 const html=X.warningRows(r);
 for(const id of ['sphere-size','contact-resolution','contact-step'])assert.match(html,new RegExp(`id="m3-ex-${id}"`),id);
 assert.match(html,/W-CONTACT-STEP: stiff \(acknowledged: on purpose\)/);
 const rows=Object.fromEntries(X.explicitRows(r.document,null,r).map(x=>[x.key,x]));
 const row=rows[`ex:contact:${c}`];
 assert.match(row.note,/Warning W-CONTACT-SPHERE-SIZE · Warning W-CONTACT-RESOLUTION · Warning W-CONTACT-STEP$/);
 assert.ok(row.warning);
 assert.match(rows['ex:step'].note,/ · Warning W-CONTACT-STEP \(acknowledged\)$/);
 assert.equal(rows['ex:step'].warning.path,`physics.${k}.contact_penalty_factor`);
 r.values.warnings=[];const plain=Object.fromEntries(X.explicitRows(r.document,null,r).map(x=>[x.key,x]));
 assert.doesNotMatch(plain[`ex:contact:${c}`].note,/W-CONTACT/);assert.equal(plain['ex:step'].warning,null);
});

test('X15: the artificial viscosity: one field, off when empty, on the step row, its work graphed, the note on the largest speed',()=>{
 const doc=record().document,was=text(doc),k=Object.keys(doc.physics)[0],field=d=>d.physics[k].artificial_viscosity;
 const both=X.setExplicitValue(doc,'viscosity','0.06, 1.2');
 assert.deepEqual(field(both),{linear_bulk_viscosity_coefficient:0.06,quadratic_bulk_viscosity_coefficient:1.2});
 const one=X.setExplicitValue(doc,'viscosity','0.3');
 assert.deepEqual(field(one),{linear_bulk_viscosity_coefficient:0.3});assert.equal(X.viscosityText(one.physics[k]),'0.3, 1.2');
 assert.equal(X.viscosityText(doc.physics[k]),'');assert.equal(X.viscosityText({artificial_viscosity:{}}),'0.06, 1.2');
 assert.equal(text(X.setExplicitValue(one,'viscosity','')),was);
 assert.match(X.explicitRows(one).find(r=>r.key==='ex:step').note,/ · C 0\.3, 1\.2/);
 assert.doesNotMatch(X.explicitRows(doc).find(r=>r.key==='ex:step').note,/ · C /);
 for(const bad of ['-0.1','0.06, -1','0.06, 1.2, 3','0.06,'])assert.throws(()=>X.setExplicitValue(doc,'viscosity',bad),/artificial viscosity/i,bad);
 const r=record(),series=r.values.history.series;series.viscous_dissipated_energy=series.dissipated_energy;
 assert.match(X.historyGraphs(r,0),/D_q \(artificial viscosity\)/);
 const rows=v=>Object.fromEntries(X.explicitValueRows(v));
 const without={...r.values};delete without.maximum_velocity_note;
 assert.equal(rows(without)[X.STRINGS.en.ringing],undefined);
 assert.match(rows({...without,maximum_velocity_note:'kept'})[X.STRINGS.en.ringing],/11 to 53 %.*23 to 48 %/);
 for(const lang of ['en','ko'])for(const key of ['viscosity','viscosity_empty','D_q','rings','ringing','ringing_note'])assert.ok(X.STRINGS[lang][key],`${lang} ${key}`);
});

test('X14: J2 plasticity: the model on the material row, the shock warning on its row, D_p graphed, the values',()=>{
 const r=record(),k=Object.keys(r.document.physics)[0],e=X.explicitOf(r.document);
 e.model={type:'j2_plasticity',hardening:'voce'};
 const b=Object.keys(e.prescribed_velocity)[0];
 r.values.warnings=[{code:'W-EXPLICIT-PLASTIC-SHOCK',path:`physics.${k}.prescribed_velocity.${b}`,message:'a step above v_HEL'}];
 const rows=Object.fromEntries(X.explicitRows(r.document,null,r).map(x=>[x.key,x]));
 assert.equal(rows['ex:material'].note,'J2 plasticity (voce hardening)');
 assert.match(rows[`ex:pv:${b}`].note,/ · Warning W-EXPLICIT-PLASTIC-SHOCK$/);assert.ok(rows[`ex:pv:${b}`].warning);
 assert.match(X.warningRows(r),/id="m3-ex-plastic-shock"/);
 for(const lang of ['en','ko'])for(const key of ['j2_plasticity','D_p','plasticity','largest_ep','plastic_work','pressure_range'])assert.ok(X.STRINGS[lang][key],`${lang} ${key}`);
 const h=r.values.history,n=h.x.values.length;
 h.series.plastic_dissipated_energy={values:h.x.values.map((_,j)=>j),unit:'J'};
 assert.match(X.historyGraphs(r,0),/D_p \(plastic work\)/);
 r.values.plasticity={largest_equivalent_plastic_strain:{value:{value:1.5,unit:'1'},time:{value:2e-5,unit:'s'},tetrahedron:7,region:'bar'},
  final_plastic_work:{value:88.96,unit:'J'},plastic_work_ratio:0.4,pressure_range:{minimum:{value:-2e9,unit:'Pa'},maximum:{value:1e9,unit:'Pa'}}};
 const v=Object.fromEntries(X.explicitValueRows(r.values));
 assert.equal(v['Largest equivalent plastic strain'],'1.5 at 0.00002 s, tetrahedron 7 (bar)');
 assert.equal(v['Plastic work D_p'],'88.96 J = 0.4 of the energy scale');
 assert.equal(v['Pressure range (tension positive)'],'-2000000000 Pa to 1000000000 Pa');
 assert.equal(n>0,true);
});
