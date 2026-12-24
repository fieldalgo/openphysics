// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6c parameter sweeps in Studio (cad_document_v12.md sections 5 and 10), the pure part: the
// parameters a sweep may vary with their values and units, the values typed or made by the helpers, a
// sweep's line, and the rows and series of a cad-sweep-v1 record (written here in section 10's shape).
const test=require('node:test'),assert=require('node:assert/strict');
const base='../../packages/simcase/src/simcase/studio/static/';
let W;
test.before(async()=>{W=await import(base+'workspace-cad-parameter-sweeps.mjs');});

const doc={format:'openphysics-cad',version:12,name:'Busbar',unit:'mm',next_id:12,files:[],workplanes:[],
 commands:[{op:'sketch',id:'sketch1',plane:'XY',points:[],lines:[],arcs:[],circles:[],
   constraints:[{id:'origin',kind:'origin',point:'a'},{id:'length',kind:'length',line:'bottom',value:20},{id:'tilt',kind:'angle',lines:['a','b'],value:30}]},
  {op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:5,flip:false},
  {op:'sweep',id:'sweep9',sketch:'sketch1',body:'body10',operation:'new',path:{axis:'Z',pitch:2,turns:3,hand:'right'}}],
 materials:[{id:'mat4',name:'Copper',thermal_conductivity:390,electrical_conductivity:5.8e7}],
 bodies:[{body:'body3',material:'mat4'},{body:'body10',material:'mat4',heat_source_density:1e6}],interfaces:[],
 conditions:[{id:'bc5',kind:'potential',volts:0.01,faces:[],unresolved:[]},{id:'bc6',kind:'displacement',dx:0,faces:[],unresolved:[]},
  {id:'bc11',kind:'mesh_size',size:0.5,faces:[],unresolved:[]}],
 studies:[{id:'study7',name:'Resistance',kind:'electric'},
  {id:'study8',name:'Length sweep',kind:'sweep',study:'study7',parameter:{kind:'dimension',sketch:'sketch1',constraint:'length'},values:[10,20,40,80]}]};

test('the parameters a sweep may vary, with their values',()=>{
 const c=W.parameterChoices(doc),keys=c.map(x=>x.parameter);
 assert.deepEqual(keys.slice(0,2),[{kind:'dimension',sketch:'sketch1',constraint:'length'},{kind:'dimension',sketch:'sketch1',constraint:'tilt'}],'dimensions only, not the origin');
 assert.deepEqual(keys.filter(p=>p.kind==='feature'),[{kind:'feature',feature:'extrude2',key:'depth'},{kind:'feature',feature:'sweep9',key:'pitch'},{kind:'feature',feature:'sweep9',key:'turns'}]);
 assert.equal(keys.filter(p=>p.kind==='material').length,7,'every property, set or not');
 assert.deepEqual(keys.filter(p=>p.kind==='condition'),[{kind:'condition',condition:'bc5',key:'volts'},{kind:'condition',condition:'bc6',key:'dx'}],'a displacement offers its own components only; a mesh size is not swept');
 assert.deepEqual(keys.filter(p=>p.kind==='body').map(p=>p.body),['body3','body10']);
 const v=p=>c.find(x=>W.parameterKey(x.parameter)===W.parameterKey(p)).value;
 assert.equal(v({kind:'feature',feature:'sweep9',key:'pitch'}),2);
 assert.equal(v({kind:'material',material:'mat4',key:'density'}),null,'not set yet');
 assert.equal(v({kind:'body',body:'body3',key:'heat_source_density'}),0,'an entry without it has 0');
 assert.equal(v({kind:'body',body:'body10',key:'heat_source_density'}),1e6);
});

test('units and words of a parameter',()=>{
 assert.equal(W.parameterUnit({kind:'dimension',sketch:'sketch1',constraint:'length'},'cm',doc),'cm');
 assert.equal(W.parameterUnit({kind:'dimension',sketch:'sketch1',constraint:'tilt'},'mm',doc),'°');
 assert.equal(W.parameterUnit({kind:'feature',feature:'extrude2',key:'depth'},'in'),'in');
 assert.equal(W.parameterUnit({kind:'feature',feature:'sweep9',key:'turns'},'mm'),'');
 assert.equal(W.parameterUnit({kind:'material',material:'mat4',key:'electrical_conductivity'}),'S/m');
 assert.equal(W.parameterUnit({kind:'condition',condition:'bc6',key:'dx'},'mm'),'mm');
 assert.equal(W.parameterUnit({kind:'body',body:'body3',key:'heat_source_density'}),'W/m³');
 assert.deepEqual(W.parameterText(doc,{kind:'material',material:'mat4',key:'electrical_conductivity'}),{en:'mat4 (Copper) · electrical conductivity',ko:'mat4(Copper) · 전기 전도율'});
 assert.deepEqual(W.sweepText(doc.studies[1],doc),{en:'Length sweep · Sweep of Resistance · sketch1 · length (length) over 10, 20, 40, 80 mm',
  ko:'Length sweep · Resistance 훑기 · sketch1 · length(length): 10, 20, 40, 80 mm'});
 assert.match(W.sweepText({...doc.studies[1],study:undefined},doc).en,/Sweep of the steady heat/);
});

test('typed values are sorted, distinct and 2 to 16',()=>{
 assert.deepEqual(W.readValues('40, 10 20;80'),{values:[10,20,40,80],sorted:true,problem:null});
 assert.deepEqual(W.readValues('1e-3 2e-3'),{values:[0.001,0.002],sorted:false,problem:null});
 assert.match(W.readValues('10, 20, 10').problem.en,/^The value 10 is given twice/);
 assert.match(W.readValues('10').problem.en,/2 to 16 values; 1 is given/);
 assert.match(W.readValues(Array.from({length:17},(_,k)=>k).join(',')).problem.ko,/지금은 17개/);
 assert.match(W.readValues('10, x').problem.en,/^"x" is not a number/);
 assert.equal(W.valuesText([10,20.5]),'10, 20.5');
});

test('even and logarithmic spacing, six significant digits',()=>{
 assert.deepEqual(W.evenValues(10,80,8),[10,20,30,40,50,60,70,80]);
 assert.deepEqual(W.evenValues(0,1,4),[0,0.333333,0.666667,1]);
 assert.deepEqual(W.logValues(1e6,1e8,3),[1e6,1e7,1e8]);
 assert.deepEqual(W.logValues(1,2,4),[1,1.25992,1.5874,2]);
 assert.equal(W.logValues(0,1,3),null,'log spacing needs values above 0');
 assert.equal(W.evenValues(1,2,1),null);assert.equal(W.evenValues(1,2,17),null);
});

test('a sweep record: rows, names in first-seen order, series with gaps, counts',()=>{
 const record={result:'cad-sweep-v1',run:'r1',document:doc,study:'study8',settings:{h_mm:2},versions:{},values:{parameter:doc.studies[1].parameter,points:[
  {value:10,status:'done',mesh_key:'m10',mesh:{nodes:50,tetrahedra:120},summary:[['resistance_ohm',1.7e-5],['power_w',5.8]]},
  {value:20,status:'refused',code:'CAD_SKETCH_CONSTRAINTS',path:'/commands/0',params:null},
  {value:40,status:'done',mesh_key:'m40',mesh:{nodes:90,tetrahedra:240},summary:[['resistance_ohm',6.9e-5],['power_w',1.45],['conditions_a/bc5',145]]},
  {value:80,status:'cancelled'}]}};
 const rows=W.sweepRows(record);
 assert.deepEqual(rows.map(r=>[r.value,r.status,r.code]),[[10,'done',null],[20,'refused','CAD_SKETCH_CONSTRAINTS'],[40,'done',null],[80,'cancelled',null]]);
 assert.equal(rows[2].summary.get('power_w'),1.45);
 assert.deepEqual(W.sweepNames(record),['resistance_ohm','power_w','conditions_a/bc5']);
 assert.deepEqual(W.sweepSeries(record,'resistance_ohm'),[[10,1.7e-5],[20,null],[40,6.9e-5],[80,null]]);
 assert.deepEqual(W.sweepCounts(record),{done:2,refused:1,cancelled:1});
 assert.equal(W.sameMesh(record),false);
});

test('a new sweep starts on the first length, and the kind is offered from version 12',async()=>{
 const S=await import(base+'workspace-cad-studies.mjs');
 assert.deepEqual(W.newSweepFields(doc),{study:'study7',parameter:{kind:'dimension',sketch:'sketch1',constraint:'length'},values:[10,20,40]});
 const bare={...doc,studies:[],commands:doc.commands.slice(0,1).map(c=>({...c,constraints:[]})),materials:[],bodies:[],conditions:[]};
 assert.equal(W.newSweepFields(bare),null,'nothing to sweep');
 const count={...bare,commands:[{op:'pattern',id:'pattern4',count:3}]};
 assert.deepEqual(W.newSweepFields(count).values,[3,4],'a count takes it and one more');
 assert.ok(S.studyKinds(12).some(([k])=>k==='sweep'));
 assert.ok(!S.studyKinds(11).some(([k])=>k==='sweep'));
 assert.deepEqual(S.studyText(doc.studies[1],doc.studies,doc),W.sweepText(doc.studies[1],doc));
});

test('a new sweep is a document the reader reads',async()=>{
 const P=await import(base+'workspace-cad-physics.mjs'),C=await import(base+'workspace-cad-schema.mjs');
 const k=(id,kind,f)=>({id,kind,...f});
 const real={format:'openphysics-cad',version:16,name:'Bar',unit:'mm',next_id:20,files:[],workplanes:[],
  commands:[{op:'sketch',id:'sketch1',plane:'XY',points:[{id:'a',xy:[0,0]},{id:'b',xy:[20,0]},{id:'c',xy:[20,10]},{id:'d',xy:[0,10]}],
   lines:[{id:'bottom',start:'a',end:'b'},{id:'right',start:'b',end:'c'},{id:'top',start:'c',end:'d'},{id:'left',start:'d',end:'a'}],arcs:[],circles:[],
   constraints:[k('origin','origin',{point:'a'}),k('h1','horizontal',{line:'bottom'}),k('v1','vertical',{line:'right'}),k('h2','horizontal',{line:'top'}),
    k('v2','vertical',{line:'left'}),k('width','length',{line:'bottom',value:20}),k('height','length',{line:'right',value:10})]},
   {op:'extrude',id:'extrude2',sketch:'sketch1',body:'body3',operation:'new',depth:5,flip:false}],
  materials:[{id:'mat4',name:'Copper',thermal_conductivity:390}],bodies:[{body:'body3',material:'mat4'}],interfaces:[],conditions:[],studies:[]};
 const made=P.addStudy(real,{name:'Width sweep',kind:'sweep',...W.newSweepFields(real)});
 const s=made.doc.studies.at(-1);
 assert.deepEqual(s,{id:made.id,name:'Width sweep',kind:'sweep',parameter:{kind:'dimension',sketch:'sketch1',constraint:'width'},values:[10,20,40]});
 assert.equal(C.cadSweepPoint(made.doc,made.id,2).commands[0].constraints.find(c=>c.id==='width').value,40);
 const edited=P.editStudy(made.doc,made.id,{values:W.readValues('30 10 20').values,study:null});
 assert.deepEqual(edited.studies.at(-1).values,[10,20,30]);
});

test('a sweep run follows its points and saves a cad-sweep-v1 record',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 assert.deepEqual(R.progressText({phase:'electric',point:2,points:4,elapsed_s:3}),{en:'Point 3 of 4 · Solving the electric field · 3 s so far',ko:'4개 점 중 3번째 · 전기장 푸는 중 · 3초 지남'});
 assert.deepEqual(R.progressText({phase:'mesh',elapsed_s:1}),{en:'Meshing · 1 s so far',ko:'메시 만드는 중 · 1초 지남'},'a study run as before');
 // version 13 section 10: runs save cad-sweep-v2; a record of the earlier name is read alike
 assert.equal(R.RESULT_KINDS.sweep,'cad-sweep-v2');
 assert.equal(R.isStudyRecord({result:'cad-sweep-v2'},doc.studies[1]),true);
 assert.equal(R.isStudyRecord({result:'cad-sweep-v1'},doc.studies[1]),true);
 assert.equal(R.isStudyRecord({result:'cad-electric-v1'},doc.studies[1]),false);
});

test('the estimate before a run, in words, and its refusal',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const limits={tetrahedra:600000,memory_mb:8192,time_s:900};
 assert.deepEqual(R.estimateText({tetrahedra:12345.6,nodes:2600,memory_mb:310.2,time_s:4,limits}),
  {en:'Up to about 12,346 tetrahedra, 2,600 nodes, 310 MB and 4 s (limits 600,000 tetrahedra, 8,192 MB, 900 s). These are upper figures, set so that a run is not refused late; a run usually needs less.',ko:'많아야 사면체 약 12,346개, 절점 2,600개, 310 MB, 4초(한도 사면체 600,000개, 8,192 MB, 900초). 실행이 늦게 거부되지 않도록 넉넉히 잡은 수치이며, 실제 실행은 대개 이보다 적게 듭니다.'});
 assert.match(R.estimateText({points:[{tetrahedra:1000,memory_mb:200},{tetrahedra:8000,memory_mb:260}],time_s:31,limits}).en,
  /^2 points: at most about 8,000 tetrahedra and 260 MB a point, about 31 s in all \(limits/);
 assert.equal(R.estimateText({}),null);
 const posted=[];
 const ok=await R.estimateCadRun({post:async(route,body)=>{posted.push([route,body]);return {tetrahedra:10,nodes:5,memory_mb:1,time_s:1,limits};},doc,study:doc.studies[1],settings:{h_mm:2}});
 assert.deepEqual(posted,[['/api/model3d/cad/estimate',{doc,study:'study8',h_mm:2}]]);
 assert.match(ok.words.en,/^Up to about 10 tetrahedra/);
 const no=await R.estimateCadRun({post:async()=>({code:'CAD_MESH_LIMIT',params:{reason:'memory',estimate:9000,limit:8192},path:null}),doc,settings:{h_mm:0.1}});
 assert.equal(no.refusal.code,'CAD_MESH_LIMIT');
 assert.match(no.words.en,/about 9,000 MB, limit 8,192 MB/);
});

test('sweep results: file names, values with units, and refusals worded on the point',async()=>{
 const X=await import(base+'workspace-cad-sweep-results.mjs');
 const record={result:'cad-sweep-v1',run:'r1',document:{...doc,name:'Bus bar/1'},study:'study8',settings:{h_mm:2},versions:{},values:{parameter:doc.studies[1].parameter,points:[
  {value:10,status:'done',mesh_key:'m',mesh:{nodes:5,tetrahedra:6},summary:[['resistance_ohm',1.724e-5]]},
  {value:20,status:'refused',code:'CAD_MESH_LIMIT',path:null,params:{reason:'memory',estimate:9000,limit:8192}},
  {value:40,status:'cancelled'}]}};
 assert.equal(X.exportName(record,'csv'),'Bus_bar_1-study8.csv');
 assert.equal(X.exportName({document:{name:'Plate'}},'msh'),'Plate-steady.msh');
 assert.equal(X.summaryText('resistance_ohm',1.724e-5),'0.00001724 Ω');
 assert.equal(X.summaryText('reactions_n/bc5/x',-1000),'−1000 N');
 assert.equal(X.summaryText('power_w',NaN),'—');
 const rows=(await import(base+'workspace-cad-parameter-sweeps.mjs')).sweepRows(record);
 assert.match(X.pointWords(record,rows[1]).en,/about 9,000 MB, limit 8,192 MB/);
 assert.match(X.pointWords(record,rows[2]).en,/^Cancelled: /);
 assert.equal(X.pointWords(record,rows[0]),null);
});

test('a cancelled sweep is followed to its end: the finished points come back as its record',async()=>{
 const R=await import(base+'workspace-cad-run.mjs');
 const record={result:'cad-sweep-v1',run:'r7',study:'study8',values:{points:[{value:10,status:'done'},{value:20,status:'cancelled'}]}};
 const statuses=[{status:'running',phase:'mesh',point:1,points:2},{status:'running',phase:'mesh',point:1,points:2},{status:'done',record}];
 let i=0,cancelled=false;
 const job=R.startCadRun({post:async route=>{if(route.endsWith('/cancel'))cancelled=true;return route.endsWith('/cancel')?{ok:true}:{run:'r7'};},
  get:async()=>statuses[Math.min(i++,statuses.length-1)],doc,study:doc.studies[1],settings:{h_mm:2},every:0,wait:async()=>{}});
 while(!job.id)await new Promise(r=>setImmediate(r));
 job.cancel();
 const last=await job.done;
 assert.equal(cancelled,true);
 assert.equal(last.status,'done');
 assert.deepEqual(last.record,record,'the server\'s record with the finished point');
 // no finished point: the server answers cancelled, a notice as before
 const none=await R.startCadRun({post:async()=>({run:'r8'}),get:async()=>({status:'cancelled'}),doc,study:doc.studies[1],settings:{h_mm:2},every:0,wait:async()=>{}}).done;
 assert.equal(none.refusal.code,'CAD_RUN_CANCELLED');
});
