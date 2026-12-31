// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// cad_document_v17.md: Studio's part of the `modes` study. The panel's kind, count, default order and fields (sections
// 2 and 3); the notes before a run (loads take no part, a symmetry plane, a separated contact, every body held, the
// properties needed); the record `cad-modes-v1` read from section 4 on a two-tetrahedron fixture written here (the
// server's record is not on this branch yet); the table, its CSV, the shape surface and its motion, the server's
// exports, the summary and the sweep's names.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M,S,O,E,Y,R,X;
test.before(async()=>{
 [M,S,O,E,Y,R,X]=await Promise.all(['modes','studies','default-order','element-order','summary','run','export'].map(m=>import(root+`workspace-cad-${m}.mjs`)));
});
const k=(id,kind,f)=>({id,kind,...f});
const box=(id,body)=>[{op:'sketch',id:`sketch${id}`,plane:'XY',points:[],lines:[],arcs:[],circles:[],constraints:[]},
 {op:'extrude',id:`extrude${id}`,sketch:`sketch${id}`,body,operation:'new',depth:5,flip:false}];
const face=(b,s)=>`${b}/extrude/${s}`;
function model(f={}){
 return {format:'openphysics-cad',version:17,name:'Two blocks',unit:'mm',next_id:50,files:[],workplanes:[],commands:[...box(1,'body3'),...box(4,'body6')],
  materials:[{id:'mat8',name:'Steel',thermal_conductivity:50,density:7850,young_modulus:2e11,poisson_ratio:0.3},{id:'mat9',name:'Brass',thermal_conductivity:100}],
  bodies:[{body:'body3',material:'mat8'},{body:'body6',material:'mat8'}],interfaces:[],
  conditions:[k('bc1','fixed',{faces:[face('body3','start')],unresolved:[]})],
  studies:[{id:'study7',name:'Frequencies',kind:'modes',count:6,element_order:2}],...f};
}

test('the panel offers Natural frequencies from version 17, with a count of 6, at second order by the rule of section 29',()=>{
 assert.ok(S.studyKinds(17).some(([k])=>k==='modes'));
 assert.ok(!S.studyKinds(16).some(([k])=>k==='modes'),'not on a version 16 document');
 assert.deepEqual(S.STUDY_KINDS.modes,['Natural frequencies','고유 진동수']);
 assert.deepEqual(S.newStudyFields('modes'),{count:6});
 assert.deepEqual(O.bornOrder({version:17},'modes'),{element_order:2});
 assert.deepEqual(O.bornOrder({version:17,kind:'assembly'},'modes'),{},'an assembly is not born at order 2, as a structural study');
 assert.deepEqual(O.kindChangeOrder({version:17},'modes',true),{element_order:2});
 assert.deepEqual(S.meshKeysOf('modes',{version:17}),['mesh']);
 assert.deepEqual(S.studyText({name:'F',kind:'modes',count:6,element_order:2}),{en:'F · Natural frequencies · 6 lowest modes · second order',ko:'F · 고유 진동수 · 가장 낮은 모드 6개 · 2차'});
 assert.equal(S.studyText({name:'F',kind:'modes',count:1}).en,'F · Natural frequencies · the lowest mode');
});

test('the count is a whole number from 1 to 40, refused as the reader words it',()=>{
 const p=c=>S.studyProblem({name:'F',kind:'modes',count:c},2);
 assert.equal(p(6),null);assert.equal(p(1),null);assert.equal(p(40),null);
 assert.deepEqual(p(41),{code:'CAD_RANGE',path:'/studies/2/count',params:{}});
 assert.deepEqual(p(0),{code:'CAD_RANGE',path:'/studies/2/count',params:{}});
 assert.deepEqual(p(2.5),{code:'CAD_SCHEMA',path:'/studies/2/count',params:{}});
 assert.deepEqual(p(NaN),{code:'CAD_SCHEMA',path:'/studies/2/count',params:{}},'an empty field');
});

test('a kind change between structural and modes sets the count, and back drops it to the panel\'s kept values',()=>{
 const to=S.changeKind({id:'s',name:'S',kind:'structural',element_order:2},'modes');
 assert.equal(to.set.kind,'modes');assert.equal(to.set.count,6);
 const back=S.changeKind({id:'s',name:'S',kind:'modes',count:12},'structural');
 assert.equal(back.set.kind,'structural');assert.ok(Object.hasOwn(back.set,'count')&&back.set.count===undefined);assert.deepEqual(back.kept,{count:12});
 assert.equal(S.changeKind({id:'s',name:'S',kind:'structural'},'modes',back.kept).set.count,12,'the kept count comes back');
});

test('the order notes of a modes study: too stiff at first order, straight edges at second, no curved-edge offer',()=>{
 const first=E.orderNotes({version:17},{kind:'modes',count:6},null,null,true);
 assert.deepEqual(first.map(n=>n.key),['bending']);assert.match(first[0].en,/frequencies of bending modes come out too high/);
 const second=E.orderNotes({version:17},{kind:'modes',count:6,element_order:2},null,{nodes:100,tetrahedra:300},true);
 assert.deepEqual(second.map(n=>n.key),['cost','straight']);
 assert.match(second[1].en,/edges of a modes study stay straight/);
 assert.match(O.firstOrderReasonText({key:'study'},'modes').en,/frequencies can be far too high\.$/);
 assert.match(O.firstOrderReasonText({key:'study'}).en,/stresses too low\.$/,'a structural study keeps its words');
});

test('notes before a run: nothing to say for a held body with its properties',()=>{
 const d=model({commands:box(1,'body3'),bodies:[{body:'body3',material:'mat8'}]});
 assert.deepEqual(M.modesNotes(d,d.studies[0]),[]);
 assert.deepEqual(M.modesNotes(d,{kind:'structural'}),[],'only a modes study');
});

test('notes before a run: the properties missing, by body, in the order the run checks them, with the field to open',()=>{
 const d=model({bodies:[{body:'body3',material:'mat8'},{body:'body6',material:'mat9'}],conditions:[k('bc1','fixed',{faces:[face('body3','start'),face('body6','start')],unresolved:[]})]});
 const [n]=M.modesNotes(d,d.studies[0]);
 assert.equal(n.key,'properties');assert.equal(n.warn,true);
 assert.deepEqual(n.bodies,[{body:'body6',material:'mat9',name:'Brass',property:'young_modulus'}]);
 assert.equal(n.en,"Natural frequencies need Young's modulus, Poisson's ratio and density for every body the study solves, and the run is refused without them. Missing: body6 (Brass): Young's modulus, Poisson's ratio, density.");
 assert.match(n.ko,/body6 \(Brass\): 영률, 푸아송 비, 밀도\.$/);
 const dens=model({materials:[{id:'mat8',name:'Steel',thermal_conductivity:50,young_modulus:2e11,poisson_ratio:0.3}],conditions:[k('bc1','fixed',{faces:[face('body3','start'),face('body6','start')],unresolved:[]})]});
 const [m]=M.modesNotes(dens,dens.studies[0]);
 assert.deepEqual(m.bodies.map(b=>[b.body,b.property]),[['body3','density'],['body6','density']]);
 // a study that lists one body asks only for that body's material
 const listed={...d.studies[0],bodies:['body3']};
 assert.ok(!M.modesNotes(d,listed).some(x=>x.key==='properties'));
 const table=model({materials:[{id:'mat8',name:'Steel',thermal_conductivity:50,density:7850,young_modulus:{kelvin:[300,400],values:[2e11,1.9e11]},poisson_ratio:0.3}],
  conditions:[k('bc1','fixed',{faces:[face('body3','start'),face('body6','start')],unresolved:[]})]});
 assert.equal(M.modesNotes(table,table.studies[0])[0].key,'table');
});

test('notes before a run: every body held, alone or through bonded bodies; loads, symmetry and separated contacts said',()=>{
 const d=model({conditions:[k('bc1','fixed',{faces:[face('body3','start')],unresolved:[]}),k('bc2','pressure',{pa:1e6,faces:[face('body6','end')],unresolved:[]}),
  k('bc3','force',{fx:1,fy:0,fz:0,faces:[face('body3','end')],unresolved:[]}),k('bc4','symmetry',{faces:[face('body3','side/a1')],unresolved:[]})]});
 const notes=M.modesNotes(d,d.studies[0],{bonded:[['body3','body6']]});
 assert.deepEqual(notes.map(n=>n.key),['loads','symmetry'],'body6 is held through its bond with body3');
 assert.match(notes[0].en,/^Pressure and force conditions take no part in natural frequencies: bc2, bc3\./);
 assert.match(notes[1].en,/^A symmetry plane \(bc4\) leaves only the modes that are symmetric about it/);
 const free=M.modesNotes(d,d.studies[0],{separated:[['body3','body6']]});
 assert.deepEqual(free.map(n=>n.key),['support','loads','symmetry','separated']);
 assert.equal(free[0].en,"Every body needs a support (fixed, symmetry or displacement), alone or through bodies bonded to it: body6 has none, so the run is refused. A free body's frequencies are not in this version.");
 assert.match(free[3].en,/^A separated contact transfers nothing \(body3 · body6\): its two sides vibrate freely, also through each other, and each side needs its own support\.$/);
 const none=model({conditions:[]});
 assert.match(M.modesNotes(none,none.studies[0],{bonded:[['body3','body6']]})[0].en,/: body3, body6 \(bonded together\) have none,/);
 assert.deepEqual(M.bondedGroups(['a','b','c','d'],[['a','c'],['c','d']]),[['a','c','d'],['b']]);
});

test('Materials: the properties a modes study needs of the materials of the bodies it solves, by the study\'s name',()=>{
 const d=model();
 const needs=M.modesMaterialNeeds(d);
 assert.deepEqual([...needs.keys()],['mat8']);assert.deepEqual([...needs.get('mat8')],[['young_modulus','Frequencies'],['poisson_ratio','Frequencies'],['density','Frequencies']]);
 assert.equal(M.modesMaterialNeeds(model({studies:[{id:'s',name:'S',kind:'structural'}]})).size,0);
});

// ---- the record ---------------------------------------------------------------------------------------------------
const b64=(bytes)=>Buffer.from(bytes).toString('base64');
const f8=a=>{const b=Buffer.alloc(a.length*8);a.forEach((v,i)=>b.writeDoubleLE(v,i*8));return b64(b);};
const f4=a=>{const b=Buffer.alloc(a.length*4);a.forEach((v,i)=>b.writeFloatLE(v,i*4));return b64(b);};
const u4=a=>{const b=Buffer.alloc(a.length*4);a.forEach((v,i)=>b.writeUInt32LE(v,i*4));return b64(b);};
// two tetrahedra on five nodes, a unit cube's corner pieces, in metres
const NODES=[0,0,0, 1,0,0, 0,1,0, 0,0,1, 1,1,1].map(x=>x*0.01);
const TETS=[0,1,2,3, 1,2,3,4];
function record(f={}){
 const doc=model({commands:box(1,'body3'),bodies:[{body:'body3',material:'mat8'}],studies:[{id:'study7',name:'Frequencies',kind:'modes',count:3,element_order:1}]});
 const shapes=[[0,0,0, 0,0,0, 0,0,0, 0,0,1, 0,0,0.5],[0,0,0, 0,1,0, 0,0,0, 0,0,0, 0,0.5,0],[0,0,0, 0,0,0, 1,0,0, 0,0,0, 0.25,0,0]];
 return {result:'cad-modes-v1',run:'cad-0123456789ab',document:doc,study:'study7',settings:{h_mm:2},mesh_key:'0'.repeat(64),mesh:{nodes:5,tetrahedra:2},versions:{},
  values:{modes:[{frequency_hz:100,relative_residual:1e-12,relative_rounding:1e-13,effective_mass_kg:[0,0,0.6]},
   {frequency_hz:100.05,relative_residual:1e-12,relative_rounding:1e-13,effective_mass_kg:[0,0.3,0]},
   {frequency_hz:450,relative_residual:1e-12,relative_rounding:1e-13,effective_mass_kg:[0.2,0,0]}],mass_kg:1,unused_loads:['bc2']},
  maps:'kept',
  field:{nodes_m:f8(NODES),tetrahedra:u4(TETS),regions:u4([0,0]),region_names:['body3'],boundary_faces:{},mode_shapes:shapes.map(f8)},
  surface:{origin_m:[0,0,0],unit:'mm',faces:[{}],regions:[{name:'body3'}],counts:{vertices:5,triangles:2},positions:f4(NODES),indices:u4([0,1,2,1,2,3]),triangle_faces:u4([0,0]),
   mode_shapes:shapes.map(f4)},...f};
}

test('the record reads: the count of modes, by rising positive frequency, masses within the mass, a shape per mode',()=>{
 assert.equal(M.isCadModesRecord(record()),true);
 const r=record();
 assert.equal(M.isCadModesRecord({...r,result:'cad-structural-v2'}),false);
 assert.equal(M.isCadModesRecord({...r,document:{...r.document,version:16}}),false,'a version 17 document');
 const swap=record();[swap.values.modes[0],swap.values.modes[2]]=[swap.values.modes[2],swap.values.modes[0]];
 assert.equal(M.isCadModesRecord(swap),false,'rising frequencies');
 const few=record();few.values.modes.pop();assert.equal(M.isCadModesRecord(few),false,'count entries');
 const heavy=record();heavy.values.modes[0].effective_mass_kg[2]=1.5;assert.equal(M.isCadModesRecord(heavy),false,'an effective mass above the mass');
 const shape=record();shape.surface.mode_shapes.pop();assert.equal(M.isCadModesRecord(shape),false,'a shape per mode');
 assert.equal(M.isCadModesRecord({...record(),maps:'not kept',field:undefined,surface:undefined}),true,'a record without its maps');
});

test('the table: frequencies, effective masses and their shares, the sums; close modes said; the CSV',()=>{
 const t=M.modesTable(record());
 assert.deepEqual(t.rows.map(r=>[r.mode,r.frequency_hz]),[[1,100],[2,100.05],[3,450]]);
 assert.deepEqual(t.sums,[0.2,0.3,0.6]);assert.deepEqual(t.shares,[0.2,0.3,0.6]);
 assert.equal(M.frequencyText(12130.07),'12,130 Hz');assert.equal(M.frequencyText(2038.45,'ko'),'2,038.5 Hz');
 assert.equal(M.massText(0.6,1),'0.6 kg (60.0 %)');
 assert.equal(M.shareText(0.6131*0.007536,0.007536),'61.3 %');assert.equal(M.shareText(0,1,'ko'),'0.0 %');
 assert.deepEqual(M.closeModes(record()),[[1,2]]);
 const notes=M.modesResultNotes(record());
 assert.deepEqual(notes.map(n=>n.key),['first_order','unused_loads','close','shares']);
 assert.match(notes[2].en,/^Modes 1, 2 have nearly the same frequency \(within 0\.1 %\): any mix of their shapes is as good/);
 const warned=record();warned.values.warnings=[{code:'locking',message:'Bending modes look too stiff.'}];
 assert.equal(M.modesResultNotes(warned)[0].en,'The solver warns (locking): Bending modes look too stiff.');
 const csv=M.modesCsv(record()).split('\r\n');
 assert.equal(csv[0],'mode,frequency_hz,effective_mass_x_kg,effective_mass_y_kg,effective_mass_z_kg,share_x,share_y,share_z,relative_residual,relative_rounding');
 assert.equal(csv[1],'1,100,0,0,0.6,0,0,0.6,1e-12,1e-13');
 assert.equal(csv[4],'sum,,0.2,0.3,0.6,0.2,0.3,0.6,,');assert.equal(csv[5],'mass_kg,1,,,,,,,,');
});

test('the shape: drawn at a share of the model\'s diagonal, coloured by its relative size 0 to 1; the motion\'s phase',()=>{
 const made=M.modeSurface(record(),0,{fraction:0.1});
 const diagonal=Math.hypot(0.01,0.01,0.01);
 assert.ok(Math.abs(made.scale/(0.1*diagonal)-1)<1e-6,'float32 positions');
 assert.deepEqual([...M.unpack(made.surface.temperature,'f4')],[0,0,0,1,0.5]);
 assert.deepEqual([made.surface.temperature_min.value,made.surface.temperature_max.value],[0,1]);
 const moved=M.unpack(made.surface.positions,'f4');assert.ok(Math.abs(moved[11]-(0.01+made.scale))<1e-7,'node 3 moved up by the drawn size');
 assert.equal(made.surface.mode_shapes,undefined);
 const half=M.modePositions(made.rest,made.shape,made.scale,-0.5);assert.ok(Math.abs(half[11]-(0.01-0.5*made.scale))<1e-7);
 assert.equal(M.motionPhase(0),0);assert.ok(Math.abs(M.motionPhase(M.CYCLE_MS/4)-1)<1e-12);
 assert.equal(M.reducedMotion({matchMedia:q=>({matches:q==='(prefers-reduced-motion: reduce)'})}),true);
 assert.equal(M.reducedMotion({matchMedia:()=>({matches:false})}),false);assert.equal(M.reducedMotion({}),false);
 assert.equal(M.modeSurface({...record(),surface:undefined},0),null);
 assert.match(M.shapeSizeText(10).en,/^The size of the motion is not a result: a mode has a shape and a frequency but no size of its own\. The shape is drawn with its largest displacement at 10 % of the model/);
 assert.match(M.shapeSizeText(10).ko,/^움직임의 크기는 결과가 아닙니다/);
});

test('the summary and the sweep: each frequency by its place, then the mass, in Hz and kg with their words',()=>{
 assert.deepEqual(Y.cadRecordSummary(record()),[['element_order',1],['mode_1_hz',100],['mode_2_hz',100.05],['mode_3_hz',450],['mass_kg',1]]);
 assert.equal(Y.cadSummaryUnit('mode_3_hz'),'Hz');assert.equal(Y.cadSummaryUnit('mass_kg'),'kg');
 assert.equal(R.RESULT_KINDS.modes,'cad-modes-v1');
 // section 7: the server's MSH and VTU with every mode, as for every record (XDMF is simcase.export's, in Python); the
 // table's CSV is the view's own
 assert.deepEqual(X.exportChoices(record()).map(c=>[c.key,c.where]),[['summary','browser'],['msh','server'],['vtu','server'],['bundle','server']]);
 assert.deepEqual(X.exportRequest('vtu',record()),['/api/model3d/cad/export/vtu',{record:record(),time_index:-1}]);
 assert.deepEqual(X.exportChoices({...record(),maps:'not kept'}).map(c=>c.key),['summary','bundle']);
});

test('the words of the summary names',async()=>{
 const K=await import(root+'workspace-cad-ko.mjs');
 assert.deepEqual(K.cadSummaryName('mode_12_hz'),{en:'Frequency of mode 12',ko:'모드 12의 진동수'});
 assert.deepEqual(K.cadSummaryName('mass_kg'),{en:'Mass of the solved bodies',ko:'푸는 바디의 질량'});
});

test('a count outside 1 to 40 is refused in words that name the number of modes',async()=>{
 const K=await import(root+'workspace-cad-ko.mjs');
 const r=K.cadRefusal({code:'CAD_RANGE',path:'/studies/0/count'},model());
 assert.match(r.en,/number of modes is outside its range \(study study7 \(Frequencies\)\): a whole number from 1 to 40/);
 assert.match(r.ko,/모드 개수/);assert.match(r.ko,/1~40의 정수/);
 assert.deepEqual(S.studyProblem({...model().studies[0],count:41},0),{code:'CAD_RANGE',path:'/studies/0/count',params:{}});
});

test('a finished natural-frequencies run draws its first mode, as a finished structural run draws its first map',()=>{
 const src=require('node:fs').readFileSync(require('node:path').join(__dirname,root,'workspace-cad-heat.mjs'),'utf8');
 assert.ok(src.includes("else if(isCadModesRecord(st.record)&&Array.isArray(st.record.surface?.mode_shapes)&&st.record.values.modes.length)claimCentre({kind:'modes',key:st.record.run??'run',map:'mode_1'});"));
});

test('a sweep of natural frequencies opens on the lowest frequency; other sweeps on their first value as before',()=>{
 const src=require('node:fs').readFileSync(require('node:path').join(__dirname,root,'workspace-cad-sweep-results.mjs'),'utf8');
 assert.ok(src.includes("state.name[key]=base?.kind==='modes'&&names.includes('mode_1_hz')?'mode_1_hz':names[0]??null;"));
});
