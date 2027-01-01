// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page modules without a server: K9 (words), F7 (stale results), A (an adapter of the test's own
// through the page shell unchanged: field map and colour bar, probe, boundary table, session Save → Open → Save;
// arrows and streamlines refuse a scalar field in named words), K1 (a setter leaves its input alone), the history
// plot. The numeric checks (S1–S4, F2) are in test_studio_physics2d.py through studio_physics2d_runner.mjs.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,F,Z,A,S,V;
test.before(async()=>{
 P=await import(root+'workspace-physics2d.mjs');F=await import(root+'workspace-physics2d-flow.mjs');
 Z=await import(root+'workspace-physics2d-solids.mjs');A=await import(root+'workspace-physics2d-actuation.mjs');
 S=await import(root+'workspace-physics2d-session.mjs');V=await import(root+'workspace-physics2d-view.mjs');
});
const hangul=/[\uac00-\ud7a3]/;
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
const SCALAR={id:'scalar-test',title:'A scalar test field',types:['test.scalar2d'],kindWords:k=>k,examplesUrl:'/none',
 treeRows:()=>[['type','Type','test.scalar2d']],rowOfPath:()=>'type',settingsOf:()=> '',bindSettingsOf:()=>{},checkLines:()=>[],newType:d=>d};
function scalarRecord(){
 // the unit square in two triangles; f = 2 x + y at the nodes
 const nodes=[0,0,1,0,1,1,0,1],f=[0,2,3,1];
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',
  document:{openphysics:'0.3',physics:{s:{type:'test.scalar2d',a:2}}},document_sha256:'0'.repeat(64),seconds:0.01,
  mesh:{nodes:b64(Float64Array,nodes),node_count:4,triangles:b64(Uint32Array,[0,1,2,0,2,3]),triangle_count:2,
   boundary:{south:b64(Uint32Array,[0,1]),east:b64(Uint32Array,[1,2]),north:b64(Uint32Array,[2,3]),west:b64(Uint32Array,[3,0])},
   coordinates:['x','y'],axisymmetric:false},
  fields:[{name:'f',title:'f',unit:'1',where:'nodes',values:b64(Float32Array,f)}],default_field:'f',vector:null,
  values:[['a',2,null],['Largest f',3,'1']],boundary:{columns:[{key:'mean',title:'mean of f',unit:'1'}],
   rows:[{name:'east',mean:2.5},{name:'north',mean:2},{name:'south',mean:1},{name:'west',mean:0.5}],depth:null},balance:null,history:null};
}

test('K9: the shell and the adapters have English and Korean words with equal keys, the Korean in Hangul',()=>{
 for(const strings of [P.STRINGS,F.STRINGS,Z.STRINGS]){
  for(const [k,v] of Object.entries(strings.en))assert.deepEqual((v.match(/\{\w+\}/g)??[]).sort(),(strings.ko[k].match(/\{\w+\}/g)??[]).sort(),k);
  assert.deepEqual(Object.keys(strings.ko).sort(),Object.keys(strings.en).sort());
  for(const [k,v] of Object.entries(strings.ko))if(!/^[a-z]$/.test(strings.en[k]))assert.match(v,hangul,k);
 }
});

test('F7: a record is labelled out of date after any edit, and current for its own document',()=>{
 const doc=JSON.parse(JSON.stringify(scalarRecord().document)),r=scalarRecord();
 assert.equal(P.staleLabel(r,doc,1),'Run 1 matches the model');
 const reordered={physics:{s:{a:2,type:'test.scalar2d'}},openphysics:'0.3'};
 assert.equal(P.matches(r,reordered),true,'the key order is not an edit');
 doc.physics.s.a=3;
 assert.equal(P.staleLabel(r,doc,1),'Run 1 does not match the model');
 assert.equal(P.matches(null,doc),false);
});

test('A: an adapter of the test\'s own runs through the page shell unchanged',()=>{
 P.registerAdapter(SCALAR);
 const r=P.checkRecord(scalarRecord());
 assert.equal(P.adapterFor(r.document).id,'scalar-test');
 const model=P.fieldModel(r,'f');
 assert.deepEqual([model.min,model.max,model.unit],[0,3,'1']);
 const v=P.fieldAt(r,'f',[0.5,0.25]);assert.ok(Math.abs(v-1.25)<1e-12,v);
 assert.equal(P.probeText(r,'f',[0.5,0.25]),'f = 1.25 1 at x = 0.5 m, y = 0.25 m');
 assert.equal(P.probeText(r,'f',[2,2]),'Outside the mesh.');
 assert.deepEqual(P.boundaryTable(r),{head:['Boundary','mean of f (1)'],rows:[['east','2.5'],['north','2'],['south','1'],['west','0.5']],depth:null,note:''});
 assert.equal(P.balanceText(r),'');assert.equal(P.historyOf(r),null);
 assert.deepEqual(P.valueRows(r),[['a','2'],['Largest f','3 1']]);
 const tr=P.makeTransform(P.meshOf(r).domain,100,100);
 assert.throws(()=>P.arrowsOf(r,tr),/This record has no vector field; arrows and streamlines need one \(f are scalar fields\)\./);
 assert.throws(()=>P.streamline(r,[0.5,0.5]),/arrows and streamlines need one/);
 const image={width:100,height:100,data:new Uint8ClampedArray(40000)};
 assert.ok(P.paintField(image,r,'f',tr)>5000);
 const text=S.writePhysics2dSession(r.document,[r]),back=S.readPhysics2dSession(JSON.parse(text));
 assert.deepEqual(back.runs,[r]);assert.equal(S.writePhysics2dSession(back.document,back.runs),text);
});

test('K5: a session of a type no adapter runs is refused in its own words; a newer one names its version',()=>{
 const r=scalarRecord();r.kind='test.other';
 assert.throws(()=>S.writePhysics2dSession(scalarRecord().document,[r]),/holds a test\.other record, which this Studio does not run/);
 assert.throws(()=>S.readPhysics2dSession({format:'openphysics-studio-session',version:2,application:'physics2d',document:{}}),/version 2, newer than this Studio reads \(version 1\)/);
 assert.throws(()=>S.readPhysics2dSession({format:'openphysics-studio-session',version:1,application:'physics2d',document:{},extra:1}),/Unknown key|no document|does not run/);
});

test('K1: a setter returns a new document and leaves its input as it was',()=>{
 const doc={openphysics:'0.3',geometry:{version:1,components:{c:{dimension:'2d',domain:{xmin:0,xmax:1,ymin:0,ymax:1}}}},
  materials:{w:{dynamic_viscosity:'1e-3 Pa s'}},physics:{flow:{type:'flow.stokes2d',prescribed_velocity:{top:['1 mm/s','0 mm/s'],bottom:['0 mm/s','0 mm/s']}}},mesh:{element_size:'0.1 mm'}};
 const before=JSON.stringify(doc);
 const out=F.setBoundary(F.setViscosity(doc,'w','2e-3 Pa s'),'left',{condition:'traction',value:['0 Pa','0 Pa']});
 assert.equal(JSON.stringify(doc),before);
 assert.equal(out.materials.w.dynamic_viscosity,'2e-3 Pa s');assert.deepEqual(out.physics.flow.traction,{left:['0 Pa','0 Pa']});
 assert.deepEqual(Object.keys(F.moveBoundary(doc,'bottom',-1).physics.flow.prescribed_velocity),['bottom','top']);
 assert.throws(()=>F.setType(doc,'flow.stokes3d'),/The flow types are flow\.stokes2d, flow\.navier_stokes2d and flow\.transient_navier_stokes2d\./);
 assert.equal(JSON.stringify(doc),before);
 assert.deepEqual(F.treeRows(doc).map(r=>r[0]),['type','materials.w','boundaries.top','boundaries.bottom','boundaries.left','boundaries.right','body_force','element_size']);
});

test('the convergence history is drawn on a log axis with every step named',()=>{
 const svg=V.historySvg({title:'Nonlinear residual (normalized)',log:true,points:[[1,0.5],[2,1e-3],[3,1e-11]]});
 assert.match(svg,/aria-label="Nonlinear residual \(normalized\): 1: 0\.5, 2: 0\.001, 3: 1e-11"/);
 assert.match(svg,/>1e-11</);assert.match(svg,/>1e0</);
 assert.equal((svg.match(/<circle /g)||[]).length,3);
});

test('the adapters of the page are those the server names (test_the_types_route_names_the_flow_adapter)',()=>{
 assert.deepEqual(P.adapters().filter(a=>a.id!=='scalar-test').map(a=>[a.id,[...a.types]]),[
  ['flow2d',['flow.stokes2d','flow.navier_stokes2d','flow.transient_navier_stokes2d']],['conjugate2d',['thermal.conjugate2d']],
  ['porous2d',['flow.darcy2d','flow.darcy_transient2d','mechanics.poroelasticity2d']],['semiconductor2d',['semiconductor.steady2d']],
  ['electrochem2d',['electrochemistry.secondary2d','electrochemistry.tertiary2d']],['contact2d',['mechanics.contact2d']],
  ['acoustics2d',['acoustics.thermoviscous2d']],
  ['topology2d',['mechanics.topology2d']],
  ['homogenization2d',['mechanics.homogenization2d','thermal.homogenization2d']],['actuation2d',['em.electrostatic_actuation2d']],['species2d',['species.transport2d']]]);
});

test('a key the document leaves out stays out when another value is edited, and its menu says so',()=>{
 const h={esc:String,refusedAt:()=>'',input:()=>'',form:(a,l,body)=>body,select:(name,label,options,value)=>JSON.stringify([name,options.map(o=>o[0]),value])};
 const design={physics:{d:{type:'mechanics.topology2d',volume_fraction:0.4}}},cell={physics:{c:{type:'mechanics.homogenization2d'}}};
 assert.match(Z.topologySettings(design,'design',h),/\["plane",\["","stress","strain"\],""\]/);
 assert.match(Z.cellSettings(cell,'cell',h),/\["cell",\["","whole","mirrored_quarter"\],""\]\["plane",\["","stress","strain"\],""\]/);
 assert.deepEqual(Z.setDesign(design,{volume_fraction:'0.5',plane:''}).physics.d,{type:'mechanics.topology2d',volume_fraction:0.5});
 assert.deepEqual(Z.setCell(cell,{cell:'whole',plane:''}).physics.c,{type:'mechanics.homogenization2d',cell:'whole'});
 const given={physics:{d:{type:'mechanics.topology2d',plane:'strain'}}};
 assert.match(Z.topologySettings(given,'design',h),/\["plane",\["stress","strain"\],"strain"\]/);
});

// -- a run belongs to the document it was started from: the page's own run loop on a server of the test's own
const until=async(what,limit=4000)=>{for(const end=Date.now()+limit;Date.now()<end;await new Promise(r=>setTimeout(r,5)))if(what())return;throw new Error('the page did not get there');};
const flow=(name,v='1 m/s')=>({openphysics:'0.3',name,materials:{water:{dynamic_viscosity:'1 Pa s'}},physics:{f:{type:'flow.stokes2d',prescribed_velocity:{left:[v,'0 m/s']}}},mesh:{element_size:'1 mm'}});
function page(){
 const server={runs:{},started:[],cancelled:[],notices:[],down:0,hold:null},ctx={$:()=>null,ui:{},render(){},notice:t=>server.notices.push(t),
  async request(url,body){
   if(url.endsWith('/check'))return {ok:true};
   if(url.endsWith('/run')){
    if(server.hold)await server.hold;
    if(Object.values(server.runs).some(r=>r.status==='running'))throw new Error('A 2D physics run is running');
    const id=`p2d-${server.started.length}`;server.started.push(body.doc.name);server.runs[id]={status:'running',doc:body.doc};return {run:id};
   }
   const id=url.split('/').at(-2);server.cancelled.push(id);if(server.runs[id].status==='running')server.runs[id].status='cancelled';return {};
  },
  async get(url){
   if(server.down>0){server.down--;throw new TypeError('fetch failed');}
   const run=server.runs[url.split('/').at(url.endsWith('/record')?-2:-1)];
   return url.endsWith('/record')?{...scalarRecord(),document:run.doc,...run.extra}:{seconds:1,...run};
  }};
 return {server,view:V.createPhysics2dView(ctx)};
}
const REFUSED={status:'failed',error:{detail:'left: refused',code:'E-CONTRACT',path:'physics.f.prescribed_velocity.left'}};

test('opening another document cancels the run of the one before; its refusal and its result stay away',async()=>{
 for(const end of [REFUSED,{status:'done'}]){
  const {server,view}=page();view.open(flow('A'));const run=view.run();await until(()=>server.started.length===1);
  server.runs['p2d-0'].status='running';view.open(flow('B'));
  assert.deepEqual(server.cancelled,['p2d-0']);assert.match(server.notices.at(-1),/document open before was cancelled/);
  Object.assign(server.runs['p2d-0'],end);await run;                    // it had ended before the cancel reached it
  assert.equal(view.refusal(),null);assert.deepEqual(view.records(),[]);
  const second=view.run();await until(()=>server.started.length===2);server.runs['p2d-1'].status='done';await second;
  assert.deepEqual(view.records().map(r=>r.document.name),['B']);
 }
});

test('a document opened before the server has named the run: that run is cancelled too, and the next one waits for it',async()=>{
 const {server,view}=page();let release;server.hold=new Promise(r=>{release=r;});
 view.open(flow('A'));const first=view.run();await new Promise(r=>setTimeout(r,10));
 view.open(flow('B'));const second=view.run();server.hold=null;release();await first;
 assert.deepEqual(server.cancelled,['p2d-0']);await until(()=>server.started.length===2);
 assert.deepEqual(server.started,['A','B']);server.runs['p2d-1'].status='done';await second;
 assert.deepEqual(view.records().map(r=>r.document.name),['B']);
});

test('a refusal of a run whose values were edited meanwhile is told, and not put at a row of the new values',async()=>{
 for(const edited of [false,true]){
  const {server,view}=page();view.open(flow('A'));const run=view.run();await until(()=>server.started.length===1);
  if(edited)view.edit(d=>({...d,mesh:{element_size:'2 mm'}}));
  Object.assign(server.runs['p2d-0'],REFUSED);await run;
  assert.equal(server.notices.at(-1),edited?P.words('run_refused_edited',{detail:'left: refused'}):'left: refused');assert.equal(view.refusal()?.path??null,edited?null:REFUSED.error.path);
 }
});

test('Cancel works from the click on, for as long as the run runs; polls without an answer do not end it',async()=>{
 const {server,view}=page();view.open(flow('A'));const early=view.run();await view.cancel();await early;
 assert.deepEqual(server.started,[]);assert.match(server.notices.at(-1),/cancelled/);
 const real=Date.now,late=view.run();await until(()=>server.started.length===1);
 server.down=1;
 try{Date.now=()=>real()+3600*1000;await new Promise(r=>setTimeout(r,1500));}finally{Date.now=real;}      // an hour later
 assert.equal(server.notices.filter(t=>t==='Still running after 15 minutes. Cancel ends it.').length,1);
 assert.deepEqual(server.cancelled,[]);await view.cancel();await late;
 assert.deepEqual(server.cancelled,['p2d-0']);assert.match(server.notices.at(-1),/cancelled/);assert.deepEqual(view.records(),[]);
});

test('a run that ended with warnings is not called complete',async()=>{
 for(const [extra,words] of [[{},/^Run 1 complete/],[{warnings:[{code:'W-ITERATION-LIMIT',path:'physics.d.iteration_limit',message:'m',acknowledged:null}]},/^Run 1 ended with 1 warning/]]){
  const {server,view}=page();view.open(flow('A'));const run=view.run();await until(()=>server.started.length===1);
  Object.assign(server.runs['p2d-0'],{status:'done',extra});await run;assert.match(server.notices.at(-1),words);
 }
});
