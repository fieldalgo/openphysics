// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page, the field export (S-EXPORT): only a run this page ran exports (a session file holds no
// full-precision arrays, and the page says so); the request names the shown run, the CSV table and, for a run with
// instants, the shown instant or none (all instants); the server's refusal is shown in its words; Run after opening
// a session says whether the result is the same as the opened run's (every array's SHA-256).
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let V,P;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});
const tick=()=>new Promise(r=>setTimeout(r,0));
const docA=()=>({openphysics:'0.3',name:'A',physics:{d:{type:'semiconductor.steady2d',temperature:'300 K'}}});
const SHA={a:'1'.repeat(64),b:'2'.repeat(64)};
function harness(record){
 const files=[];
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,
  async request(url){if(url==='/api/physics2d/check')return {ok:true,adapter:'semiconductor2d'};if(url==='/api/physics2d/run')return {run:'p2d-1',status:'running'};return {};},
  async get(url){return url.endsWith('/record')?record():{run:'p2d-1',status:'done',seconds:1};},
  async getFile(url){files.push(url);return ctx.answer?.(url)??{blob:{},name:'semiconductor-steady2d.vtu'};}};
 return {view:V.createPhysics2dView(ctx),files,ctx};
}
const rec=(run,sha,extra={})=>({result:P.RECORD,adapter:'semiconductor2d',run,document:docA(),result_sha256:sha,...extra});

test('a session opened from a file does not export; a run of this page does, with the shown run in the request',async()=>{
 const {view,files}=harness(()=>rec('p2d-1',{...SHA}));
 view.open(docA(),{runs:[rec('p2d-old',{...SHA})]});await tick();
 assert.equal(view.canExport(),false);
 await view.exportFile('vtu');
 assert.deepEqual(files,[]);                                   // nothing asked of the server
 await view.run();
 assert.equal(view.canExport(),true);
 assert.ok(view.status().endsWith(P.W.export_same),view.status());
 await view.exportFile('vtu');
 view.setExport({table:'triangles'});await view.exportFile('csv');
 assert.deepEqual(files,['/api/physics2d/runs/p2d-1/export/vtu','/api/physics2d/runs/p2d-1/export/csv?table=triangles']);
 assert.equal(view.exportNote(),P.words('export_saved',{file:'semiconductor-steady2d.vtu'}));
});

test('a run with instants asks for the shown instant, or for all of them; a refusal is shown in its words',async()=>{
 const sweep={points:[{index:0,voltages:{}},{index:1,voltages:{}},{index:2,voltages:{}}]};
 const {view,files,ctx}=harness(()=>rec('p2d-1',{...SHA},{sweep}));
 view.open(docA());await tick();
 await view.run();
 view.showInstant?.(1);
 await view.exportFile('vtu');
 view.setExport({scope:'all',table:'domain'});await view.exportFile('csv');
 assert.deepEqual(files,['/api/physics2d/runs/p2d-1/export/vtu?time_index=1','/api/physics2d/runs/p2d-1/export/csv?table=domain']);
 ctx.answer=()=>({refusal:{detail:'The field export does not cover x yet.',code:'E-EXPORT',reason:'type',path:null}});
 await view.exportFile('vtu');
 assert.equal(view.exportNote(),'The field export does not cover x yet.');
});

test('Run after opening a session says whether its result is the opened run\'s',async()=>{
 const {view}=harness(()=>rec('p2d-1',{x:SHA.a,y:SHA.b}));
 view.open(docA(),{runs:[rec('p2d-old',{x:SHA.a,y:SHA.a})]});await tick();
 await view.run();
 assert.ok(view.status().endsWith(P.words('export_differs',{n:1,m:2})),view.status());
 assert.equal(V.sameResult({x:SHA.a},{x:SHA.a}),P.W.export_same);
});

test('the export words are in English and Korean',()=>{
 for(const k of ['export','export_vtu','export_csv','export_instant','export_all','export_table','table_nodes','table_triangles',
  'table_domain','export_writing','export_saved','export_needs_run','export_same','export_differs','csv_graph'])
  assert.ok(P.STRINGS.en[k]&&/[\uac00-\ud7a3]/.test(P.STRINGS.ko[k]),k);
});

test('a contact run offers its contact nodes and prescribed displacements as CSV tables, and only it',async()=>{
 const contact=rec('p2d-1',SHA.a,{contact:{units:{pressure:'Pa',gap:'m'},pairs:[]}});
 const {view,files}=harness(()=>contact);
 view.open(docA());await tick();await view.run();
 for(const t of ['contact_nodes','prescribed_dofs']){view.setExport({table:t});await view.exportFile('csv');assert.match(files.at(-1),new RegExp(`table=${t}`));}
 assert.equal(P.STRINGS.en.table_contact_nodes,'contact nodes');assert.equal(P.STRINGS.ko.table_prescribed_dofs,'지정 변위');
 // another run without sets asks for the nodes table instead of a table it has not
 const other=harness(()=>rec('p2d-1',SHA.a));
 other.view.open(docA());await tick();await other.view.run();
 other.view.setExport({table:'contact_nodes'});await other.view.exportFile('csv');
 assert.match(other.files.at(-1),/table=nodes/);
});
