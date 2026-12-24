// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Open of a bare document (workspace-document-route.mjs): the page each shipped example opens on, the heat
// entry's name on the 3D page, and a label for a region without material (it stopped the multiphysics view).
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const EXAMPLES=path.join(__dirname,'../../examples/simcase');
let R,M;
test.before(async()=>{await import(root+'workspace-physics2d-view.mjs');R=await import(root+'workspace-document-route.mjs');M=await import(root+'workspace-multiphysics.mjs');});
const load=name=>JSON.parse(fs.readFileSync(path.join(EXAMPLES,name),'utf8'));

test('each shipped document opens on the page that runs its type, any other in the multiphysics view',()=>{
 const pages={'mechanics.contact3d':'model3d','mechanics.plasticity3d':'model3d','mechanics.hyperelasticity3d':'model3d','mechanics.topology3d':'model3d','mechanics.rotating_modes3d':'model3d',
  'mechanics.prestressed_modes3d':'model3d','mechanics.elasticity3d':'model3d','mechanics.modes3d':'model3d','moisture.transient3d':'model3d',
  'em.driven3d':'model3d','em.magnetostatics3d':'model3d','em.eddy_current3d':'model3d','em.induction_heating3d':'model3d','acoustics.pressure3d':'model3d',
  'thermal.steady3d':'model3d','thermal.transient3d':'model3d','joule.steady3d':'model3d','mechanics.thermoelastic3d':'model3d',
  'mechanics.hygrothermal3d':'model3d','thermal.homogenization3d':'model3d','thermoelectric.steady3d':'model3d','thermoelectric.transient3d':'model3d',
  'acoustics.modes3d':'model3d','piezoelectric.modes3d':'model3d','piezoelectric.harmonic3d':'model3d','mechanics.homogenization3d':'model3d',
  'em.transient_eddy2d':'transient-magnetics','em.rotating_machine2d':'transient-magnetics','em.rotating_machine_static2d':'transient-magnetics',
  'em.eddy_current2d':'transient-magnetics','em.induction_heating_axisymmetric':'transient-magnetics',
  'mechanics.plate2d':'plates-shells','mechanics.shell3d':'plates-shells','mechanics.shell_large_displacement3d':'plates-shells','flow.stokes2d':'physics2d','flow.navier_stokes2d':'physics2d',
  'mechanics.finite_strain_plasticity3d':'model3d','mechanics.explicit_dynamics3d':'model3d','flow.stokes3d':'model3d','flow.navier_stokes3d':'model3d','thermal.conjugate3d':'model3d','em.moving_conductor3d':'model3d',
  'flow.darcy2d':'physics2d','thermal.conjugate2d':'physics2d','flow.darcy_transient2d':'physics2d',
  'mechanics.poroelasticity2d':'physics2d','semiconductor.steady2d':'physics2d','flow.transient_navier_stokes2d':'physics2d',
  'mechanics.frame3d':'frames','mechanics.frame_modes3d':'frames','mechanics.frame_buckling3d':'frames','mechanics.frame_large_displacement3d':'frames',
  'mechanics.topology2d':'physics2d','mechanics.homogenization2d':'physics2d','thermal.homogenization2d':'physics2d','em.electrostatic_actuation2d':'physics2d',
  'em.charged_particles3d':'tracing','flow.particles3d':'tracing','em.rays3d':'tracing',
  'mechanics.contact2d':'physics2d',
  'electrochemistry.secondary2d':'physics2d','electrochemistry.tertiary2d':'physics2d','acoustics.thermoviscous2d':'physics2d'};
 const seen=new Set();
 for(const name of fs.readdirSync(EXAMPLES).filter(f=>f.endsWith('.json'))){
  const doc=load(name),types=Object.values(doc.physics).map(p=>p.type);
  assert.equal(R.documentRoute(doc),types.length===1&&!Object.values(doc.physics)[0].circuit?pages[types[0]]??null:null,name);types.forEach(t=>seen.add(t));
 }
 for(const type of Object.keys(pages))assert.ok(seen.has(type),type);
});

test('three structural kinds open on the 3D page',()=>{
 const doc=load('plasticity_bar_cycle.json');
 for(const type of ['mechanics.elasticity3d','mechanics.modes3d','mechanics.thermoelastic3d'])
  assert.equal(R.documentRoute({...doc,physics:{load:{type}}}),'model3d');
 assert.equal(R.documentRoute({...doc,geometry:{},physics:{load:{type:'mechanics.elasticity3d'}}}),null);
});

test('the two moisture kinds open on the 3D page, their entry under its own name',()=>{
 const doc=load('plasticity_bar_cycle.json');
 for(const type of ['moisture.transient3d','mechanics.hygrothermal3d']){
  const own={...doc,physics:{soak:{type}}};
  assert.equal(R.documentRoute(own),'model3d');assert.deepEqual(R.model3dDocument(own),{doc:own,renamed:null});
 }
});

test('a frame document without its frame block keeps the multiphysics view, which says what it does not run',()=>{
 const doc=load('frame_cantilever_tip_load.json');assert.equal(R.documentRoute(doc),'frames');
 for(const geometry of [undefined,{},{frame:null},{frame:[]},{version:1,components:{}}])assert.equal(R.documentRoute({...doc,geometry}),null);
});

test('a coupled document, several physics or a malformed one keeps the multiphysics view',()=>{
 const doc=load('flow_channel_post.json');
 for(const other of [{...doc,couplings:{}},{...doc,openphysics:'0.3/multiphysics.1'},{...doc,physics:{...doc.physics,b:{type:'flow.stokes2d'}}},{...doc,physics:[]},{...doc,physics:{a:3}},null,[]])
  assert.equal(R.documentRoute(other),null);
});

test('a 3D document without physics opens on the 3D page as written, a 2D one in the multiphysics view',()=>{
 const {physics,...solid}=load('plasticity_bar_cycle.json'),{physics:_,...flat}=load('flow_channel_post.json');
 for(const doc of [solid,{...solid,physics:{}}]){assert.equal(R.documentRoute(doc),'model3d');assert.deepEqual(R.model3dDocument(doc),{doc,renamed:null});}
 assert.equal(R.documentRoute(flat),null);
});

test('only a heat entry of another name is renamed for the 3D page',()=>{
 const heat={openphysics:'0.3',physics:{warm:{type:'thermal.steady3d',prescribed_temperature:{z0:'300 K'}}}},before=JSON.stringify(heat);
 assert.deepEqual(R.model3dDocument(heat),{doc:{openphysics:'0.3',physics:{heat:heat.physics.warm}},renamed:'warm'});assert.equal(JSON.stringify(heat),before);
 const load3={physics:{load:{type:'mechanics.elasticity3d'}}},named={physics:{heat:{type:'thermal.steady3d'}}};
 for(const doc of [load3,named])assert.deepEqual(R.model3dDocument(doc),{doc,renamed:null});
});

test('a region without material has a label',()=>{
 for(const ref of [null,undefined,''])assert.equal(M.materialLabel(ref),'no material');
 assert.equal(M.materialLabel('steel'),'Steel');
});

test('a view that comes up closes the other pages, whichever way it was opened',()=>{
 // every pair is opened in a browser by tools/studio_browser/open_document_browser.mjs, check P
 const fs=require('node:fs'),path=require('node:path'),dir=path.join(__dirname,'../../packages/simcase/src/simcase/studio/static');
 const read=name=>fs.readFileSync(path.join(dir,name),'utf8'),app=read('workspace-app.mjs');
 const list=/function onlyPage\(view\)\{for\(const other of \[([^\]]+)\]\)/.exec(app)[1].split(',');
 const drawn=[...app.slice(app.indexOf('function renderPanels(){')).split('\n')[0].matchAll(/(?:^|[;}{])if\((\w+)\.active\(\)\)\{/g)].map(m=>m[1]);
 assert.deepEqual([...list,'multiView'].sort(),drawn.sort());                      // every view renderPanels may draw
 for(const view of list)assert.ok(app.includes(`onShow:()=>onlyPage(${view})`),view);
 assert.ok(app.includes('onOpen:()=>{onlyPage(multiView);'));
 const shown=/cadLanguage\.show\((.*?),magView/.exec(app)[1];                       // the pages that have their Korean ask for it
 for(const view of ['m3View.active()','frameView.active()','traceView.active()','magView.korean()','p2dView.korean()'])assert.ok(shown.includes(view),view);
 for(const name of ['magnetics2d','shell','physics2d','tracing','model3d']){
  const shows=[...read(`workspace-${name}-view.mjs`).matchAll(/[;{ ](?:shown|visible)=true;(.{0,16})/g)].map(m=>m[1]);
  assert.ok(shows.length>=2,name);for(const next of shows)assert.equal(next,'ctx.onShow?.();'+next.slice(15),name);
 }
});

test('leaving a page loses and changes nothing unseen',()=>{
 // done in a browser by tools/studio_browser/leave_page_browser.mjs
 const fs=require('node:fs'),path=require('node:path'),dir=path.join(__dirname,'../../packages/simcase/src/simcase/studio/static');
 const app=fs.readFileSync(path.join(dir,'workspace-app.mjs'),'utf8'),body=name=>app.slice(app.indexOf(`function ${name}(`)).split(/\n}\n/)[0];
 const own=Object.fromEntries([.../const OWN_PAGES=\{([^}]+)\}/.exec(app)[1].matchAll(/'?([\w-]+)'?:(\w+)/g)].map(m=>[m[1],m[2]]));
 assert.deepEqual(Object.keys(own).sort(),['frames','physics2d','plates-shells','tracing','transient-magnetics']);
 for(const view of Object.values(own))assert.ok(app.includes(`notice:(text,kind)=>{if(${view}.active())notice(text,kind);}`)||app.includes(`notice:text=>{if(${view}.active())notice(text);}`),view);   // a run of a page that was left
 assert.match(body('openTemplateCard'),/if\(viewCardAction\(view\)==='show'\)\{view\.show\(\);topOfPage\(\);/);          // the document it holds, not the example
 for(const name of ['chooseTemplate','requestLoad','guardLeave'])assert.match(body(name),/heldBy3d\(\)\)return;/,name);
 assert.ok(body('chooseTemplate').indexOf('heldBy3d()')<body('chooseTemplate').indexOf('.leave()'));
 assert.match(body('library3d'),/m3View\.inProject\(\)&&!held/);assert.match(body('updateHistory'),/const shown=shownEdits\(\);/);
 for(const key of ['undo','redo'])assert.ok(app.includes(`$('${key}-edit').onclick=()=>shownEdits().${key}();`),key);
});
