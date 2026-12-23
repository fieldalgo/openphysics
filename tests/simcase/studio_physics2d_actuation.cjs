// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The electrostatic actuation page without a server or a browser: SA12 (words in both languages, and that the language
// switch knows each), and what the page does with a run whose document was edited or replaced meanwhile. The numbers are
// checked by test_studio_physics2d_actuation.py.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P,A,K,V;
test.before(async()=>{
 P=await import(root+'workspace-physics2d.mjs');A=await import(root+'workspace-physics2d-actuation.mjs');K=await import(root+'workspace-cad-ko.mjs');V=await import(root+'workspace-physics2d-view.mjs');
});
const hangul=/[\uac00-\ud7a3]/,slots=s=>(s.match(/\{\w+\}/g)??[]).sort();
const examples=require(root+'physics2d-actuation-examples.json');

test('SA12: the words have equal keys and slots in English and Korean, the Korean in Hangul',()=>{
 for(const s of [A.STRINGS,P.STRINGS]){
  assert.deepEqual(Object.keys(s.ko).sort(),Object.keys(s.en).sort());
  for(const [k,v] of Object.entries(s.en))assert.deepEqual(slots(s.ko[k]),slots(v),k);
 }
 for(const [k,v] of Object.entries(A.STRINGS.ko))if(k!=='limit_volts')assert.match(v,hangul,k);
});

test('SA12: the language switch has the Korean of the tree, the settings, the closing sentence and the names in a record',()=>{
 const doc=examples[2].document,kinds=['type','voltages','travel','modes','materials.silicon','gap','shape','element_size'];
 assert.deepEqual(A.treeRows(doc).map(r=>r[0]),kinds);
 for(const [,label] of A.treeRows(doc))assert.match(K.korean(label),hangul,label);
 const seen=[],h={esc:s=>s,refusedAt:()=>'',input:(n,l)=>{seen.push(l);return '';},form:(a,l,b)=>{seen.push(l);return b;}};
 for(const k of kinds)seen.push(A.settingsOf(doc,k,h).replace(/<[^>]*>/g,'')||'Type');
 assert.ok(seen.length>15);for(const s of seen)assert.match(K.korean(s),hangul,s);
 for(const s of ['Run 2 ended after 3.1 s. Usable limit 138.6 V (pull-in).','Run 1 ended after 3 s without finding a usable limit.','Run 1 ended after 3 s. Usable limit 2367.8 V, below the voltage maximum: another motion gives way first.',
  'Element layers in the gap','818 nodes, 1366 triangles','150 V: no stable state','150 V: no modes, the mesh gives way','mode 2: |u| ((m/kg)^(1/2))','region','voltage – travel',
  'u_x has no value here.','Point 3 of 10: voltage 50 V, travel 0.1, electric force x per depth 0 N/m, electric force y per depth -6 N/m, charge per depth 1e-7 C/m; not stable'])
  assert.match(K.korean(s),hangul,s);
 assert.equal(K.korean('Run 2 ended after 3.1 s. Usable limit 138.6 V (pull-in).'),'실행 2이 3.1초 만에 끝났습니다. 쓸 수 있는 한계 138.6 V(풀인).');
 assert.match(K.korean('Point 3 of 10: voltage 50 V, travel 0.1, electric force x per depth 0 N/m, electric force y per depth -6 N/m, charge per depth 1e-7 C/m; not stable'),/^10개 중 3번째 점: 전압 50 V, 이동 0\.1.*안정하지 않음$/);
});

test('SA12: every sentence the adapter writes itself carries its Korean, the engine\'s own is marked as English',()=>{
 const v=(value,unit='V')=>({value,unit}),stability={usable_limit:{electric_potential:v(null),reason:null,travel:null},voltage_maximum:v(null),usable_limit_over_voltage_maximum:null,
  curve_end:{travel:0.3,electric_potential:v(90),reason:'solver_stopped',detail:'steps too small'},mesh_note:'the gap has 1 layer',ripples_note:'short ripples'};
 const html=A.limitHtml({actuation:{stability,voltages:[]}})+A.tablesHtml({actuation:{stability,voltages:[],vibration:{mode_count:1,unbiased_natural_frequencies:[v(5,'Hz')],note:'small vibration'}}});
 for(const [,attr,body] of html.matchAll(/<(?:p|h3|th|td|span)([^>]*)>([^<]+)</g)){
  if(!/[a-z]{3}/.test(body))continue;
  assert.ok(/data-cad-ko="[^"]*[\uac00-\ud7a3]/.test(attr)||/translate="no" lang="en"/.test(attr),body);
 }
});

/** The page's view with a server of the test's own: runs end when `finish` is called. */
function page(){
 const said=[],asked=[];let ended,answer;const wait=new Promise(r=>{ended=r;});
 const view=V.createPhysics2dView({$:()=>null,ui:{},render:()=>{},notice:text=>said.push(text),
  request:async(url,body)=>{if(url.endsWith('/check'))return {ok:true,adapter:'actuation2d'};if(url.endsWith('/run')){asked.push(body.doc);return {run:'p2d-1'};}return {};},
  get:async url=>{await wait;return url.endsWith('/record')?answer.record:answer.status;}});
 return {view,said,asked,finish:a=>{answer=a;ended();}};
}
const volts=value=>({value,unit:'V'});
const record=doc=>({result:P.RECORD,adapter:'actuation2d',kind:A.TYPE,document:doc,fields:[],default_field:'region',mesh:{},
 actuation:{stability:{usable_limit:{electric_potential:volts(null),reason:null,travel:null},voltage_maximum:volts(null),usable_limit_over_voltage_maximum:null,
  curve_end:{travel:0.3,electric_potential:volts(90),reason:'maximum_travel',detail:null},mesh_note:null,ripples_note:''},voltages:[],vibration:null}});
const first=examples[0].document,second=examples[1].document;

test('a run that ends without a limit says so and is not called complete',async()=>{
 const p=page();p.view.open(first);const run=p.view.run();p.finish({status:{status:'done',seconds:2},record:record(first)});await run;
 assert.equal(p.said.at(-1),'Run 1 ended after 2 s without finding a usable limit.');assert.equal(p.view.records().length,1);
 assert.ok(!p.said.some(s=>/complete/i.test(s)));
});

test('the result of a run is not given to a document opened meanwhile',async()=>{
 const p=page();p.view.open(first,{asTitle:'beam.json'});const run=p.view.run();p.view.open(second);
 p.finish({status:{status:'done',seconds:2},record:record(first)});await run;
 assert.deepEqual(p.view.records(),[]);assert.deepEqual(p.view.document(),second);
 assert.equal(p.said.at(-1),'The run of beam.json ended after another document was opened: it finished. Its result was not kept.');
});

test('nor its refusal, and the refusal of earlier values is not shown at the edited ones',async()=>{
 const refused={status:{status:'failed',error:{detail:'the gap closes',path:'mesh.element_size',code:'E-DOMAIN'}}};
 const p=page();p.view.open(first,{asTitle:'beam.json'});const run=p.view.run();p.view.open(second);p.finish(refused);await run;
 assert.equal(p.view.refusal(),null);assert.match(p.said.at(-1),/^The run of beam\.json ended .*refused \(the gap closes\)/);
 // the same document, edited while it ran: an edit replaces the document, so open() is not what tells them apart
 const q=page();q.view.open(first);const again=q.view.run();q.view.edit(d=>A.setTravel(d,'0.3'));q.finish(refused);await again;
 assert.equal(q.view.refusal(),null);assert.equal(q.said.at(-1),'The values the run was started with were refused: the gap closes');
 const r=page();r.view.open(first);const third=r.view.run();r.finish(refused);await third;
 assert.equal(r.view.refusal().path,'mesh.element_size');
});

test('a cancelled run of a document that is no longer open is told as that one\'s',async()=>{
 const p=page();p.view.open(first,{asTitle:'beam.json'});const run=p.view.run();p.view.open(second);p.finish({status:{status:'cancelled'}});await run;
 assert.match(p.said.at(-1),/^The run of beam\.json .*it was cancelled/);
});

test('another state keeps the quantity shown, or shows the state\'s first field',()=>{
 const f=(name,group,quantity)=>({name,group,quantity}),r={fields:[f('u@0',0,'u'),f('m@0',0,'mode_1'),f('u@1',1,'u'),{name:'region'}]};
 assert.equal(P.fieldInGroup(r,'u@0',1),'u@1');assert.equal(P.fieldInGroup(r,'m@0',1),'u@1');assert.equal(P.fieldInGroup(r,'region',1),'region');
 assert.deepEqual(P.fieldsOf(r,1).map(x=>x.name),['u@1','region']);
});
