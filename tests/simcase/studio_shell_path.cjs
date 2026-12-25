// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The load path of a shell with large deflection on Studio's page of plates and shells, without a browser: its rows, the switch
// from a static shell and back, how a stopped path is called everywhere, that all parts show one state, and the run's buttons
// (registration S3, S6, S7, S9, S10). The records' numbers against simcase.run are in test_studio_shell_path.py.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {registerHooks}=require('node:module');
registerHooks({resolve:(specifier,context,next)=>specifier.startsWith('/vendor/three-')?{url:'data:text/javascript,',shortCircuit:true}:next(specifier,context)});
const DIR='../../packages/simcase/src/simcase/studio/static/';
const example=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'..','..','examples','simcase',`${name}.json`),'utf8'));
let M,P,S,V,D;
test.before(async()=>{[M,P,S,V,D]=await Promise.all(['shell','shell-path','shell-session','shell-view','shell-path-view'].map(n=>import(`${DIR}workspace-${n}.mjs`)));});
const b64=(Type,list)=>Buffer.from(new Type(list).buffer).toString('base64');
/** A path of 2 triangles whose displacement at state k is k mm at every vertex; the forces of `kept` are 100 k + component. */
function record({count=6,kept=[0,2,3,5],by=null,values={},document=example('shell_roof_snap_through'),negative=[0,0,0,1,1,0]}={}){
 const states=[...Array(count).keys()],per=n=>b64(Float32Array,kept.flatMap(k=>Array.from({length:2*n},(_,c)=>100*k+c%n)));
 return {result:'studio-shell-run-v1',run:'shell-x',kind:M.PATH,status:by?'stopped':'done',document,document_sha256:'0'.repeat(64),
  values:{load_factor_scales:'loads',complete:!by,...(by?{stopped:{at_load_factor:{value:.5,unit:'1'},target:{value:1,unit:'1',condition:'stop_load_factor'},reason:'the reason of the engine'}}:{}),
   highest_stable_load_factor:{value:.2,unit:'1'},critical_points:[],unsure_steps:[],came_back:null,notes:[],...values},
  mesh:{nodes:b64(Float64Array,[0,0,0,1,0,0,1,1,0,0,1,0]),dim:3,triangles:b64(Uint32Array,[0,1,2,0,2,3]),node_count:4,triangle_count:2},
  path:{state_count:count,stopped_by:by,load_factor:b64(Float64Array,states.map(k=>k/10)),negative_eigenvalue_count:b64(Int32Array,states.map(k=>negative[k])),
   displacement:b64(Float64Array,states.flatMap(k=>Array(4).fill([0,0,-k/1000]).flat())),maximum_displacement:b64(Float64Array,states.map(k=>k/1000)),strain_energy:b64(Float64Array,states),
   support_names:['left'],support_force:b64(Float64Array,states.flatMap(k=>[0,0,k])),support_moment:b64(Float64Array,states.flatMap(()=>[0,0,0]))},
  states:{kept,always:{3:['bracket 0','W-LOAD-ABOVE-LIMIT']},membrane_force_per_width:per(3),moment_per_width:per(3),shear_force_per_width:per(2)},
  units:{membrane_force_per_width:'N/m',moment_per_width:'N',shear_force_per_width:'N/m',displacement:'m'},laminate_axis:null};
}

test('S6: the path and imperfection rows give back what the document says, and a change changes only itself',()=>{
 const roof=example('shell_roof_snap_through'),text=M.documentText(roof),e=d=>Object.values(d.physics)[0];
 const full=structuredClone(roof);
 e(full).path={control:'arc_length',arc_length:{initial_load_factor:.050,maximum:'1.50 mm',max_steps:80,stop_load_factor:-1,stop_displacement:{position:['0 mm','0.0 mm','2.54 m'],component:'uz',value:'-12.0 mm'}}};
 e(full).imperfection={amplitude:'0.060 mm',half_waves:{x:1}};
 const list=structuredClone(roof);e(list).path={control:'load',load_factors:{values:[.25,1]}};
 const bare=structuredClone(roof);e(bare).path={control:'arc_length'};
 const none=structuredClone(roof);delete e(none).path;
 for(const d of [roof,full,list,bare,none]){
  assert.equal(M.documentText(M.setPath(d,M.pathFields(d))),M.documentText(d));
  const im=e(d).imperfection;assert.equal(M.documentText(M.setImperfection(d,{amplitude:im?.amplitude??'',x:im?.half_waves.x??'',y:im?.half_waves.y??''})),M.documentText(d));
 }
 assert.deepEqual(M.pathFields(full).i+','+M.pathFields(full).j,'0,0');
 const fields={initial_load_factor:'',maximum:'',max_steps:'',stop_load_factor:'',i:'',j:'',value:'',load_factors:''};
 assert.deepEqual(e(M.setPath(full,{...M.pathFields(full),max_steps:'81'})).path.arc_length,{...e(full).path.arc_length,max_steps:81});
 assert.deepEqual(e(M.setPath(full,{control:'load',load_factors:'0.5 1'})).path,{control:'load',load_factors:[.5,1]});
 assert.equal('path' in e(M.setPath(full,{control:''})),false);
 const moved=e(M.setPath(full,{...M.pathFields(full),i:'12',j:'0'})).path.arc_length.stop_displacement;
 assert.deepEqual(moved.position,M.vertexPosition(full,12,0).map(v=>`${v} mm`));
 const inches=e(M.switchUnits(full,'length','cm'));assert.equal(inches.path.arc_length.maximum,'0.15 cm');assert.equal(inches.path.arc_length.stop_displacement.value,'-1.2 cm');assert.equal(inches.imperfection.amplitude,'0.006 cm');
 for(const [f,re] of [[()=>M.setPath(none,{...fields,control:'arc_length',maximum:'2'}),/Write the unit of the longest step/],[()=>M.setPath(none,{...fields,control:'arc_length',maximum:'-2 mm'}),/must be positive/],
  [()=>M.setPath(none,{...fields,control:'arc_length',max_steps:'2.5'}),/whole number/],[()=>M.setPath(none,{...fields,control:'arc_length',value:'1 mm'}),/Give the vertex/],[()=>M.setPath(none,{...fields,control:'arc_length',i:'1',j:'1'}),/displacement to stop at/],
  [()=>M.setPath(none,{...fields,control:'arc_length',i:'13',j:'1',value:'1 mm'}),/i from 0 to 12/],[()=>M.setPath(none,{...fields,control:'arc_length',stop_load_factor:'0'}),/starts at load factor 0/],
  [()=>M.setPath(none,{...fields,control:'load'}),/Give the load factors/],[()=>M.setPath(none,{...fields,control:'load',load_factors:'0.5, 0.4'}),/increase from above 0/],[()=>M.setPath(none,{...fields,max_steps:'5'}),/with values of its own/],
  [()=>M.setImperfection(none,{amplitude:'0.1',x:'1'}),/Write the unit of the amplitude/],[()=>M.setImperfection(none,{amplitude:'1 mm'}),/half-waves along x/],[()=>M.setImperfection(none,{amplitude:'1 mm',x:'0'}),/1 or more/],
  [()=>M.setPath(example('shell_scordelis_lo_roof'),{control:''}),/belongs to a shell with large deflection/]])assert.throws(f,re);
 assert.equal(M.documentText(roof),text);
 const pressed=M.setQuantity(roof,'gauge_pressure','1 kPa');assert.equal(e(pressed).pressure_load,'fixed_direction');
 assert.equal(M.documentText(M.setQuantity(pressed,'gauge_pressure','')),text);
 assert.deepEqual(M.treeRows(full).slice(-2).map(r=>r[0]),['path','imperfection']);
 assert.deepEqual(M.treeRows(full,{path:'physics.roof.path.arc_length.maximum'}).filter(r=>r[2].endsWith('⚠')).map(r=>r[0]),['path']);
});

test('S7: a static shell becomes one with large deflection, and only what the other type does not take is changed',()=>{
 for(const name of ['shell_cross_ply_panel','shell_scordelis_lo_roof']){
  const doc=example(name),e=Object.values(doc.physics)[0];e.accept={'W-SMALL-STRAIN':'a reason'};doc.results={mesh_check:true};for(const m of Object.values(doc.materials))m.strength={a:'1 MPa'};
  const text=M.documentText(doc),{doc:next,changes}=M.toPath(doc),want=JSON.parse(text),w=Object.values(want.physics)[0];
  delete w.accept;delete want.results;for(const m of Object.values(want.materials))delete m.strength;w.type=M.PATH;if(w.gauge_pressure)w.pressure_load='fixed_direction';
  assert.deepEqual(next,want);assert.equal(M.documentText(doc),text);
  assert.equal(changes.length,3+(w.gauge_pressure?1:0)+(Object.keys(want.materials).length?1:0));
 }
 assert.throws(()=>M.toPath(example('plate_mindlin_square')),/Only a static shell/);
});

test('S3: who ended a path is said in words of its own, in both languages, and never as complete',()=>{
 const languages={en:/not (a )?complete/,ko:/끝까지 푼 경로가 아닙니다|미완성/};
 try{for(const [language,words] of Object.entries(languages)){
  globalThis.location={href:`http://x/?lang=${language}`};const said=new Set();
  for(const by of ['user','time','max_steps','failed'])for(const count of [6,1]){
   const r=record({by,count,kept:count===1?[0]:undefined}),end=P.ending(r);
   assert.equal(end.complete,false);assert.equal(end.by,by);assert.match(end.label,words);if(count>1)assert.match(end.text,words);
   assert.doesNotMatch(end.text,/The path is complete|경로를 끝까지 풀었습니다/);said.add(end.text);
   const html=D.pathHtml(r,D.pathStart(r));assert.ok(html.split(`(${end.label})`).length>=5,'beside the curve, the view and both tables');assert.match(html,/shell-path-end stopped/);
  }
  assert.equal(said.size,8);assert.equal(P.ending(record()).complete,true);
 }}finally{delete globalThis.location;}
 assert.match(P.ending({...record(),stop_came_too_late:true}).text,/came too late/);
 const en=Object.keys(P.PATH_STRINGS.en),ko=P.PATH_STRINGS.ko;assert.deepEqual(Object.keys(ko).sort(),en.slice().sort());for(const k of en)assert.match(ko[k],/[가-힣]/,k);
});

test('S3: a session keeps how the path ended, and one whose record disagrees with itself is refused',()=>{
 for(const by of [null,'user','time','max_steps','failed']){
  const r=record({by}),text=S.writeShellSession(r.document,[r]),back=S.readShellSession(JSON.parse(text));
  assert.deepEqual(back.runs[0],r);assert.deepEqual(P.ending(back.runs[0]),P.ending(r));
 }
 const spoil=(by,f)=>{const r=record({by});f(r);return ()=>S.readShellSession({format:'openphysics-studio-session',version:1,application:'plates-shells',document:r.document,runs:[r]});};
 for(const f of [spoil('user',r=>{r.status='done';}),spoil('user',r=>{r.values.complete=true;}),spoil('user',r=>{r.path.stopped_by=null;}),spoil(null,r=>{r.path.stopped_by='user';})])assert.throws(f,/in one place that its path is complete/);
 assert.throws(spoil(null,r=>{r.states.kept=[0,2,3];}),/does not hold together/);assert.throws(spoil(null,r=>{r.path.load_factor=b64(Float64Array,[0]);}),/does not hold together/);
});

/** An element that keeps what is set on it; children found by their data attribute in the HTML that was drawn. */
function drawn(html){
 const make=attributes=>{const on={};return {dataset:{...attributes},hidden:false,disabled:false,textContent:'',innerHTML:'',value:'',attributes:{},setAttribute(k,v){this.attributes[k]=v;},addEventListener(k,f){on[k]=f;},fire(k,target=this){on[k]?.({target});}};};
 const one=new Map(),circles=[...html.matchAll(/<circle [^>]*data-state="(\d+)"/g)].map(m=>make({state:m[1]}));
 return {circles,querySelector(q){const name=/^\[([\w-]+)\]$/.exec(q)[1];if(!new RegExp(` ${name}[ =>/]`).test(html))return null;if(!one.has(name))one.set(name,make({}));return one.get(name);},
  querySelectorAll:q=>q.includes('circle')?circles:[]};
}
test('S10: marker, words, view, tables and probe show one state; a state not kept says so and shows no other state\'s values',()=>{
 const r=record({values:{critical_points:[{kind:'limit',after_step:2,bracket:{load_factor:{values:[.2,.3]}},negative_eigenvalue_counts:[0,1]}],unsure_steps:[5]}}),ui={...D.pathStart(r),field:'moment_per_width'};
 const seen=[];let pick;class View{constructor(_,f){pick=f;}load(m){seen.push(m);}update(m){seen.push(m);}}
 const host=drawn(D.pathHtml(r,ui)),at=n=>host.querySelector(`[data-shell-${n}]`);
 D.bindPath(host,r,ui,{View,say(){},redraw(){}});pick({vertex:2,triangle:1});
 const cv=P.curveOf(r,ui.curve),scale=P.curveScale(cv),all=[0,1,2,3,4,5];
 for(const k of [...all,...all.toReversed(),3,1]){
  if(k%2)at('state').fire('input',{value:String(k)});else host.circles[k].fire('click');
  const m=seen.at(-1);assert.equal(m.state,k);assert.equal(at('canvas').dataset.state,String(k));assert.equal(at('marker').dataset.at,String(k));
  assert.equal(at('marker').attributes.cy,scale.y(cv.points[k].y).toFixed(2));assert.ok(at('state-line').textContent.startsWith(`State ${k} of 5, λ = ${M.shown(k/10)}`));
  assert.ok(at('state-values').innerHTML.includes(`${M.shown(k/1000)} m`));assert.ok(at('supports').innerHTML.includes(`[0.000, 0.000, ${M.shown(k)}] N`));assert.ok(at('probe').textContent.includes(`${M.shown(-k/1000)}] m at vertex 2, state ${k}`));
  const kept=[0,2,3,5].includes(k);assert.equal(at('not-kept').hidden,kept);assert.equal(m.values===null,!kept);
  if(kept){const [a,b,c]=[100*k,100*k+1,100*k+2];assert.ok(Math.abs(m.values[1]-((a+b)/2+Math.hypot((a-b)/2,c)))<1e-3);}
  else{assert.match(at('not-kept').textContent,new RegExp(`State ${k}: .*not kept.*${k-1}, ${k+1}`));assert.equal(at('bar').innerHTML,'');assert.doesNotMatch(at('probe').textContent,/N at triangle/);}
 }
 assert.deepEqual(cv.steps.map(s=>s.kind),['stable','stable','change','unstable','doubt']);assert.deepEqual(cv.marks.map(m=>[m.a,m.b]),[[2,3]]);
 assert.deepEqual(P.legendOf(cv).map(l=>l[0]),['stable','unstable','doubt','critical','shown']);
 assert.deepEqual(P.pathModel(r,0,'moment_per_width','largest_principal').bar,P.pathModel(r,5,'moment_per_width','largest_principal').bar);
 assert.notDeepEqual(P.pathModel(r,0,'moment_per_width','largest_principal',false).bar,P.pathModel(r,5,'moment_per_width','largest_principal',false).bar);
});

test('before the run: what fits in the time, and what may not',()=>{
 const e={per_state:16.6,memory:2.36e9,states_in_time:36,seconds:600,record_bytes:2e7},doc=example('shell_roof_snap_through');
 assert.match(P.pathEstimateText(e,doc),/About 17 s a state and 2\.4 GB .* in 10 minutes about 36 states\..*stops it after 600 s and keeps/);
 assert.match(P.pathEstimateText(e,M.setPath(doc,{...M.pathFields(doc),control:'load',load_factors:Array.from({length:50},(_,k)=>k+1).join(' ')})),/You gave 50 load factors/);
 assert.doesNotMatch(P.pathEstimateText(e,doc,{kept:1e7,limit:4e7}),/session/);assert.match(P.pathEstimateText(e,doc,{kept:3e7,limit:4e7}),/session with this run may pass/);
});

// -- the page's run
const tick=()=>new Promise(r=>setTimeout(r,0));
function page(){
 const nodes={},calls=[],ui={page:'Model'},notices=[];
 const host=()=>{let html='',found=new Map();return {dataset:{},classList:{toggle(){}},get innerHTML(){return html;},set innerHTML(v){html=v;found=new Map();},
  querySelectorAll(q){const name=/^\[([\w-]+)\]$/.exec(q)?.[1];if(!name)return [];
   if(!found.has(q))found.set(q,[...html.matchAll(new RegExp(` ${name}(?:="([^"]*)")?(?=[ />])`,'g'))].map(m=>{const key=name.slice(5).replace(/-(\w)/g,(_,c)=>c.toUpperCase()),on={};
    return {dataset:{[key]:m[1]??''},textContent:'',setAttribute(){},addEventListener(k,f){on[k]=f;},click(){on.click?.();}};}));
   return found.get(q);},querySelector(q){return this.querySelectorAll(q)[0]??null;}};};
 const $=id=>nodes[id]??=host(),ask=(url,body)=>new Promise((answer,fail)=>calls.push({url,body,answer,fail}));
 Object.assign(globalThis,{document:{querySelector:()=>host(),querySelectorAll:()=>[]},requestAnimationFrame(){},fetch:async()=>({ok:true,json:async()=>[]})});
 const view=V.createShellView({$,ui,notice(text,kind){notices.push([text,kind]);},request:ask,get:url=>ask(url),render:()=>view.renderPage(),applications(){}});
 const take=async part=>{for(let i=0;i<400;i++){const k=calls.findIndex(c=>c.url.endsWith(part));if(k>=0)return calls.splice(k,1)[0];await new Promise(r=>setTimeout(r,5));}throw new Error(`no request to ${part}`);};
 return {view,take,notices,calls,canvas:$('canvas'),inspector:$('inspector'),html:()=>$('canvas').innerHTML+$('inspector').innerHTML,press:q=>($('canvas').querySelector(q)??$('inspector').querySelector(q)).click(),
  async pass(){(await take('/check')).answer({ok:true,estimated_seconds:null,triangles:288,path:{per_state:.37,memory:2.3e8,states_in_time:1600,seconds:600,record_bytes:1e6}});await tick();}};
}
test('S3: Stop and keep is answered at once, also when it is pressed before the server has named the run; the result is a stopped run',async()=>{
 for(const early of [true,false]){
  const p=page();p.view.open(example('shell_roof_snap_through'));await p.pass();assert.match(p.html(),/data-shell-run-estimate/);
  const run=p.view.run(),started=await p.take('/run');assert.match(p.html(),/data-shell-stop.*data-shell-cancel/s);
  if(early){p.press('[data-shell-stop]');assert.match(p.html(),/Stopping after this state/);assert.ok(!p.calls.some(c=>c.url.endsWith('/stop')));}
  started.answer({run:'r',path:{seconds:600}});
  if(!early){const poll=await p.take('/runs/r');poll.answer({status:'running',progress:{state:3,load_factor:.25}});await tick();
   assert.match(p.canvas.querySelector('[data-shell-progress]').textContent,/State 3 solved, λ = 0\.2500 · \d+ of 600 s/);p.press('[data-shell-stop]');assert.match(p.html(),/data-shell-stop disabled.*Stopping after this state/s);}
  (await p.take('/runs/r/stop')).answer({status:'running',stopping:true});
  (await p.take('/runs/r')).answer({status:'stopped',seconds:2});(await p.take('/record')).answer(record({by:'user'}));await run;
  assert.match(p.html(),/data-shell-path-end="user"/);assert.match(p.html(),/Stopped by you at state 5/);assert.doesNotMatch(p.html(),/The path is complete|data-shell-stop/);
  assert.ok(p.notices.some(([t,k])=>/^Run 1 stopped, 6 states kept: not complete: stopped by you/.test(t)&&k==='error'));assert.ok(!p.notices.some(([t])=>/Run 1 complete/.test(t)));
  assert.match(p.view.sessionText(),/"stopped_by":\s*"user"/);
 }
});

test('S4: Cancel keeps nothing; a path of a document that was left can still be cancelled',async()=>{
 for(const left of [false,true]){
  const p=page();p.view.open(example('shell_roof_snap_through'));await p.pass();
  const run=p.view.run();(await p.take('/run')).answer({run:'r',path:{seconds:600}});const poll=await p.take('/runs/r');
  if(left){p.view.open(example('shell_cross_ply_panel'));await p.pass();assert.match(p.html(),/data-shell-left-run/);assert.doesNotMatch(p.html(),/data-shell-stop/);}
  p.press('[data-shell-cancel]');(await p.take('/cancel')).answer({status:'cancelled'});poll.answer({status:'cancelled',error:{detail:'x'}});await run;
  assert.deepEqual(p.view.records(),[]);assert.doesNotMatch(p.html(),/data-shell-run disabled/);
  if(!left)assert.ok(p.notices.some(([t])=>/nothing of it is kept/.test(t)));
 }
});

test('S7: the page switches a static shell, says what it changed, and Undo gives the document back byte for byte',async()=>{
 const doc=example('shell_cross_ply_panel'),text=M.documentText(doc),p=page();p.view.open(doc);await p.pass();
 p.press('[data-shell-follow]');await p.pass();assert.equal(M.kindOf(p.view.document()),M.PATH);assert.match(p.html(),/type changed, pressure_load added/);
 p.press('[data-shell-undo]');await p.pass();assert.equal(p.view.documentText(),text);assert.doesNotMatch(p.html(),/data-shell-undo/);
});

test('a path that the page does not know, because it was loaded again, is told and can be cancelled',async()=>{
 const p=page();p.view.open(example('shell_roof_snap_through'));await p.pass();
 (await p.take('/api/shell/busy')).answer({run:null});await tick();assert.doesNotMatch(p.html(),/data-shell-other/);
 const run=p.view.run();(await p.take('/run')).fail(new Error('A plate or shell run is running; wait for it to finish.'));
 (await p.take('/api/shell/busy')).answer({run:'r9',status:'running',kind:M.PATH,name:'<b>Old</b>',can_cancel:true,seconds:12.7});await run;
 assert.match(p.html(),/data-shell-other>.*&lt;b&gt;Old&lt;\/b&gt;.*12 s so far/);assert.doesNotMatch(p.html(),/data-shell-run disabled/);
 p.press('[data-shell-cancel-other]');(await p.take('/runs/r9/cancel')).answer({status:'cancelled'});(await p.take('/api/shell/busy')).answer({run:null});await tick();
 assert.doesNotMatch(p.html(),/data-shell-other/);
 // it is asked for again while the note is shown, and a path that had ended is not called cancelled
 const again=p.view.run();(await p.take('/run')).fail(new Error('busy'));const old={run:'r9',kind:M.PATH,name:'Old',can_cancel:true};
 (await p.take('/api/shell/busy')).answer({...old,seconds:1});await again;
 p.press('[data-shell-cancel-other]');(await p.take('/runs/r9/cancel')).answer({status:'done'});(await p.take('/api/shell/busy')).answer({...old,run:'r10',seconds:1});await tick();
 assert.ok(p.notices.at(-1)[0].includes('had already ended'));assert.match(p.html(),/data-shell-other/);
 await new Promise(r=>setTimeout(r,1500));(await p.take('/api/shell/busy')).answer({...old,run:'r10',seconds:3});await tick();
 assert.match(p.canvas.querySelector('[data-shell-other-words]').textContent,/3 s so far/);
 await new Promise(r=>setTimeout(r,1500));(await p.take('/api/shell/busy')).answer({run:null});await tick();assert.doesNotMatch(p.html(),/data-shell-other/);
});

test('the largest stable load factor says why it ends where it does; the end of given load factors names the limit point',()=>{
 const row=values=>P.pathRows(record({negative:[0,0,0,0,0,0],...values})).find(r=>r[0]===P.pathWords('highest'))[1];
 assert.match(row({}),/^0\.2000 \(the path met no unstable state, so this is how far it went and not a strength\)$/);
 const doubt=row({values:{unsure_steps:[3,5]}});assert.match(doubt,/counted only up to state 2: the step to state 3 is not certain/);assert.doesNotMatch(doubt,/how far it went/);
 assert.match(row({negative:[0,0,0,1,1,1],values:{unsure_steps:[3]}}),/up to state 2/);assert.equal(row({negative:[0,0,0,1,1,1],values:{unsure_steps:[5]}}),'0.2000');
 const held={load_factor_scales:'held values'},document=example('shell_roof_snap_through');
 assert.equal(row({document,negative:[0,0,0,1,1,1],values:held}),'0.2000 (it holds only while the values are held)');
 assert.match(row({document,values:{...held,force_past_peak:{bracket:{load_factor:{values:[.2,.3]}}}}}),/how far it went.*; it holds only while the values are held; pushed by a force/);
 assert.match(P.ending(record({by:'failed',values:{control:'load'}})).text,/the reason of the engine\. Given load factors cannot pass a limit point.*by arc length/);
 for(const r of [record({by:'failed',values:{control:'arc_length'}}),record({by:'user',values:{control:'load'}})])assert.doesNotMatch(P.ending(r).text,/limit point/);
});
