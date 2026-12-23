// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page of Studio's 2D magnetics (workspace-magnetics2d-view.mjs) driven without a browser: a document in another time
// unit, another document opened during a check or a run, a result older than the document, names with dots. Each test
// fails on the page as it was on 2026-12-23. The page's hosts are stand-ins that keep the HTML and find what was bound.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const DIR='../../packages/simcase/src/simcase/studio/static/';
const json=(...p)=>JSON.parse(fs.readFileSync(path.join(__dirname,...p),'utf8'));
const example=name=>json('../../examples/simcase',`${name}.json`);
const RECORD=json('studio_session_fixtures/magnetics2d-busbar-run-record.json');
const tick=()=>new Promise(r=>setTimeout(r,0));
let M,V,S;
test.before(async()=>{M=await import(DIR+'workspace-magnetics2d.mjs');V=await import(DIR+'workspace-magnetics2d-view.mjs');S=await import(DIR+'workspace-magnetics2d-session.mjs');});

const unescape=s=>s.replace(/&(amp|lt|gt|quot|#39);/g,(_,k)=>({amp:'&',lt:'<',gt:'>',quot:'"','#39':"'"})[k]);
/** An element that keeps its HTML; querySelectorAll('[data-x]') gives one stand-in per occurrence, kept until the HTML changes. */
function host(){
 let html='',found=new Map();
 return {dataset:{},classList:{toggle(){}},get innerHTML(){return html;},set innerHTML(v){html=v;found=new Map();},
  querySelectorAll(selector){
   const attribute=/^\[([\w-]+)\]$/.exec(selector)?.[1];if(!attribute)return [];
   if(!found.has(selector)){const key=attribute.slice(5).replace(/-(\w)/g,(_,c)=>c.toUpperCase());
    found.set(selector,[...html.matchAll(new RegExp(` ${attribute}(?:="([^"]*)")?(?=[ >])`,'g'))].map(m=>({dataset:{[key]:unescape(m[1]??'')},addEventListener(){}})));}
   return found.get(selector);},
  querySelector(selector){return selector==='[data-mag-canvas]'?null:this.querySelectorAll(selector)[0]??null;}};
}
/** The page with a server whose answers are given by hand: post and get list {url, body, answer(value), fail(error)}. */
function page(){
 const hosts={},$=id=>hosts[id]??=host(),calls=[],ui={page:'Model'};
 const ask=(url,body)=>new Promise((answer,fail)=>calls.push({url,body,answer,fail}));
 globalThis.document={querySelector:()=>host(),querySelectorAll:()=>[]};
 globalThis.fetch=async()=>({ok:true,json:async()=>[]});
 const view=V.createMagnetics2dView({$,ui,notice(){},request:ask,get:url=>ask(url),render:()=>view.renderPage(),applications(){}});
 const take=async part=>{for(let i=0;i<400;i++){const k=calls.findIndex(c=>c.url.includes(part));if(k>=0)return calls.splice(k,1)[0];await new Promise(r=>setTimeout(r,5));}throw new Error(`no request to ${part}`);};
 return {view,$,take,async pass(){(await take('/check')).answer({ok:true});await tick();},
  select(key){const row=$('tree').querySelectorAll('[data-mag-select]').find(b=>b.dataset.magSelect===key);assert.ok(row,`no row ${key}`);row.onclick();},
  runOff:()=>/data-mag-run disabled/.test($('canvas').innerHTML)};
}
const input=(html,name)=>unescape(new RegExp(` name="${name}" value="([^"]*)"`).exec(html)[1]);

for(const [unit,end] of [['s',0.001],['ms',1],['us',1000],['min',2],['h',3],['ns',5e5]])
 test(`times in ${unit}: the form shows the document's unit, and Apply without a change changes nothing`,async()=>{
  const doc=example('transient_eddy_busbar_pair');doc.study.time={unit,values:Array.from({length:201},(_,i)=>end*i/200)};
  const p=page();p.view.open(doc);await p.pass();p.select('times');
  const form=p.$('inspector').innerHTML,stop=input(form,'stop'),steps=input(form,'steps');
  assert.equal(stop,`${end} ${unit}`);
  assert.deepEqual(M.setTimes(doc,stop,steps),doc);
  assert.deepEqual(M.setTimes(doc,`${2*end} ${unit}`,100).study.time,{unit,values:Array.from({length:101},(_,i)=>2*end*i/100)});      // stays in its unit
  assert.deepEqual(M.setTimes(doc,'4 s',4).study.time,{unit:'s',values:[0,1,2,3,4]});
 });

test('a rotor speed is checked against the times in their own unit',()=>{
 const doc=example('machine_slotless_4pole'),values=doc.study.time.values;assert.equal(doc.study.time.unit,'s');
 const entry=d=>Object.values(d.physics)[0],speed=entry(M.setRotorSpeed(doc,'9000 deg/s')).rotor_speed;
 for(const [unit,factor] of [['ms',1e3],['us',1e6],['min',1/60]]){
  const same={...doc,study:{...doc.study,time:{unit,values:values.map(v=>v*factor)}}};
  assert.equal(entry(M.setRotorSpeed(same,'9000 deg/s')).rotor_speed,speed,unit);
  assert.throws(()=>M.setRotorSpeed(same,'9001 deg/s'),/must be a whole pitch/,unit);
  assert.throws(()=>M.setRotorSpeed(same,'9001 deg/s'),e=>/nearest speed that is: 157\.07963\d* rad\/s/.test(e.message),unit);
 }
});

test('a late check of the document before does not refuse the one opened after it',async()=>{
 const p=page(),bad=example('transient_eddy_busbar_pair');bad.name='bad';
 p.view.open(bad);const late=await p.take('/check');
 p.view.open(example('transient_eddy_coil_over_plate'));await p.pass();
 late.answer({ok:false,detail:'a refusal of the first document',path:'study'});await tick();
 assert.ok(!p.$('inspector').innerHTML.includes('a refusal of the first document'));
 const run=p.view.run();(await p.take('/run')).answer({run:'r'});                     // Run is not blocked
 (await p.take('/runs/r')).answer({status:'failed',error:{detail:'stop here'}});await run;
});

test('a late check that fails is dropped too, and the answer about the current values still counts',async()=>{
 const p=page();p.view.open(example('transient_eddy_busbar_pair'));const late=await p.take('/check');
 p.view.open(example('transient_eddy_coil_over_plate'));const now=await p.take('/check');
 now.answer({ok:false,detail:'the current refusal',path:'study'});await tick();
 late.fail(new Error('lost connection'));await tick();
 assert.ok(p.$('inspector').innerHTML.includes('the current refusal')&&!p.$('inspector').innerHTML.includes('lost connection'));
});

for(const end of ['done','failed'])
 test(`a run that ends (${end}) after another document was opened leaves no trace in it`,async()=>{
  const p=page();p.view.open(RECORD.document);await p.pass();
  const run=p.view.run();(await p.take('/run')).answer({run:'r'});const poll=await p.take('/runs/r');
  const other=example('transient_eddy_coil_over_plate');p.view.open(other);await p.pass();
  assert.match(p.$('canvas').innerHTML,/data-mag-left-run/);assert.ok(p.runOff());        // the server still runs the first one
  poll.answer(end==='done'?{status:'done',seconds:1}:{status:'failed',error:{detail:'the first document failed'}});await tick();
  if(end==='done')p.take('/record').then(c=>c.answer(structuredClone(RECORD)),()=>{});     // asked for by the old page only
  await run;
  assert.deepEqual(p.view.records(),[]);
  assert.ok(!('runs' in JSON.parse(p.view.sessionText())));assert.deepEqual(JSON.parse(p.view.sessionText()).document,other);
  assert.ok(!p.$('inspector').innerHTML.includes('the first document failed'));
  assert.ok(!p.runOff()&&!/data-mag-left-run/.test(p.$('canvas').innerHTML));
 });

test('a result says when the document has changed since, and stops saying it when the values are back',async()=>{
 const p=page(),changed=M.setTimes(RECORD.document,'0.5 ms',100);
 p.view.open(RECORD.document,{runs:[structuredClone(RECORD)]});await p.pass();
 assert.doesNotMatch(p.$('canvas').innerHTML,/data-mag-stale/);
 p.view.open(changed,{runs:[structuredClone(RECORD)]});await p.pass();
 assert.match(p.$('canvas').innerHTML,/data-mag-stale>The document has changed since Run 1\./);
 p.view.open(M.setTimes(changed,'1 ms',200),{runs:[structuredClone(RECORD)]});await p.pass();
 assert.doesNotMatch(p.$('canvas').innerHTML,/data-mag-stale/);
});

test('a material, a source and a wall whose names have dots open their settings',async()=>{
 const text=JSON.stringify(example('transient_eddy_busbar_pair')).replaceAll('"copper"','"Al 6061.T6"'),doc=JSON.parse(text),e=Object.values(doc.physics)[0];
 const [first]=Object.keys(e.conductors);e.conductors={'bar.1':e.conductors[first],...Object.fromEntries(Object.entries(e.conductors).filter(([k])=>k!==first))};
 const walls=e.prescribed_magnetic_vector_potential;walls['side.left']=walls.left;delete walls.left;
 const p=page();p.view.open(doc);await p.pass();
 for(const [row,form] of [['materials.Al 6061.T6','data-mag-material="Al 6061.T6"'],['conductors.bar.1','data-mag-drive="bar.1"'],['walls.side.left','data-mag-wall="side.left"']]){
  p.select(row);assert.ok(p.$('inspector').innerHTML.includes(form),row);}
});

test('the graphs against frequency run from low to high, whatever order the document lists',()=>{
 const r=structuredClone(json('studio_session_fixtures/magnetics2d-harmonic.json')['core loss']),b=Buffer.from(r.instants,'base64'),[low,high]=[b.readDoubleLE(0),b.readDoubleLE(8)];
 assert.ok(low<high);const before=M.seriesOf(r)[0];
 b.writeDoubleLE(high,0);b.writeDoubleLE(low,8);r.instants=b.toString('base64');
 for(const s of M.seriesOf(r))for(const line of Object.values(s.lines))assert.deepEqual(line.map(p=>p[0]),[low,high]);
 const [line]=Object.values(M.seriesOf(r)[0].lines),[was]=Object.values(before.lines);
 assert.deepEqual(line.map(p=>p[1]),was.map(p=>p[1]).reverse());                 // each value stays at its frequency
 assert.deepEqual(M.menuOf(r).entries.map(e=>e.value),[high,low]);                    // the menu keeps the document's order
});

test('the sentences with a name in them are read on their own page, never in another page\'s English',async()=>{
 const {korean,showPageWords}=await import(DIR+'workspace-cad-ko.mjs');await import(DIR+'workspace-magnetics2d-ko.mjs');await import(DIR+'workspace-physics2d-actuation.mjs');
 const others=['Run 1 complete: Structural, 1,234 nodes.','Run 1 complete: Eddy currents in time.','12 K at the end','2 W (region die)','Materials: SiO2','Heat flux = 3 W/m² at (0, 0, 1) m','Mode 2: 1.3 kHz','rotor: Torque'];
 for(const text of others)for(const page of [null,'elsewhere'])assert.equal(korean(text,page),text);
 assert.equal(korean('Temperature'),'온도');                                    // a text without a name is the same words everywhere
 assert.equal(korean('Run 1 complete: Eddy currents in time.'),'Run 1 complete: Eddy currents in time.');
 showPageWords('magnetics2d');assert.equal(korean('Run 1 complete: Eddy currents in time.'),'Run 1 완료: 시간 영역 와전류.');assert.equal(korean('Mode 2: 1.3 kHz'),'Mode 2: 1.3 kHz');
 showPageWords(null);assert.equal(korean('12 K at the end'),'12 K at the end');
 const app=fs.readFileSync(path.join(__dirname,DIR,'workspace-app.mjs'),'utf8');                // the workspace says which page is shown
 assert.match(app,/cadLanguage\.show\(.*,magView\.korean\(\)\?'magnetics2d':p2dView\.korean\(\)\?'physics2d':null\);/);
});

test('in Korean every text the page writes has its Korean: rows, forms, notes, values, menus and messages',async()=>{
 const {korean}=await import(DIR+'workspace-cad-ko.mjs'),{TEMPLATES}=await import(DIR+'workspace-magnetics2d-ko.mjs');
 for(const [en,ko] of TEMPLATES)assert.deepEqual([...ko.matchAll(/\{\w+\}/g)].map(m=>m[0]).sort(),[...en.matchAll(/\{\w+\}/g)].map(m=>m[0]).sort(),en);
 const says=(text,want)=>assert.equal(korean(text,'magnetics2d'),want);
 says('Run 2 complete: Eddy currents in time, 26 of 201 instants keep field maps (every 8).','Run 2 완료: 시간 영역 와전류. 시각 201개 중 26개가 장을 남깁니다(8개마다).');
 says('|B|, largest in a period (T)','|B|, 한 주기의 최댓값 (T)');says('Sine current 1 A, 2 kHz (region a)','사인 전류 1 A, 2 kHz (영역 a)');
 says('current 200 A ∠ 60 deg (region b)','전류 200 A ∠ 60 deg (영역 b)');says('Materials: Al 6061.T6','재료: Al 6061.T6');
 const {titles}={titles:json('../../packages/simcase/src/simcase/studio/static/magnetics2d-examples.json').map(x=>x.title)};for(const t of titles)assert.match(korean(t),/[가-힣]/,t);
 const names=/^[^A-Za-z]*$|^(?:[\d.e+-]+ )?[\w/().,^ …·∠μσ=:-]*$/;
 const english=text=>/[A-Za-z]{3}/.test(text)&&!/[가-힣]/.test(korean(text,'magnetics2d'))&&!names.test(text)&&!/^[\d.e+-]+ Ohm\/m$/.test(text);
 for(const [name,r] of Object.entries(json('studio_session_fixtures/magnetics2d-harmonic.json'))){
  const p=page();p.view.open(r.document,{runs:[r]});await p.pass();
  const texts=()=>['tree','inspector','canvas'].flatMap(id=>p.$(id).innerHTML.replace(/<svg[\s\S]*?<\/svg>|<section[^>]*translate="no"[\s\S]*?<\/section>/g,'').split(/<[^>]*>/).map(t=>unescape(t).trim()).filter(Boolean));
  for(const [row] of M.treeRows(r.document)){p.select(row);for(const text of texts())assert.ok(!english(text),`${name}, ${row}: ${text}`);}
 }
});
