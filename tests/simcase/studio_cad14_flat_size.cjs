// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A mesh size on the faces at a largest stress in a nearly flat element (cad_document_v16.md section 22.4): the sizes
// come from the element's shortest edge and half its longest, rounded down to two digits; the button counts first, falls
// back to the second size where the first passes the limit or is stopped, offers only a size within the limit (a
// structure's limit for a structural run), and sets it as one mesh_size condition in one apply; no word promises a right
// value or that the note goes.
/** A fixture's CAD documents of version 16 as the current version 17, which only changes the version (version 17 section 1). */
const current=(k,v)=>v&&v.format==='openphysics-cad'&&v.version===16?{...v,version:17}:v;
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const bar=JSON.parse(fs.readFileSync(path.join(__dirname,'cad10_hanging_bar.json'),'utf8'),current);
let F;
test.before(async()=>{F=await import(root+'workspace-cad-flat-size.mjs');});

const END='body3/extrude2/sketch1/end',DA='body3/extrude2/sketch1/side/sketch1-da',AB='body3/extrude2/sketch1/side/sketch1-ab';
const record=(entry,extra={})=>({result:'cad-structural-v2',run:'run1',study:'study99',settings:{h_mm:2},
 values:{bodies:{body3:{max_von_mises_pa:11.93e6}}},
 flat_maxima:{shape_limit:0.05,bodies:{body3:{shape:0.02,elements:3,faces:[END,DA,AB],touched:2,longest_edge_mm:2.69,shortest_edge_mm:0.3254,max_von_mises_without_flat_pa:4e6,...entry}}},...extra});
const withSize=(doc,faces,size)=>({...doc,conditions:[...doc.conditions,{id:'bc90',kind:'mesh_size',size,faces,unresolved:[]}],next_id:Math.max(doc.next_id,91)});

function fakeDocument(){
 class El{constructor(tag){this.tagName=tag.toUpperCase();this.children=[];this.attrs={};this.dataset={};this.className='';this._text='';this.disabled=false;}
  append(...c){for(const x of c)this.children.push(typeof x==='string'?{textContent:x,all:()=>[]}:x);}
  setAttribute(k,v){this.attrs[k]=String(v);}
  set textContent(v){this._text=String(v);}get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
  all(){return [this,...this.children.flatMap(c=>c.all())];}
  find(cls){return this.all().find(e=>String(e.className).split(' ').includes(cls))??null;}
 }
 return {createElement:t=>new El(t)};
}
/** Mount, click and wait, with count replies given in order; returns {host, asked, applied}. */
async function drive(rec,doc,replies,{clicks=['cad-flat-size-count']}={}){
 const prev=globalThis.document;globalThis.document=fakeDocument();
 try{
  const state={},asked=[],applied=[];let host;
  const count=async body=>{asked.push(body);const r=replies.shift();if(r instanceof Error)throw r;return r;};
  const mount=()=>{host=document.createElement('div');F.mountFlatSize(host,rec,doc,{word:en=>en,count,apply:(d,l)=>applied.push({doc:d,label:l}),state,render:()=>{}});};
  mount();
  for(const c of clicks){const b=host.find(c);assert.ok(b,`a ${c} button`);await b.onclick();mount();}
  return {host,asked,applied,state};
 }finally{globalThis.document=prev;}
}
const fits=(estimate,extra={})=>({ok:true,estimate,limit:900000,structure_limit:600000,margin:1.86,...extra});

test('the sizes: the shortest edge, then half the longest, each rounded down to two significant digits',()=>{
 assert.equal(F.floorTwo(0.3254),0.32);assert.equal(F.floorTwo(1.347),1.3);assert.equal(F.floorTwo(0.595),0.59);
 assert.equal(F.floorTwo(1.3),1.3);assert.equal(F.floorTwo(12.9),12);assert.equal(F.floorTwo(0),null);
 const [o]=F.flatSizeOffers(record({}),bar);
 assert.deepEqual(o,{body:'body3',faces:[END,DA],sizes:[0.32,1.3],kept:null,larger:0},'the two faces the element touches');
 // half the longest no larger than the shortest: one size only
 assert.deepEqual(F.flatSizeOffers(record({longest_edge_mm:0.6}),bar)[0].sizes,[0.32]);
});

test('the size goes on the faces the element touches; all the named faces where touched is missing or 0',()=>{
 assert.deepEqual(F.flatSizeFaces({faces:[END,DA,AB],touched:1}),[END]);
 assert.deepEqual(F.flatSizeFaces({faces:[END,DA,AB],touched:3}),[END,DA,AB]);
 assert.deepEqual(F.flatSizeFaces({faces:[END,DA,AB],touched:0}),[END,DA,AB]);
 assert.deepEqual(F.flatSizeFaces({faces:[END,DA,AB]}),[END,DA,AB]);
 assert.deepEqual(F.flatSizeOffers(record({touched:0}),bar)[0].faces,[END,DA,AB]);
});

test('no button where the record names no face, has no faces key, or the model is an assembly',()=>{
 assert.deepEqual(F.flatSizeOffers(record({faces:[],touched:0}),bar),[]);
 const old=record({});delete old.flat_maxima.bodies.body3.faces;
 assert.deepEqual(F.flatSizeOffers(old,bar),[]);
 assert.deepEqual(F.flatSizeOffers(record({}),{...bar,kind:'assembly'}),[]);
 assert.deepEqual(F.flatSizeOffers({result:'cad-structural-v2'},bar),[]);
});

test('faces that already have the size or a smaller one: no button; a larger size is said and replaced',()=>{
 const all=F.flatSizeOffers(record({}),withSize(bar,[END,DA,AB],0.25))[0];
 assert.equal(all.kept,0.25);
 assert.equal(F.flatSizeText.kept(0.25,3).en,'These 3 faces already have a mesh size of 0.25 mm, no larger than the one offered, and the nearly flat element is there anyway.');
 const some=F.flatSizeOffers(record({}),withSize(bar,[END],2))[0];
 assert.equal(some.kept,null);assert.equal(some.larger,1);
});

test('setting the size: one mesh_size condition on the faces, in the document unit; smaller sizes kept',()=>{
 const next=F.withFlatSize(bar,[END,DA,AB],0.32);
 const sized=next.conditions.filter(c=>c.kind==='mesh_size');
 assert.equal(sized.length,1);assert.deepEqual(sized[0].faces,[END,DA,AB]);assert.equal(sized[0].size,0.32);
 assert.equal(next.conditions.length,bar.conditions.length+1,'the supports stay');
 // a larger size on one face is replaced, a smaller one on another is kept
 const two={...withSize(bar,[END],2),conditions:[...withSize(bar,[END],2).conditions,{id:'bc91',kind:'mesh_size',size:0.1,faces:[DA],unresolved:[]}],next_id:92};
 const after=F.withFlatSize(two,[END,DA,AB],0.32);
 const by=f=>after.conditions.find(c=>c.kind==='mesh_size'&&c.faces.includes(f))?.size;
 assert.equal(by(END),0.32);assert.equal(by(DA),0.1);assert.equal(by(AB),0.32);
 assert.ok(!after.conditions.some(c=>c.id==='bc90'),'a condition left with no face goes');
 // a model in cm takes the size in cm
 const cm=F.withFlatSize({...bar,unit:'cm'},[END],0.32);
 assert.equal(cm.conditions.find(c=>c.kind==='mesh_size').size,0.032);
});

test('the limit: a structural run is held to structure_limit; a stopped count does not fit',()=>{
 assert.equal(F.countLimit(fits(1)),600000);assert.equal(F.countLimit({ok:true,estimate:1,limit:900000}),900000);
 assert.equal(F.countFits(fits(599999)),true);assert.equal(F.countFits(fits(605979)),false);
 assert.equal(F.countFits(fits(1000,{whole:false})),false);assert.equal(F.countFits({ok:false}),false);
});

test('count first at the shortest edge: within the limit it is offered, and Set applies one change',async()=>{
 const {asked,applied,host,state}=await drive(record({}),bar,[fits(21358)],{clicks:['cad-flat-size-count','cad-flat-size-set']});
 assert.equal(asked.length,1);assert.equal(asked[0].h_mm,2);
 assert.equal(asked[0].doc.conditions.find(c=>c.kind==='mesh_size').size,0.32,'the count is of the size on the faces');
 assert.equal(applied.length,1,'one apply, one Undo step');
 assert.equal(applied[0].label.en,'Mesh size 0.32 mm on 2 faces at a nearly flat element');
 assert.deepEqual(applied[0].doc,F.withFlatSize(bar,[END,DA],0.32));
 assert.equal(state['run1/body3'].phase,'done');
 assert.equal(host.textContent,'Set 0.32 mm on 2 faces. Mesh and run again to see whether the largest stress still sits in a nearly flat element. The new largest value may be higher or lower than this one, and need not be the right value either.');
});

test('the offer before Set says the count and the limit, and that a larger size is replaced',async()=>{
 const {host}=await drive(record({}),withSize(bar,[END],2),[fits(21358)]);
 assert.match(host.textContent,/^With 0\.32 mm on these 2 faces the mesh counts about 21,358 tetrahedra \(limit 600,000\)\. The size replaces a larger one on 1 face\.Set 0\.32 mm on these 2 faces$/);
});

test('over the limit at the shortest edge: half the longest is counted and offered; over at both, nothing is set',async()=>{
 const one=await drive(record({}),bar,[fits(605979),fits(435930)]);
 assert.equal(one.asked.length,2);assert.equal(one.asked[1].doc.conditions.find(c=>c.kind==='mesh_size').size,1.3);
 assert.equal(one.state['run1/body3'].size,1.3);assert.equal(one.applied.length,0,'nothing set before Set');
 const both=await drive(record({}),bar,[fits(900001),fits(700000)]);
 assert.equal(both.applied.length,0);
 assert.match(both.host.textContent,/^At 0\.32 mm and at 1\.3 mm on these faces the count passes the limit of 600,000: no size is set\. A finer size on fewer faces, set in Conditions, may fit\./);
 assert.doesNotMatch(both.host.textContent,/smaller model|very long/);
});

test('a stopped count falls back to the second size; stopped at the second, nothing is set',async()=>{
 const stop=()=>Object.assign(new Error('stopped'),{code:'CAD_CANCELLED'});
 const back=await drive(record({}),bar,[stop(),fits(435930)]);
 assert.equal(back.state['run1/body3'].phase,'offer');assert.equal(back.state['run1/body3'].size,1.3);
 const none=await drive(record({}),bar,[stop(),stop()]);
 assert.equal(none.applied.length,0);
 assert.match(none.host.textContent,/^The count was stopped after \d+ s: no size is set\./);
});

test('a run of an earlier model has no button; the words promise neither a right value nor that the note goes',async()=>{
 const prev=globalThis.document;globalThis.document=fakeDocument();
 try{const host=document.createElement('div');F.mountFlatSize(host,record({}),bar,{word:en=>en,count:async()=>{throw new Error('no count');},apply:()=>{},state:{},current:false});
  assert.equal(host.children.length,0);}finally{globalThis.document=prev;}
 const T=F.flatSizeText,all=[T.count(0.32,3),T.offer(0.32,3,1,2,0),T.set(0.32,3),T.over([0.32,1.3],600000),T.stopped(12),T.kept(0.2,3),T.done(0.32,3),T.label(0.32,3)];
 for(const t of all){assert.ok(t.en&&t.ko);assert.doesNotMatch(t.en,/will be right|is right|correct|goes away|removes/);}
 assert.match(T.done(0.32,3).en,/need not be the right value/);assert.match(T.done(0.32,3).ko,/옳은 값이라는 보장은 없습니다/);
});

test('after Set the line stays through a draw of the old model; once the change was drawn, Undo gives the button back',async()=>{
 const {state}=await drive(record({}),bar,[fits(21358)],{clicks:['cad-flat-size-count','cad-flat-size-set']});
 const prev=globalThis.document;globalThis.document=fakeDocument();
 try{
  const draw=current=>{const host=document.createElement('div');F.mountFlatSize(host,record({}),bar,{word:en=>en,count:async()=>null,apply:()=>{},state,current});return host;};
  assert.match(draw(true).textContent,/^Set 0\.32 mm on 2 faces\./,'a draw before the change lands keeps the line');
  assert.match(draw(false).textContent,/^Set 0\.32 mm on 2 faces\./,'the changed model');
  assert.equal(draw(true).textContent,'Count the tetrahedra with 0.32 mm on the 2 faces at this place','undone');
 }finally{globalThis.document=prev;}
});

test('one face is "this face"',()=>{
 assert.equal(F.flatSizeText.set(1.4,1).en,'Set 1.4 mm on this face');
 assert.equal(F.flatSizeText.offer(1.4,1,1153,600000,0).en,'With 1.4 mm on this face the mesh counts about 1,153 tetrahedra (limit 600,000).');
 assert.equal(F.flatSizeText.count(1.4,1).en,'Count the tetrahedra with 1.4 mm on the face at this place');
 assert.ok(F.flatSizeText.done(1.4,1).en.startsWith('Set 1.4 mm on 1 face. Mesh and run again'));
});

test('over the limit on one face: "this face", and the run\'s size instead of fewer faces',()=>{
 // one face cannot be narrowed to fewer; the run's own size is what lowers the count there
 const one=F.flatSizeText.over([1.4],600000,1);
 assert.equal(one.en,'At 1.4 mm on this face the count passes the limit of 600,000: no size is set. A larger mesh size for the run lowers the count.');
 assert.equal(one.ko,'이 면에 1.4 mm에서 셈이 한도 600,000개를 넘습니다: 크기를 설정하지 않았습니다. 실행의 메시 크기를 키우면 셈이 줄어듭니다.');
 const two=F.flatSizeText.over([0.32,1.3],600000,3);
 assert.equal(two.en,'At 0.32 mm and at 1.3 mm on these faces the count passes the limit of 600,000: no size is set. A finer size on fewer faces, set in Conditions, may fit.');
 assert.match(two.ko,/^이 면들에 0\.32 mm와 1\.3 mm 모두에서 .* 더 적은 면에 더 작은 크기를 조건에서 주면 맞을 수 있습니다\.$/);
});

test('one face in Korean reads "이 면", as the English reads "this face"; several keep their number',()=>{
 const T=F.flatSizeText;
 assert.equal(T.count(1.4,1).ko,'이 자리의 면에 1.4 mm를 주고 사면체 세기');
 assert.equal(T.offer(1.4,1,330024,600000,0).ko,'이 면에 1.4 mm를 주면 사면체를 약 330,024개로 셉니다(한도 600,000개).');
 assert.equal(T.set(1.4,1).ko,'이 면에 1.4 mm 설정');
 assert.equal(T.count(0.32,3).ko,'이 자리의 면 3개에 0.32 mm를 주고 사면체 세기');
 assert.equal(T.set(0.32,3).ko,'이 면 3개에 0.32 mm 설정');
});
