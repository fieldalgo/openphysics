// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The condition editor (workspace-cad-boundaries.mjs) on version 7 faces
// (docs/packages/simcase/cad_document_v7.md section 5): the words of imported, rounded and bevelled
// faces, and a face group, one reference carried by several faces, which the face list offers once and
// the 3D view lights whole. The worker's reply is built by hand here.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let B;
test.before(async()=>{B=await import(root+'workspace-cad-boundaries.mjs');});
const en=e=>e,ko=(e,k)=>k;

test('every face reference kind has its own words in both languages',()=>{
 const cases=[
  ['body3/import2/face/102','Face 102','면 102'],
  ['body3/fillet5/round/e4','Round e4','라운드 e4'],
  ['body3/chamfer6/bevel/e7','Bevel e7','모따기 e7'],
  ['body3/extrude2/sketch1/start','Extrusion start','돌출 시작면'],
  ['body3/extrude2/sketch1/end','Extrusion end','돌출 끝면'],
  ['body3/extrude2/sketch1/side/l4','Side · l4','옆면 · l4'],
  ['body3/revolve2/sketch1/start','Revolution start','회전 시작면'],
  ['body3/revolve2/sketch1/end','Revolution end','회전 끝면'],
  ['body3/revolve2/sketch1/side/arc5','Side · arc5','옆면 · arc5'],
  ['body3/hole4/sketch3/wall/p2','Hole wall · p2','구멍 벽면 · p2'],
  ['body3/hole4/sketch3/floor/p2','Hole floor · p2','구멍 바닥면 · p2'],
 ];
 for(const [ref,e,k] of cases){
  assert.equal(B.cadFaceLabel(ref,en),e,ref);
  assert.equal(B.cadFaceLabel(ref,ko),k,ref);
 }
 // a reference of no known form is never called an extrusion end: it is shown as written
 for(const ref of ['body3/import2/round/e4','body3/offset7/face/3','odd'])assert.equal(B.cadFaceLabel(ref,en),ref);
 // six faces of an imported box: six different labels
 const box=[101,102,103,104,105,106].map(n=>B.cadFaceLabel('body1/import1/face/'+n,en));
 assert.equal(new Set(box).size,6);
});

/** Elements with children, text, attributes and dataset: enough for the editor to build and click. */
function fakeDom(){
 class Node{
  constructor(tag){this.tagName=tag.toUpperCase();this.children=[];this.attributes={};this.dataset={};this.ownText='';if(tag==='select')this.value='';}
  get textContent(){return this.ownText+this.children.map(c=>c.textContent).join('');}
  set textContent(t){this.ownText=String(t);this.children=[];}
  get lastChild(){return this.children.at(-1)??null;}
  get options(){return this.children.filter(c=>c.tagName==='OPTION');}
  setAttribute(k,v){this.attributes[k]=String(v);}getAttribute(k){return this.attributes[k]??null;}
  append(...nodes){for(const n of nodes)this.children.push(n);}
  replaceChildren(...nodes){this.children=[];this.ownText='';this.append(...nodes);}
  insertBefore(node){this.children.push(node);}
  add(option){this.children.push(option);}
  all(){return this.children.flatMap(c=>[c,...c.all()]);}
 }
 const document={createElement:tag=>new Node(tag)};
 const Option=function(text,value){const o=new Node('option');o.textContent=text;o.value=value;return o;};
 return {document,Option};
}

test('a face group is one entry in the face list and lights all its faces',()=>{
 const dom=fakeDom(),saved={document:globalThis.document,Option:globalThis.Option};
 globalThis.document=dom.document;globalThis.Option=dom.Option;
 try{
  const band='body3/import2/face/102',top='body3/import2/face/101';
  // two bands of one STEP face carry the same reference (a group), between two other faces
  const table=[{index:0,reference:top,area_mm2:10},{index:1,reference:band,area_mm2:3},
   {index:2,reference:null,area_mm2:1},{index:3,reference:band,area_mm2:4}];
  const reply={bodies:[{face_table:table}],display:{faces:table.map(f=>({names:f.reference?[f.reference]:[]}))}};
  const doc={unit:'mm',commands:[],conditions:[]},selection={faces:[],camera:'iso'};
  const lit={marked:[],selected:null};
  const viewer={canvas:dom.document.createElement('canvas'),get selected(){return lit.selected;},
   mark(ids){lit.marked=[...ids];},select(i){lit.selected=i;},setView(){}};
  const inspector=dom.document.createElement('div'),host=dom.document.createElement('div');
  const editor=B.mountBoundaryEditor(inspector,host,viewer,doc,reply,selection,{word:en,apply(){},drafts:new Map()});
  const buttons=inspector.all().filter(n=>n.tagName==='BUTTON'&&n.dataset.face);
  assert.deepEqual(buttons.map(b=>[b.dataset.face,b.textContent]),[[top,'Face 101'],[band,'Face 102']]);
  // choosing the group lights both bands and selects one of them
  buttons[1].onclick({});
  assert.deepEqual(selection.faces,[band]);
  assert.deepEqual(lit.marked,[1,3]);
  assert.ok([1,3].includes(lit.selected),String(lit.selected));
  const status=()=>inspector.all().find(n=>n.attributes.role==='status').textContent;
  assert.equal(status(),'2 faces · 7 mm²');
  // picking the other band in the view keeps that band selected and the whole group lit
  lit.selected=1;editor.pick(1);
  assert.deepEqual(selection.faces,[band]);assert.deepEqual(lit.marked,[1,3]);assert.equal(lit.selected,1);
  // adding the top face to the selection lights the group and the top face; the top face is selected
  inspector.all().find(n=>n.dataset.face===top).onclick({shiftKey:true});
  assert.deepEqual(selection.faces,[band,top]);assert.deepEqual(lit.marked,[1,3,0]);assert.equal(lit.selected,0);
  assert.equal(status(),'3 faces · 17 mm²');
 }finally{globalThis.document=saved.document;globalThis.Option=saved.Option;}
});
