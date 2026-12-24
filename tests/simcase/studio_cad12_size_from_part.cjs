// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The mesh size chosen from the part: while the size field still holds its untouched default, the first model
// reply with a body sets it to the diagonal of the box around the bodies / 20, to 3 significant digits, with a note
// beside the field. A saved size (even 2 mm), a typed size and later bodies are never changed; undoing to no body
// lets the next first body choose again only while the field still holds the chosen value. The mesh form, the
// study's run settings and Count tetrahedra all read the one field.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'workspace-cad-mesh.mjs');});

// A small DOM, enough for the mesh form: elements with children, text, value and remove().
function fakeDocument(){
 class El{constructor(tag){this.tagName=tag.toUpperCase();this.children=[];this.attrs={};this.dataset={};this.style={};this._text='';this.id='';this.className='';this.value='';this.parent=null;}
  append(...c){for(const x of c){const e=typeof x==='string'?Object.assign(new El('#text'),{_text:x}):x;e.parent=this;this.children.push(e);}}
  remove(){if(this.parent){this.parent.children=this.parent.children.filter(c=>c!==this);this.parent=null;}}
  setAttribute(k,v){this.attrs[k]=String(v);}
  set textContent(v){this.children=[];this._text=String(v);}
  get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
  get valueAsNumber(){return this.value===''?NaN:Number(this.value);}
  all(){return [this,...this.children.flatMap(c=>c.all())];}
  find(f){return this.all().find(f)??null;}
 }
 return {createElement:tag=>new El(tag),root:new El('div')};
}
const word=(en)=>en;
function shown(mesh){
 const doc=fakeDocument(),prev=globalThis.document;globalThis.document=doc;
 try{mesh.render(doc.root,{render(){},request(){throw new Error('no request here');},$:()=>null},{version:16,commands:[]},new Map(),word);}
 finally{globalThis.document=prev;}
 const input=doc.root.find(e=>e.name==='mesh-size-mm'),note=doc.root.find(e=>e.id==='cad-mesh-size-chosen');
 return {input,note:note?.textContent??null};
}
const body=(min,max)=>({measure:{bbox:{min,max}}});
// a box 400 x 300 x 400 mm: diagonal 640.3 mm, so 32.0 mm
const plate={bodies:[body([0,0,0],[400,300,400])]};
const sketchOnly={bodies:[]};
const NOTE=' 32 mm, chosen from the part\'s size (diagonal / 20); type your own to change it';

test('the diagonal and the size: 3 significant digits of diagonal / 20, in mm',()=>{
 assert.equal(M.bodiesDiagonalMm(sketchOnly),null);
 assert.equal(M.bodiesDiagonalMm({}),null);
 assert.equal(M.bodiesDiagonalMm({bodies:[body([0,0,0],[3,4,12])]}),13);
 // two bodies: the box around both
 assert.equal(M.bodiesDiagonalMm({bodies:[body([0,0,0],[3,0,0]),body([0,4,0],[0,4,12])]}),13);
 assert.equal(M.sizeFromPart(691.2),34.6);assert.equal(M.sizeFromPart(0.5),0.025);assert.equal(M.sizeFromPart(24680),1230);
 assert.equal(M.sizeFromPart(0),null);
});

test('an import: the first reply with a body chooses the size; form, run settings and count read it',()=>{
 const mesh=M.createCadMeshControls();mesh.reset();
 assert.equal(mesh.sizeMm(),2);
 mesh.observe(null);assert.equal(mesh.sizeMm(),2);
 mesh.observe(plate);
 assert.equal(mesh.sizeMm(),32);assert.deepEqual(mesh.settings(),{h_mm:32});
 const {input,note}=shown(mesh);
 // Count tetrahedra and Generate read this input
 assert.equal(input.value,'32');assert.equal(note,NOTE);
 // the Korean note
 const doc=fakeDocument(),prev=globalThis.document;globalThis.document=doc;
 try{mesh.render(doc.root,{render(){},$:()=>null},{version:16,commands:[]},new Map(),(en,ko)=>ko);}finally{globalThis.document=prev;}
 assert.equal(doc.root.find(e=>e.id==='cad-mesh-size-chosen').textContent,' 32 mm, 부품 크기(대각선 / 20)에서 고른 값입니다. 바꾸려면 직접 입력하세요');
});

test('a first extrude: a sketch alone keeps the default; the extrude chooses; a second body does not',()=>{
 const mesh=M.createCadMeshControls();mesh.reset();
 mesh.observe(sketchOnly);assert.equal(mesh.sizeMm(),2);assert.equal(shown(mesh).note,null);
 mesh.observe(plate);assert.equal(mesh.sizeMm(),32);
 mesh.observe({bodies:[...plate.bodies,body([0,0,0],[4000,3000,4000])]});
 assert.equal(mesh.sizeMm(),32);assert.equal(shown(mesh).note,NOTE);
});

test('a saved size, even 2 mm, is never changed',()=>{
 for(const h of [2,7.5]){
  const mesh=M.createCadMeshControls();mesh.reset(h);
  mesh.observe(plate);assert.equal(mesh.sizeMm(),h);assert.equal(shown(mesh).note,null);
 }
 // a saved curve tolerance stays with it
 const mesh=M.createCadMeshControls();mesh.reset(2,0.2);mesh.observe(plate);assert.deepEqual(mesh.settings(),{h_mm:2,curve_tolerance_mm:0.2});
});

test('a typed size, even 2, is never changed, and typing takes the note away',()=>{
 const before=M.createCadMeshControls();before.reset();
 const {input}=shown(before);input.value='2';input.oninput();
 before.observe(plate);assert.equal(before.sizeMm(),2);assert.equal(shown(before).note,null);
 const after=M.createCadMeshControls();after.reset();after.observe(plate);
 const view=shown(after);view.input.value='5';view.input.oninput();
 assert.equal(after.sizeMm(),5);assert.equal(shown(after).note,null);
 after.observe(sketchOnly);after.observe({bodies:[body([0,0,0],[40,30,40])]});assert.equal(after.sizeMm(),5);
});

test('undoing the first body lets the next one choose again, only while the value is the chosen one',()=>{
 const mesh=M.createCadMeshControls();mesh.reset();
 mesh.observe(plate);mesh.observe(sketchOnly);
 // still the chosen value, with its note
 assert.equal(mesh.sizeMm(),32);assert.equal(shown(mesh).note,NOTE);
 mesh.observe({bodies:[body([0,0,0],[40,30,40])]});assert.equal(mesh.sizeMm(),3.2);
 // a later reset (another document opened) starts again from the default
 mesh.reset();assert.equal(mesh.sizeMm(),2);assert.equal(shown(mesh).note,null);
});

test('a part in inches: the reply\'s box is in mm, so the size is in mm, the field\'s unit',()=>{
 // a 10 x 10 x 1 in plate (254 x 254 x 25.4 mm): diagonal 360.1 mm, so 18.0 mm
 const mesh=M.createCadMeshControls();mesh.reset();
 mesh.observe({bodies:[body([0,0,0],[254,254,25.4])]});
 assert.equal(mesh.sizeMm(),18);assert.equal(shown(mesh).note,' 18 mm, chosen from the part\'s size (diagonal / 20); type your own to change it');
});
