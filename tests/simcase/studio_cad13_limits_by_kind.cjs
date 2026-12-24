// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The element limit by kind of run on the screen (cad_document_v16.md sections 21.4 and 24): the count line weighs the
// heat and electric runs' limit, says between it and the allowance before meshing that the part is still meshed to
// see, and names what the count means for a run with a structure, with its own size and a button that types it; a
// mesh over a structure run's limit says it serves heat and electric runs only; the structure_elements refusal and an
// elements refusal past the allowance are worded. A reply without section 24's keys reads as before.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let K,M;
test.before(async()=>{K=await import(root+'workspace-cad-ko.mjs');M=await import(root+'workspace-cad-mesh.mjs');});
const reply=o=>({ok:true,limit:900000,estimate_limit:1350000,structure_limit:600000,margin:1.86,whole:true,h_mm:5,
 curve_tolerance_mm:0.1,graded_share:0.05,...o});
const counts=e=>({estimate:e,tetrahedra:e,volume_tetrahedra:Math.round(e*0.95)});
const AT='At 5 mm, curve tolerance 0.1 mm: ';

test('within both limits at the margin: the line is the fitting one, with nothing for a structure',()=>{
 const t=K.cadMeshCount(reply(counts(300000)));
 assert.equal(t.verdict,'fits');
 assert.ok(t.en.startsWith(`${AT}counted about 300,000 tetrahedra, limit 900,000. Expected to fit the element limit`));
 assert.ok(!/structure/.test(t.en)&&!/구조/.test(t.ko)&&!('suggestStructure' in t));
});

test('within the heat limit, not a structure run\'s at the margin: its own size and button',()=>{
 const t=K.cadMeshCount(reply({...counts(400000),suggested_structure_h_mm:6.2,suggested_structure_estimate:310000}));
 assert.equal(t.verdict,'fits');assert.equal(t.suggestStructure,6.2);assert.ok(!('suggest' in t));
 assert.ok(t.en.endsWith(' A run with a structure takes at most 600,000 tetrahedra: with the safety factor its mesh may exceed that. For one, try 6.2 mm: counted about 310,000 tetrahedra there, within 600,000 even at the safety factor 1.86.'));
 assert.ok(t.ko.endsWith(' 구조가 든 실행은 사면체를 600,000개까지만 받으며, 안전 배수를 곱하면 메시가 그 수를 넘을 수 있습니다. 그런 실행에는 6.2 mm로 해 보세요: 그 크기에서 사면체를 약 310,000개로 세며, 안전 배수 1.86을 곱해도 600,000개 안입니다.'));
 // over a structure run's limit itself: refused for one
 const over=K.cadMeshCount(reply(counts(700000)));
 assert.equal(over.verdict,'maybe');
 assert.ok(over.en.endsWith(' A run with a structure takes at most 600,000 tetrahedra and would be refused at this size.'));
 assert.ok(over.ko.endsWith(' 구조가 든 실행은 사면체를 600,000개까지만 받으므로 이 크기에서는 거부됩니다.'));
});

test('between the limit and the allowance before meshing: still meshed to see, with both sizes',()=>{
 const t=K.cadMeshCount(reply({...counts(1000000),suggested_h_mm:6.7,suggested_estimate:420000,suggested_structure_h_mm:7.6,suggested_structure_estimate:300000}));
 assert.equal(t.verdict,'over');assert.equal(t.suggest,6.7);assert.equal(t.suggestStructure,7.6);
 assert.equal(t.en,`${AT}counted about 1,000,000 tetrahedra, over the limit of 900,000. The count is a guess, so the part is still meshed to see; a mesh over 900,000 is then refused, after the meshing time. Try 6.7 mm: counted about 420,000 tetrahedra there, within the limit even at the safety factor 1.86. A run with a structure takes at most 600,000 tetrahedra and would be refused at this size. For one, try 7.6 mm: counted about 300,000 tetrahedra there, within 600,000 even at the safety factor 1.86.`);
 assert.ok(t.ko.startsWith('5 mm, 곡선 허용오차 0.1 mm에서: 사면체를 약 1,000,000개로 세어 한도 900,000개를 넘습니다. 셈은 어림이므로 그래도 메시를 만들어 보며, 메시가 900,000개를 넘으면 메시 생성 시간이 지난 뒤 거부됩니다.'));
});

test('past the allowance, or a count that stopped: refused, naming what was passed; one size serving both is said once',()=>{
 const t=K.cadMeshCount(reply({...counts(1400000),suggested_h_mm:8,suggested_estimate:300000}));
 assert.equal(t.verdict,'refused');assert.equal(t.suggest,8);assert.ok(!('suggestStructure' in t));
 assert.ok(t.en.startsWith(`${AT}counted about 1,400,000 tetrahedra, over the 1,350,000 a count may reach before meshing (the mesh itself may have 900,000). The mesh would be refused. Try 8 mm:`));
 assert.ok(t.en.endsWith(' would be refused at this size. 8 mm serves such a run too.'));
 assert.ok(t.ko.endsWith(' 8 mm는 그런 실행에도 맞습니다.'));
 const stopped=K.cadMeshCount(reply({...counts(1350001),whole:false}));
 assert.equal(stopped.verdict,'refused');assert.ok(stopped.en.includes('counted at least 1,350,001 tetrahedra, over the 1,350,000'));
 // a size whose count does not fit a structure run is not said to serve one
 const heatOnly=K.cadMeshCount(reply({...counts(1400000),suggested_h_mm:6,suggested_estimate:500000}));
 assert.ok(!/serves such a run/.test(heatOnly.en)&&heatOnly.en.endsWith(' would be refused at this size.'));
});

test('a reply without section 24\'s keys reads as before',()=>{
 const t=K.cadMeshCount({ok:true,limit:600000,margin:1.86,whole:true,h_mm:5,...counts(700000)});
 assert.equal(t.verdict,'refused');
 assert.equal(t.en,'At 5 mm: counted about 700,000 tetrahedra, over the limit of 600,000. The mesh would be refused.');
});

test('the refusals: a mesh over a structure run\'s limit, and an estimate past the allowance',()=>{
 const s=K.cadRefusal({code:'CAD_MESH_LIMIT',params:{reason:'structure_elements',tetrahedra:712345,limit:600000}});
 assert.equal(s.en,'The mesh has 712,345 tetrahedra, more than the 600,000 a run with a structure takes. Use a larger mesh size for this study. The mesh is kept: heat and electric runs at these settings can still use it.');
 assert.equal(s.ko,'메시의 사면체가 712,345개로, 구조가 든 실행이 받는 600,000개를 넘습니다. 이 스터디에는 메시 크기를 키우세요. 메시는 보관되므로 같은 설정의 열·전기 실행은 그대로 쓸 수 있습니다.');
 assert.ok(!/model is kept|모델을 유지/.test(s.en+s.ko));
 const e=K.cadRefusal({code:'CAD_MESH_LIMIT',params:{reason:'elements',estimate:1400000,limit:900000,estimate_limit:1350000,whole:true}});
 assert.ok(e.en.startsWith('The mesh would exceed the element limit (about 1,400,000 tetrahedra counted, over the 1,350,000 a count may reach before meshing; the mesh itself may have 900,000).'));
 assert.ok(e.ko.includes('(사면체를 약 1,400,000개로 세어 메시 전에 셈이 닿을 수 있는 1,350,000개를 넘습니다. 메시 자체의 한도는 900,000개)'));
 // a structure run's elements refusal has no allowance: as before
 const st=K.cadRefusal({code:'CAD_MESH_LIMIT',params:{reason:'elements',estimate:650000,limit:600000,whole:true}});
 assert.ok(st.en.startsWith('The mesh would exceed the element limit (about 650,000 tetrahedra, limit 600,000).'));
});

// A small DOM, enough for the mesh form
function fakeDocument(){
 class El{constructor(tag){this.tagName=tag.toUpperCase();this.children=[];this.attrs={};this.dataset={};this.style={};this._text='';this.id='';this.className='';this.value='';this.parent=null;}
  append(...c){for(const x of c){const e=typeof x==='string'?Object.assign(new El('#text'),{_text:x}):x;e.parent=this;this.children.push(e);}}
  remove(){if(this.parent){this.parent.children=this.parent.children.filter(c=>c!==this);this.parent=null;}}
  setAttribute(k,v){this.attrs[k]=String(v);}
  dispatchEvent(){return true;}
  set textContent(v){this.children=[];this._text=String(v);}
  get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
  get valueAsNumber(){return this.value===''?NaN:Number(this.value);}
  all(){return [this,...this.children.flatMap(c=>c.all())];}
  find(f){return this.all().find(f)??null;}
 }
 return {createElement:tag=>new El(tag),root:new El('div')};
}
async function form(answer){
 const mesh=M.createCadMeshControls();mesh.reset();
 const dom=fakeDocument(),prev=globalThis.document;globalThis.document=dom;
 let root=null;const draw=()=>{root=fakeDocument().root;mesh.render(root,ctx,{version:16,commands:[]},new Map(),en=>en);};
 const ctx={render:draw,request:async()=>answer,$:()=>null};
 try{draw();return {mesh,root:()=>root,draw,dom};}finally{globalThis.document=prev;}
}
const withDom=async(dom,f)=>{const prev=globalThis.document;globalThis.document=dom;try{return await f();}finally{globalThis.document=prev;}};

test('the mesh form: a structure size button types its size; a mesh over a structure run\'s limit says it serves heat and electric only',async()=>{
 const f=await form(reply({...counts(400000),suggested_structure_h_mm:6.2,suggested_structure_estimate:310000}));
 await withDom(f.dom,async()=>{
  await f.root().find(e=>e.id==='cad-mesh-count').onclick();
  const b=f.root().find(e=>e.id==='cad-mesh-count-use-structure');
  assert.equal(b?.textContent,'Use 6.2 mm for a structural run');assert.equal(f.root().find(e=>e.id==='cad-mesh-count-use'),null);
  b.onclick();assert.equal(f.root().find(e=>e.name==='mesh-size-mm').value,'6.2');
 });
 const stats={nodes:330000,tetrahedra:712345,volume_mm3:1000};
 for(const [only,shown] of [[true,true],[false,false]]){
  const g=await form({ok:true,stats,display:null,heat_electric_only:only});
  await withDom(g.dom,async()=>{
   await g.root().find(e=>e.id==='cad-mesh-form').onsubmit({preventDefault(){}});
   assert.ok(g.root().find(e=>e.id==='cad-mesh-stats'));
   const line=g.root().find(e=>e.id==='cad-mesh-heat-electric-only');
   assert.equal(!!line,shown);
   if(line)assert.equal(line.textContent,'This mesh serves heat and electric runs only: it has more tetrahedra than a run with a structure takes. Use a larger size for one.');
  });
 }
});
