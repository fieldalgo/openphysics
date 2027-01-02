// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The semiconductor page: SRH unticked is not refused (else it could never be switched off). The lifetimes only SRH
// reads, which the reader refuses once no mechanism reads them, leave each semiconductor material with it, and the page
// says which values it removed, each with its value, as the 2D page has no Undo.
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),{join}=require('node:path');
const folder=join(__dirname,'../../packages/simcase/src/simcase/studio/static');
let S,V;
test.before(async()=>{S=await import(join(folder,'workspace-physics2d-semiconductor.mjs'));V=await import(join(folder,'workspace-physics2d-view.mjs'));});
const examples=()=>JSON.parse(fs.readFileSync(join(folder,'physics2d-semiconductor-examples.json'),'utf8'));
const entry=doc=>Object.values(doc.physics)[0];
const pn=()=>examples().find(x=>x.name==='semiconductor_pn_diode').document;

test('SRH unticked removes the lifetimes of every semiconductor material, and only them',()=>{
 for(const {name,document:doc} of examples()){
  const r=S.recombinationEdit(doc,[]);
  assert.deepEqual(entry(r.doc).recombination,[],name);
  assert.deepEqual(r.removed,[{material:'si',key:'electron_lifetime',value:'1 us'},{material:'si',key:'hole_lifetime',value:'1 us'}],name);
  assert.equal('electron_lifetime' in r.doc.materials.si||'hole_lifetime' in r.doc.materials.si,false,name);
  assert.deepEqual(Object.keys(r.doc.materials.si),Object.keys(doc.materials.si).filter(k=>!k.endsWith('_lifetime')),name);
  assert.deepEqual(S.setRecombination(doc,[]),r.doc,name);
 }
});

test('the notice names each removed value with its value',()=>{
 const doc=pn(),r=S.recombinationEdit(doc,[]);
 const said=S.removedNotice(doc,r.removed);
 assert.match(said,/without SRH/);
 assert.match(said,/materials\.si\.electron_lifetime 1 us, materials\.si\.hole_lifetime 1 us/);
 assert.equal(S.removedNotice(doc,S.recombinationEdit(doc,['srh']).removed),'');
});

test('the form applies it and announces the notice once the edit is made',()=>{
 const doc=pn(),form={dataset:{},values:{},onsubmit:null};
 const saved=globalThis.FormData;globalThis.FormData=class{constructor(f){this.f=f;}get(k){return this.f.values[k]??null;}has(k){return k in this.f.values;}entries(){return Object.entries(this.f.values);}};
 try{
  const host={querySelectorAll:sel=>sel==='[data-sc-recombination]'?[form]:[]};
  let made=null,said=null;
  S.bindSettingsOf(host,(fn,announce)=>{made=fn(doc);said=typeof announce==='function'?announce():announce;});
  form.onsubmit({preventDefault(){}});
  assert.deepEqual(entry(made).recombination,[]);
  assert.match(said,/materials\.si\.electron_lifetime 1 us/);
 }finally{globalThis.FormData=saved;}
});

test('the 2D page shows the notice the edit announces, computed once the edit is made',async()=>{
 const ctx={ui:{page:''},render(){},notice(){},$:()=>null,async request(){return {ok:true,adapter:'semiconductor2d'};},async get(){return {};}};
 const view=V.createPhysics2dView(ctx);view.open(pn());
 let said='';
 view.edit(x=>{const r=S.recombinationEdit(x,[]);said=S.removedNotice(x,r.removed);return r.doc;},()=>said);
 assert.deepEqual(entry(view.document()).recombination,[]);
 assert.equal(view.status(),said);
 assert.match(view.status(),/materials\.si\.hole_lifetime 1 us/);
});

test('SRH kept, the lifetimes stay; a mechanism that was not listed removes nothing',()=>{
 const doc=pn();
 assert.equal(JSON.stringify(S.setRecombination(doc,['srh'])),JSON.stringify(doc));
 const none=S.setRecombination(doc,[]);
 assert.deepEqual(S.recombinationEdit(none,[]).removed,[]);
});

test('the English and Korean words have the same keys, the new one in Hangul',()=>{
 assert.deepEqual(Object.keys(S.STRINGS.en).sort(),Object.keys(S.STRINGS.ko).sort());
 assert.match(S.STRINGS.ko.mechanism_off,/[\uac00-\ud7a3]/);
 for(const k of ['{mechanisms}','{removed}'])assert.equal(S.STRINGS.ko.mechanism_off.includes(k),true,k);
});
