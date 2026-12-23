// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D frames page keeps a value as the document writes it: a load written {"unit", "values"} was shown as
// "[object Object]", and Apply wrote that text over the load. three.js, from the server's /vendor, is an empty module.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');const {registerHooks}=require('node:module');
registerHooks({resolve:(specifier,context,next)=>specifier.startsWith('/vendor/three')?{url:'data:text/javascript,export%20default%20{}',shortCircuit:true}:next(specifier,context)});
const STATIC=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const EXAMPLE=path.join(__dirname,'..','..','examples','simcase','frame_cantilever_tip_load.json');
let V;before(async()=>{V=await import(pathToFileURL(path.join(STATIC,'workspace-frame-view.mjs')).href);});

test('a vector with its unit apart reads as the list of its components, which the field writes back',()=>{
 const load={unit:'kN',values:[0,0,-20]};
 assert.equal(V.textOfValue(load),'0 kN, 0 kN, -20 kN');
 assert.deepEqual(V.valueOfText({forms:['SL']},V.textOfValue(load)),['0 kN','0 kN','-20 kN']);
 assert.equal(V.textOfValue({values:[1,2]}),'1, 2');
 assert.equal(V.textOfValue([0,1.5]),'0, 1.5');assert.equal(V.textOfValue(undefined),'');assert.equal(V.textOfValue('2 kN'),'2 kN');
});

const element=()=>({innerHTML:'',textContent:'',dataset:{},classList:{toggle(){}},querySelector:()=>null,querySelectorAll:()=>[],addEventListener(){}});
/** The page with `doc` open; apply(path, typed) submits that field's form, with the text it shows when nothing is typed. */
async function page(doc){
 const forms=[],hosts={inspector:{...element(),querySelectorAll:selector=>selector==='[data-frame-field]'?forms:[]}};
 globalThis.document={documentElement:{lang:'en'},querySelector:element,querySelectorAll:()=>[]};
 const ctx={$:id=>hosts[id]??=element(),ui:{page:'Model'},render(){},notice(){},applications(){},
  get:async()=>({fields:[{pattern:'physics.*.nodal_loads[].force',kind:'quantity',forms:['SL']}],quantities:[]}),request:async()=>({ok:true,runnable:true})};
 const view=V.createFrameView(ctx);await view.open(doc);await new Promise(r=>setTimeout(r,0));
 ctx.ui.page='Applications';                                   // the settings without the 3D view
 return {view,forms};
}
test('the form of a field changes nothing when nothing was typed',async()=>{
 const doc=JSON.parse(fs.readFileSync(EXAMPLE,'utf8')),entry=Object.keys(doc.physics)[0];
 doc.physics[entry].nodal_loads[0].force={unit:'kN',values:[0,0,-20]};
 const {view,forms}=await page(JSON.parse(JSON.stringify(doc)));
 const field=`physics.${entry}.nodal_loads[0].force`,submit=typed=>{
  const form={dataset:{frameField:field},typed:typed??V.textOfValue(view.document().physics[entry].nodal_loads[0].force)};
  forms.splice(0,forms.length,form);view.renderPage();form.onsubmit({preventDefault(){}});};
 globalThis.FormData=class{constructor(form){this.form=form;}get(){return this.form.typed;}};
 submit();assert.deepEqual(view.document(),doc);
 submit('0 kN, 0 kN, -5 kN');assert.deepEqual(view.document().physics[entry].nodal_loads[0].force,['0 kN','0 kN','-5 kN']);
});
