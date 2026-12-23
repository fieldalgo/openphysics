// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The browser checks' reload (tools/studio_browser/reload.mjs): it returns when another document answers, however many
// questions the document before still answers after Page.reload has returned.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const TOOLS=path.join(__dirname,'..','..','tools','studio_browser');
let reload;test.before(async()=>{({reload}=await import(pathToFileURL(path.join(TOOLS,'reload.mjs')).href));});

/** A page whose old document (three buttons) answers `late` questions after the reload, then fails one, then is the new one (none yet). */
function page(late){
 let window={},buttons=3,left=null;const asked=[];
 return {asked,buttons:()=>buttons,
  async call(method){asked.push(method);left=late;},
  async eval(expression){
   if(left!==null&&left--<=0){left=null;window={};buttons=0;throw new Error('the document went away');}
   return new Function('window','return '+expression)(window);},
  async until(expression){for(let i=0;i<50;i++)if(await this.eval(expression).catch(()=>false))return;throw new Error('timed out');}};
}
test('after a reload the next question is answered by the new document',async()=>{
 for(const late of [0,1,7]){const p=page(late);await reload(p);assert.equal(p.buttons(),0,`${late} late answers`);assert.deepEqual(p.asked,['Page.reload']);}
});
test('no browser check reloads without it',()=>{
 const using=fs.readdirSync(TOOLS).filter(f=>f.endsWith('_browser.mjs')).map(f=>[f,fs.readFileSync(path.join(TOOLS,f),'utf8')]);
 for(const [f,text] of using)assert.ok(!/Page\.reload/.test(text),f);
 assert.ok(using.filter(([,text])=>text.includes("from './reload.mjs'")).length>=4);
});
