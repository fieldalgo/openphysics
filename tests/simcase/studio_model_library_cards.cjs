// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Every Model library card has its own icon and its Korean words, so the next card added cannot miss them (the
// browser check C7 of tools/studio_browser/physics2d_browser.mjs is local; this one runs with the node tests).
//  - Its icon: a `.cards button[data-template=<id>]::before` rule in workspace.css, or, for one card only, the
//    default rule; no two cards draw the same glyph in the same colours.
//  - Its Korean: korean() gives the title, status, description and scope in Hangul, and every line of the
//    chooser's notes too.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let A,K;
test.before(async()=>{A=await import(STATIC+'workspace-applications.mjs');K=await import(STATIC+'workspace-cad-ko.mjs');});
const cards=()=>[...A.APPLICATIONS,...A.COUPLED_TEMPLATES,...A.VIEW_TEMPLATES];
const hangul=/[\uac00-\ud7a3]/;

/** {selector: declarations} of every `.cards button[...]::before` rule (a rule may list several selectors). */
function iconRules(){
 const css=fs.readFileSync(path.join(STATIC_DIR,'workspace.css'),'utf8'),out=new Map();
 for(const m of css.matchAll(/([^{}]*\.cards button\[data-template[^{}]*::before[^{}]*)\{([^}]*)\}/g))
  for(const sel of m[1].split(','))out.set(sel.trim(),m[2]);
 return out;
}
const declared=(decl,prop)=>(new RegExp(`(?:^|;)\\s*${prop}\\s*:\\s*([^;]+)`).exec(decl)??[])[1]?.trim()??null;

test('every card has its own icon rule (one card at most on the default), each drawn differently',()=>{
 const rules=iconRules(),base=rules.get('.cards button[data-template]::before');
 assert.ok(base,'the default icon rule');
 const icons=cards().map(c=>{const own=rules.get(`.cards button[data-template=${c.id}]::before`);
  const pick=p=>(own&&declared(own,p))??declared(base,p);
  return {id:c.id,own:!!own,icon:[pick('content'),pick('background'),pick('color')].join('|')};});
 const defaults=icons.filter(i=>!i.own).map(i=>i.id);
 assert.ok(defaults.length<=1,`cards on the default icon: ${defaults.join(', ')} (give each its own rule)`);
 const seen=new Map();
 for(const i of icons){assert.ok(!seen.has(i.icon),`${i.id} draws the same icon as ${seen.get(i.icon)}`);seen.set(i.icon,i.id);}
});

test('every card says its title, status, description and scope in Korean',()=>{
 for(const c of cards())for(const key of ['title','status','description','scope']){
  const ko=K.korean(c[key]);
  assert.ok(ko!==c[key]&&hangul.test(ko),`${c.id}.${key} has no Korean: ${JSON.stringify(c[key])}`);
 }
});

test('every line of the chooser notes is in Korean',()=>{
 for(const line of A.CHOOSER_NOTES){const ko=K.korean(line);assert.ok(ko!==line&&hangul.test(ko),`no Korean: ${line.slice(0,60)}…`);}
});
