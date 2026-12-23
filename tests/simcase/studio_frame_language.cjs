// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D frames page in English and Korean: every word it uses exists in both languages with the same values in it,
// numbers and units are the same text, and the page takes the workspace's language. What a change of the language
// keeps is checked in a browser (tools/studio_browser/frame_browser.mjs, F9).
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const text=name=>fs.readFileSync(path.join(DIR,name),'utf8');
let F;
before(async()=>{F=await import(pathToFileURL(path.join(DIR,'workspace-frame.mjs')).href);});
const held=s=>[...s.matchAll(/\{(\w+)\}/g)].map(m=>m[1]).sort();

test('both languages have the same words with the same values in them',()=>{
 const {en,ko}=F.STRINGS;
 assert.deepEqual(Object.keys(en).sort(),Object.keys(ko).sort());
 for(const key of Object.keys(en))assert.deepEqual(held(ko[key]),held(en[key]),key);
});

test('every word the page asks for exists, and no label of the view is written in it',()=>{
 const view=text('workspace-frame-view.mjs'),asked=[...(view+text('workspace-frame.mjs')).matchAll(/words\('(\w+)'/g)].map(m=>m[1]);
 assert.ok(asked.length>80);
 for(const key of asked)assert.ok(key in F.STRINGS.en,key);
 assert.deepEqual([...view.matchAll(/<(?:label|button|legend|h3|h4|th|option)[^<>]*>([A-Za-z]{3,})/g)].map(m=>m[1]),[]);
});

test('numbers and units are the same text in both languages',()=>{
 const said=l=>{F.setLanguage(l);return [F.scaleWords('deformed',14),F.scaleWords('diagram',2e-5,'N m'),F.shownUnit(1234.5,'N')];};
 const en=said('en');assert.deepEqual(said('ko'),en);F.setLanguage('en');
});

test('the page takes the language of the workspace and is not translated a second time',()=>{
 const view=text('workspace-frame-view.mjs'),app=text('workspace-app.mjs');
 assert.ok(view.includes("setLanguage(document.documentElement.lang==='ko'?'ko':'en')"));
 assert.ok(view.includes("$('cad-language')?.addEventListener('change',languageChanged)"));
 assert.match(app,/cadLanguage\.show\([^;]*frameView\.active\(\)/);
 assert.equal(view.split('translate="no"').length,4);                       // the tree, the settings and the page
});
