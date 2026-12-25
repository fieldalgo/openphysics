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

test('the refusals of the page are Korean in Korean, and those of the kind have a Korean sentence first',()=>{
 const doc=()=>({physics:{f:{type:'mechanics.frame3d',nodal_loads:[]}},geometry:{frame:{nodes:{A:[0,0,0]},sections:{},members:{m:{start:'A',end:'A',released:{end:['rz']}}}}}});
 const said=op=>{try{F.edit(doc(),op);}catch(e){return e.message;}};
 const ops=[{op:'add_node',name:'',at:[0,0,0]},{op:'add_node',name:'A',at:[0,0,0]},{op:'add_node',name:'B',at:[0,'',0]},{op:'remove_member',name:'x'},{op:'remove_load',list:'nodal_loads',index:2},
  {op:'release',member:'m',end:'end',component:'rz'},{op:'add_section',name:'s'},{op:'add_member',name:'n'},{op:'add_spring'},{op:'hold',node:'A'},{op:'add_nodal_load'},{op:'add_member_load'}];
 F.setLanguage('en');const en=ops.map(said);assert.equal(en[0],'Give the node a name.');assert.ok(en.every(t=>t&&!/[가-힣]/.test(t)),JSON.stringify(en));
 F.setLanguage('ko');for(const t of ops.map(said))assert.match(t,/[가-힣].*[.]?$/);
 for(const t of ops.map(said))assert.doesNotMatch(t,/the |Fill|There|Give/);
 const refusal={detail:'width must be > 0 m',korean:'값이 허용 범위를 벗어남.'};
 assert.equal(F.refusalText(refusal),'값이 허용 범위를 벗어남. width must be > 0 m');
 assert.equal(F.refusalText({code:'E-CONTRACT',korean:'단위·이름 코드가 다루지 않는 문서 종류별 거부.',detail:'node A belongs to no member'}),'이 골조는 이대로 풀 수 없습니다. node A belongs to no member');
 F.setLanguage('en');assert.equal(F.refusalText(refusal),refusal.detail);
});

test('no Korean word of the page calls a station a support, and what is held is a support',()=>{
 for(const [key,ko] of Object.entries(F.STRINGS.ko))assert.doesNotMatch(ko,/지점/,key);
 assert.equal(F.STRINGS.ko.held,'지지');
});

test('one page at a time: a model opened from a file closes the frames page too',()=>{
 const app=text('workspace-app.mjs');
 assert.match(app,/function onlyPage\(view\)\{for\(const other of \[m3View,magView,shellView,p2dView,frameView,traceView\]\)/);
 assert.match(app,/onOpen:\(\)=>\{onlyPage\(multiView\);/);
 assert.equal(app.split('onlyPage(null);').length,3);                        // the workspace's file and the project
});

test('removing a member takes its member loads with it, says so, and leaves its nodes, supports and nodal loads',()=>{
 const doc={physics:{f:{type:'mechanics.frame3d',held:{A:['clamped']},nodal_loads:[{node:'C',force:['1 N','0 N','0 N']}],
  member_loads:[{member:'ab',line_force_density:['0 N/m','0 N/m','1 N/m']},{member:'bc',temperature_change:'1 K'},{member:'bc',distance:'1 m'}]}},
  geometry:{frame:{nodes:{A:[0,0,0],B:[1,0,0],C:[2,0,0]},sections:{},members:{ab:{start:'A',end:'B'},bc:{start:'B',end:'C'}}}}},before=JSON.stringify(doc);
 assert.deepEqual(F.memberRemoval(doc,'bc'),{loads:2,loose:['C']});assert.deepEqual(F.memberRemoval(doc,'ab'),{loads:1,loose:['A']});
 const one=F.edit(doc,{op:'remove_member',name:'bc'});assert.equal(JSON.stringify(doc),before);
 assert.deepEqual(one.physics.f,{...doc.physics.f,member_loads:[doc.physics.f.member_loads[0]]});
 assert.deepEqual(one.geometry.frame,{...doc.geometry.frame,members:{ab:doc.geometry.frame.members.ab}});
 assert.deepEqual(F.memberRemoval(one,'ab'),{loads:1,loose:['A','B','C']});                 // C has been loose since bc went
 const none=F.edit(one,{op:'remove_member',name:'ab'});assert.ok(!('member_loads' in none.physics.f));assert.deepEqual(none.physics.f.held,doc.physics.f.held);
 assert.throws(()=>F.memberRemoval(doc,'x'),/There is no member named x\./);assert.throws(()=>F.edit(doc,{op:'remove_member',name:'x'}),/There is no member named x\./);
});

test('Undo and Redo act on the model on screen, and on nothing where a page has no edits',()=>{
 const app=text('workspace-app.mjs'),body=app.slice(app.indexOf('function shownEdits('),app.indexOf('\n}\n',app.indexOf('function shownEdits('))+2);
 const page=(shown,library=false)=>{
  const view=name=>({name,active:()=>name===shown}),names=['magView','shellView','p2dView','traceView','frameView','m3View','multiView'];
  return new Function(...names,'ui','NO_EDITS','WORKSPACE_EDITS',body+'\nreturn shownEdits();')(...names.map(view),{page:library?'Applications':'Model'},{name:'none'},{name:'workspace'}).name;
 };
 for(const name of ['magView','shellView','p2dView','traceView'])for(const library of [false,true])assert.equal(page(name,library),'none',name);
 for(const name of ['frameView','m3View','multiView']){assert.equal(page(name),name);assert.equal(page(name,true),'none',name);}
 assert.equal(page(''),'workspace');assert.equal(page('',true),'none');
 for(const way of ['undo','redo'])assert.ok(app.includes(`$('${way}-edit').onclick=()=>shownEdits().${way}();`),way);
 assert.match(app,/const shown=shownEdits\(\),canUndo=shown\.canUndo\(\),canRedo=shown\.canRedo\(\);/);
 assert.match(app,/renderPanels\(\);updateHistory\(\);/);
 assert.match(app,/function trackEdit\(group=null\)\{if\([^)]*\)[^{]*frameView\.active\(\)\)return;/);
});

test('a unit switch answered after the frame changed writes nothing',()=>{
 const view=text('workspace-frame-view.mjs'),at=view.indexOf('async function switchUnits('),body=view.slice(at,view.indexOf('\n }\n',at));
 assert.match(body,/sent=doc,[^;]*unitRequest\(f,keeper\.written\(sent\),/);
 assert.ok(body.indexOf('if(sent!==doc)return')>body.indexOf('await ctx.request')&&body.indexOf('if(sent!==doc)return')<body.indexOf('change('),body);
});
