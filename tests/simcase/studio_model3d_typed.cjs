// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Text typed on the 3D model page in a form with a button of its own and not applied: which forms these are, what Save and
// Run say, and that the text of a row left is set aside, of these forms alone. The page itself is checked in a browser
// (tools/studio_browser/open_asks_browser.mjs).
const test=require('node:test'),assert=require('node:assert/strict'),{readFileSync,readdirSync}=require('node:fs'),{join}=require('node:path');
const folder=join(__dirname,'../../packages/simcase/src/simcase/studio/static');
let T,P;
test.before(async()=>{T=await import(join(folder,'workspace-model3d-typed.mjs'));P=await import(join(folder,'workspace-pending-edits.mjs'));});

/** A form and its page, as far as these modules read them. */
function control(name,value,type='text'){return {name,value,defaultValue:value,type,tagName:'INPUT'};}
function form(attributes,...elements){
 const list=Object.entries(attributes).map(([name,value])=>({name,value}));
 const one=s=>{const m=/^form\[([a-z0-9-]+)(?:="([^"]*)")?\]$/.exec(s);return m&&m[1] in attributes&&(m[2]===undefined||attributes[m[1]]===m[2]);};
 return {tagName:'FORM',id:'',attributes:list,elements,hasAttribute:n=>n in attributes,getAttribute:n=>attributes[n]??null,matches:s=>s.split(',').some(one)};
}
const page=(...forms)=>({forms,querySelectorAll(s){return s==='form'?this.forms:this.forms.filter(f=>f.matches(s));},contains:()=>false});

test('every form of the page with a button that sets a value is known, and every other one adds something or only looks',()=>{
 const seen=new Set();
 for(const file of readdirSync(folder).filter(f=>/^workspace-model3d.*\.mjs$/.test(f)))
  for(const [,name,value] of readFileSync(join(folder,file),'utf8').matchAll(/<form class="m3-[a-z-]+"(?: (data-[a-z0-9-]+)(?:="([a-z]+)")?)?/g))if(name)seen.add(value?`${name}=${value}`:name);
 const known=new Set(T.VALUE_FORMS.map(([s])=>/\[([^\]]+)\]/.exec(s)[1].replaceAll('"','')));
 const adds=[...seen].filter(n=>!known.has(n));
 for(const n of adds)assert.match(n,/-add-|-add$|^data-m3-nl-|^data-m3-wave-|^data-rk-support$|^data-m3-probe$|^data-m3-kept$|^data-m3-moisture-(humidity|support)$|^data-m3-ex-form(=support|=tr|=contact)?$/,n);
 for(const n of known)assert.ok(seen.has(n)||n.startsWith('data-m3-ex-form='),n);
 for(const k of ['iv','id','bf'])assert.ok(known.has(`data-m3-ex-form=${k}`));       // drawn from a list, so not seen above
});

test('the words name each field once, in both languages',()=>{
 const start=control('start','0 s'),on=control('on','1 ms'),axis=control('axis_1','1, 0, 0'),host=page(form({'data-m3-times':''},start),form({'data-m3-window':''},on),form({'data-m3-axes':'core'},axis));
 assert.deepEqual(T.typedNames(host),[]);
 start.value='1 s';assert.deepEqual(T.typedNames(host),['Study times']);
 on.value='2 ms';axis.value='0, 1, 0';assert.deepEqual(T.typedNames(host),['Study times','Source time window','Material axes (core)']);
 assert.equal(T.typedWords(['Study times'],'en'),'Study times holds text that is not applied. Press the button beside it to apply it, or put the value back, then try again.');
 assert.match(T.typedWords(['Study times','Body force'],'en'),/^Study times, Body force hold text/);
 assert.equal(T.typedWords(['해석 시각'],'ko'),'해석 시각에 적용하지 않은 글이 있습니다. 그 칸의 단추를 눌러 적용하거나 값을 되돌린 뒤 다시 하십시오.');
 assert.equal(T.valueFormName(form({'data-m3-axes':''}),'ko'),'재료 축');
});

test('a row left keeps the text of the value forms, not of an Add form, and gets it back',()=>{
 const rows=P.rowsTyped(T.VALUE_FORM),draw=()=>[form({'data-m3-times':''},control('stop','1 s')),form({'data-m3-add-fixed':''},control('name','z0'))];
 const host=page();P.keepTyped(host,()=>{host.forms=draw();},rows,'study');
 host.forms[0].elements[0].value='7 s';host.forms[1].elements[0].value='z1';
 P.keepTyped(host,()=>{host.forms=[];},rows,'materials');
 assert.deepEqual([...rows.typed.keys()],['study']);assert.deepEqual(Object.values(rows.typed.get('study')),[{stop:['1 s','7 s']}]);
 P.keepTyped(host,()=>{host.forms=draw();},rows,'study');
 assert.equal(host.forms[0].elements[0].value,'7 s');assert.equal(host.forms[1].elements[0].value,'z0');assert.equal(rows.typed.size,0);
 // the page itself is left: the text is set aside too, once, and comes back when it is shown again
 P.setAside(host,rows);assert.deepEqual([...rows.typed.keys()],['study']);host.forms=[];P.setAside(host,rows);assert.equal(rows.typed.size,1);
 P.keepTyped(host,()=>{host.forms=draw();},rows,'study');assert.equal(host.forms[0].elements[0].value,'7 s');assert.equal(rows.typed.size,0);
 rows.forget();assert.equal(rows.shown,null);
});

test('without a selector every form of a row left is set aside, as on the pages that apply them all',()=>{
 const rows=P.rowsTyped(),host=page();P.keepTyped(host,()=>{host.forms=[form({'data-any':''},control('a','1'))];},rows,'one');
 host.forms[0].elements[0].value='2';P.keepTyped(host,()=>{host.forms=[];},rows,'two');assert.equal(rows.typed.size,1);
});
