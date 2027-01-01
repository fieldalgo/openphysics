// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The fold "How far can I trust this answer?" (workspace-evidence.mjs): what it asks, when it asks, what it writes.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');const {pathToFileURL}=require('node:url');
const DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let E;
before(async()=>{E=await import(pathToFileURL(path.join(DIR,'workspace-evidence.mjs')).href);});
const doc=(types,more={})=>({physics:Object.fromEntries(types.map((t,i)=>[`p${i}`,{type:t}])),mesh:{element_size:'1 mm'},...more});
const ANSWER={language:'en',summary:['Not yours.','Not judged.','Recorded checks: 1.'],
 groups:[{title:'p0 (joule.steady3d)',has_evidence:true,count:1,checks:[{section:'Validation',url:'https://x/#v',rows:['JH1; a < b & c']}],
  not_met_count:1,not_met:[{text:'6.92e-3 > 5e-3 <img src=x onerror=alert(1)>',url:'javascript:alert(1)'}],recorded_as_failed:[]},
  {title:'p1 (thermal.other)',has_evidence:false,count:0,checks:[],not_met_count:0,not_met:[],recorded_as_failed:[]}],
 engine:[{name:'hexahedra',url:'https://x/h',not_met_count:13,not_met:null}],read:[{about:'its limits',url:'https://x/#l'}]};
/** A fold and its page as toggled() uses them. */
function page(E_,document,language='en'){
 const q=E_.evidenceQuery(document,language),body={innerHTML:''};
 const fold={dataset:{runEvidence:q},lang:language,open:false,querySelector:()=>body};
 return {fold,body,root:{querySelectorAll:()=>[fold]}};
}
const settled=()=>new Promise(r=>setImmediate(r));

test('the request: every entry with its type, connections, and the element shape only when the document says it',()=>{
 const ask=(d,l='en')=>Object.fromEntries([...new URLSearchParams(E.evidenceQuery(d,l))].map(([k,v],i)=>[k==='entry'?`entry${i}`:k,v]));
 assert.deepEqual(ask(doc(['joule.steady3d'])),{entry0:'p0:joule.steady3d',shape:'tetrahedra',language:'en'});
 assert.deepEqual(ask(doc(['a','b'],{couplings:{x:{from:'p0.out',to:'p1.in'}},mesh:{element_type:'hexahedron'}}),'ko'),{entry0:'p0:a',entry1:'p1:b',coupling:'p0:p1',shape:'hexahedra',language:'ko'});
 assert.ok(!('shape' in ask(doc(['a'],{mesh:{element_type:'prism'}}))));
 for(const none of [undefined,null,{},{physics:{}},{physics:{a:{}}}])assert.equal(E.evidenceHtml(none,'en'),'');
 assert.deepEqual(Object.keys(E.STRINGS.en),Object.keys(E.STRINGS.ko));
});

test('the fold is closed and empty at first',()=>{
 const html=E.evidenceHtml(doc(['first.type']),'en');
 assert.equal(html.split('<details').length,2);
 assert.ok(!/ open/.test(html)&&html.includes('<div></div>')&&html.includes('How far can I trust this answer?'));
 assert.ok(E.evidenceHtml(doc(['first.type']),'ko').includes('이 답을 어디까지 믿어도 되나?'));
});

test('the answer: the summary first, every text escaped, only https links, what is left out is said',()=>{
 const html=E.answerHtml(ANSWER);
 assert.ok(html.startsWith('<ul data-evidence-summary><li>Not yours.</li><li>Not judged.</li>'));
 assert.ok(!html.includes('<img')&&html.includes('&lt;img')&&html.includes('a &lt; b &amp; c'));
 assert.ok(!html.includes('href="javascript'));
 assert.ok(html.includes('13 about hexahedral elements are left out')&&html.includes('No evidence data yet'));
 const places=['data-evidence-summary','What it was checked against','Recorded as not met','The solver behind it','To read'].map(t=>html.indexOf(t));
 assert.deepEqual(places,[...places].sort((a,b)=>a-b));assert.ok(places[0]>=0);
});

test('nothing is asked until it is opened, and once however often it is opened or drawn',async()=>{
 const d=doc(['asked.once']),{fold,body,root}=page(E,d);let n=0,release;
 const gate=new Promise(r=>{release=r;}),get=async url=>{n++;await gate;assert.ok(url.startsWith('/api/evidence?entry='));return {ok:true,json:async()=>ANSWER};};
 E.evidenceHtml(d,'en');await E.toggled(fold,{get,root});assert.equal(n,0);          // closed
 fold.open=true;const first=E.toggled(fold,{get,root}),second=E.toggled(fold,{get,root});
 assert.ok(body.innerHTML.includes('Loading'));release();await first;await second;
 assert.equal(n,1);assert.ok(body.innerHTML.includes('JH1'));
 const again=E.evidenceHtml(d,'en');assert.ok(again.includes(' open>')&&again.includes('JH1'));      // drawn again: open and filled
 fold.open=false;await E.toggled(fold,{get,root});assert.ok(!/ open/.test(E.evidenceHtml(d,'en')));
 fold.open=true;await E.toggled(fold,{get,root});assert.equal(n,1);
});

test('a failure is one line in the fold, and opening it again asks again',async()=>{
 const d=doc(['fails.once']),{fold,body,root}=page(E,d,'ko');let n=0;
 const replies=[async()=>{throw new Error('<b>offline</b>');},async()=>({ok:false,status:500,json:async()=>{throw new Error('no JSON');}}),
  async()=>({ok:false,status:400,json:async()=>({detail:'give 1 to 32'})}),async()=>({ok:true,json:async()=>({...ANSWER,language:'ko'})})];
 const get=(...a)=>replies[n++](...a);
 for(const words of ['&lt;b&gt;offline','HTTP 500.','give 1 to 32']){
  fold.open=true;await E.toggled(fold,{get,root});
  assert.ok(body.innerHTML.includes(words)&&body.innerHTML.includes('불러오지 못했습니다')&&body.innerHTML.split('<p').length===2,body.innerHTML);
  fold.open=false;await E.toggled(fold,{get,root});}
 fold.open=true;await E.toggled(fold,{get,root});await settled();assert.equal(n,4);assert.ok(body.innerHTML.includes('JH1'));
});

test('the two pages use this one part, once each',()=>{
 for(const [name,use] of [['workspace-model3d-view.mjs','evidenceHtml(r.document)'],['workspace-multiphysics-view.mjs','evidenceHtml(source)']]){
  const text=fs.readFileSync(path.join(DIR,name),'utf8');assert.equal(text.split(use).length,2,name);assert.equal(text.split('evidenceHtml(').length,2,name);}
});
