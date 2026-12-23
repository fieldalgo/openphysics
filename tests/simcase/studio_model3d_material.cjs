// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Materials from a periodic cell on the 3D model page (workspace-model3d-material.mjs) without a browser: the words, the
// choice of the two files and the body they are sent in, the kept list, and an added material against a document that
// changed meanwhile. The route is in test_studio_homogenized_material.py.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
let K;
before(async()=>{K=await import('../../packages/simcase/src/simcase/studio/static/workspace-model3d-material.mjs');});
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'})[c]);
const file=(name,text)=>new File([text],name);
const answer=(n,omitted=null)=>({material:{orthotropic:{},source:`cell <${n}>`},text:`{"n": ${n}}`,omitted});

test('the English and Korean words have equal keys and placeholders, the Korean in Hangul',()=>{
 const {en,ko}=K.STRINGS;assert.deepEqual(Object.keys(ko).sort(),Object.keys(en).sort());
 for(const [k,v] of Object.entries(ko)){assert.match(v,/[가-힣]/,k);assert.deepEqual((v.match(/\{\w+\}/g)??[]).sort(),(en[k].match(/\{\w+\}/g)??[]).sort(),k);}
});

test('the two files of a folder in any order, and nothing else',async()=>{
 const summary=file('summary.json','{"é":1}'),fields=file('fields.npz','PK');
 for(const chosen of [[summary,fields],[fields,summary]]){
  const found=K.resultFiles(chosen);assert.equal(found.summary,summary);assert.equal(found.fields,fields);
  assert.equal(await K.filesBody(found).text(),'{"summary_bytes":8}\n{"é":1}PK');          // bytes, not characters
 }
 for(const chosen of [[],[summary],[fields],[summary,file('a.json','')],[summary,fields,summary]])assert.throws(()=>K.resultFiles(chosen),/two files summary\.json and fields\.npz/);
});

test('kept materials: the newest eight, each with its name; a refusal keeps nothing',async()=>{
 const sent=[],kept=K.createKeptMaterials({upload:async url=>{if(sent.length)throw new Error('the result: no');sent.push(url);return answer(0);},request:async(url,body)=>({doc:{...body.doc,materials:{[body.name]:body.material}}})});
 const two=[file('summary.json','{}'),file('fields.npz','')];
 await kept.fromFiles(two);await assert.rejects(kept.fromFiles(two),/the result: no/);assert.equal(kept.list().length,1);
 assert.deepEqual(await kept.added({a:1},0,'board'),{doc:{a:1,materials:{board:answer(0).material}}});assert.equal(kept.list()[0].name,'board');
 for(let i=1;i<=8;i++)kept.keep(answer(i));
 assert.deepEqual(kept.list().map(k=>k.text),[1,2,3,4,5,6,7,8].map(n=>`{"n": ${n}}`));
 kept.forget(0);assert.equal(kept.list()[0].text,'{"n": 2}');
});

test('the section escapes what it shows and says what was left out',()=>{
 const html=K.keptHtml([{name:'a"b',...answer(1)},{name:'c',...answer(2,'thermal_conductivity is <left> out')}],{esc,problem:'no <b>'});
 assert.match(html,/cell &lt;1&gt;/);assert.match(html,/value="a&quot;b"/);assert.match(html,/Left out: thermal_conductivity is &lt;left&gt; out/);
 assert.match(html,/role="alert"[^>]*>no &lt;b&gt;/);assert.equal((html.match(/role="note"/g)??[]).length,1);
 assert.doesNotMatch(K.keptHtml([],{esc}),/role="alert"|data-m3-kept=/);
});

test('a material is added as one edit, and not to a document that changed or was replaced meanwhile',async()=>{
 for(const [change,omitted] of [[false,null],[true,null],[false,'thermal_conductivity is left out: why']]){
  let doc={v:1},submit;const log=[];
  const kept=K.createKeptMaterials({upload:async()=>answer(1),request:async(url,body)=>{if(change)doc={v:2};return {doc:{...body.doc,added:body.name},omitted};}});kept.keep(answer(1));
  const form={dataset:{m3Kept:'0'},elements:{name:{value:' board '}},addEventListener:(_,f)=>{submit=f;}};
  const host={querySelector:()=>({addEventListener(){}}),querySelectorAll:s=>s==='[data-m3-kept]'?[form]:[]};
  K.bindKept(host,kept,{doc:()=>doc,commit:n=>log.push(['commit',n]),notice:t=>log.push(['notice',t]),render(){},problem:t=>{if(t)log.push(['problem',t]);},save(){}});
  await submit({preventDefault(){}});
  assert.deepEqual(log,change?[['problem',K.STRINGS.en.changed]]:[['commit',{v:1,added:'board'}],['notice','Material board added. Undo takes it out.'+(omitted?' Left out: '+omitted:'')]]);
 }
});
