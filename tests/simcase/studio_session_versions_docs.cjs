// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The workspace page's project-file entry kinds said a workspace entry is an optical session of
// version 6, 7, 9 or 10 and a multiphysics entry one of version 8, while the reader takes
// OPTICAL_SESSION_VERSIONS and MULTIPHYSICS_VERSIONS. The English and Korean pages name the
// versions the code reads. Plain text comparison only.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const ROOT=path.join(__dirname,'../..');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const page=rel=>fs.readFileSync(path.join(ROOT,rel),'utf8');
// [6,7,9,10,11,12,13,14,16] → "6, 7, 9 to 14 or 16" / "6, 7, 9–14, 16"
function words(list,{range,last}){
 const runs=[];for(const v of list){const r=runs.at(-1);if(r&&v===r[1]+1)r[1]=v;else runs.push([v,v]);}
 const parts=runs.map(([a,b])=>a===b?String(a):b===a+1?`${a}, ${b}`:`${a}${range}${b}`);
 return last&&parts.length>1?parts.slice(0,-1).join(', ')+last+parts.at(-1):parts.join(', ');
}

test('the project file\'s entry kinds name the session versions the reader takes',async()=>{
 const {KIND_VERSIONS}=await import(STATIC+'workspace-project-file.mjs');
 const optical=[...KIND_VERSIONS.workspace],multi=[...KIND_VERSIONS.multiphysics];
 const en=page('docs/packages/simcase/workspace.md').replace(/\s+/g,' ');
 const ko=page('docs/locales/ko/pages/packages/simcase/workspace.md').replace(/\s+/g,' ');
 assert.ok(en.includes(`an optical session of version ${words(optical,{range:' to ',last:' or '})}, the versions the session reader reads; \`multiphysics\`: a session of version ${words(multi,{range:' to ',last:' or '})}, one per tab`),'English');
 assert.ok(ko.includes(`세션 reader가 읽는 버전 ${words(optical,{range:'–'})}의 광학 세션, \`multiphysics\`: 버전 ${words(multi,{range:'–'})} 세션`),'Korean');
 // the File menu's session-file row names the versions written (all but 6, which Open also reads)
 const row=(rel,head)=>page(rel).split('\n').find(l=>l.startsWith(head));
 const enRow=row('docs/packages/simcase/workspace.md','| Session file |'),koRow=row('docs/locales/ko/pages/packages/simcase/workspace.md','| 세션 파일 |');
 const written=optical.filter(v=>v!==6);
 assert.ok(enRow.includes(`versions ${words(written,{range:' to ',last:' and '}).replace(', 9',' and 9')}`),enRow.slice(0,300));
 assert.ok(koRow.includes(`버전 ${words(written,{range:'–'})} 가운데`),koRow.slice(0,300));
 assert.ok(enRow.includes('File › Open also reads optical version 6.')&&koRow.includes('File › Open은 광학 버전 6도 읽습니다.'));
 for(const v of multi){assert.match(enRow,new RegExp(`[ \\[]${v}[\\]),]`),'en '+v);assert.match(koRow,new RegExp(`[ \\[]${v}[\\]),]`),'ko '+v);}
});
