// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Materials from a periodic cell, on the 3D model page's Materials row: kept in this tab while other documents are opened,
// added to the open document as one edit. The server does the work (material_api.py): the entry and every refusal are
// those of the command line's `simcase material`. Nothing is written to disk and no session file holds a kept material.
import {chosenLanguage} from './workspace-warnings.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'From a periodic cell',
  about:'The result of a 3D homogenization document as one material of this one. Choose summary.json and fields.npz of its results folder.',
  files:'Result files',name:'Name',name_of:'Name of kept material {n}',add:'Add to this document',download:'Download as JSON',forget:'Remove from this list',
  kept:'Kept in this tab, also when another document is opened. No region uses an added material until you name it there.',
  two:'Choose the two files summary.json and fields.npz of one results folder.',
  changed:'The document changed while the material was added; nothing was added. Add it again.',
  read:'Material read from the result files.',added:'Material {name} added. Undo takes it out.',missing:'Left out: {why}'}),
 ko:Object.freeze({title:'주기 셀에서',
  about:'3D 균질화 문서의 결과를 이 문서의 재료 하나로 씁니다. 결과 폴더의 summary.json과 fields.npz를 고르세요.',
  files:'결과 파일',name:'이름',name_of:'둔 재료 {n}의 이름',add:'이 문서에 넣기',download:'JSON으로 내려받기',forget:'이 목록에서 빼기',
  kept:'이 탭에 남으며, 다른 문서를 열어도 그대로입니다. 넣은 재료는 지역에 그 이름을 적기 전까지 쓰이지 않습니다.',
  two:'한 결과 폴더의 summary.json과 fields.npz 두 파일을 고르세요.',
  changed:'재료를 넣는 동안 문서가 바뀌어 아무것도 넣지 않았습니다. 다시 넣으세요.',
  read:'결과 파일에서 재료를 읽었습니다.',added:'재료 {name}: 넣었습니다. 실행 취소로 뺄 수 있습니다.',missing:'빠진 것: {why}'}),
});
const words=(key,vars={})=>STRINGS[chosenLanguage()][key].replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));
export const MAX_KEPT=8;

/** The two files of a results folder among the chosen ones, whatever their order, or a refusal in words. */
export function resultFiles(files){
 const list=[...files],one=end=>list.filter(f=>f.name.toLowerCase().endsWith(end)),[summary]=one('.json'),[fields]=one('.npz');
 if(list.length!==2||!summary||!fields)throw new Error(words('two'));
 return {summary,fields};
}
/** The body of /api/model3d/material/files. */
export const filesBody=({summary,fields})=>new Blob([`{"summary_bytes":${summary.size}}\n`,summary,fields]);

/** The kept materials of a tab. ctx: {upload(url, blob) → reply JSON, request(url, body) → reply JSON}. */
export function createKeptMaterials(ctx){
 const kept=[];
 return {
  list:()=>kept.slice(),
  /** Keep an answer of the server ({material, text, omitted, …}); the oldest goes beyond MAX_KEPT. */
  keep(answer){kept.push({name:'cell',...answer});if(kept.length>MAX_KEPT)kept.shift();},
  forget(i){kept.splice(i,1);},
  async fromFiles(files){this.keep(await ctx.upload('/api/model3d/material/files',filesBody(resultFiles(files))));},
  /** {doc, omitted}: the document with kept material i as `name`, and why its conductivity was left out, or null; the server refuses a name in use. */
  async added(doc,i,name){kept[i].name=name;return ctx.request('/api/model3d/material/add',{doc,name,material:kept[i].material});},
 };
}

/** The section of the Materials row. */
export function keptHtml(list,{esc,problem=''}){
 return `<section class="m3-kept" id="m3-kept" aria-labelledby="m3-kept-title"><h4 id="m3-kept-title">${esc(words('title'))}</h4><p class="muted">${esc(words('about'))}</p>`+
  `<label class="m3-kept-files">${esc(words('files'))} <input type="file" multiple accept=".json,.npz" data-m3-kept-files></label>`+
  (problem?`<p class="m3-refused" role="alert" id="m3-kept-problem">${esc(problem)}</p>`:'')+
  list.map((k,i)=>`<form class="m3-heat-add" data-m3-kept="${i}"><p class="m3-kept-source" translate="no">${esc(k.material.source)}</p>`+
   (k.omitted?`<p class="m3-kept-omitted" role="note">${esc(words('missing',{why:k.omitted}))}</p>`:'')+
   `<label>${esc(words('name'))} <input name="name" value="${esc(k.name)}" spellcheck="false" aria-label="${esc(words('name_of',{n:i+1}))}"></label><button type="submit">${esc(words('add'))}</button>`+
   `<button type="button" data-m3-kept-json="${i}">${esc(words('download'))}</button><button type="button" data-m3-kept-forget="${i}">${esc(words('forget'))}</button></form>`).join('')+
  (list.length?`<p class="muted">${esc(words('kept'))}</p>`:'')+`</section>`;
}

/**
 * Bind the section. page: {doc() → the open document, commit(next), notice(text), render(), problem(text), save(name, text)}.
 */
export function bindKept(host,kept,page){
 const files=host.querySelector('[data-m3-kept-files]');if(!files)return;
 const attempt=async work=>{try{page.problem('');const said=await work();if(said)page.notice(said);}catch(e){page.problem(e.message);}page.render();};
 files.addEventListener('change',()=>attempt(async()=>{await kept.fromFiles(files.files);return words('read');}));
 host.querySelectorAll('[data-m3-kept]').forEach(form=>form.addEventListener('submit',ev=>{ev.preventDefault();
  const name=form.elements.name.value.trim(),asked=page.doc();
  return attempt(async()=>{const {doc:next,omitted}=await kept.added(asked,+form.dataset.m3Kept,name);
   if(page.doc()!==asked)throw new Error(words('changed'));
   page.commit(next);return words('added',{name})+(omitted?' '+words('missing',{why:omitted}):'');});}));
 host.querySelectorAll('[data-m3-kept-json]').forEach(b=>{b.onclick=()=>page.save('material.json',kept.list()[+b.dataset.m3KeptJson].text+'\n');});
 host.querySelectorAll('[data-m3-kept-forget]').forEach(b=>{b.onclick=()=>{kept.forget(+b.dataset.m3KeptForget);page.problem('');page.render();};});
}
