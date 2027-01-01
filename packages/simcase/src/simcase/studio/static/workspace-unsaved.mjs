// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What a page of its own (transient magnetics, plates and shells, 2D physics, particles and rays) holds that no file does: the question
// before another document takes its place, and what Save says when the page has a refusal. The 3D frames page asks
// in its own words (workspace-frame-view.mjs) and takes only the latter from here.

const WORDS={
 en:{edits:(t)=>`${t} has changes that no file holds. Opening another document removes them. Open it?`,
  runs:(t,n)=>`${t} has ${n===1?'a run':`${n} runs`} that no file holds. Opening another document removes ${n===1?'it':'them'}. Open it?`,
  both:(t,n)=>`${t} has ${n===1?'a run':`${n} runs`} and changes that no file holds. Opening another document removes them. Open it?`,
  kept:t=>`${t} is kept as it is.`,refused:(file,why)=>`Saved ${file}. The model in it does not run as it is: ${why}`},
 ko:{edits:(t)=>`${t}: 파일로 저장하지 않은 고침이 있습니다. 다른 문서를 열면 없어집니다. 열까요?`,
  runs:(t,n)=>`${t}: 파일로 저장하지 않은 실행이 ${n}개 있습니다. 다른 문서를 열면 없어집니다. 열까요?`,
  both:(t,n)=>`${t}: 파일로 저장하지 않은 실행 ${n}개와 고침이 있습니다. 다른 문서를 열면 없어집니다. 열까요?`,
  kept:t=>`${t}: 그대로 두었습니다.`,refused:(file,why)=>`${file} 파일을 저장했습니다. 이 모형은 이대로는 실행되지 않습니다: ${why}`}};
const words=()=>WORDS[globalThis.document?.documentElement?.lang==='ko'?'ko':'en'];

/** What Save says of a file whose document the page shows a refusal of; null when it has none ({detail, path, code};
 * soft: the document is right, only too large to run here). */
export const savedRefused=(file,refusal,why=refusal?.detail)=>refusal&&!refusal.soft&&(refusal.path||refusal.code)?words().refused(file,why):null;

/**
 * What of a page no file holds. text(): its document as text, or null; records(): its runs; typed(): whether a value is
 * typed and not applied; title(): its name; say(words): shows them.
 */
export function unsavedWork({text,records,typed,title,say}){
 let written=null,held=new Set();
 const runs=()=>records().filter(r=>!held.has(r)).length,edited=()=>text()!==written||typed();
 return {
  /** another document, with the runs of its file, is shown; recovered: from this browser, so no file is known to hold it */
  opened({recovered=false}={}){written=recovered?null:text();held=new Set(recovered?[]:records());},
  /** a file with the document, and with the runs unless ``runs`` is false, was written */
  saved({runs:withRuns=true}={}){written=text();if(withRuns)held=new Set(records());},
  any:()=>text()!==null&&(runs()>0||edited()),runs,
  /** what no file holds of the shown document, to give back to it when it is brought back (restore) */
  keep:()=>({written,held:new Set(held)}),restore(k){written=k.written;held=new Set(k.held);},
  /** the same without what is only typed: what a copy in the browser can keep */
  keeps:()=>text()!==null&&(runs()>0||text()!==written),
  /** Asked before another document takes the place of runs or changes that no file holds; false: this one stays. */
  mayReplace(){
   const n=runs(),w=words();if(text()===null||(!n&&!edited()))return true;
   if(globalThis.confirm((n?edited()?w.both:w.runs:w.edits)(title(),n)))return true;
   say(w.kept(title()));return false;
  },
 };
}
