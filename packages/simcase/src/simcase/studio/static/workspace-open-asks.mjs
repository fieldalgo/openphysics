// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The question before a file takes the place of models of the project (the optical, heat or Joule heating model, the
// multiphysics model, the 3D model) of which edits, runs or results are in no file. The pages of their own ask for
// themselves (workspace-unsaved.mjs).

const plural=(n,word)=>`${n} ${word}${n===1?'':'s'}`;
const andList=items=>items.length<2?items.join(''):items.slice(0,-1).join(', ')+' and '+items.at(-1);
/** What a model holds that no file does, in words. result: a result that no file can hold. */
const parts={
 en:({runs=0,edited=false,result=false})=>andList([...(runs?[plural(runs,'run')]:[]),...(edited?['edits']:[]),...(result?['a result']:[])]),
 ko:({runs=0,edited=false,result=false})=>[...(runs?[`실행 ${runs}개`]:[]),...(edited?['고친 내용']:[]),...(result?['결과']:[])].join(', '),
};
/** A Korean name with its object particle: by its last syllable, both where that is no Hangul. */
export function withObject(name){const c=String(name).charCodeAt(String(name).length-1)-0xac00;return name+(c>=0&&c<11172?(c%28?'을':'를'):'을(를)');}
const WORDS={
 en:{replace:name=>`Replace ${name}?`,untitled:'Untitled project',stay:'Cancel',go:'Open without saving',
  project:list=>`In no file: ${andList(list)}. Save project first to keep ${list.length===1?'it':'them'}.`,saveProject:'Save project, then open',
  results:'A result of heat conduction or Joule heating goes into no file: compute it again from the model.',
  keptProject:'Kept the current project and its runs.'},
 ko:{replace:name=>`${withObject(name)} 바꿀까요?`,untitled:'이름 없는 프로젝트',stay:'취소',go:'저장하지 않고 열기',
  project:list=>`파일에 없는 것: ${list.join(', ')}. 남기려면 먼저 프로젝트를 저장하십시오.`,saveProject:'프로젝트를 저장하고 열기',
  results:'열전도와 줄 가열의 결과는 어느 파일에도 들어가지 않습니다. 모델에서 다시 계산하십시오.',
  keptProject:'지금 프로젝트와 실행 결과를 그대로 두었습니다.'},
};
const wordsOf=lang=>WORDS[lang]??WORDS.en;
export const keptProjectText=lang=>wordsOf(lang).keptProject;

/**
 * The question before a file replaces models of the project of which edits (or results no file can hold) are in no file.
 * models: [{title, runs, edited, result}]; null when nothing is at stake.
 */
export function replaceProjectQuestion({name=null,models=[],lang='en'}){
 const atStake=models.filter(m=>m.runs>0||m.edited||m.result);if(!atStake.length)return null;
 const w=wordsOf(lang),savable=atStake.filter(m=>m.runs>0||m.edited),lines=[];
 if(savable.length)lines.push(w.project(savable.map(m=>`${m.title} (${parts[lang]({runs:m.runs,edited:m.edited})})`)));
 if(atStake.some(m=>m.result))lines.push(w.results);
 return {title:w.replace(name||w.untitled),description:lines.join(' '),save:savable.length?{kind:'project',label:w.saveProject}:null,leave:w.go,stay:w.stay};
}
