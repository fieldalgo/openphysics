// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// How a page says that a run ended with something to check. A run that ended with warnings is finished, not
// "complete": its words say how many things there are to check, and nothing about it is drawn in the colour of
// success (class "check", workspace.css). The warnings themselves are workspace-warnings.mjs's.
// A kind takes this by calling it; the kinds that do not keep their own words.
import {chosenLanguage} from './workspace-warnings.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({complete:'Run {run} complete',one:'Run {run} finished — 1 thing to check',many:'Run {run} finished — {count} things to check',
  step_one:'Finished — 1 thing to check',step_many:'Finished — {count} things to check',above:'read it above the results',above_many:'read them above the results'}),
 ko:Object.freeze({complete:'해석 {run} 완료',one:'해석 {run} 끝남 — 확인할 것 1개',many:'해석 {run} 끝남 — 확인할 것 {count}개',
  step_one:'끝남 — 확인할 것 1개',step_many:'끝남 — 확인할 것 {count}개',above:'결과 위에 적혀 있습니다',above_many:'결과 위에 적혀 있습니다'}),
});
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));

/** How many warnings a run record holds. One that the document accepts still counts: it says what the result is. */
export const thingsToCheck=record=>Array.isArray(record?.warnings)?record.warnings.length:0;
/** "Run 2 finished — 1 thing to check: read it above the results." or "Run 2 complete." and `more` after it. */
export function finishedText(run,record,more='',language=chosenLanguage()){
 const W=STRINGS[language],count=thingsToCheck(record),tail=more?` ${more}`:'';
 if(!count)return `${fill(W.complete,{run})}.${tail}`;
 return `${fill(count===1?W.one:W.many,{run,count})}: ${count===1?W.above:W.above_many}.${tail}`;
}
/** The state of a run's progress list when it ended: {state: 'done'|'check', text: null or the last step's words}. */
export function finishedStep(record,language=chosenLanguage()){
 const W=STRINGS[language],count=thingsToCheck(record);
 return count?{state:'check',text:fill(count===1?W.step_one:W.step_many,{count})}:{state:'done',text:null};
}
