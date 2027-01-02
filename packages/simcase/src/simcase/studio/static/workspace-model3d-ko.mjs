// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The Korean of the 3D page's physics modules for the page's language switch (workspace-cad-language.mjs): each
// module's STRINGS has an English and a Korean table with the same keys (K9); a text equal to an English entry is
// shown as its Korean entry. The CAD table (workspace-cad-ko.mjs) is asked first; this one fills what it does not have
// (the rows of Structure, Natural frequencies, Contact, Plasticity, Large deformation, the electromagnetic and
// acoustic kinds, conjugate heat and 3D flow, which read in English in Korean before).
import {STRINGS as WAVE} from './workspace-model3d-wave.mjs';
import {STRINGS as NONLINEAR} from './workspace-model3d-nonlinear.mjs';
import {STRINGS as STRUCTURE} from './workspace-model3d-structure.mjs';
import {STRINGS as CELLS} from './workspace-model3d-cells.mjs';
import {korean as cadKorean} from './workspace-cad-ko.mjs';
import {KOREAN as SWITCH_REFUSALS} from './workspace-model3d-switches.mjs';

const pairs=new Map();
for(const table of [WAVE,NONLINEAR,STRUCTURE,CELLS])
 for(const [key,english] of Object.entries(table.en)){
  const korean=table.ko[key];
  // a text with {placeholders} is a pattern, not a label; the first module to give a text keeps it
  if(typeof english==='string'&&typeof korean==='string'&&!/\{\w+\}/.test(english)&&!pairs.has(english.trim()))
   pairs.set(english.trim(),korean);
 }

// The notices of an edit that took mesh.controls entries along (workspace-model3d.mjs: deletedText, editField,
// removedLayerText, deletedSelectionText): a lead, then the sentences of the entries gone or kept.
const names=list=>list.replace(/,? and /g,', ');
const ALL='실행 취소로 모두 복원할 수 있습니다.';
const LEADS=[
 [/^(.+) is void now; Undo restores (?:both|them all)\.$/,(_,w)=>`${w}을(를) 빈 공간(void)으로 바꿨습니다. ${ALL}`],
 [/^(.+) is (.+) now; Undo restores (?:both|them all)\.$/,(_,w,m)=>`${w}의 재료를 ${m}(으)로 바꿨습니다. ${ALL}`],
 [/^(.+) removed; Undo restores (?:both|them all)\.$/,(_,w)=>`${w}을(를) 제거했습니다. ${ALL}`],
 [/^(.+) deleted, and the mesh sizes? (.+) that selected it; Undo restores (?:both|them all)\.$/,
  (_,n,sizes)=>`${n}을(를) 삭제했습니다. 그것을 고르는 메시 크기 ${names(sizes)}도 함께 삭제했습니다. ${ALL}`],
 [/^(.+) deleted; Undo restores both\.$/,(_,n)=>`${n}을(를) 삭제했습니다. ${ALL}`],
];
const TAILS=[
 [/ (?:The mesh control|The (\d+) mesh controls) that selected (.+?) went too: nothing of .+ is left\.$/,
  (_,n,list)=>` ${names(list)}을(를) 고르는 메시 제어 ${n??1}개도 삭제했습니다: ${names(list)}은(는) 더 남아 있지 않습니다.`],
 [/ (One|\d+) mesh controls? stays? for the other parts selected with .+\.$/,
  (_,n)=>` 메시 제어 ${n==='One'?1:n}개는 함께 고른 다른 부분에 남습니다.`],
];
/** The Korean of a notice of mesh controls taken along with an edit, or null when the text is not one. */
function controlsKorean(key){
 let head=key,tail='',peeled=false;
 for(let again=true;again;){again=false;
  for(const [re,ko] of TAILS){const m=re.exec(head);if(m){tail=ko(...m)+tail;head=head.slice(0,m.index);peeled=again=true;break;}}}
 for(const [re,ko] of LEADS){const m=re.exec(head);if(m)return ko(...m)+tail;}
 if(!peeled)return null;
 const lead=cadKorean(head);
 return lead===head?null:lead+tail;
}
// texts with names in them (the refusals of a physics switch): a pattern and the Korean of its match
const patterns=[...SWITCH_REFUSALS];

/** The Korean of a 3D page label, or null when the modules have none. */
export function model3dKorean(text){
 const key=String(text).trim();
 if(pairs.has(key))return String(text).replace(key,()=>pairs.get(key));
 for(const [pattern,korean] of patterns){const m=pattern.exec(key);if(m)return String(text).replace(key,()=>korean(...m));}
 const notice=controlsKorean(key);
 return notice===null?null:String(text).replace(key,()=>notice);
}
