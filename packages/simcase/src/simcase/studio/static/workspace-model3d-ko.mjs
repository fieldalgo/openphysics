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
const ONE='실행 취소로 복원할 수 있습니다.';
const undo=w=>w==='it'?ONE:ALL;
const LEADS=[
 [/^(.+) is void now; Undo restores (it|both|them all)\.$/,(_,w,u)=>`${w}을(를) 빈 공간(void)으로 바꿨습니다. ${undo(u)}`],
 [/^(.+) is (.+) now; Undo restores (it|both|them all)\.$/,(_,w,m,u)=>`${w}의 재료를 ${m}(으)로 바꿨습니다. ${undo(u)}`],
 [/^(.+) renamed (.+); Undo restores it\.$/,(_,w,t)=>`${w}의 이름을 ${t}(으)로 바꿨습니다. ${ONE}`],
 [/^(.+) removed; Undo restores (?:both|them all)\.$/,(_,w)=>`${w}을(를) 제거했습니다. ${ALL}`],
 [/^(.+) deleted, and the mesh sizes? (.+) that selected it; Undo restores (?:both|them all)\.$/,
  (_,n,sizes)=>`${n}을(를) 삭제했습니다. 그것을 고르는 메시 크기 ${names(sizes)}도 함께 삭제했습니다. ${ALL}`],
 [/^(.+) deleted; Undo restores both\.$/,(_,n)=>`${n}을(를) 삭제했습니다. ${ALL}`],
];
// a part of one sentence (no ". " in it): the tails are peeled from the end, one sentence each
const P='((?:(?!\\. ).)+?)';
const tail=(src)=>new RegExp(' '+src.replace(/@/g,P)+'$');
const TAILS=[
 [tail('@ of @ now also names? @, with the same values?: @ named @ together\\.'),
  (_,maps,from,to,_f,who)=>` ${names(maps)}의 ${from} 값을 ${to}에도 같은 값으로 주었습니다: ${from}은(는) ${who.replace(/^the layer (.+) and another region$/,'층 $1과(와) 다른 영역').replace(/^(.+) and another region$/,'$1과(와) 다른 영역')}을 함께 가리켰습니다.`],
 [tail('@ already had (?:a value|values) of @, kept as (?:it was|they were): @ does not take the values of @\\.'),
  (_,list,to)=>` ${names(list)}에는 이미 ${to}의 값이 있어 그대로 두었습니다: ${to}은(는) 이전 이름의 값을 받지 않습니다.`],
 [tail('@ still names? @, which no longer holds @: change (?:it|them) if @ belongs there\\.'),
  (_,list,from,to)=>` ${names(list)}은(는) 아직 ${from}을(를) 가리키며, ${from}에는 더 이상 ${to}이(가) 없습니다: ${to}이(가) 거기 속하면 바꾸십시오.`],
 [tail("@ of @ belongs? to @'s material and no longer reach(?:es)? the layer @, which is @ now\\."),
  (_,list,from,_m,layer,text)=>` ${names(list)}의 ${from} 값은 ${from}의 재료에 속하므로, 이제 ${text}인 층 ${layer}에는 닿지 않습니다.`],
 [tail('@ of @ no longer reach(?:es)? the layer @: a void layer takes none\\.'),
  (_,list,from,layer)=>` ${names(list)}의 ${from} 값은 이제 층 ${layer}에 닿지 않습니다: 빈 층은 받지 않습니다.`],
 [tail("@ of @ no longer reach(?:es)? the layer @: @ is another region's name, and giving it those values would change that region\\."),
  (_,list,from,layer,m)=>` ${names(list)}의 ${from} 값은 이제 층 ${layer}에 닿지 않습니다: ${m}은(는) 다른 영역의 이름이라, 그 값을 주면 그 영역이 바뀝니다.`],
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
