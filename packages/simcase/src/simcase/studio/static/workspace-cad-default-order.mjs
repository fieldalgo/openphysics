// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The element order a new structural study starts with (cad_document_v16.md section 29). Studio writes element_order 2 at
// birth and remembers, in the page only, that nobody has chosen it yet; the first estimate of the study, by Estimate size
// or before its first run, chooses once: order 2 stays where it fits, and where order 2 is refused for a limit or a time
// over the run's limit while order 1 fits, the study becomes first order by one edit of its own. After that, or once the
// page is reloaded, the document opened again or restored, the order is the user's and is never changed silently. The
// document never says "automatic".

import {cadLabel} from './workspace-cad-history.mjs';

/** Version 16 section 29.1: the fields a new study of `kind` starts with on `doc`: element_order 2 for a structural study
 * on a part document of version 16, nothing otherwise (thermo-structural, an assembly, an earlier version). */
export function bornOrder(doc,kind){
 // version 17 section 3: a modes study starts at second order by the same rule
 // and a buckling study (version 17 section 16.10, decision 1); it is never set to first order by the first estimate
 return (kind==='structural'||kind==='modes'||kind==='buckling')&&doc?.version>=16&&doc?.kind!=='assembly'?{element_order:2}:{};
}

const n=x=>Number(x).toLocaleString('en-US',{maximumFractionDigits:0}),nk=x=>Number(x).toLocaleString('ko-KR',{maximumFractionDigits:0});
const has=x=>Number.isFinite(x);

/**
 * Version 16 section 29.2: what the first estimate chooses, from estimateCadRun's answer for a structural study at
 * order 2 ({refusal?, answer?, warning?, first?}): {order: 2} where order 2 fits (no refusal and no time over the limit);
 * {order: 1, reason} where order 2 is refused with CAD_MESH_LIMIT or CAD_ELEMENT_ORDER, or its time is over the limit,
 * and order 1 is not refused; null where nothing is chosen (both refused, another refusal, or no answer). `reason`:
 * {key: 'elements' | 'unknowns' | 'memory' | 'time' | 'study', params}.
 */
export function orderChoice(r){
 if(!r)return null;
 const ref=r.refusal,over=!ref&&r.warning?.key==='time_over_limit';
 if(!ref&&!over)return r.answer?{order:2}:null;
 const limit=ref?.code==='CAD_MESH_LIMIT'||ref?.code==='CAD_ELEMENT_ORDER';
 if(!over&&!limit)return null;
 if(!r.first||r.first.refusal||!r.first.answer)return null;
 if(over)return {order:1,reason:{key:'time',params:r.warning.params??{}}};
 if(ref.code==='CAD_ELEMENT_ORDER')return {order:1,reason:{key:'study',params:ref.params??{},words:r.words??null}};
 const key={unknowns:'unknowns',memory:'memory'}[ref.params?.reason]??'elements';
 return {order:1,reason:{key,params:ref.params??{}}};
}

/** The line of a study not chosen yet (section 29.2, item 1). */
export const PENDING_ORDER_TEXT=Object.freeze({en:'Second order, if it fits: the first estimate, or the first run, chooses.',ko:'맞으면 2차: 첫 추정이나 첫 실행이 정합니다.'});

/** Section 29.2: the words of a study set to first order, naming which of the five reasons it was with the figures, and
 * that first-order results can be much too stiff in bending. {en, ko}. No measured share of the difference is said. */
export function firstOrderReasonText(reason,kind='structural'){
 const p=reason?.params??{};
 const why={
  elements:has(p.estimate)&&has(p.limit)?[`at second order the mesh would have about ${n(p.estimate)} tetrahedra, more than the ${n(p.limit)} it may have`,`2차로는 메시의 사면체가 약 ${nk(p.estimate)}개로 한도 ${nk(p.limit)}개를 넘습니다`]
   :['at second order the mesh would have more tetrahedra than it may have','2차로는 메시의 사면체가 한도를 넘습니다'],
  unknowns:has(p.estimate)&&has(p.limit)?[`second-order elements would need about ${n(p.estimate)} unknowns, more than the ${n(p.limit)} the solver takes`,`2차 요소로는 미지수가 약 ${nk(p.estimate)}개로 풀이기가 받는 ${nk(p.limit)}개를 넘습니다`]
   :['second-order elements would need more unknowns than the solver takes','2차 요소로는 미지수가 풀이기가 받는 수를 넘습니다'],
  memory:has(p.estimate)&&has(p.limit)?[`at second order the run would need about ${n(p.estimate)} MB, more than the ${n(p.limit)} MB limit`,`2차로는 실행에 메모리가 약 ${nk(p.estimate)} MB 들어 한도 ${nk(p.limit)} MB를 넘습니다`]
   :['at second order the run would need more memory than the limit','2차로는 실행에 메모리가 한도보다 많이 듭니다'],
  time:has(p.time_s)&&has(p.limit_s)?[`at second order the run would take about ${n(p.time_s)} s, over the ${n(p.limit_s)} s at which a run is stopped`,`2차로는 실행이 약 ${nk(p.time_s)}초 걸려, 실행을 멈추는 ${nk(p.limit_s)}초를 넘습니다`]
   :['at second order the run would take longer than a run may','2차로는 실행이 한도 시간보다 오래 걸립니다'],
  study:['this study cannot be solved at second order','이 스터디는 2차로 풀 수 없습니다'],
 }[reason?.key]??['second order does not fit','2차가 맞지 않습니다'];
 // version 17 section 3: in a modes study the same stiffness puts the frequencies too high
 const tail=kind==='modes'?['First-order elements are much too stiff in bending, so their frequencies can be far too high.','1차 요소는 굽힘에서 크게 뻣뻣하므로, 진동수가 크게 높게 나올 수 있습니다.']
  :['First-order results can be much too stiff in bending, and their stresses too low.','1차 결과는 굽힘에서 크게 뻣뻣할 수 있고, 응력이 낮게 나올 수 있습니다.'];
 const extra=reason?.key==='study'&&reason.words?[` (${reason.words.en.replace(/\.$/,'')})`,`(${reason.words.ko.replace(/\.$/,'')})`]:['',''];
 return {en:`Set to first order: ${why[0]}${extra[0]}. ${tail[0]}`,ko:`1차로 정했습니다: ${why[1]}${extra[1]}. ${tail[1]}`};
}

const SHORT={elements:['second order over the element limit','2차가 요소 한도를 넘음'],unknowns:["second order over the unknowns' limit",'2차가 미지수 한도를 넘음'],
 memory:['second order over the memory limit','2차가 메모리 한도를 넘음'],time:['second order over the time limit','2차가 시간 한도를 넘음'],study:['second order cannot solve it','2차로 풀 수 없음']};
/** The Undo label of the edit that sets a study to first order at the first estimate (its own history step). */
export function firstOrderLabel(study,reason){
 const [en,ko]=SHORT[reason?.key]??['second order does not fit','2차가 맞지 않음'];
 return cadLabel(`Study ${study.name} at first order (${en})`,`스터디 ${study.name}을(를) 1차로 (${ko})`);
}

/**
 * Section 29.2 item 3: a kind change of a study not chosen yet starts it anew. The order fields to add to the edit:
 * thermo_structural drops the key ({element_order: 1}, which removes it), structural writes 2; any other kind takes no
 * element order (editStudy drops it). Null for a kind change after the choice (the order is kept, section 15.1).
 */
export function kindChangeOrder(doc,kind,pending){
 if(!pending)return null;
 if(kind==='thermo_structural')return {element_order:1};
 if(kind==='structural'||kind==='modes'||kind==='buckling')return bornOrder(doc,kind).element_order===2?{element_order:2}:{element_order:1};
 return null;
}
