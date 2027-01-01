// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Frictionless contact between bodies (cad_document_v17.md section 11), Studio's part: the state in the list of
// touching bodies, how each study kind treats a pair in contact before a run, the contact results of a structural
// run and the words of its refusals and warnings. Dependency-free, so that the node tests read it as the page does.
// The words are for a user: the first body of an entry is the side the pressure is taken on, but no word for it is
// shown; a body is named as the rest of Studio names it.

/** The first version with the state `contact` (section 11.2); the schema holds the same constant. */
export const CONTACT_SINCE=17;

/**
 * The states offered for a pair of touching bodies, in the list's order, with their words, {value, en, ko}. The words
 * of `bonded` and `separated` are those the list has always had; `contact` is added from version 17 only.
 */
export function interfaceStateOptions(version){
 const out=[{value:'bonded',en:'bonded: heat passes',ko:'접합: 열이 통함'},{value:'separated',en:'separated: no heat passes',ko:'분리: 열이 통하지 않음'}];
 if(version>=CONTACT_SINCE)out.push({value:'contact',en:'contact: they press, slide and may part; heat passes',ko:'접촉: 누르고 미끄러지며 떨어질 수 있음, 열이 통함'});
 return out;
}

/** The Undo label of setting a pair's state, {en, ko}: what the state is, for each of the three. */
export function interfaceLabelWords([a,b],state){
 if(state==='contact')return {en:`Put ${a} and ${b} in contact`,ko:`${a}·${b} 접촉`};
 return state==='separated'?{en:`Separate ${a} and ${b}`,ko:`${a}·${b} 분리`}:{en:`Bond ${a} and ${b}`,ko:`${a}·${b} 접합`};
}

/** The words of an entry whose bodies do not touch now, {en, ko}: its state, and that it has no effect. */
export function notTouchingWords(state){
 return state==='contact'?{en:'in contact; the bodies do not touch now, so this has no effect.',ko:'접촉. 지금은 맞닿지 않아 효과가 없습니다.'}
  :{en:'separated; the bodies do not touch now, so this has no effect.',ko:'분리. 지금은 맞닿지 않아 효과가 없습니다.'};
}

/**
 * The note before a run of `study` (or of the steady heat run, study null) on the pairs in contact it solves
 * (section 11.4), [{key, warn, pairs, en, ko}], or []: a pair with a body the study's `bodies` leave out is not
 * solved (its face is free, version 16 section 18.2), so it is not named. `name(body)` gives a body's name as the
 * page shows it. A structural run is refused with contact_not_built until the server's contact solve is built, and
 * the note says so; its words change when the solve lands.
 */
export function contactNotes(study,pairs,name=b=>String(b)){
 const kind=study?.kind??'steady_heat';
 const listed=Array.isArray(study?.bodies)?new Set(study.bodies):null;
 const solved=(pairs??[]).filter(([a,b])=>!listed||(listed.has(a)&&listed.has(b)));
 if(!solved.length)return [];
 const list=solved.map(p=>p.map(name).join(' · ')).join(', ');
 const one=solved.length===1;
 const them={en:one?`the pair in contact (${list})`:`the pairs in contact (${list})`,ko:`접촉 쌍(${list})`};
 const note=(key,warn,en,ko)=>[{key,warn,pairs:solved,en,ko}];
 if(kind==='steady_heat'||kind==='transient_heat')return note('contact_heat',false,
  `Heat passes across ${them.en} as across a bonded pair. The contact's own resistance is not counted: the whole touching area conducts, also where a load would part the bodies.`,
  `열은 ${them.ko}을 접합 쌍처럼 지나갑니다. 접촉 자체의 저항은 셈하지 않으므로, 하중이 바디를 떼어 놓을 곳까지 맞닿은 면 전체가 열을 전합니다.`);
 if(kind==='electric')return note('contact_current',false,
  `Current passes across ${them.en} as across a bonded pair. The contact's own resistance is not counted: the whole touching area conducts.`,
  `전류는 ${them.ko}을 접합 쌍처럼 지나갑니다. 접촉 자체의 저항은 셈하지 않으므로 맞닿은 면 전체가 전류를 전합니다.`);
 if(kind==='joule')return note('contact_current',false,
  `Heat and current pass across ${them.en} as across a bonded pair. The contact's own resistance is not counted: the whole touching area conducts.`,
  `열과 전류는 ${them.ko}을 접합 쌍처럼 지나갑니다. 접촉 자체의 저항은 셈하지 않으므로 맞닿은 면 전체가 전합니다.`);
 if(kind==='modes')return note('contact_modes',false,
  `Natural frequencies treat ${them.en} as separated: the two sides vibrate freely, also through each other, and each side needs its own support. A contact that nothing presses opens in any vibration, so it has no frequencies of its own.`,
  `고유 진동수는 ${them.ko}을 분리로 다룹니다. 두 쪽은 서로를 지나서까지 자유롭게 진동하며, 각 쪽에 지지가 따로 있어야 합니다. 아무것도 누르지 않는 접촉은 어떤 진동에도 열리므로 그 자체의 진동수가 없습니다.`);
 if(kind==='thermo_structural')return note('contact_kind',true,
  `This thermo-structural study solves ${them.en}, and the run is refused: contact is not solved together with heat and stress in this version, and treating the pair as separated would let the heated bodies pass through each other. Set the pair to bonded or separated for this study, or leave one of its bodies out under Bodies solved.`,
  `이 열-구조 스터디는 ${them.ko}을 풀므로 실행이 거부됩니다. 이 버전에서는 접촉을 열, 응력과 함께 풀지 않으며, 그 쌍을 분리로 다루면 데워진 바디가 서로를 지나갈 수 있기 때문입니다. 이 스터디에서는 그 쌍을 접합이나 분리로 두거나, 푸는 바디에서 한 바디를 빼세요.`);
 if(kind==='structural')return note('contact_structural',true,
  `In this study the bodies of ${them.en} press on each other, slide without friction and may part. The contact solve is not in this server yet, so a run of this study is refused until it is; set the pair to bonded or separated for now.`,
  `이 스터디에서 ${them.ko}의 바디는 서로 누르고, 마찰 없이 미끄러지며, 떨어질 수 있습니다. 접촉 풀이가 아직 이 서버에 없으므로 그때까지 이 스터디의 실행은 거부됩니다. 지금은 그 쌍을 접합이나 분리로 두세요.`);
 return [];
}
