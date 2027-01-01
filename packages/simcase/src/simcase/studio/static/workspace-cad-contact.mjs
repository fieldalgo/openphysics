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
