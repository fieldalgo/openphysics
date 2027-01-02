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

/** Whether bonded pairs `edges` ([x, y] each) join body a to body b. */
function joined(a,b,edges){
 const seen=new Set([a]),queue=[a];
 while(queue.length){const x=queue.shift();if(x===b)return true;
  for(const [p,q] of edges){const y=p===x?q:q===x?p:null;if(y!==null&&!seen.has(y)){seen.add(y);queue.push(y);}}}
 return false;
}

/**
 * A pair in contact [a, b] inside one group of bonded pairs `edges` ([x, y] each), or null: `group`, the bonded pairs
 * of that group in the order given (those the server's params.bonded name), and `cuts`, those of them that alone part
 * a from b when set to contact or separated (every chain of bonded pairs from a to b passes through each), in the
 * same order; none when a ring of them joins the two.
 */
export function sameGroup([a,b],edges){
 if(!joined(a,b,edges))return null;
 const group=edges.filter(([x,y])=>joined(a,x,edges)&&joined(a,y,edges));
 return {pair:[a,b],group,cuts:group.filter(e=>!joined(a,b,group.filter(f=>f!==e)))};
}

/**
 * The pairs in contact that a structural `study` would solve inside one group (cad_document_v17.md section 11.6: a
 * group is the bodies bonded pairs hold together), as sameGroup gives each. Only pairs and bonded pairs whose bodies
 * the study solves count (a body its `bodies` leave out takes no part, as the server counts them). The server
 * refuses such a run with CAD_STRUCTURE, reason `contact_same_group`, before meshing.
 */
export function sameGroupContacts(study,contact,bonded){
 if(study?.kind!=='structural')return [];
 const listed=Array.isArray(study?.bodies)?new Set(study.bodies):null,on=b=>!listed||listed.has(b);
 const edges=(bonded??[]).filter(([x,y])=>on(x)&&on(y));
 return (contact??[]).filter(([x,y])=>on(x)&&on(y)).map(p=>sameGroup(p,edges)).filter(Boolean);
}

/**
 * The words of a pair in contact inside one group, {en, ko}: `pair`, `group` and `cuts` as the page names them (a
 * pair's two bodies joined by ' · '); what to do names the bonded pairs that alone part the two bodies, or, with
 * none (a ring joins them), asks for enough of the group's; `before` for the note before a run, else the refusal's.
 */
export function sameGroupWords(pair,group,cuts,before=false){
 const list=group.join(', '),one=cuts.length===1,some=cuts.join(', ');
 const todo=cuts.length?{en:one?`Set the bonded pair ${some} to contact or separated`:`Set one of the bonded pairs ${some} to contact or separated`,
   ko:one?`접합 쌍 ${some}을(를) 접촉이나 분리로 두거나`:`접합 쌍 ${some} 가운데 하나를 접촉이나 분리로 두거나`}
  :{en:'Set enough of those bonded pairs to contact or separated that none of them still joins the two bodies',
   ko:'두 바디를 잇는 접합 쌍이 남지 않도록 그 가운데 여럿을 접촉이나 분리로 두거나'};
 return {en:`${before?'This study is refused when it runs: the pair':'The pair'} ${pair} is in contact, but bonded pairs also hold its two bodies in one group (${list}). Contact is solved between such groups, not inside one. ${todo.en}, or set the pair ${pair} to bonded.`,
  ko:`${before?'이 스터디는 실행하면 거부됩니다. ':''}접촉 쌍(${pair})의 두 바디는 접합 쌍(${list})으로 한 그룹에 묶여 있습니다. 접촉은 이렇게 묶인 그룹 사이에서 풀고, 한 그룹 안에서는 풀지 않습니다. ${todo.ko}, ${pair}을(를) 접합으로 두세요.`};
}

/**
 * The note before a run of `study` (or of the steady heat run, study null) on the pairs in contact it solves
 * (section 11.4), [{key, warn, pairs, en, ko}], or []: a pair with a body the study's `bodies` leave out is not
 * solved (its face is free, version 16 section 18.2), so it is not named. `name(body)` gives a body's name as the
 * page shows it. A structural study solves the contact at either element order and needs no note, but for a pair
 * inside one group (`bonded`, the touching pairs left bonded), which it is refused for.
 */
export function contactNotes(study,pairs,name=b=>String(b),bonded=[]){
 const kind=study?.kind??'steady_heat';
 // a structural study solves its pairs in contact at either order, but not one inside a group: refused before meshing
 if(kind==='structural'){
  const shown=p=>p.map(name).join(' · ');
  return sameGroupContacts(study,pairs,bonded).map(g=>({key:'contact_same_group',warn:true,pairs:[g.pair],
   ...sameGroupWords(shown(g.pair),g.group.map(shown),g.cuts.map(shown),true)}));
 }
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
 // version 17 section 17.5: a buckling study refuses a pair in contact it solves, as a thermo-structural one
 if(kind==='buckling')return note('contact_kind',true,
  `This buckling study solves ${them.en}, and the run is refused: buckling with contact is not in this version. Treating the pair as separated would be wrong here, as a part held only by pressing on another would lose that hold. Set the pair to bonded or separated for this study, or leave one of its bodies out under Bodies solved.`,
  `이 좌굴 스터디는 ${them.ko}을 풀므로 실행이 거부됩니다. 접촉이 있는 좌굴은 이 버전에 없습니다. 그 쌍을 분리로 다루면 다른 바디를 눌러서만 붙들린 부품이 그 붙듦을 잃으므로 여기서는 맞지 않습니다. 이 스터디에서는 그 쌍을 접합이나 분리로 두거나, 푸는 바디에서 한 바디를 빼세요.`);
 if(kind==='thermo_structural')return note('contact_kind',true,
  `This thermo-structural study solves ${them.en}, and the run is refused: contact is not solved together with heat and stress in this version, and treating the pair as separated would let the heated bodies pass through each other. Set the pair to bonded or separated for this study, or leave one of its bodies out under Bodies solved.`,
  `이 열-구조 스터디는 ${them.ko}을 풀므로 실행이 거부됩니다. 이 버전에서는 접촉을 열, 응력과 함께 풀지 않으며, 그 쌍을 분리로 다루면 데워진 바디가 서로를 지나갈 수 있기 때문입니다. 이 스터디에서는 그 쌍을 접합이나 분리로 두거나, 푸는 바디에서 한 바디를 빼세요.`);
 return [];
}

/**
 * The pairs in contact of a structural record's structure values (section 11.8), in the record's order:
 * [{tag, first, second, force_n, normal_force_n, area_mm2, paired_area_mm2, max_pressure_pa, max_gap_mm, pressing, vertices}];
 * `first` is the body the pressure is taken on (the entry's first) and `force_n` the contact force on it. Empty for a
 * record without contacts.
 */
export function contactRows(values){
 return Object.entries(values?.contacts??{}).map(([tag,x])=>{
  const pair=tag.replace(/^~/,'').split('|'),first=x.slave,second=pair.find(b=>b!==first)??pair[1];
  return {tag,first,second,force_n:x.force_n,normal_force_n:x.normal_force_n,area_mm2:x.area_mm2,paired_area_mm2:x.paired_area_mm2,
   max_pressure_pa:x.max_pressure_pa,max_gap_mm:x.max_gap_mm,pressing:x.pressing_vertices,vertices:x.vertices};
 });
}

/**
 * The words of a contact warning (section 11.9) for a user, {en, ko}, by its code; null for another code. With
 * `params` of W-CONTACT-FACETS ({pair, faces}) the words begin with the pair and its faces, `name(body)` naming a body
 * as the page does.
 */
export function contactWarningWords(code,params=null,name=b=>String(b)){
 const words=contactWarningText(code);
 if(!words||code!=='W-CONTACT-FACETS'||typeof params?.pair!=='string')return words;
 // the pair as the table names it, its first body first: the faces are that body's
 const two=params.pair.replace(/^~/,'').split('|'),first=String(params.faces?.[0]??'').split('/')[0];
 const pair=(two.includes(first)?[first,two.find(b=>b!==first)??first]:two).map(name).join(' · '),faces=(params.faces??[]).join(', ');
 const one=(params.faces??[]).length===1;
 return {en:`Pair ${pair}${faces?`, ${one?'face':'faces'} ${faces}`:''}: ${words.en}`,ko:`쌍 ${pair}${faces?`, 면 ${faces}`:''}: ${words.ko}`};
}
function contactWarningText(code){
 return {
  'W-CONTACT-COARSE':{en:'A pressing area is small against the element size, so the contact force itself may be off. Give the touching faces a smaller mesh size and run again.',
   ko:'누르는 면적이 요소 크기에 비해 작아 접촉력 자체가 틀릴 수 있습니다. 맞닿은 면의 메시 크기를 줄여 다시 실행하세요.'},
  'W-CONTACT-PRESSURE':{en:'The contact force is within about 5 %, but the largest contact pressure is not right at this mesh. For the pressure, give the touching faces a smaller mesh size.',
   ko:'접촉력은 약 5 % 안에서 맞지만, 이 메시에서 최대 접촉 압력은 맞지 않습니다. 압력을 보려면 맞닿은 면의 메시 크기를 줄이세요.'},
  'W-CONTACT-P1-CURVED':{en:'A contact on a curved face solved at first order: its total force and area can be trusted, its pressures are rough. Solve at second order for the pressure.',
   ko:'휘어진 면의 접촉을 1차로 풀었습니다. 전체 힘과 면적은 믿을 수 있지만 압력은 거칩니다. 압력은 2차로 푸세요.'},
  // a curved touching face (free-form, or with mesh points off its CAD surface) solved at order 2 with straight
  // elements takes its triangles' directions: 5 to 34 % off in the largest pressure as measured
  'W-CONTACT-FACETS':{en:"A curved touching face (a free-form one, or one whose mesh points are off its CAD surface) was solved at second order with straight elements, along its triangles' directions: the contact force is within a few per cent, but the largest pressure can be well off (5 to 34 % in the cases measured). Solve at second order with curved edges to fix it.",
   ko:'휘어진 맞닿은 면(자유 곡면이거나 메시 점이 CAD 면에서 벗어난 면)을 직선 요소의 2차로 풀어 삼각형의 방향을 따랐습니다. 접촉력은 몇 % 안에서 맞지만 최대 압력은 크게 틀릴 수 있습니다(잰 경우에서 5~34 %). 휘어진 모서리의 2차로 풀면 바로잡힙니다.'},
 }[code]??null;
}

/** What the largest contact pressure is, under the table (section 11.8), {en, ko}. */
export const MAX_PRESSURE_NOTE={en:'The largest pressure is read at one vertex. Along the edge of a contact it is more the force of a thin strip than a pressure, and it changes with the mesh: the force and the pressing area are the measures to trust.',
 ko:'최대 압력은 한 꼭짓점에서 읽은 값입니다. 접촉의 가장자리에서는 압력이라기보다 가는 띠의 힘에 가깝고 메시에 따라 달라지므로, 믿을 값은 힘과 누르는 면적입니다.'};

/**
 * Whether a pair's largest gap is a gap at all (section 11.6): a point touches while its gap is at most 1e-9 of the
 * largest displacement, so a largest gap at or below that is rounding and the pair stayed closed. `largest_mm` is the
 * largest displacement of the bodies, in mm.
 */
export const stayedClosed=(gap_mm,largest_mm)=>Number.isFinite(gap_mm)&&gap_mm<=1e-9*Math.max(0,Number(largest_mm)||0);
/** The words of a pair that stayed closed, in the gap's cell. */
export const CLOSED_WORDS={en:'0 (stays closed)',ko:'0 (닫힌 채)'};

/**
 * The words of each W-SEPARATED-COARSE of a run (cad_document_v17.md section 16), [{pair, share, en, ko}], in the
 * record's order: on that share of a separated pair's touching area the mesh is too coarse to show the two bodies apart,
 * and what to do. `name(body)` names a body as the page does. [] for a run without one.
 */
export function separatedCoarseWords(record,name=b=>String(b)){
 const list=Array.isArray(record?.values?.warnings)?record.values.warnings:[];
 return list.filter(w=>w?.code==='W-SEPARATED-COARSE'&&typeof w.params?.pair==='string'&&Number.isFinite(w.params?.share)).map(w=>{
  const pair=w.params.pair.replace(/^~/,'').split('|').map(name).join(' · ');
  // three significant digits: a share just over the 10 % limit (0.1034) is said as 10.3 %, not 10 %
  const pct=Number((w.params.share*100).toPrecision(3));
  return {pair:w.params.pair,share:w.params.share,
   en:`The separated pair ${pair}: on ${pct} % of its touching area the mesh is too coarse to show the two bodies apart, so there they are not apart in this run. Give the touching faces a smaller mesh size and run again.`,
   ko:`분리 쌍 ${pair}: 맞닿은 면적 가운데 ${pct} %에서 메시가 너무 거칠어 두 바디를 떼어 놓지 못하므로, 이 실행에서 그곳의 두 바디는 떨어져 있지 않습니다. 맞닿은 면의 메시 크기를 줄여 다시 실행하세요.`};
 });
}
