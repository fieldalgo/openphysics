// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 8: the import diagnostics of a STEP file from the worker's
// --step-list reply as it is today (protocol 8, cad_document_v7.md section 10). Each solid's row gains
// its shells, edges, vertices, surface kinds and merge candidates from the reply's measure, a status
// (importable, repaired on import, open), and the reader's warnings attached to it as worded notes in
// English and Korean with a severity. A warning this module does not know keeps the reader's English
// text, marked as such. Nothing here reads the file or calls the worker. The solid list of
// workspace-cad-import.mjs shows these rows. The stage 8 contract (v16) is expected to give warnings codes
// and to add per-face and per-edge findings; warningNote has a place for a coded warning, worded as the
// reader's text until the codes are fixed.
import {solidRows} from './workspace-cad-import.mjs';

/** Severities, most serious first: a note that blocks the import, one the import repairs, one to
 * check against the file, and information. */
export const SEVERITIES=Object.freeze(['blocks','repair','check','info']);

const num=x=>Number(x);
const fmt=(x,digits=6)=>Number.isFinite(x)?Number(x.toPrecision(digits)):null;

// The reader's warning texts that this prototype words (the worker's step.rs phrasing). Each gives
// the solid or part it is about and a note {kind, severity, en, ko, values}.
const PATTERNS=[
 {re:/^solid (?:'([^']*)'|#(\d+)): imported as (?:surfaces: the outer shell is not closed|an open body \(the shell is not closed\))$/,
  note:()=>({kind:'open_shell',severity:'blocks',
   en:'The shell does not close, so the solid has no inside and cannot become a body.',
   ko:'셸이 닫히지 않아 안쪽이 없으므로 바디가 될 수 없습니다.'})},
 {re:/^solid (?:'([^']*)'|#(\d+)): needs repair before it can be modelled: .*?(\d+) failed tests?/,
  note:m=>({kind:'needs_repair',severity:'repair',values:{failed:num(m[3])},
   en:`The kernel's check fails ${m[3]} test${m[3]==='1'?'':'s'}; the import snaps vertices and repairs gaps up to 0.001 mm, and is refused if the solid is still invalid.`,
   ko:`커널 검사 ${m[3]}개를 통과하지 못합니다. 가져올 때 꼭짓점을 맞추고 0.001 mm까지의 틈을 고치며, 그래도 유효하지 않으면 거절됩니다.`})},
 {re:/^solid (?:'([^']*)'|#(\d+)): (\d+) seam edges added to faces that wind around their surface$/,
  note:m=>({kind:'seams_added',severity:'info',values:{edges:num(m[3])},
   en:`${m[3]} seam edge${m[3]==='1'?'':'s'} added where faces wrap around a cylinder, cone or torus; the shape is unchanged.`,
   ko:`원기둥·원뿔·토러스를 감싸는 면에 이음 모서리 ${m[3]}개를 더했습니다. 형상은 그대로입니다.`})},
 {re:/^solid (?:'([^']*)'|#(\d+)): (\d+) faces? on a periodic surface with several bands split into one face per band$/,
  note:m=>({kind:'bands_split',severity:'info',values:{faces:num(m[3])},
   en:`${m[3]} face${m[3]==='1'?'':'s'} with several bands split into one face per band; face references count the bands.`,
   ko:`띠가 여럿인 면 ${m[3]}개를 띠마다 면 하나로 나눴습니다. 면 참조는 띠를 셉니다.`})},
 {re:/^part '([^']*)': the file states its (surface area|volume) as ([\d.e+-]+) (mm²|mm³); it imported as ([\d.e+-]+) (?:mm²|mm³) \(([\d.]+)% off\)$/,
  part:true,
  note:m=>{const area=m[2]==='surface area';return {kind:area?'stated_area':'stated_volume',severity:'check',
   values:{stated:num(m[3]),read:num(m[5]),percent:num(m[6]),unit:m[4]},
   en:`The file states its ${area?'area':'volume'} as ${fmt(num(m[3]))} ${m[4]}; the solids read measure ${fmt(num(m[5]))} ${m[4]} (${m[6]} % off).`,
   ko:`파일이 밝힌 ${area?'넓이':'부피'}는 ${fmt(num(m[3]))} ${m[4]}이고, 읽은 솔리드는 ${fmt(num(m[5]))} ${m[4]}입니다(${m[6]} % 차이).`};}},
];

// the coded kinds worded here (the kernel report's kinds; cad_document_v16, to be confirmed by the contract)
const OPEN={kind:'open_shell',severity:'blocks',en:'The shell does not close, so the solid has no inside and cannot become a body.',
 ko:'셸이 닫히지 않아 안쪽이 없으므로 바디가 될 수 없습니다.'};
const CODED={
 open_body:()=>({...OPEN}),
 imported_as_surfaces:()=>({...OPEN}),
 needs_repair:()=>({kind:'needs_repair',severity:'repair',
  en:"The kernel's check fails this solid; the import snaps vertices and repairs gaps up to 0.001 mm, and is refused if the solid is still invalid.",
  ko:'커널 검사가 이 솔리드를 통과시키지 않습니다. 가져올 때 꼭짓점을 맞추고 0.001 mm까지의 틈을 고치며, 그래도 유효하지 않으면 거절됩니다.'}),
 face_left_out:v=>Number.isFinite(v.faces)?{kind:'face_left_out',severity:'check',values:{faces:v.faces},
  en:`${v.faces} face${v.faces===1?'':'s'} of the file could not be read and ${v.faces===1?'was':'were'} left out.`,
  ko:`파일의 면 ${v.faces}개를 읽지 못해 뺐습니다.`}:null,
};

/** One reader warning as {solid: {name}|{item}|null, part: name|null, note}; an unknown text gives a
 * note of kind `reader` that keeps the text (in English, translate=no in the page). */
export function warningNote(text){
 // a coded warning, in the shape the worker track plans for the stage 8 contract: {code (the kernel
 // report's kind), item, part, paths, values: {faces, times}, message (the kernel's detail)}; an older
 // {solid} names the solid by item or name. The kinds whose meaning is fixed are worded here; the others
 // (and every figure that is only in the detail, such as a stated area) keep the reader's text.
 if(text&&typeof text==='object'){
  const by=text.item??text.solid;
  const solid=by===undefined||by===null?null:typeof by==='number'?{item:by}:{name:String(by)};
  const message=String(text.message??text.code??'');
  const worded=CODED[text.code]?.(text.values??{});
  const note=worded?{...worded,code:text.code,text:message}:{kind:'reader',code:text.code??null,severity:text.code==='file'?'check':'info',text:message,en:message,ko:message,verbatim:true};
  return {solid,part:solid?null:text.part??null,note};
 }
 for(const p of PATTERNS){
  const m=p.re.exec(text);
  if(!m)continue;
  const note=p.note(m);
  if(p.part)return {solid:null,part:m[1],note};
  return {solid:m[1]!==undefined?{name:m[1]}:{item:num(m[2])},part:null,note};
 }
 return {solid:null,part:null,note:{kind:'reader',severity:'info',text,en:text,ko:text,verbatim:true}};
}

const worst=notes=>SEVERITIES.find(s=>notes.some(n=>n.severity===s))??null;

/**
 * The diagnostic rows of a --step-list reply: solidRows' rows with
 * {shells, edges, vertices, surfaces ({kind: count}), mergeable (faces that share a surface with
 * another face: faces − merged faces), sheet (an open solid of one face), status ('ok' | 'repair' |
 * 'uncertain' (needs repair: the measure stays unreliable; never counted as repaired) | 'open' |
 * 'unmeasured'), severity, notes}, plus {file: notes about no solid, parts: {name: notes}}.
 * An open solid's volume is null (it has no inside), not 0.
 */
export function diagnoseReply(reply){
 const rows=solidRows(reply).map((r,i)=>{
  const s=reply.solids[i],m=s.measure??{};
  const surfaces={...(m.merged?.face_types??{})};
  const mergedFaces=m.merged?.faces;
  return {...r,shells:m.shells??null,edges:m.edges??null,vertices:m.vertices??null,surfaces,
   // stage 8b: the unit the solid was read in, where the worker knows it (IGES), and how its faces are named
   // `naming` (contract version 16 section 4.6): "de" or "translation"; a worker built before the key gave it
   // in `names` as a string, which a STEP listing uses for the product names (an array)
   unit:typeof s.unit==='string'?s.unit:null,naming:typeof s.naming==='string'?s.naming:typeof s.names==='string'?s.names:null,
   mergeable:Number.isFinite(mergedFaces)&&Number.isFinite(m.faces)?Math.max(0,m.faces-mergedFaces):null,
   // cad_document_v16.md section 4.5: a solid the kernel's check fails (needs_repair) is listed with
   // measure_reliable false; its volume and area are not shown and reach nothing else (a missing key: true)
   reliable:s.measure_reliable!==false,
   sheet:!r.closed&&r.faces===1,volume_mm3:r.closed&&s.measure_reliable!==false?r.volume_mm3:null,
   area_mm2:s.measure_reliable!==false?r.area_mm2:null,notes:[]};
 });
 const file=[],parts={};
 for(const text of reply?.warnings??[]){
  const w=warningNote(text);
  if(w.part!==null){
   const holders=rows.filter(r=>r.path.includes(w.part)||r.name===w.part);
   const note={...w.note};
   // a stated area that open sheets of the same part account for (the file counts the sheets)
   if(note.kind==='stated_area'){
    const sheets=holders.filter(r=>r.sheet&&Number.isFinite(r.area_mm2));
    const gap=note.values.stated-note.values.read,sheetArea=sheets.reduce((a,r)=>a+r.area_mm2,0);
    if(sheets.length&&Math.abs(gap-sheetArea)<=1e-6*Math.max(1,note.values.stated)){
     note.explained={sheets:sheets.map(r=>r.key),area_mm2:fmt(sheetArea)};
     note.severity='info';
     const ids=sheets.map(r=>`#${r.item}`).join(', ');
     note.en+=` The difference is the area of the open sheet${sheets.length>1?'s':''} ${ids} (${fmt(sheetArea)} mm²), which the file counts and the bodies leave out.`;
     note.ko+=` 차이는 열린 면 ${ids}의 넓이(${fmt(sheetArea)} mm²)로, 파일은 이를 세고 바디에서는 빠집니다.`;
    }
   }
   // listed once under its part, not on each of its solids
   (parts[w.part]??=[]).push(note);
   continue;
  }
  const row=w.solid&&rows.find(r=>w.solid.name!==undefined?r.name===w.solid.name:r.item===w.solid.item);
  if(row)row.notes.push(w.note);else file.push(w.note);
 }
 for(const r of rows){
  if(r.sheet)r.notes.push({kind:'sheet',severity:'info',en:'A single face, not a solid: often a construction or reference surface. Leave it out.',
   ko:'솔리드가 아닌 면 하나입니다. 흔히 작도·기준면이니 빼세요.'});
  // contract version 16 section 4.5: measure_reliable false is the same as a needs_repair warning on the
  // solid, so a worker that sends the warning without the key gets the same row
  if(r.notes.some(n=>n.kind==='needs_repair')){r.reliable=false;r.volume_mm3=null;r.area_mm2=null;}
  if(!r.reliable)r.notes.push({kind:'measure_unreliable',severity:'check',
   en:'The kernel\'s check fails this solid, so its volume and area are uncertain until it is repaired; Studio does not use them.',
   ko:'커널 검사가 이 솔리드를 통과시키지 않아, 수리하기 전에는 부피와 넓이가 불확실합니다. Studio는 이 값을 쓰지 않습니다.'});
  // an IGES body sewn from trimmed surfaces is named by the translation's numbers (cad_document_v16.md section 4.6)
  if(r.naming==='translation')r.notes.push({kind:'translation_names',severity:'info',
   en:'Sewn from trimmed surfaces: its faces are numbered by the kernel\'s translation, not by the file\'s entities, so a changed file may number them differently.',
   ko:'다듬은 곡면을 꿰매 만든 솔리드입니다. 면 번호는 파일의 항목이 아니라 커널 번역의 번호라, 파일이 바뀌면 번호가 달라질 수 있습니다.'});
  if(r.mergeable>0)r.notes.push({kind:'mergeable',severity:'info',values:{faces:r.mergeable},
   // a fact only: joining faces (merge_faces) is not in this version (cad_document_v16.md section 5.3)
   en:`${r.mergeable} face${r.mergeable===1?' lies':'s lie'} on one surface with a neighbour.`,
   ko:`면 ${r.mergeable}개가 이웃과 같은 곡면 위에 있습니다.`});
  r.notes.sort((a,b)=>SEVERITIES.indexOf(a.severity)-SEVERITIES.indexOf(b.severity));
  // a solid that needs repair (an unreliable measure) is never counted as repaired on import; "repaired"
  // names section 4.5's `repaired` issue (edges split at a pole, faces turned, gaps covered), whose note
  // kind is `repaired` once the structured issues are read
  r.status=!r.closed?'open':!r.measured?'unmeasured':!r.reliable?'uncertain':r.notes.some(n=>n.kind==='repaired')?'repair':'ok';
  r.severity=worst(r.notes);
 }
 return {rows,file,parts};
}

/** The counts of a diagnosis for the dialog's summary line. */
export function diagnosisSummary({rows}){
 const count=s=>rows.filter(r=>r.status===s).length;
 return {solids:rows.length,importable:rows.filter(r=>r.pickable).length,open:count('open'),repair:count('repair'),
  uncertain:count('uncertain'),
  sheets:rows.filter(r=>r.sheet).length,mergeable:rows.reduce((a,r)=>a+(r.mergeable??0),0)};
}

/** The summary line in both languages. */
export function summaryWords(s){
 const en=[`${s.solids} solid${s.solids===1?'':'s'}`,`${s.importable} can be imported`];
 const ko=[`솔리드 ${s.solids}개`,`가져올 수 있음 ${s.importable}개`];
 if(s.repair){en.push(`${s.repair} repaired on import`);ko.push(`가져올 때 복구 ${s.repair}개`);}
 if(s.uncertain){en.push(`${s.uncertain} ${s.uncertain===1?'needs':'need'} repair (measure uncertain)`);ko.push(`수리 필요(측정 불확실) ${s.uncertain}개`);}
 if(s.open){en.push(`${s.open} open (${s.sheets} single face${s.sheets===1?'':'s'})`);ko.push(`열림 ${s.open}개(면 하나짜리 ${s.sheets}개)`);}
 if(s.mergeable){en.push(`${s.mergeable} ${s.mergeable===1?'face':'faces'} on one surface with a neighbour`);ko.push(`이웃과 같은 곡면 위의 면 ${s.mergeable}개`);}
 return {en:en.join(' · '),ko:ko.join(' · ')};
}

/** The words of a row's status, a note's severity and a surface kind, [en, ko]; a status's symbol is
 * shown beside its word, never alone. */
export const STATUS_WORDS=Object.freeze({ok:['✓','Ready','가져올 수 있음'],repair:['⟳','Repaired on import','가져올 때 복구'],
 uncertain:['⚠','Needs repair (measure uncertain)','수리 필요(측정 불확실)'],
 open:['✕','Open shell','열린 셸'],unmeasured:['?','Not measured','측정 안 됨']});
export const SEVERITY_WORDS=Object.freeze({blocks:['Blocks','막음'],repair:['Repair','복구'],check:['Check','확인'],info:['Note','참고']});
const SURFACE_WORDS={plane:['plane','planes','평면'],cylinder:['cylinder','cylinders','원기둥'],cone:['cone','cones','원뿔'],
 sphere:['sphere','spheres','구'],torus:['torus','tori','토러스'],bspline:['B-spline','B-splines','B-스플라인'],other:['other','other','기타']};

/** A row's surface kinds as one line, {en, ko}, most faces first (then by name), or null when none are known. */
export function surfacesText(row){
 const kinds=Object.entries(row?.surfaces??{}).filter(([,n])=>n>0).sort((a,b)=>b[1]-a[1]||a[0].localeCompare(b[0]));
 if(!kinds.length)return null;
 const word=(k,n,i)=>(SURFACE_WORDS[k]??[k,k,k])[i===2?2:n===1?0:1];
 return {en:kinds.map(([k,n])=>`${n} ${word(k,n,0)}`).join(', '),ko:kinds.map(([k,n])=>`${word(k,n,2)} ${n}`).join(', ')};
}

/** The length unit the solids were read in, {en, ko}, when the worker knows it (IGES; STEP gives none):
 * one line for the dialog's facts when every solid has the same unit, else null (each row then says its own). */
export function unitLine({rows}){
 const units=[...new Set(rows.map(r=>r.unit).filter(u=>typeof u==='string'))];
 if(units.length!==1||rows.some(r=>r.unit===null))return null;
 return {en:`length unit read: ${units[0]}, shown in mm`,ko:`읽은 길이 단위: ${units[0]}, mm로 보임`};
}

/** A row's own unit line, {en, ko}, when the solids of a file were read in different units. */
export function rowUnit(row,{rows}){
 if(!row.unit||unitLine({rows}))return null;
 return {en:`read in ${row.unit}`,ko:`${row.unit}로 읽음`};
}
