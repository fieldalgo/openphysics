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
import {acceptableWords,listingAcceptable} from './workspace-cad-accept.mjs';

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
   en:`The CAD kernel's check fails ${m[3]} test${m[3]==='1'?'':'s'}. Imported as it is, the import first moves corners onto their edges and closes gaps up to 0.001 mm, and is refused if the solid still fails; a repair offered beside it goes further and says what it changes.`,
   ko:`CAD 커널 검사 ${m[3]}개를 통과하지 못합니다. 그대로 가져오면 먼저 꼭짓점을 모서리 위로 옮기고 0.001 mm까지의 틈을 닫으며, 그래도 통과하지 못하면 거절됩니다. 옆에 권하는 수리는 그보다 더 고치며 무엇을 바꾸는지 말합니다.`})},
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

// contract version 16 section 4.5: the codes of the listing's `issues`, the kernel's issue kinds on the pin.
// Each is worded from its code and values; the kernel's `message` is kept beside it (note.text). A code a
// later kernel adds is shown by its message.
const OPEN={kind:'open_shell',severity:'blocks',en:'The shell does not close, so the solid has no inside and cannot become a body.',
 ko:'셸이 닫히지 않아 안쪽이 없으므로 바디가 될 수 없습니다.'};
const plural=(n,one,many)=>n===1?one:many;
const CODED={
 not_imported:()=>({kind:'not_imported',severity:'blocks',
  en:'This part could not be read from the file and is not in the model.',ko:'이 부품은 파일에서 읽지 못해 모델에 없습니다.'}),
 refused:()=>({kind:'refused',severity:'blocks',
  en:"The CAD kernel refuses this part's geometry, so it is not in the model; the reader's reason is given with it.",
  ko:'CAD 커널이 이 부품의 형상을 받지 않아 모델에 없습니다. 읽기가 밝힌 이유를 함께 보입니다.'}),
 // worded on the row from the solid's open_kind (section 4.4), not from these codes
 open_body:()=>({...OPEN}),
 imported_as_surfaces:()=>({...OPEN}),
 needs_repair:()=>({kind:'needs_repair',severity:'repair',
  en:"The CAD kernel's check fails this solid. Imported as it is, the import first moves corners onto their edges and closes gaps up to 0.001 mm, and is refused if the solid still fails; a repair offered beside it goes further and says what it changes.",
  ko:'CAD 커널 검사가 이 솔리드를 통과시키지 않습니다. 그대로 가져오면 먼저 꼭짓점을 모서리 위로 옮기고 0.001 mm까지의 틈을 닫으며, 그래도 통과하지 못하면 거절됩니다. 옆에 권하는 수리는 그보다 더 고치며 무엇을 바꾸는지 말합니다.'}),
 face_left_out:v=>Number.isFinite(v.faces)?{kind:'face_left_out',severity:'check',values:{faces:v.faces},
  en:`${v.faces} face${v.faces===1?'':'s'} of the file could not be read and ${v.faces===1?'was':'were'} left out.`,
  ko:`파일의 면 ${v.faces}개를 읽지 못해 뺐습니다.`}
  :{kind:'face_left_out',severity:'check',en:'A face of the file could not be read or made and was left out.',ko:'파일의 면 하나를 읽거나 만들지 못해 뺐습니다.'},
 faces_not_shown:v=>{const n=Number.isFinite(v.faces)?v.faces:null;return {kind:'faces_not_shown',severity:'info',...(n===null?{}:{values:{faces:n}}),
  en:`${n===null?'Some faces':`${n} ${plural(n,'face','faces')}`} could not be divided into triangles for display and ${n===1?'is':'are'} not shown; ${n===1?'it is':'they are'} still part of the solid.`,
  ko:`${n===null?'일부 면을':`면 ${n}개를`} 화면용 삼각형으로 나누지 못해 보이지 않습니다. 솔리드에는 그대로 있습니다.`};},
 repaired:()=>({kind:'repaired',severity:'info',
  en:'The reader repaired something on the way (edges split at a pole, faces turned or gaps covered); its text is given with it.',
  ko:'읽는 도중 무언가를 고쳤습니다(극점에서 모서리를 나눔, 면을 뒤집음, 틈을 덮음). 읽기 원문을 함께 보입니다.'}),
 // the worker's own codes, from what the STEP file states of its units and products
 unit_missing:()=>({kind:'unit_missing',severity:'check',
  en:'The file states no length unit for this solid, so its lengths are read as millimetres. Check its size.',
  ko:'파일에 이 솔리드의 길이 단위가 없어 길이를 밀리미터로 읽었습니다. 크기를 확인하세요.'}),
 unit_unreadable:()=>({kind:'unit_unreadable',severity:'blocks',
  en:'The length unit the file states for this solid cannot be read, so its size is not known and it cannot be imported.',
  ko:'파일에 적힌 이 솔리드의 길이 단위를 읽을 수 없어 크기를 알 수 없으므로 가져올 수 없습니다.'}),
 outside_products:()=>({kind:'outside_products',severity:'check',
  en:"This solid belongs to none of the file's products, so its places in the assembly are not known. It is read once, where it is drawn; check its position and how many there should be.",
  ko:'이 솔리드는 파일의 어느 제품에도 속하지 않아 조립체에서 놓이는 자리를 알 수 없습니다. 그려진 자리에 한 번만 읽었으니 위치와 개수를 확인하세요.'}),
 file:()=>({kind:'file',severity:'check',
  en:"A note about the file as a whole (its assembly structure, its limits or its entity ids); the reader's text is given with it.",
  ko:'파일 전체에 대한 알림입니다(조립 구조, 한도, 항목 번호). 읽기 원문을 함께 보입니다.'}),
};
// a repaired or file issue whose message the patterns above know keeps their finer words (seams added,
// bands split, a stated area that open sheets explain)
const BY_MESSAGE=new Set(['repaired','file']);

/** One reader warning as {solid: {name}|{item}|null, part: name|null, note}; an unknown text gives a
 * note of kind `reader` that keeps the text (in English, translate=no in the page). A section 4.5 issue
 * ({code, item, part, paths, values: {times, faces}, message}) gives a note with its `code`, its `times`
 * when more than one, and the kernel's `message` as `text`. */
export function warningNote(text){
 if(text&&typeof text==='object'){
  const by=text.item??text.solid;
  const solid=by===undefined||by===null?null:typeof by==='number'?{item:by}:{name:String(by)};
  const message=String(text.message??text.code??''),values=text.values??{};
  const times=Number.isInteger(values.times)&&values.times>1?values.times:null;
  if(BY_MESSAGE.has(text.code)){
   const known=fromPatterns(message);
   if(known){known.note={...known.note,code:text.code,text:message,...(times?{times}:{})};
    if(!known.solid&&!known.part&&solid)known.solid=solid;return known;}
  }
  const worded=CODED[text.code]?.(values);
  const note=worded?{...worded,code:text.code,text:message,...(times?{times}:{})}
   :{kind:'reader',code:text.code??null,severity:text.code==='file'?'check':'info',text:message,en:message,ko:message,verbatim:true};
  return {solid,part:text.part??null,note};
 }
 return fromPatterns(text)??{solid:null,part:null,note:{kind:'reader',severity:'info',text,en:text,ko:text,verbatim:true}};
}
function fromPatterns(text){
 for(const p of PATTERNS){
  const m=p.re.exec(text);
  if(!m)continue;
  const note=p.note(m);
  if(p.part)return {solid:null,part:m[1],note};
  return {solid:m[1]!==undefined?{name:m[1]}:{item:num(m[2])},part:null,note};
 }
 return null;
}

const worst=notes=>SEVERITIES.find(s=>notes.some(n=>n.severity===s))??null;

/**
 * The diagnostic rows of a --step-list reply: solidRows' rows with
 * {shells, edges, vertices, surfaces ({kind: count}), mergeable (faces that share a surface with
 * another face: faces − merged faces), sheet (an open solid of one face), status ('ok' | 'repair' |
 * 'uncertain' (needs repair: the measure stays unreliable; never counted as repaired) | 'acceptable' (version 16
 * section 4.9: fails only tests that can be accepted; imported only with the user's consent) | 'open' |
 * 'blocked' (closed, with a note that blocks its import; it cannot be ticked) | 'unmeasured'), severity, notes, fixed (version 16
 * section 4.11: closed with `read_fix`, so 'ok' though its measure is not reliable)}, plus {file: notes about no solid, parts: {name: notes}}.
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
   // version 16 section 4.4: what an entry that is not closed is and what it misses (null, or absent from an
   // older worker, for a closed solid)
   open_kind:s.open_kind==='surface_model'||s.open_kind==='open_solid'?s.open_kind:null,
   free_edges:Number.isInteger(s.free_edges)?s.free_edges:null,largest_gap_mm:Number.isFinite(s.largest_gap_mm)?s.largest_gap_mm:null,
   loops:Array.isArray(s.loops)?s.loops:null,repairable_at_mm:Number.isFinite(s.repairable_at_mm)?s.repairable_at_mm:null,
   // version 16 section 4.4: a closed solid the import refuses on tolerance tests alone, handed to a repair at a gap of at
   // least hand_over_gap_mm; `checks` names the failing tests as the kernel reports them (null on every other solid)
   hand_over:s.hand_over==='tolerance'&&Number.isFinite(s.hand_over_gap_mm)?'tolerance':null,
   hand_over_gap_mm:s.hand_over==='tolerance'&&Number.isFinite(s.hand_over_gap_mm)?s.hand_over_gap_mm:null,
   hand_over_checks:s.hand_over==='tolerance'&&Array.isArray(s.checks)?s.checks.filter(c=>typeof c==='string'):null,
   // version 16 sections 4.5 and 10: the solid's presentation in the file, display only
   color:Array.isArray(s.color)&&s.color.length===3&&s.color.every(c=>Number.isFinite(c)&&c>=0&&c<=1)?s.color:null,
   layer:typeof s.layer==='string'&&s.layer?s.layer:null,hidden:s.hidden===true,instance:typeof s.instance==='string'&&s.instance?s.instance:null,
   // cad_document_v16.md section 4.5: a solid the kernel's check fails (needs_repair) is listed with
   // measure_reliable false; its volume and area are not shown and reach nothing else (a missing key: true)
   reliable:s.measure_reliable!==false,
   // version 16 section 4.9: a closed solid that fails the kernel's check only on the tests the section lets
   // through, with a volume its mesh confirms; null for any other solid or a listing before the key
   acceptable:r.closed?listingAcceptable(s.acceptable):null,
   // version 16 sections 4.4 and 4.9: `"judged": false` on a closed solid the listing had no time to judge (it is
   // never true or null; every other solid has no key); its acceptable is null and it carries no hand-over
   judged:r.closed&&s.judged===false?false:null,
   // version 16 section 4.10: the volume check of the solid as listed (a warning, never a refusal); null before the key
   volume_check:s.volume_check&&typeof s.volume_check==='object'?s.volume_check:null,
   // version 16 section 4.11: what the import will set onto a cone's apex or a sphere's pole by itself; null before the key
   read_fix:Array.isArray(s.read_fix)&&s.read_fix.length?s.read_fix:null,
   sheet:!r.closed&&r.faces===1,volume_mm3:r.closed&&s.measure_reliable!==false?r.volume_mm3:null,
   area_mm2:s.measure_reliable!==false?r.area_mm2:null,notes:[]};
 });
 const file=[],parts={};
 // contract version 16 section 4.5: the structured `issues` when the listing has them, else version 7's strings
 const source=Array.isArray(reply?.issues)?reply.issues:reply?.warnings??[];
 for(const text of source){
  const w=warningNote(text);
  const at=w.solid?rows.filter(r=>w.solid.name!==undefined?r.name===w.solid.name:r.item===w.solid.item):[];
  if(at.length){for(const row of at)row.notes.push(w.note);continue;}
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
  file.push(w.note);
 }
 for(const r of rows){
  if(r.sheet)r.notes.push({kind:'sheet',severity:'info',en:'A single face, not a solid: often a construction or reference surface. Leave it out.',
   ko:'솔리드가 아닌 면 하나입니다. 흔히 작도·기준면이니 빼세요.'});
  // contract version 16 section 4.5: measure_reliable false is the same as a needs_repair warning on the
  // solid, so a worker that sends the warning without the key gets the same row
  if(r.notes.some(n=>n.kind==='needs_repair')){r.reliable=false;r.volume_mm3=null;r.area_mm2=null;}
  // version 16 section 4.11: a closed solid with `read_fix` is one the import opens valid by setting its cone apexes or
  // sphere poles, which its row says; it needs no repair, so the repair words go. Its volume and area, measured on the
  // solid as read before the fix, are given after the import (r.fixed)
  r.fixed=r.closed&&r.read_fix!==null;
  if(r.fixed)r.notes=r.notes.filter(n=>n.kind!=='needs_repair');
  // version 16 section 4.9: an acceptable solid says what it fails in words instead, before the user imports it
  if(r.acceptable&&!r.fixed){const w=acceptableWords(r.acceptable);r.notes.push({kind:'acceptable',severity:'check',en:w.en,ko:w.ko,...(w.printed?{text:w.printed}:{})});}
  else if(!r.reliable&&!r.fixed){r.notes.push({kind:'measure_unreliable',severity:'check',
   en:'The kernel\'s check fails this solid, so its volume and area are uncertain until it is repaired; Studio does not use them.',
   ko:'커널 검사가 이 솔리드를 통과시키지 않아, 수리하기 전에는 부피와 넓이가 불확실합니다. Studio는 이 값을 쓰지 않습니다.'});
   // version 16 sections 4.4 and 4.9: a solid the listing had no time to judge says so; the dialog offers to accept
   // it, and the import, which always judges, imports it when acceptable and refuses it with the reason otherwise
   if(r.judged===false)r.notes.push({kind:'not_judged',severity:'check',
    en:'The listing had no time to judge whether this solid can be repaired or accepted as read (a large file). Accepting it below lets the import judge it: it is imported if it is acceptable, and refused with the reason if not.',
    ko:'목록이 시간이 없어 이 솔리드를 수리하거나 읽은 그대로 받아들일 수 있는지 판정하지 못했습니다(큰 파일). 아래에서 받아들이기를 고르면 가져오기가 판정합니다. 받아들일 수 있으면 가져오고, 아니면 이유와 함께 거부합니다.'});}
  // an IGES body sewn from trimmed surfaces is named by the translation's numbers (cad_document_v16.md section 4.6)
  if(r.naming==='translation')r.notes.push({kind:'translation_names',severity:'info',
   en:'Sewn from trimmed surfaces: its faces are numbered by the kernel\'s translation, not by the file\'s entities, so a changed file may number them differently.',
   ko:'다듬은 곡면을 꿰매 만든 솔리드입니다. 면 번호는 파일의 항목이 아니라 커널 번역의 번호라, 파일이 바뀌면 번호가 달라질 수 있습니다.'});
  if(r.mergeable>0)r.notes.push({kind:'mergeable',severity:'info',values:{faces:r.mergeable},
   // a fact only: joining faces (merge_faces) is not in this version (cad_document_v16.md section 5.3)
   en:`${r.mergeable} face${r.mergeable===1?' continues':'s continue'} a neighbouring face on the same surface (the file splits one surface into several faces); this does not stop the import.`,
   ko:`면 ${r.mergeable}개가 같은 곡면 위의 이웃 면을 이어 갑니다(파일이 한 곡면을 여러 면으로 나눔). 가져오기를 막지는 않습니다.`});
  r.notes.sort((a,b)=>SEVERITIES.indexOf(a.severity)-SEVERITIES.indexOf(b.severity));
  // a solid that needs repair (an unreliable measure) is never counted as repaired on import; "repaired"
  // names section 4.5's `repaired` issue (edges split at a pole, faces turned, gaps covered)
  // a closed solid with a note that blocks its import (a length unit the file states and the worker cannot read) is
  // listed but cannot be ticked: the worker refuses its import whatever the dialog sends
  if(r.closed&&r.notes.some(n=>n.severity==='blocks'))r.pickable=false;
  r.status=!r.closed?'open':!r.pickable?'blocked':!r.measured?'unmeasured':r.acceptable?'acceptable':!r.reliable&&!r.fixed?'uncertain':r.notes.some(n=>n.code==='repaired')?'repair':'ok';
  r.severity=worst(r.notes);
 }
 return {rows,file,parts};
}

/** The counts of a diagnosis for the dialog's summary line. */
export function diagnosisSummary({rows}){
 const count=s=>rows.filter(r=>r.status===s).length;
 // the walk of batch 13: a solid the kernel's check fails, imported as it is, may be refused (the import's own repair is
 // small): it is not counted as importable but as one that may not import
 return {solids:rows.length,importable:rows.filter(r=>r.pickable&&r.status!=='uncertain').length,open:count('open'),repair:count('repair'),
  uncertain:count('uncertain'),acceptable:count('acceptable'),
  sheets:rows.filter(r=>r.sheet).length,
  surface_models:rows.filter(r=>!r.closed&&r.open_kind==='surface_model').length,open_solids:rows.filter(r=>!r.closed&&r.open_kind==='open_solid').length,mergeable:rows.reduce((a,r)=>a+(r.mergeable??0),0)};
}

/** The summary line in both languages. */
export function summaryWords(s){
 // `offered` ({count, repair, accept}): solids not importable as they are that the dialog offers a repair or acceptance,
 // counted as importable after that choice
 const o=s.offered?.count>0?s.offered:null;
 const how=o?(o.repair&&o.accept?[' after a repair or by accepting it as read','수리하거나 읽은 그대로 받아들인 뒤']:o.repair?[' after a repair','수리한 뒤']:[' if accepted as read','읽은 그대로 받아들인 뒤']):null;
 const en=[`${s.solids} solid${s.solids===1?'':'s'}`,o?`${s.importable+o.count} can be imported (${o.count}${how[0]})`:`${s.importable} can be imported`];
 const ko=[`솔리드 ${s.solids}개`,o?`가져올 수 있음 ${s.importable+o.count}개(${o.count}개는 ${how[1]})`:`가져올 수 있음 ${s.importable}개`];
 if(s.repair){en.push(`${s.repair} repaired on import`);ko.push(`가져올 때 복구 ${s.repair}개`);}
 if(s.acceptable){en.push(`${s.acceptable} ${s.acceptable===1?'fails':'fail'} only the kernel's strict check (can be accepted)`);ko.push(`커널의 엄격한 검사만 통과 못 함(받아들일 수 있음) ${s.acceptable}개`);}
 if(s.uncertain){en.push(`${s.uncertain} may not import (${s.uncertain===1?'it needs':'they need'} a repair not yet tried)`);ko.push(`가져오지 못할 수 있음 ${s.uncertain}개(아직 해 보지 않은 수리가 필요함)`);}
 // version 16 section 4.4: an open entry by what the listing says it is; an older listing by its single faces
 if(s.open&&(s.surface_models||s.open_solids)){
  const e=[s.surface_models?`${s.surface_models} surface model${s.surface_models===1?'':'s'}`:'',s.open_solids?`${s.open_solids} open solid${s.open_solids===1?'':'s'}`:''].filter(Boolean);
  const k=[s.surface_models?`곡면 모델 ${s.surface_models}개`:'',s.open_solids?`열린 솔리드 ${s.open_solids}개`:''].filter(Boolean);
  en.push(`${s.open} open (${e.join(', ')})`);ko.push(`열림 ${s.open}개(${k.join(', ')})`);}
 else if(s.open){en.push(`${s.open} open (${s.sheets} single face${s.sheets===1?'':'s'})`);ko.push(`열림 ${s.open}개(면 하나짜리 ${s.sheets}개)`);}
 if(s.mergeable){en.push(`${s.mergeable} ${s.mergeable===1?'face splits':'faces split'} a surface with a neighbour`);ko.push(`이웃과 한 곡면을 나눈 면 ${s.mergeable}개`);}
 return {en:en.join(' · '),ko:ko.join(' · ')};
}

/** The words of a row's status, a note's severity and a surface kind, [en, ko]; a status's symbol is
 * shown beside its word, never alone. */
export const STATUS_WORDS=Object.freeze({ok:['✓','Ready','가져올 수 있음'],repair:['⟳','Repaired on import','가져올 때 복구'],
 uncertain:['⚠','May not import: it needs a repair that has not been tried','가져오지 못할 수 있음: 아직 해 보지 않은 수리가 필요함'],
 acceptable:['⚠','Fails only the strict check','엄격한 검사만 통과 못 함'],
 open:['✕','Open shell','열린 셸'],blocked:['✕','Cannot be imported','가져올 수 없음'],unmeasured:['?','Not measured','측정 안 됨']});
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
