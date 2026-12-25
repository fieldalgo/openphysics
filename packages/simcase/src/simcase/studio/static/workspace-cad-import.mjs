// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// STEP import and export in Studio (cad_document_v7.md sections 3, 4 and 9): the strict reading of a
// chosen file, the size limit of a model's files, the solid list of the worker's --step-list reply,
// and the export file name. The document operations (adding a file with its imports in one history
// entry, reusing a file of the same SHA-256) are the document module's.

import {openShellWords,assemblyRefusalText} from './workspace-cad-ko.mjs';
import {diagnoseReply,diagnosisSummary,summaryWords,surfacesText,unitLine,rowUnit,STATUS_WORDS,SEVERITY_WORDS} from './workspace-cad-import-diagnostics.mjs';
import {buildStepAssembly,offersAssembly} from './workspace-cad-step-assembly.mjs';
import {addCadFile,addFileNotice} from './workspace-cad-assembly-files.mjs';
import {makeCadAssembly} from './workspace-cad-assembly.mjs';
import {cadLabel} from './workspace-cad-history.mjs';

/** The files of a document hold at most this many bytes together (section 3). */
export const FILES_LIMIT=10485760;

/** A refusal in the shape the workers and readers use. */
const refusal=(reason,params={})=>Object.assign(new Error(`CAD_IMPORT ${reason}`),{name:'CadRefusal',code:'CAD_IMPORT',params:{reason,...params},path:''});

// C0 controls other than TAB, LF and CR: JSON writers in JavaScript and Python escape them
// differently, which would break byte stability. DEL and C1 are written unescaped by both.
const CONTROL=/[\u0000-\u0008\u000B\u000C\u000E-\u001F]/;

/**
 * The text of a chosen STEP file, decoded strictly from its bytes: UTF-8 that refuses invalid
 * sequences and keeps a byte order mark and every carriage return. Throws CAD_IMPORT encoding for a
 * file that does not decode or holds a control character other than TAB, LF and CR; nothing is
 * converted or corrected.
 */
export function decodeStepFile(bytes){
 let text;
 try{text=new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(bytes);}
 catch{throw refusal('encoding');}
 if(CONTROL.test(text))throw refusal('encoding');
 return text;
}

/** The UTF-8 length of a text. */
export const utf8Bytes=text=>new TextEncoder().encode(text).length;

/**
 * Check the files limit before a request: the total of the document's files with a new text of
 * `bytes` (a file whose sha256 a document entry already has adds nothing). Throws CAD_IMPORT size
 * {bytes, limit}.
 */
export function checkFilesLimit(doc,bytes,sha256=null){
 const files=doc?.files??[];
 if(sha256&&files.some(f=>f.sha256===sha256))return;
 const total=files.reduce((n,f)=>n+(f.bytes??0),0)+bytes;
 if(total>FILES_LIMIT)throw refusal('size',{bytes:total,limit:FILES_LIMIT});
}

const fmt=(x,digits=6)=>Number.isFinite(x)?Number(x.toPrecision(digits)):null;

/**
 * The rows of the solid list from a --step-list reply (worker protocol 6), in reader order. Each row:
 * {key, item, occurrence, path (the product names along the occurrence, for display; an IGES listing
 * gives `names` as a string, how its faces are named, so its path is empty), name, closed,
 * faces (read), file_faces, volume_mm3, area_mm2, size_mm (exact bounding box extents), measured
 * (false when the kernel could not measure the solid), pickable}. A solid's `measure` is the kernel's
 * body measure in mm, as in the model reply. Only closed solids can be picked (an open one would be
 * refused with CAD_IMPORT open). The file's own validation properties are not listed in 5a: the
 * reader reports a mismatch with the measures in the reply's warnings, which the list shows.
 */
export function solidRows(reply){
 return (reply?.solids??[]).map(s=>{
  const m=s.measure??null,box=m?.bbox,size=box?.min&&box?.max?box.max.map((v,i)=>fmt(v-box.min[i])):null;
  return {key:`${s.item}@${(s.occurrence??[]).join('.')}`,item:s.item,occurrence:s.occurrence??[],path:Array.isArray(s.names)?s.names:[],name:s.name??'',
   closed:!!s.closed,faces:s.faces??null,file_faces:s.file_faces??null,volume_mm3:m?fmt(m.volume):null,area_mm2:m?fmt(m.area):null,
   size_mm:size,measured:!!m,pickable:!!s.closed};
 });
}

/** A STEP schema name without the numbers that follow it ("AP242_..._MIM_LF { 1 0 10303 442 1 1 4 }" -> its name). */
export const schemaName=s=>typeof s==='string'?s.replace(/\s*\{[^{}]*\}\s*$/,'')||s:s;
/** The reply's header lines: schema, originating system and the reader's warnings. */
export const listHeader=reply=>({schema:reply?.schema??null,system:reply?.system??null,warnings:[...(reply?.warnings??[])]});

/** The picked rows as import selections, in the order listed (one import each, section 4). Contract version 16
 * section 4.1: each also gives the name the import is filled with (the solid's label, else its part's name, cut to
 * 80 characters at a character boundary; none when that is empty or only spaces) and, when the file colours the
 * solid, its appearance; the operation writes them into a version 16 document only. */
export const pickedSelections=(rows,picked)=>rows.filter(r=>(r.pickable||r.repairWith||r.acceptWith)&&picked.has(r.key)).map(r=>{
 const name=importName(r),color=Array.isArray(r.color)?[...r.color]:null;
 // version 16 section 4.4: an open solid the user chose to import with a repair at the listing's estimate
 return {item:r.item,occurrence:[...r.occurrence],...(name?{name}:{}),...(color?{appearance:{color}}:{}),...(r.repairWith?{repair:{...r.repairWith}}:{}),...(r.acceptWith?{accept:'kernel_check'}:{})};
});
/** The display name an import of a listed solid starts with (version 16 section 4.1), or null. */
export function importName(r){
 for(const s of [r.name,(r.path??[]).at(-1)]){
  const cut=[...String(s??'')].slice(0,80).join('');
  if(cut.trim())return cut;
 }
 return null;
}

/** The name of a new model made from a file: the file name without its extension (section 4). */
export function modelNameOf(fileName){
 const base=String(fileName).split(/[\\/]/).pop()||'Imported model',dot=base.lastIndexOf('.');
 return (dot>0?base.slice(0,dot):base)||'Imported model';
}

/** The default export file name: the model name with .step (section 9). Characters that file
 * systems refuse become underscores. */
export const exportFileName=doc=>`${String(doc?.name||'model').replace(/[\\/:*?"<>|\u0000-\u001F]/g,'_')}.step`;

/** What repair did to an imported body, from the model reply's import.repaired (worker protocol 6),
 * as {en, ko} lines; an empty list when the body was valid without repair (null). */
export function repairLines(repaired){
 if(!repaired)return [];
 const r=repaired,out=[];
 const n=(k,en,ko)=>{if(Number.isFinite(r[k])&&r[k]>0)out.push({en:`${en}: ${r[k]}`,ko:`${ko}: ${r[k]}`});};
 if(r.healed===true)out.push({en:'Tolerance-scale defects healed first',ko:'허용오차 규모의 결함을 먼저 고침'});
 n('rebuilt','Faces rebuilt','다시 만든 면');n('sewn','Free-edge pairs sewn','꿰맨 열린 모서리 쌍');
 n('moved_vertices','Corners moved onto their edges','모서리 위로 옮긴 꼭짓점');n('grown_vertices','Vertex tolerances grown','허용오차를 늘린 꼭짓점');
 n('grown_edges','Edge tolerances grown','허용오차를 늘린 모서리');
 if(Number.isFinite(r.largest_gap_mm)&&r.largest_gap_mm>0)out.push({en:`Largest gap closed: ${fmt(r.largest_gap_mm,3)} mm`,ko:`메운 가장 큰 틈: ${fmt(r.largest_gap_mm,3)} mm`});
 return out;
}

/**
 * The volume a row shows: an open solid has no inside, so none (null, shown as "—"), whatever the reader
 * measured for it.
 */
export const shownVolume=row=>row.closed?row.volume_mm3:null;

/** Why a row cannot be picked, {en, ko}, or null for a closed solid: its shell does not close, and how
 * many of the file's faces were read when some were left out. */
/** #rrggbb of a colour [r, g, b], each 0 to 1. */
export function hexColor(c){return '#'+c.map(x=>Math.round(x*255).toString(16).padStart(2,'0')).join('');}
/** The presentation line of a listed solid, {en, ko}, or null: its instance name, colour, layer and whether
 * the file hides it (contract version 16 section 4.5); display only, none of it reaches the model. */
export function presentationWords(r){
 const en=[],ko=[];
 if(r.instance){en.push(`instance ${r.instance}`);ko.push(`인스턴스 ${r.instance}`);}
 if(r.color){en.push(`colour ${hexColor(r.color)}`);ko.push(`색 ${hexColor(r.color)}`);}
 if(r.layer){en.push(`layer ${r.layer}`);ko.push(`레이어 ${r.layer}`);}
 if(r.hidden){en.push('hidden in the file');ko.push('파일에서 숨김');}
 return en.length?{en:en.join(' · ').replace(/^./,c=>c.toUpperCase()),ko:ko.join(' · ')}:null;
}

export function openShellLine(row){
 if(row.closed)return null;
 // version 16 section 4.4: what the listing says the open entry is, and what is missing
 if(row.open_kind==='surface_model'||row.open_kind==='open_solid'){const [en,ko]=openShellWords(row);
  return {en:`${en} It cannot be imported as it is.`,ko:`${ko} 이대로는 가져올 수 없습니다.`};}
 const left=Number.isFinite(row.file_faces)&&Number.isFinite(row.faces)&&row.faces<row.file_faces;
 return {en:`Open shell: its faces do not close, so it has no inside and no volume, and cannot be imported.${left?` ${row.faces} of its ${row.file_faces} faces were read.`:''}`,
  ko:`열린 셸: 면이 닫히지 않아 안쪽도 부피도 없으므로 가져올 수 없습니다.${left?` 면 ${row.file_faces}개 중 ${row.faces}개를 읽었습니다.`:''}`};
}

/**
 * The notice of a finished import, {en, ko}: the file, the bodies its picked solids became (the import
 * commands of `after` that `before` does not have), and, for a new model, its name. `before` is null when
 * the import made a new model.
 */
export function importNotice(fileName,before,after,checked=null){
 const had=new Set((before?.commands??[]).map(c=>c.id));
 const bodies=(after?.commands??[]).filter(c=>c.op==='import'&&!had.has(c.id)).map(c=>c.body);
 const n=bodies.length,list=bodies.join(', ');
 const surfaces=surfaceReadingText(checked,bodies);
 // version 16 section 4.11: what the import set onto a cone's apex or a sphere's pole, then section 4.10's volume check
 const entry=b=>(checked?.bodies??[]).find(x=>x.id===b)?.import;
 const checks=bodies.flatMap(b=>[readFixText(entry(b)?.read_fix,b),volumeCheckText(entry(b)?.volume_check,b)]).filter(Boolean);
 const read=surfaces||checks.length?{en:[surfaces?.en,...checks.map(c=>c.en)].filter(Boolean).join(' '),ko:[surfaces?.ko,...checks.map(c=>c.ko)].filter(Boolean).join(' ')}:null;
 const join=(t,r)=>r?`${t} ${r}`:t;
 if(!before)return {en:join(`Imported ${n===1?'1 solid':n+' solids'} from ${fileName} into the new model ${after.name}: ${list}. Each solid is one body; the file is kept in the model.`,read?.en),
  ko:join(`${fileName}에서 솔리드 ${n}개를 가져와 새 모델 ${after.name}을(를) 만들었습니다: ${list}. 솔리드마다 바디 하나이고, 파일은 모델 안에 보관됩니다.`,read?.ko)};
 return {en:join(`Imported ${n===1?'1 solid':n+' solids'} from ${fileName} into ${after.name}: ${list}. Each solid is one body; the file is kept in the model.`,read?.en),
  ko:join(`${fileName}에서 솔리드 ${n}개를 ${after.name}(으)로 가져왔습니다: ${list}. 솔리드마다 바디 하나이고, 파일은 모델 안에 보관됩니다.`,read?.ko)};
}

/**
 * Version 16 section 4.1: the sentence on how the new bodies' surfaces were read, from the replay reply's
 * bodies[].import.surfaces {read, converted, kept[, fallback]}, or null when no face was converted (a file
 * without revolved lines, or a solid read again as written) — the import then reads as it always did.
 */
export function surfaceReadingText(checked,bodies){
 const by=new Map((checked?.bodies??[]).map(b=>[b.id,b.import?.surfaces]));
 const hits=bodies.map(b=>[b,by.get(b)]).filter(([,s])=>s?.read==='analytic'&&s.converted>0);
 if(!hits.length)return null;
 const converted=hits.reduce((a,[,s])=>a+s.converted,0),kept=hits.reduce((a,[,s])=>a+(s.kept??0),0);
 const names=hits.map(([b])=>b).join(', ');
 const faces=n=>n===1?'1 face':`${n} faces`;
 return {en:`${faces(converted)} written as revolved lines ${converted===1?'was':'were'} read as the cylinders, cones and planes they are (${names})`
   +(kept?`; ${faces(kept)} that ${kept===1?'is':'are'} not exactly one of these ${kept===1?'stays':'stay'} as written.`:'.'),
  ko:`회전 직선으로 적힌 면 ${converted}개를 원래의 원기둥·원뿔·평면으로 읽었습니다(${names}).`
   +(kept?` 정확히 그런 면이 아닌 ${kept}개는 적힌 그대로 둡니다.`:'')};
}

const fixMm=x=>String(Number(Number(x).toPrecision(3)));
/**
 * Version 16 section 4.11: the words of a solid's `read_fix`, the list of what the import sets by itself, in its order
 * (apex, then pole): [{method: "apex", rows, largest_move_mm}, {method: "pole", vertices, largest_move_mm}]. `who` the
 * body of an import made (past tense), or null for a dialog row, which says what the import will do. {en, ko}, or null
 * when the key is absent, empty or not of this form. The solid opens valid; the words say what moved and by at most
 * how much, nothing more.
 */
export function readFixText(list,who=null){
 if(!Array.isArray(list)||!list.length)return null;
 const count=x=>Number.isSafeInteger(x)&&x>0,move=x=>Number.isFinite(x)&&x>=0,done=who!==null;
 const en=[],ko=[];
 for(const f of list){
  if(f?.method==='apex'&&count(f.rows)&&move(f.largest_move_mm)){
   const at=`${f.rows} ${f.rows===1?'place':'places'}, up to ${fixMm(f.largest_move_mm)} mm`,atKo=`${f.rows}곳, 가장 크게 ${fixMm(f.largest_move_mm)} mm`;
   en.push(done?`the tip of a cone surface was closed onto its apex (${at})`:`the tip of the cone surface is closed onto its apex (${at})`);
   ko.push(done?`원뿔 면의 끝을 꼭짓점에 맞췄습니다(${atKo}).`:`원뿔 면의 끝을 꼭짓점에 맞춥니다(${atKo}).`);
  }else if(f?.method==='pole'&&count(f.vertices)&&move(f.largest_move_mm)){
   const at=`${f.vertices} ${f.vertices===1?'point':'points'}, up to ${fixMm(f.largest_move_mm)} mm`,atKo=`${f.vertices}곳, 가장 크게 ${fixMm(f.largest_move_mm)} mm`;
   en.push(done?`a sphere's pole points were set onto its pole (${at})`:`a sphere's pole points are set onto its pole (${at})`);
   ko.push(done?`구면의 극점을 맞췄습니다(${atKo}).`:`구면의 극점을 맞춥니다(${atKo}).`);
  }else return null;
 }
 return done?{en:`${who}: ${en.join('; ')}.`,ko:`${who}: ${ko.join(' ')}`}
  :{en:`On import, ${en.join('; ')}.`,ko:`가져올 때 ${ko.join(' ')}`};
}
const VOLUME_UNCHECKED={open:['it is not closed','닫힌 입체가 아닙니다'],no_volume:['the CAD kernel gave no volume','CAD 커널이 부피를 내지 않았습니다'],
 no_mesh:['it has no surface mesh','표면 메시가 없습니다'],stopped:['the check ran out of time','확인이 시간 한도에 걸렸습니다']};
const vnum=x=>Number(x).toLocaleString('en-US',{maximumSignificantDigits:6}),vnumKo=x=>Number(x).toLocaleString('ko-KR',{maximumSignificantDigits:6});
/**
 * Version 16 section 4.10: the words of a solid's `volume_check` (`who`: the body, or null for the solid of a dialog row),
 * {en, ko, warn}: a warning when `exceeds` (the part still opens unchanged), "not checked" with its reason when the check
 * could not be made (never worded as a failure), null when it passes or the key is absent.
 */
export function volumeCheckText(check,who=null){
 if(!check||typeof check!=='object')return null;
 const leadKo=who?`${who}: `:'';
 // an open solid says so in its own words, and a repair may close it: its unchecked volume is not said again
 if(check.checked===false&&check.reason==='open')return null;
 if(check.checked===false){
  const [en,ko]=VOLUME_UNCHECKED[check.reason]??['the reason is not given','이유가 주어지지 않았습니다'];
  return {en:`${who?`${who}: its`:'Its'} volume was not checked against its surface: ${en}.`,ko:`${leadKo}부피를 표면과 견주어 확인하지 못했습니다: ${ko}.`,warn:false};
 }
 if(check.exceeds!==true)return null;
 // the coordinator's rule: how far apart the two volumes are, and that the surfaces may not meet their edges; no promise
 const v=check.volume_mm3,m=check.mesh_volume_mm3,d=Math.abs(v-m);
 const pct=Number.isFinite(v)&&v>0?String(Number((100*d/v).toPrecision(2))):'—';
 const [subject,subjectKo]=who?[`The volume of ${who}`,`${who}의 부피는`]:['The volume of this solid','이 솔리드의 부피는'];
 return {en:`${subject} may be wrong: its surfaces give ${vnum(v)} mm³ and its displayed shape ${vnum(m)} mm³, ${vnum(d)} mm³ (${pct} %) apart. The file's surfaces may not meet their edges exactly. The solid is opened as the file gives it.`,
  ko:`${subjectKo} 틀릴 수 있습니다: 곡면으로는 ${vnumKo(v)} mm³, 화면에 그린 모양으로는 ${vnumKo(m)} mm³로 ${vnumKo(d)} mm³(${pct} %) 차이 납니다. 파일의 곡면이 모서리와 정확히 맞지 않을 수 있습니다. 솔리드는 파일에 있는 그대로 엽니다.`,warn:true};
}

// ---- the File menu flows ---------------------------------------------------------------------------
// Studio's DOM: a dialog listing the solids of a chosen file, then one history entry that adds the
// file with an import per picked solid (addImport). Refusals are worded from code and
// params (cadRefusal); a kernel message never enters the sentence.

const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
const num=x=>x===null||x===undefined?'—':String(x);

/** A list of diagnosis notes, each led by its severity word; a reader text that has no words of its own
 * keeps its English, marked as the reader's. */
/**
 * Notes with the same words told once (the walk of batch 13: one IGES file gave "The reader repaired something on the
 * way" four times word for word): their counts added, their reader texts kept together, in the first one's place.
 */
export function mergedNotes(notes){
 const out=[],seen=new Map();
 for(const n of notes){
  const key=n.verbatim?null:JSON.stringify([n.severity,n.kind,n.en,n.ko]);
  const m=key&&seen.get(key);
  if(!m){const c={...n};if(key)seen.set(key,c);out.push(c);continue;}
  m.times=(m.times??1)+(n.times??1);
  if(n.text&&n.text!==m.text)m.text=m.text?`${m.text}\n${n.text}`:n.text;
 }
 return out;
}
function noteList(notes,word,className){
 const ul=el('ul',className?{className}:{});
 for(const n of mergedNotes(notes)){
  const [en,ko]=SEVERITY_WORDS[n.severity];
  const li=el('li',{dataset:{kind:n.kind,severity:n.severity}},el('span',{className:'cad-step-severity'},word(`${en}:`,`${ko}:`)),' ');
  if(n.verbatim)li.append(el('span',{translate:false},n.en),el('span',{className:'muted'},word(' (reader text)',' (읽기 원문, 영어)')));
  else li.append(word(n.en,n.ko));
  // version 16 section 4.5: an issue that came more than once, and the kernel's message beside the words
  if(n.times)li.append(el('span',{className:'muted cad-step-times'},word(` (${n.times} times)`,` (${n.times}번)`)));
  if(!n.verbatim&&n.text)li.append(' ',el('details',{className:'cad-step-reader'},el('summary',{},word('The file reader\'s own words (English)','파일 읽기의 원문(영어)')),el('span',{translate:false},n.text)));
  ul.append(li);
 }
 return ul;
}

/**
 * Show the solid list of a --step-list reply in a modal dialog; resolves with the picked selections
 * (in listed order) or null on Cancel. A single closed solid starts picked.
 */
/** The gap Studio's offer to cover missing faces sews at: only the patch matters, so a small gap (as the worker's tests use). */
export const PATCH_OFFER_GAP_MM=0.01;
/** `x` rounded up at 3 significant digits: a repair gap that is never below the listing's own figure. */
const ceil3=x=>{const e=10**(Math.floor(Math.log10(x))-2);return Number((Math.ceil(x/e-1e-9)*e).toPrecision(3));};
/** The repair Studio offers to import an open solid with (version 16 section 4.4), {gap_mm, patch_holes, holes?}, or
 * null: sewing at the listing's estimate repairable_at_mm (3 significant digits) when it is within the repair's 1 mm;
 * else, when every loop of free edges is planar, covering those holes with new faces. A surface model is never offered
 * a repair (the import refuses it whatever follows). A closed solid the listing hands over (`hand_over` "tolerance") is
 * offered {gap_mm, patch_holes: false, hand_over: true, checks}: the gap is hand_over_gap_mm rounded up at 3
 * significant digits, since a repair below it leaves the import's own refusal. */
/** The failing tests a hand-over names, short: each kernel test as "Class::Test #n", the numbers of one class joined
 * ("SmBrep::Test #0, #1, #2"), in the order first named; a check of another form is kept as it is. The kernel's full
 * messages stay in the row's check note. */
export function checkNames(checks){
 const order=[],numbers=new Map();
 for(const c of Array.isArray(checks)?checks:[]){
  const m=/^(\S+?)::Test #(\d+)\b/.exec(String(c));
  const key=m?m[1]:String(c);
  if(!numbers.has(key)){numbers.set(key,[]);order.push(key);}
  if(m&&!numbers.get(key).includes(m[2]))numbers.get(key).push(m[2]);
 }
 return order.map(k=>numbers.get(k).length?`${k}::Test ${numbers.get(k).map(n=>'#'+n).join(', ')}`:k).join('; ');
}

/** Whether a closed solid's hand-over is for its cones' apexes (version 16 section 4.4): every failing test is the
 * surface pole test SmSurface #5 or the generating-curve test SmSurfOfRevolution #10, matched by class and number. */
export const apexHandOver=checks=>Array.isArray(checks)&&checks.length>0
 &&checks.every(c=>/^SmSurface::Test #5 /.test(String(c))||/^SmSurfOfRevolution::Test #10 /.test(String(c)));
export function repairOffer(row){
 const h=row?.hand_over_gap_mm;
 if(row?.hand_over==='tolerance'&&Number.isFinite(h)&&h>0&&h<=1)return {gap_mm:ceil3(h),patch_holes:false,hand_over:true,checks:row.hand_over_checks??[]};
 if(row?.open_kind!=='open_solid')return null;
 const r=row.repairable_at_mm;
 if(Number.isFinite(r)&&r>0&&r<=1)return {gap_mm:Number(r.toPrecision(3)),patch_holes:false};
 const loops=Array.isArray(row.loops)?row.loops:[];
 if(loops.length&&loops.every(l=>l?.planar===true))return {gap_mm:PATCH_OFFER_GAP_MM,patch_holes:true,holes:loops.length};
 return null;
}

/**
 * `assembly` (version 16 section 4.2): null when the listing has no tree; else what opening it as an assembly gives,
 * {ok: true, parts, instances}, or why it cannot, {ok: false, words: {en, ko}} (a refusal of section 4.2.2) or
 * {ok: false, held: true} (a model is open, and an assembly opens as a new model). The dialog then offers "As an
 * assembly" beside "Chosen solids into a part", which stays the default; it resolves to {assembly: true} when chosen.
 */
export function chooseSolids(reply,fileName,word,{repair=false,accept=false,assembly=null,adding=false}={}){
 // stage 8: each row carries its status and the reader's warnings about it (workspace-cad-import-diagnostics.mjs)
 const diagnosis=diagnoseReply(reply),rows=diagnosis.rows,head=listHeader(reply),picked=new Set();
 // stage 8b: an IGES file (the server chose --iges-list from its first line) is listed as STEP's, read
 // through the kernel's translation; its schema is the translation's, so the dialog says IGES instead
 const iges=reply?.format==='iges',units=unitLine(diagnosis);
 const unitNote=r=>{const u=rowUnit(r,diagnosis);return u?[el('br'),el('span',{className:'muted cad-step-unit'},word(u.en,u.ko))]:[];};
 // version 16 section 4.9: an acceptable solid is imported only once the user accepts it below (where the model
 // can hold the key), never by default; elsewhere it cannot be picked, as the import would be refused `invalid`
 for(const r of rows)if(r.acceptable)r.pickable=false;
 // a solid the listing had no time to judge (`"judged": false`) is refused `invalid` when imported as read and not
 // accepted; it is offered acceptance, which the import judges (version 16 sections 4.4 and 4.9)
 if(accept)for(const r of rows)if(r.judged===false)r.pickable=false;
 // version 16 section 4.4: a solid the listing hands over is refused `invalid` when imported alone; it is picked
 // with its repair (below) where the model can hold one
 if(repair)for(const r of rows)if(repairOffer(r)?.hand_over)r.pickable=false;
 const closed=rows.filter(r=>r.pickable);if(closed.length===1)picked.add(closed[0].key);
 const dialog=el('dialog',{id:'cad-step-dialog',className:'cad-step-dialog','aria-labelledby':'cad-step-title'});
 const go=el('button',{type:'button',id:'cad-step-import'},word('Import','가져오기'));
 // version 16 section 4.2: the way of opening a file with an assembly tree; the part import stays the default
 const footnote=el('p',{className:'muted',id:'cad-step-footnote'});
 const way={value:'part'},wayBox=assembly?el('fieldset',{id:'cad-step-way',className:'cad-step-way'},el('legend',{},assembly.mode==='add'?word('Add as','더하는 방법'):word('Open as','여는 방법'))):null;
 const update=()=>{
  const whole=way.value==='assembly'&&!assembly?.usesRows;
  // the rows are not used by the assembly: their boxes are disabled until the part import is chosen again
  for(const box of table.querySelectorAll('tr[data-solid] td:first-child input[type=checkbox]')){
   if(box.dataset.wasDisabled===undefined)box.dataset.wasDisabled=String(box.disabled);
   box.disabled=whole||box.dataset.wasDisabled==='true';if(!whole)delete box.dataset.wasDisabled;
   box.closest('tr').classList.toggle('cad-step-not-used',whole);
  }
  footnote.textContent=whole?word('The assembly reads each part of the file once and keeps the file once in the new model.','조립체는 파일의 부품마다 한 번 읽고, 파일은 새 모델에 한 번만 담습니다.')
   :word('Each picked solid becomes one body; the file is kept in the model. What repair did shows with the import once it replays.',
   '고른 솔리드마다 바디 하나가 되고, 파일은 모델 안에 보관됩니다. 복구가 한 일은 가져온 뒤 다시 만들 때 함께 보입니다.');
  table.setAttribute('aria-disabled',String(whole));
  const mode=assembly?.mode??(adding?'add':'new'),joining=way.value==='assembly';
  go.disabled=whole?false:!picked.size;
  go.textContent=joining&&mode==='add'?word('Add to the assembly','조립체에 더하기'):joining&&mode==='combine'?word('Make the assembly','조립체 만들기')
   :mode==='add'&&!whole?word('Add to the assembly','조립체에 더하기'):whole?word('Open as an assembly','조립체로 열기'):picked.size>1?word(`Import ${picked.size} solids`,`솔리드 ${picked.size}개 가져오기`):word('Import','가져오기');
 };
 const table=el('table',{id:'cad-step-solids'},el('caption',{},word('Solids in the file','파일의 솔리드')));
 const header=el('tr');for(const h of [['',''],['Solid','솔리드'],['Placement','배치'],['Faces','면'],['Volume (mm³)','부피 (mm³)'],['Area (mm²)','넓이 (mm²)'],['Size (mm)','크기 (mm)']])header.append(el('th',{scope:'col'},word(...h)));
 table.append(header);
 for(const r of rows){
  const pick=el('input',{type:'checkbox',checked:picked.has(r.key),disabled:!r.pickable,'aria-label':word(`Import ${r.name||'solid'} (${r.item})`,`${r.name||'솔리드'}(${r.item}) 가져오기`)});
  pick.onchange=()=>{if(pick.checked)picked.add(r.key);else picked.delete(r.key);update();};
  const where=r.occurrence.length?`${r.path.join(' › ')||'—'} [${r.occurrence.join('.')}]`:word('not in a product','제품 밖');
  const faces=r.faces===r.file_faces||r.file_faces===null?num(r.faces):word(`${num(r.faces)} of ${num(r.file_faces)}`,`${num(r.file_faces)}개 중 ${num(r.faces)}개`);
  const [symbol,en,ko]=STATUS_WORDS[r.status];
  const nameCell=el('td',{},el('span',{translate:false},`${r.name||'—'} · #${r.item}`),' ',
   el('span',{className:'cad-step-status',dataset:{status:r.status}},el('span',{'aria-hidden':'true'},symbol),' ',word(en,ko)));
  // version 16 sections 4.5 and 10: the solid's colour, layer, visibility and instance name in the file (display only)
  const shown=presentationWords(r);
  if(shown)nameCell.append(el('br'),el('span',{className:'muted cad-step-presentation'},
   ...(r.color?[el('span',{className:'cad-step-swatch',style:`background:${hexColor(r.color)}`,'aria-hidden':'true'}),' ']:[]),word(shown.en,shown.ko)));
  const open=openShellLine(r);
  if(open)nameCell.append(el('br'),el('span',{className:'muted cad-step-open'},word(open.en,open.ko)));
  // version 16 section 4.11: what the import will set onto an apex or a pole by itself, said quietly
  const fix=readFixText(r.read_fix);
  if(fix)nameCell.append(el('br'),el('span',{className:'muted cad-step-read-fix'},word(fix.en,fix.ko)));
  // version 16 section 4.10: a volume the surface does not confirm is a warning; a check not made is said quietly
  const volume=volumeCheckText(r.volume_check);
  if(volume)nameCell.append(el('br'),el('span',{className:volume.warn?'validation-warning cad-step-volume':'muted cad-step-volume',dataset:{warn:String(volume.warn)}},word(volume.en,volume.ko)));
  // version 16 section 4.4: an open solid the listing estimates sewing closes may be imported with a repair at that gap,
  // as one history entry; the user ticks it, and the replay decides (an estimate, never applied silently)
  const offer=repair?repairOffer(r):null;
  // a solid offered both (a handed-over solid that is also acceptable, NIST FTC-11): the repair first, since it mends
  // the shape, then accepting it as read; the two exclude each other, and either one lets the solid be picked
  const ways={repair:null,accept:null};
  const chosen=()=>{const on=!!(ways.repair?.checked||ways.accept?.checked);pick.disabled=!on;pick.checked=on;if(on)picked.add(r.key);else picked.delete(r.key);update();};
  if(offer){
   const box=ways.repair=el('input',{type:'checkbox',className:'cad-step-repair'});box.dataset.solid=r.key;
   box.onchange=()=>{r.repairWith=box.checked?{gap_mm:offer.gap_mm,...(offer.patch_holes?{patch_holes:true}:{})}:null;
    if(box.checked&&ways.accept?.checked){ways.accept.checked=false;r.acceptWith=false;}chosen();};
   const n=offer.holes;
   // the tests by name and number; the kernel's own messages are in the row's check note
   const checks=checkNames(offer.checks);
   nameCell.append(el('br'),el('label',{className:'cad-step-repair-offer'},box,' ',offer.hand_over&&apexHandOver(offer.checks)
    ?word(`Import with a repair that closes the tips of its cones exactly, where the CAD kernel's check finds them very slightly open, moving a point by at most about ${offer.gap_mm} mm; the faces, edges and tolerances stay as they are, and if the solid still fails the check the import is refused`,
     `CAD 커널 검사가 아주 살짝 벌어져 있다고 보는 원뿔 끝을 정확히 닫는 수리와 함께 가져오기(점이 최대 약 ${offer.gap_mm} mm 움직임). 면, 모서리, 공차는 그대로이며, 그래도 검사를 통과하지 못하면 가져오기가 거부됩니다`)
    :offer.hand_over
    ?word(`Import with a repair that closes gaps of up to about ${offer.gap_mm} mm, which the kernel's check finds wider than its tolerance; the faces stay as they are, and if the solid still fails the check the import is refused`,
     `커널 검사가 허용 오차보다 넓다고 보는 약 ${offer.gap_mm} mm까지의 틈을 닫는 수리와 함께 가져오기. 면은 그대로이며, 그래도 검사를 통과하지 못하면 가져오기가 거부됩니다`)
    :offer.patch_holes
    ?word(`Import with a repair that covers its ${n===1?'missing face':`${n} holes`} with ${n===1?'a new flat face':'new flat faces'} (if the shell does not close, the import is refused)`,
     `빠진 면 ${n}곳을 새 평면으로 덮는 수리와 함께 가져오기(셸이 닫히지 않으면 가져오기가 거부됩니다)`)
    :word(`Import with a repair at a sewing gap of about ${offer.gap_mm} mm (an estimate; if the shell does not close, the import is refused)`,
     `틈 약 ${offer.gap_mm} mm로 꿰매는 수리와 함께 가져오기(추정값이며, 셸이 닫히지 않으면 가져오기가 거부됩니다)`)));
   // the kernel's tests by name and number, under the reader's text (the words above say what they find)
   if(offer.hand_over&&checks)nameCell.append(' ',el('details',{className:'cad-step-reader cad-step-offer-tests'},el('summary',{},word('The file reader\'s own words (English)','파일 읽기의 원문(영어)')),el('span',{translate:false},checks)));
  }
  // version 16 section 4.9: the user accepts a solid that fails only the tests the section lets through; the
  // import then carries "accept": "kernel_check" and every result that uses the body says so
  if(accept&&(r.acceptable||r.judged===false)){
   const box=ways.accept=el('input',{type:'checkbox',className:'cad-step-accept'});box.dataset.solid=r.key;
   box.onchange=()=>{r.acceptWith=box.checked;if(box.checked&&ways.repair?.checked){ways.repair.checked=false;r.repairWith=null;}chosen();};
   nameCell.append(el('br'),el('label',{className:'cad-step-accept-offer'},box,' ',r.acceptable
    ?word('Accept it as read: import it although the strict check fails, and say so with every result that uses it',
     '읽은 그대로 받아들이기: 엄격한 검사를 통과하지 못해도 가져오고, 이 솔리드를 쓰는 모든 결과에 그 사실을 알림')
    :word('Accept it as read if the import finds it acceptable: not judged here; the import judges it, and refuses it with the reason if it is not',
     '가져오기가 받아들일 수 있다고 보면 읽은 그대로 받아들이기: 여기서는 판정하지 못했으며, 가져오기가 판정하고 받아들일 수 없으면 이유와 함께 거부합니다')));
  }
  // the row's own notes (a part's are listed once below the table); the open shell's is the line above
  const notes=r.notes.filter(n=>n.kind!=='open_shell');
  if(notes.length)nameCell.append(noteList(notes,word,'cad-step-notes'));
  const kinds=surfacesText(r);
  table.append(el('tr',{dataset:{solid:r.key,closed:String(r.closed)}},el('td',{},pick),nameCell,el('td',{},where),el('td',{},faces,...(kinds?[el('br'),el('span',{className:'muted cad-step-surfaces'},word(kinds.en,kinds.ko))]:[])),
   // the columns keep their places (one cell each), so a row reads the same for every solid
   ...(r.acceptable?[el('td',{},num(r.acceptable.volume_mm3)),el('td',{className:'cad-step-uncertain'},word('uncertain','불확실'))]
    // version 16 section 4.11: measured on the solid as read, before the import sets its apexes or poles
    :r.fixed?[el('td',{className:'muted cad-step-after-import'},word('after import','가져온 뒤')),el('td',{className:'muted cad-step-after-import'},word('after import','가져온 뒤'))]
    :r.reliable===false?[el('td',{className:'cad-step-uncertain'},word('uncertain (needs repair)','불확실(수리 필요)')),el('td',{className:'cad-step-uncertain'},word('uncertain','불확실'))]
    :[el('td',{},num(shownVolume(r))),el('td',{},num(r.area_mm2))]),el('td',{},r.size_mm?r.size_mm.join(' × '):'—',...unitNote(r))));
 }
 if(wayBox){
  const radio=(value,checked,disabled)=>{const r=el('input',{type:'radio',name:'cad-step-way',value,checked,disabled});r.onchange=()=>{if(r.checked){way.value=value;update();}};return r;};
  // version 16 section 27: with an assembly open the file's parts are added to it; with a part open, the part and the
  // file make a new assembly (the part as it is, then the file's parts)
  const mode=assembly.mode??'new',counts=assembly.ok&&Number.isFinite(assembly.parts)
   ?[`${assembly.parts} part definition${assembly.parts===1?'':'s'} and ${assembly.instances} instance${assembly.instances===1?'':'s'}, each fixed where the file places it`,
    `부품 정의 ${assembly.parts}개와 인스턴스 ${assembly.instances}개, 각각 파일이 놓은 자리에 고정`]:null;
  const desc=!counts?null:mode==='add'?word(`${counts[0]}; added to this assembly`,`${counts[1]}; 이 조립체에 더함`)
   :mode==='combine'?word(`this part, then ${counts[0]}; opens as a new model`,`이 부품, 그다음 ${counts[1]}; 새 모델로 엶`)
   :word(`${counts[0]}; opens as a new model`,`${counts[1]}; 새 모델로 엶`);
  const [partWords,wholeWords]=mode==='add'?[['Chosen solids as one new part of this assembly','고른 솔리드를 이 조립체의 새 부품 하나로'],['The file\'s parts, added to this assembly','파일의 부품을 이 조립체에 더하기']]
   :mode==='combine'?[['Chosen solids into this part','고른 솔리드를 이 부품에'],['This part and the file as a new assembly','이 부품과 파일을 새 조립체로']]
   :[['Chosen solids into a part','고른 솔리드를 부품으로'],['As an assembly','조립체로']];
  wayBox.append(el('label',{},radio('part',true,false),' ',word(...partWords)),
   el('label',{},radio('assembly',false,!assembly.ok),' ',word(...wholeWords),...(desc?[' ',el('span',{className:'muted'},`(${desc})`)]:[])));
  if(!assembly.ok){
   const why=assembly.held?{en:'An assembly opens as a new model, and a project holds one 3D model: import the file in a new tab to open it as an assembly.',
    ko:'조립체는 새 모델로 열리는데 프로젝트에는 3D 모델이 하나만 들어갑니다. 조립체로 열려면 새 탭에서 파일을 가져오세요.'}:assembly.words;
   wayBox.append(el('p',{id:'cad-step-assembly-refused',className:'validation-warning',role:'note'},word(why.en,why.ko)));
  }
 }
 const facts=el('p',{id:'cad-step-facts'},el('span',{translate:false},fileName),` · ${iges?'IGES':schemaName(head.schema)??'—'}${head.system?' · '+head.system:''}`,
  ...(units?[' · ',el('span',{className:'cad-step-units'},word(units.en,units.ko))]:[]));
 // the warnings about no solid in particular; those about a solid or a part are shown with it
 const fileNotes=diagnosis.file;
 const warnings=noteList(fileNotes,word,null);warnings.id='cad-step-warnings';warnings.setAttribute('aria-label',word('Reader warnings','읽기 경고'));
 const parts=Object.entries(diagnosis.parts),partNotes=el('ul',{id:'cad-step-part-notes','aria-label':word('Notes about parts','부품 알림')});
 for(const [part,list] of parts)partNotes.append(el('li',{},el('strong',{},word('Part ','부품 '),el('span',{translate:false},part)),noteList(list,word,null)));
 // solids that become importable by a repair or by accepting them (the boxes offered in their rows)
 const offeredRows=rows.filter(r=>!r.pickable&&((repair&&repairOffer(r))||(accept&&r.acceptable)));
 const offered={count:offeredRows.length,repair:offeredRows.some(r=>repair&&repairOffer(r)),accept:offeredRows.some(r=>accept&&r.acceptable)};
 const words=summaryWords({...diagnosisSummary(diagnosis),offered});
 const cancel=el('button',{type:'button',id:'cad-step-cancel'},word('Cancel','취소'));
 dialog.append(el('h2',{id:'cad-step-title'},iges?word('Import IGES','IGES 가져오기'):word('Import STEP','STEP 가져오기')),facts,
  rows.length?el('p',{id:'cad-step-summary',role:'status'},word(words.en,words.ko)):'',
  wayBox??'',
  fileNotes.length?el('section',{},el('h3',{},word('Warnings','경고')),warnings):'',
  rows.length?table:el('p',{},word('The file holds no solid.','파일에 솔리드가 없습니다.')),
  parts.length?partNotes:'',
  footnote,
  el('div',{className:'dialog-buttons'},go,cancel));
 update();
 document.body.append(dialog);
 return new Promise(resolve=>{
  const done=value=>{dialog.close();dialog.remove();resolve(value);};
  go.onclick=()=>done(way.value==='assembly'?(assembly?.usesRows?{assembly:true,solids:pickedSelections(rows,picked)}:{assembly:true}):pickedSelections(rows,picked));cancel.onclick=()=>done(null);
  dialog.addEventListener('cancel',e=>{e.preventDefault();done(null);});
  if(typeof dialog.showModal==='function')dialog.showModal();else dialog.setAttribute('open','');
 });
}

/** The notice of a file opened as an assembly (version 16 section 4.2.2), {en, ko}. */
export function assemblyNotice(fileName,doc){
 const n=doc.parts.length,m=doc.instances.length;
 return {en:`Opened ${fileName} as an assembly: ${n} part definition${n===1?'':'s'} and ${m} instance${m===1?'':'s'}, each fixed where the file places it. Delete an instance's fixed constraint to place it by mates instead.`,
  ko:`${fileName}을(를) 조립체로 열었습니다: 부품 정의 ${n}개와 인스턴스 ${m}개이며, 각각 파일이 놓은 자리에 고정되어 있습니다. 메이트로 배치하려면 인스턴스의 고정 구속을 지우세요.`};
}

/**
 * File › Import CAD file… (a STEP or IGES file): read the chosen file strictly, list its solids, and add the picked ones in one
 * history entry. into: the open CAD document, or null to make a new version 7 model named after the
 * file. ops: the document operations ({addImport, blankCadDocument}). Returns nothing; reports through
 * say({en, ko}).
 */
/** The params of a refused listing, with `kind: 'list'` on the CAD worker's memory refusal (version 16 section 30), whose
 * words say it was reading a file; any other refusal's params as they came. */
export function listParams(reply){
 const p=reply?.params??null;
 return reply?.code==='CAD_WORKER'&&p?.reason==='memory'&&p.kind===undefined?{...p,kind:'list'}:p;
}

export async function importStepFile(file,{into,ops,request,word,apply,openNew,say,refusal,label}){
 if(typeof ops?.addImport!=='function')return say({en:'This Studio cannot add STEP imports to a model yet.',ko:'이 Studio는 아직 모델에 STEP 가져오기를 더할 수 없습니다.'});
 let text;
 try{text=decodeStepFile(new Uint8Array(await file.arrayBuffer()));if(utf8Bytes(text)>FILES_LIMIT)checkFilesLimit({files:[]},utf8Bytes(text));}
 catch(e){return say(refusal(e,into));}
 let reply;
 try{reply=await request('/api/model3d/cad/step-list',{name:file.name,text});}
 // a stopped wait (CAD_CANCELLED) is worded as a refusal; any other failure keeps its message
 catch(e){return say(e?.code?refusal(e,into):{en:e.message,ko:e.message});}
 // version 16 section 30: a listing's memory refusal is worded as reading a file (kind 'list', as a stopped wait is)
 if(!reply?.ok)return say(refusal({code:reply?.code,params:listParams(reply),path:reply?.path,message:reply?.refused},into));
 const base0=into??null;
 // version 16: an open solid may be imported with a repair, offered only where the model can hold one
 const canRepair=typeof ops.addFeature==='function'&&(base0?base0.version>=16:true);
 // version 16 section 4.9: a solid that fails only the strict check may be accepted in a version 16 model
 // version 16 section 4.2.2: the assembly is built before the dialog, with no request, so a refusal is said there
 let built=null,assembly=null,added=null;
 const tree=offersAssembly(reply),intoAssembly=base0?.kind==='assembly';
 // version 16 section 27: a file added to an open assembly (its parts, or the chosen solids as one new part), or an open
 // part and the file made into a new assembly; the add is built before the dialog, with no request
 const adding=(listing,solids=null)=>addCadFile(intoAssembly?base0:makeCadAssembly(base0),{name:file.name,text,listing,solids});
 const flat={...reply,tree:null};
 if(intoAssembly){
  if(tree)try{added=adding(reply);assembly={ok:true,mode:'add',parts:added.parts.length,instances:added.instances.length};}
  catch(e){assembly={ok:false,mode:'add',words:assemblyRefusalText(e)};}
 }else if(base0&&base0.version>=16){
  if(tree)try{added=adding(reply);assembly={ok:true,mode:'combine',parts:added.parts.length,instances:added.instances.length};}
  catch(e){assembly={ok:false,mode:'combine',words:assemblyRefusalText(e)};}
  else assembly={ok:true,mode:'combine',usesRows:true};
 }else if(tree){
  if(base0)assembly={ok:false,held:true};
  else try{built=buildStepAssembly(file.name,text,reply);assembly={ok:true,parts:built.parts.length,instances:built.instances.length};}
  catch(e){assembly={ok:false,words:assemblyRefusalText(e)};}
 }
 // the solids may be repaired or accepted, as in a part import, also as a part added to an assembly
 const solids=await chooseSolids(reply,file.name,word,{repair:canRepair,accept:base0?base0.version>=16:true,assembly,adding:intoAssembly});
 if(solids?.assembly&&built){
  const checked=await openNew(built);
  if(checked===undefined||checked?.ok)say(assemblyNotice(file.name,built));
  return;
 }
 const addLabel=n=>cadLabel(`Add ${n} to the assembly`,`${n}을(를) 조립체에 더하기`);
 // the picked solids as the dialog gives them, with their names, colours, repairs and acceptance
 const pick=list=>list.map(x=>({...x,occurrence:[...(x.occurrence??[])]}));
 if(intoAssembly&&(solids?.assembly||solids?.length)){
  let out;try{out=solids.assembly?added:adding(flat,pick(solids));}catch(e){return say(refusal(e,base0));}
  const checked=await apply(out.doc,addLabel(file.name));
  if(checked===undefined||checked?.ok)say(addFileNotice(file.name,out));
  return;
 }
 if(solids?.assembly&&assembly?.mode==='combine'){
  // the new model's history starts at the part as an assembly; the add is its one Undo step
  let whole,out;
  try{whole=makeCadAssembly(base0);out=addCadFile(whole,{name:file.name,text,...(assembly.usesRows?{listing:flat,solids:pick(solids.solids??[])}:{listing:reply})});}
  catch(e){return say(refusal(e,base0));}
  const opened=await openNew(whole);
  if(opened!==undefined&&!opened?.ok)return;
  const checked=await apply(out.doc,addLabel(file.name));
  if(checked===undefined||checked?.ok)say(addFileNotice(file.name,out));
  return;
 }
 if(!solids?.length)return;
 const base=into??ops.blankCadDocument(modelNameOf(file.name),'mm');
 let next;
 try{
  const made=ops.addImport(base,{name:file.name,text,solids});next=made.doc;
  // each import with a repair is followed by that repair, in the same history entry
  solids.forEach((s,i)=>{if(s.repair&&made.bodies?.[i])next=ops.addFeature(next,{op:'repair',body:made.bodies[i],...s.repair}).doc;});
 }
 catch(e){return say(refusal(e,base));}
 // the notice once the model replays: a refused replay (a worker timeout, an invalid solid) shows its own
 // refusal, and Messages must not say the import was made. A host that answers nothing (undefined) is
 // taken as accepting.
 const checked=await (into?apply(next,label(file.name,solids.length)):openNew(next));
 if(checked===undefined||checked?.ok)say(importNotice(file.name,into,next,checked));
}

/**
 * File › Export › STEP file…: the worker writes the model's bodies (AP242, mm); the browser saves the
 * text under the model name + .step. Nothing in the model changes.
 */
export async function exportStepFile(doc,{request,save,say,refusal}){
 // version 13: an assembly is refused as the worker and the server refuse it (CAD_EXPORT at /kind)
 if(doc?.kind==='assembly')return say(refusal({code:'CAD_EXPORT',params:{reason:'assembly'},path:'/kind'},doc));
 let reply;
 try{reply=await request('/api/model3d/cad/step-export',{doc});}
 catch(e){return say(e?.code?refusal(e,doc):{en:e.message,ko:e.message});}
 if(!reply?.ok)return say(refusal({code:reply?.code,params:reply?.params,path:reply?.path,message:reply?.refused},doc));
 save(exportFileName(doc),reply.text);
}

/**
 * The STEP files a document keeps, each with Replace… (cad_stage7c.md section 1.4): the chosen file is
 * decoded strictly as on import and given to replaceCadFile (`ops.replaceCadFile`); the edit is applied
 * with its contact pairs matched in the same history entry (apply(next, label, {contacts})). In an
 * assembly each part definition's files are listed and replaced through the part edit (
 * replaceCadPartFile: editCadPart with replaceCadFile, and a remapped import's faces unresolved on every
 * instance), and the match covers every instance of that part definition. say({en, ko}) reports a refusal, worded by refusal(e, doc). Both texts
 * are listed first through request('/api/model3d/cad/step-list', {name, text}) (stage 7c section 1.4:
 * each import keeps or is remapped to its solid); a refused listing or replacement changes nothing.
 * `notice`, the document's cadOperationNotice, says each remap of the last replacement.
 * Returns the section, or null when the document keeps no file.
 */
/**
 * The lines of an assembly file's replacement (version 16 section 4.3), [{key, en, ko}] from the notice's `moved`
 * (instances kept where the user placed them), `vanished` (instances whose placement the new file no longer has) and
 * `kept_files` (part definitions whose part the new file no longer has, kept with the old text). Instances are named
 * by their name and ID.
 */
export function assemblyReplaceLines(notice,doc){
 const who=ids=>ids.map(id=>{const x=(doc?.instances??[]).find(i=>i.id===id);return x?.name?`${x.name} (${id})`:id;}).join(', ');
 const part=id=>{const p=(doc?.parts??[]).find(q=>q.id===id);return p?.name?`${p.name} (${id})`:id;};
 const out=[];
 if(notice?.moved?.length)out.push({key:'moved',en:`Kept where you placed them, not moved to the new file's positions: ${who(notice.moved)} (moved, or held by mates instead of a fixed constraint).`,
  ko:`새 파일의 위치로 옮기지 않고 사용자가 놓은 자리에 두었습니다: ${who(notice.moved)} (옮겼거나 고정 구속 대신 메이트로 배치함).`});
 if(notice?.vanished?.length)out.push({key:'vanished',en:`The new file no longer places ${who(notice.vanished)}: kept where they were, with their part, and no longer linked to the file.`,
  ko:`새 파일은 더 이상 ${who(notice.vanished)}을(를) 배치하지 않습니다. 부품과 함께 있던 자리에 두고, 파일과의 연결은 끊었습니다.`});
 for(const k of notice?.kept_files??[])out.push({key:'kept_file',en:`The new file no longer has the part of ${part(k.part)}: it keeps the old file's text as its own file ${k.file}. Delete it and its instances to drop that text.`,
  ko:`새 파일에는 ${part(k.part)}의 부품이 없습니다. 이 부품 정의는 이전 파일의 내용을 자기 파일 ${k.file}로 지킵니다. 그 내용을 버리려면 부품 정의와 인스턴스를 지우세요.`});
 return out;
}

export function mountStepFiles(host,doc,{word,apply,ops,say=null,refusal,request=null,notice=null}){
 const assembly=doc?.kind==='assembly';
 // version 16 section 4.2.4: an assembly built from a file holds it in its own files, replaced over every part at once
 const files=assembly?[...(doc.files??[]).map(f=>({...f,key:f.id,part:null,whole:true})),...(doc.parts??[]).flatMap(p=>(p.files??[]).map(f=>({...f,key:`${p.id}/${f.id}`,part:p.id})))]
  :(doc?.files??[]).map(f=>({...f,key:f.id,part:null}));
 if(!files.length)return null;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const box=el('section',{id:'cad-step-files'},el('h3',{},word('STEP files','STEP 파일'))),root=box;
 const ul=el('ul',{});
 for(const f of files){
  const pick=el('input',{type:'file',accept:'.step,.stp',hidden:true,dataset:{replaceFile:f.key}});
  const able=typeof (f.whole?ops?.replaceCadAssemblyFile:assembly?ops?.replaceCadPartFile:ops?.replaceCadFile)==='function'&&typeof request==='function';
  const button=el('button',{type:'button',disabled:!able},word('Replace…','교체…'));
  button.onclick=()=>pick.click();
  pick.onchange=async()=>{
   const chosen=pick.files?.[0];pick.value='';if(!chosen)return;
   let next;
   try{
    const text=decodeStepFile(new Uint8Array(await chosen.arrayBuffer()));
    // the solid lists of the old and the new text, which the replacement compares import by import
    const list=async(n,t)=>{const r=await request('/api/model3d/cad/step-list',{name:n,text:t});
     if(!r?.ok)throw Object.assign(new Error(r?.refused??'The STEP file cannot be listed.'),{code:r?.code??null,params:listParams(r),path:r?.path??null});
     return r;};
    const listed={before:await list(f.name,f.text),after:await list(chosen.name,text)};
    if(!root.isConnected)return;      // drawn again meanwhile: this panel's document is no longer the model's
    const entry={name:chosen.name,text,listed};
    next=f.whole?ops.replaceCadAssemblyFile(doc,f.id,entry):assembly?ops.replaceCadPartFile(doc,f.part,f.id,entry):ops.replaceCadFile(doc,f.id,entry);
   }catch(e){return say(refusal(e,doc));}
   if(next===doc||JSON.stringify(next)===JSON.stringify(doc))return;
   const scope=assembly&&!f.whole?new Set((doc.instances??[]).filter(i=>i.part===f.part).map(i=>i.id)):null;
   apply(next,{en:`Replace ${f.name} by ${chosen.name}`,ko:`${f.name}을(를) ${chosen.name}(으)로 교체`},{contacts:{scope}});
  };
  const name=el('span',{translate:false});name.textContent=`${assembly&&!f.whole?`${f.part} · `:''}${f.id} · ${f.name} · ${f.bytes} B`;
  ul.append(el('li',{dataset:{file:f.key}},name,' ',button,pick));
 }
 // stage 7c section 1.4: the last replacement's remaps (cadOperationNotice's `remapped`)
 for(const r of notice?.remapped??[]){
  const p=el('p',{className:'cad-step-files-remapped',dataset:{import:r.import}});
  p.textContent=r.from===r.to
   ?word(`${r.import} still reads solid #${r.to}, but its face count changed: its faces were numbered anew, so pick them again.`,
    `${r.import}은(는) 여전히 솔리드 #${r.to}을(를) 읽지만 면 개수가 바뀌었습니다. 면 번호가 새로 매겨졌으니 면을 다시 고르세요.`)
   :word(`${r.import} now reads solid #${r.to} of the new file (was #${r.from}): its faces were numbered anew, so pick them again.`,
    `${r.import}은(는) 이제 새 파일의 솔리드 #${r.to}을(를) 읽습니다(이전 #${r.from}). 면 번호가 새로 매겨졌으니 면을 다시 고르세요.`);
  box.append(p);
 }
 // version 16 section 4.3: what replacing an assembly's file left as it was (assemblyReplaceLines)
 for(const t of assemblyReplaceLines(notice,doc)){const p=el('p',{className:'cad-step-files-assembly',dataset:{kind:t.key}});p.textContent=word(t.en,t.ko);box.append(p);}
 // version 16 section 4.3: names and colours the replacement kept although the new file differs, and those it filled
 const hex=c=>'#'+c.map(x=>Math.round(x*255).toString(16).padStart(2,'0')).join('');
 for(const d of notice?.appearance??[]){
  const p=el('p',{className:'cad-step-files-kept',dataset:{import:d.import}});
  const en=[],ko=[];
  if(d.name){en.push(`the name “${d.name.file}”`);ko.push(`이름 “${d.name.file}”`);}
  if(d.color){en.push(`the colour ${hex(d.color.file)}`);ko.push(`색 ${hex(d.color.file)}`);}
  const kept=[d.name?`“${d.name.kept}”`:'',d.color?hex(d.color.kept):''].filter(Boolean).join(', ');
  p.textContent=word(`The new file gives ${d.import} ${en.join(' and ')}; the model keeps its own (${kept}). Rename or recolour it to take the file's.`,
   `새 파일은 ${d.import}에 ${ko.join('과(와) ')}을(를) 줍니다. 모델은 자기 값(${kept})을 지킵니다. 파일 값을 쓰려면 이름이나 색을 바꾸세요.`);
  box.append(p);
 }
 for(const d of notice?.filled??[]){
  const p=el('p',{className:'cad-step-files-filled',dataset:{import:d.import}});
  const keys=d.keys.map(k=>k==='name'?['name','이름']:['colour','색']);
  p.textContent=word(`${d.import} had no ${keys.map(k=>k[0]).join(' or ')}; it now has the new file's.`,
   `${d.import}에 ${keys.map(k=>k[1]).join('과(와) ')}이(가) 없어 새 파일의 값을 넣었습니다.`);
  box.append(p);
 }
 const note=el('p',{role:'status',className:'cad-step-files-note'});
 say??=t=>{if(t)note.textContent=word(t.en,t.ko);};
 box.append(ul,note);host.append(box);
 return box;
}
