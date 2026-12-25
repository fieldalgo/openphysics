// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the contact adapter (server side physics2d_contact.py): mechanics.contact2d, planar contact between
// bodies or against a rigid line or cylinder, on four routes (frictionless or with friction, small or large sliding).
// Its setters change values only (geometry, contact surfaces and the shape of a rigid surface are edited in the
// document) and refuse in named words before the document changes. Each tree row lists its fields: a quantity (a
// number and a unit of the row's kind, written as typed, never converted), a number, a choice, a vector of two
// quantities ("x, y") or the load path's table. One setter, setRow, writes a row's fields. A run estimated over 30 s
// asks first (S9). The unit spellings accepted are the reader's own (each is checked against Document.validate by the
// tests).

export const ID='contact2d';
export const CONTACT='mechanics.contact2d';
export const TYPES=Object.freeze([CONTACT]);
export const EXAMPLES_URL='/static/physics2d-contact-examples.json';
export const CONFIRM_ABOVE_SECONDS=30;
export const MAX_STEPS=200;

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Contact (2D)',kind:'Contact (2D)',entry:'Contact solve',sliding:'Sliding',small:'small',large:'large',
  friction:'Friction coefficient (every pair)',pair_friction:'Friction coefficient of this pair',multipliers:'Multipliers',
  standard:'standard',dual:'dual',pair:'Contact pair',material:'Material',youngs_modulus:'Young\'s modulus',
  poisson_ratio:'Poisson\'s ratio',prescribed:'Prescribed displacement',traction:'Traction',load_path:'Load path',
  load_factor:'Load factor (a comma-separated list)',translation:'Translation of {pair} (rows of x, y; one row per step)',
  center:'Centre (x, y)',radius:'Radius',displacement:'Displacement (x, y)',point:'Point (x, y)',normal:'Normal (x, y)',
  x:'x',y:'y',value:'Value (x, y)',mesh:'Element size',read_only:'edited in the document',
  route_frictionless:'frictionless, small sliding (one solve)',route_frictional:'Coulomb friction, small sliding',
  route_large:'frictionless, large sliding',route_large_frictional:'Coulomb friction, large sliding',
  against_master:'against {master}',against_line:'against a rigid line',against_cylinder:'against a rigid cylinder',
  steps:'{n} steps',unsettled_title:'The load path does not settle',unsettled_step:'Did not settle: step {k} of {m}.',
  unsettled_last:'Last settled: step {k}.',unsettled_none:'No step settled.',unsettled_next:'Next step: more load steps before step {k} (a finer load path).',
  unsettled_large:'Or run it with sliding: large (the surfaces are paired again at each step).',
  unsettled_unknown:'Did not settle at a step the kind does not name ({m} steps).',unsettled_next_any:'Next step: more load steps (a finer load path).'}),
 ko:Object.freeze({title:'접촉(2D)',kind:'접촉(2D)',entry:'접촉 풀이',sliding:'미끄러짐',small:'작은',large:'큰',
  friction:'마찰 계수(모든 짝)',pair_friction:'이 짝의 마찰 계수',multipliers:'승수',
  standard:'표준',dual:'쌍대',pair:'접촉 짝',material:'재료',youngs_modulus:'영률',
  poisson_ratio:'푸아송비',prescribed:'지정 변위',traction:'견인력',load_path:'하중 경로',
  load_factor:'하중 계수(쉼표로 나눈 목록)',translation:'{pair}의 이동(x, y 행; 걸음마다 한 행)',
  center:'중심(x, y)',radius:'반지름',displacement:'변위(x, y)',point:'점(x, y)',normal:'법선(x, y)',
  x:'x 성분',y:'y 성분',value:'값(x, y)',mesh:'요소 크기',read_only:'문서에서 고침',
  route_frictionless:'마찰 없음, 작은 미끄러짐(한 번 풂)',route_frictional:'쿨롱 마찰, 작은 미끄러짐',
  route_large:'마찰 없음, 큰 미끄러짐',route_large_frictional:'쿨롱 마찰, 큰 미끄러짐',
  against_master:'{master}에 대해',against_line:'강체 직선에 대해',against_cylinder:'강체 원기둥에 대해',
  steps:'{n}걸음',unsettled_title:'하중 경로가 자리 잡지 않습니다',unsettled_step:'자리 잡지 않음: {m}걸음 중 {k}번째.',
  unsettled_last:'마지막으로 자리 잡은 걸음: {k}번째.',unsettled_none:'자리 잡은 걸음이 없습니다.',unsettled_next:'다음 단계: {k}번째 걸음 앞에 하중 걸음을 더 두세요(더 촘촘한 하중 경로).',
  unsettled_large:'또는 sliding: large로 푸세요(걸음마다 면을 다시 짝짓습니다).',
  unsettled_unknown:'종류가 밝히지 않은 걸음에서 자리 잡지 않았습니다({m}걸음).',unsettled_next_any:'다음 단계: 하중 걸음을 더 두세요(더 촘촘한 하중 경로).'}),
});
export const W=STRINGS.en;
const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A contact document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||e.type!==CONTACT)fail(`The contact adapter runs ${CONTACT}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=()=>W.kind;
const frictional=e=>e.friction_coefficient!==undefined&&e.friction_coefficient!==null||Object.values(e.contact??{}).some(c=>c.friction_coefficient!==undefined&&c.friction_coefficient!==null);
export const routeOf=e=>{const large=(e.sliding??'small')==='large';return frictional(e)?(large?'large_frictional':'frictional'):(large?'large':'frictionless');};
const masterOf=c=>c.master!==undefined?'master':c.rigid_line?'rigid_line':c.rigid_cylinder?'rigid_cylinder':null;

// The reader decides: a field names the quantity the kind's reader reads at its path (simcase's slots), the form lists
// that quantity's menu from the server's /api/quantities (no second copy here), and a setter checks only that a value is
// a number and a unit (or a number). The unit, the sign and the range are the reader's: the check route answers each
// edit and its refusal is shown at the row. So the page refuses nothing the reader accepts.
let MENUS=null;
/** The reader's menus ({quantity: {unit, menu}}), from /api/quantities; the shell passes them (menusUrl). */
export function useMenus(table){MENUS=table&&typeof table==='object'?table:null;}
export const menuOf=quantity=>MENUS?.[quantity]?.menu??null;
export const MENUS_URL='/api/quantities';
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind, written as typed (trimmed, its spacing kept); refused in named words. */
export function quantity(raw,name,what){
 const m=QNUM.exec(String(raw??'')),menu=menuOf(name);
 if(!m)fail(`Enter ${what} as a number and a unit${menu?` such as 1 ${menu[0]}`:''}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 if(!(m[2]??'').trim())fail(`Give ${what} a unit${menu?` (${menu.join(', ')})`:''}.`);
 return String(raw).trim();
}
/** A dimensionless value: a finite number (its range is the reader's). */
function number(raw,what){
 const t=String(raw??'').trim(),v=Number(t);
 if(t===''||!Number.isFinite(v))fail(`Enter ${what} as a number.`);
 return v;
}
/** "x, y": two quantities of a kind (each written as typed), or two numbers for a direction. */
function pair2(raw,name,what){
 const parts=String(raw??'').split(',').map(s=>s.trim());
 if(parts.length!==2||parts.some(p=>p===''))fail(`Enter ${what} as two values, x and y, separated by a comma.`);
 if(name==='number')return parts.map(p=>number(p,`each component of ${what}`));
 return parts.map((p,i)=>quantity(p,name,`the ${'xy'[i]} component of ${what}`));
}
/** The load factors, a comma-separated list of numbers (1 to MAX_STEPS of them); written as the reader's tagged
 * array of bare numbers, {values: [...]}, whatever their count. */
export function factorList(raw){
 const parts=String(raw??'').split(',').map(s=>s.trim()).filter(s=>s!=='');
 if(!parts.length||parts.length>MAX_STEPS)fail(`The load factor is a list of 1 to ${MAX_STEPS} numbers.`);
 return parts.map(p=>number(p,'each load factor'));
}
/** A pair's translation rows, "x, y; x, y; …" (lengths, each written as typed; 1 to MAX_STEPS rows). */
export function translationRows(raw){
 const rows=String(raw??'').split(/[;\n]/).map(s=>s.trim()).filter(s=>s!=='');
 if(!rows.length||rows.length>MAX_STEPS)fail(`A translation has 1 to ${MAX_STEPS} rows of x, y.`);
 return rows.map((r,k)=>pair2(r,'displacement',`row ${k+1} of the translation`));
}
const shown=v=>v===undefined||v===null?'—':Array.isArray(v)?`(${v.map(shown).join(', ')})`:isObject(v)?Object.entries(v).map(([k,x])=>`${k} ${shown(x)}`).join(', '):String(v);
const pairText=v=>Array.isArray(v)?v.join(', '):'';
const rowsText=rows=>Array.isArray(rows)?rows.map(r=>r.join(', ')).join('; '):'';

/** The load path's row count: the load factors', else the first translation's, else 1. */
const factorValues=f=>Array.isArray(f)?f:Array.isArray(f?.values)?f.values:f===undefined||f===null?null:[f];
export function pathRows(e){
 const p=e.load_path??{},f=factorValues(p.load_factor??e.load_factors);
 if(f)return f.length;
 const t=Object.values(p.translation??{});return t.length?t[0].length:1;
}

/** The rows of the tree: [key, label, text, fields]; a field is {path, label, quantity (the reader's at that path),
 * kind, optional} with path from the physics entry (or, with root, from the document). Kinds: none (a number and a
 * unit), 'number', a choice list, 'vector' (two quantities), 'direction' (two numbers), 'factors' or 'translation'. */
export function rows(doc){
 const {e}=entryOf(doc),route=routeOf(e),out=[['type',W.kind,`${CONTACT} · ${W[`route_${route}`]}`,[]]];
 const add=(key,label,text,fields)=>out.push([key,label,text,fields]);
 add('entry',W.entry,`${W.sliding} ${W[e.sliding??'small']}${frictional(e)?`, μ ${shown(e.friction_coefficient)}, ${W.multipliers} ${W[e.multipliers??'standard']}`:''}`,
  [{path:['sliding'],label:W.sliding,kind:[['small',W.small],['large',W.large]]},
   {path:['friction_coefficient'],label:W.friction,kind:'number',quantity:'friction_coefficient',optional:true},
   ...(frictional(e)?[{path:['multipliers'],label:W.multipliers,kind:[['standard',W.standard],['dual',W.dual]]}]:[])]);
 for(const [m,v] of Object.entries(doc.materials??{}))add(`material.${m}`,`${W.material}: ${m}`,`E ${shown(v.youngs_modulus)}, ν ${shown(v.poisson_ratio)}`,
  [{path:['youngs_modulus'],root:['materials',m],label:W.youngs_modulus,quantity:'youngs_modulus'},
   {path:['poisson_ratio'],root:['materials',m],label:W.poisson_ratio,kind:'number',quantity:'poisson_ratio'}]);
 for(const [pair,c] of Object.entries(e.contact??{})){
  const shape=masterOf(c),fields=[{path:['contact',pair,'friction_coefficient'],label:W.pair_friction,kind:'number',quantity:'friction_coefficient',optional:true}];
  if(shape==='rigid_cylinder')fields.push({path:['contact',pair,'rigid_cylinder','center'],label:W.center,kind:'vector',quantity:'position'},
   {path:['contact',pair,'rigid_cylinder','radius'],label:W.radius,quantity:'length'},
   {path:['contact',pair,'rigid_cylinder','displacement'],label:W.displacement,kind:'vector',quantity:'displacement',optional:true});
  if(shape==='rigid_line')fields.push({path:['contact',pair,'rigid_line','point'],label:W.point,kind:'vector',quantity:'position'},
   {path:['contact',pair,'rigid_line','normal'],label:W.normal,kind:'direction',quantity:'normal_direction'},
   {path:['contact',pair,'rigid_line','displacement'],label:W.displacement,kind:'vector',quantity:'displacement',optional:true});
  const against=shape==='master'?words('against_master',{master:c.master}):shape==='rigid_line'?W.against_line:W.against_cylinder;
  add(`contact.${pair}`,`${W.pair}: ${pair}`,`${c.slave} ${against}`,fields);
 }
 if(route!=='frictionless'||e.load_path||e.load_factors){
  const rigid=Object.entries(e.contact??{}).filter(([,c])=>masterOf(c)!=='master').map(([q])=>q);
  add('load_path',W.load_path,words('steps',{n:pathRows(e)}),[{path:['load_path','load_factor'],label:W.load_factor,kind:'factors',quantity:'load_path_factor',optional:true},
   ...rigid.map(q=>({path:['load_path','translation',q],label:words('translation',{pair:q}),kind:'translation',quantity:'displacement',optional:true}))]);
 }
 for(const [tag,comps] of Object.entries(e.prescribed_displacement??{}))add(`prescribed.${tag}`,`${W.prescribed}: ${tag}`,shown(comps),
  ['x','y'].map(c=>({path:['prescribed_displacement',tag,c],label:W[c],quantity:'prescribed_displacement',optional:true})));
 for(const [tag,v] of Object.entries(e.traction??{}))add(`traction.${tag}`,`${W.traction}: ${tag}`,shown(v),[{path:['traction',tag],label:W.value,kind:'vector',quantity:'traction'}]);
 add('mesh',W.mesh,shown(doc.mesh?.element_size),[{path:['mesh','element_size'],root:[],label:W.mesh,quantity:'element_size'}]);
 return out;
}
export const treeRows=(doc,refusal=null)=>rows(doc).map(([key,label,text])=>[key,label,text+(refusal?.path&&rowOfPath(doc,refusal.path)===key&&key!=='type'?' ⚠':'')]);
const rowFields=(doc,key)=>(rows(doc).find(r=>r[0]===key)??fail(`No row ${key}.`))[3];
const holder=(out,f)=>{const {e}=entryOf(out);return f.root?(f.root.length?f.root.reduce((o,k)=>o?.[k],out):out):e;};
const getAt=(o,path)=>path.reduce((x,k)=>x?.[k],o);
/** A quantity written as {value, accept} (an accepted warning) reads and writes its value; accept is kept. */
const accepted=v=>isObject(v)&&'value' in v;
const valueOf=v=>accepted(v)?v.value:v;
/** The text a field's form shows for the document's value: a submitted text equal to it leaves the value as it is. */
function shownText(f,raw){
 const v=valueOf(raw);
 if(Array.isArray(f.kind))return String(v??f.kind[0][0]);
 if(f.kind==='vector'||f.kind==='direction')return pairText(v);
 if(f.kind==='factors')return (factorValues(v)??[]).join(', ');
 if(f.kind==='translation')return rowsText(v);
 return String(v??'');
}
function setAt(o,path,v){let x=o;for(const k of path.slice(0,-1)){if(!isObject(x[k]))x[k]={};x=x[k];}if(v===undefined)delete x[path.at(-1)];else x[path.at(-1)]=v;}
/** A row's fields: {label: raw}; a blank optional field is removed (the kind's default applies). The load path's
 * columns (the load factors and each translation) keep one length, as the kind requires: a change that leaves two
 * lengths is refused in named words. */
export function setRow(doc,key,values){
 const out=copy(doc),fields=rowFields(out,key);
 for(const f of fields){
  if(!(f.label in values))continue;
  const raw=values[f.label],h=holder(out,f),blank=String(raw??'').trim()==='',current=getAt(h,f.path);
  if(String(raw??'')===shownText(f,current))continue;     // unchanged: the document's own value, as it is written
  if(blank&&f.optional){setAt(h,f.path,undefined);continue;}
  const what=`the ${String(f.label).replace(/\s*\(.*\)$/,'').toLowerCase()}`;
  let v;
  if(Array.isArray(f.kind)){if(!f.kind.some(([x])=>x===raw))fail(`${f.label} is ${f.kind.map(([,t])=>t).join(' or ')}.`);v=raw;}
  else if(f.kind==='number')v=number(raw,what);
  else if(f.kind==='vector')v=pair2(raw,f.quantity,what);
  else if(f.kind==='direction')v=pair2(raw,'number',what);
  else if(f.kind==='factors'){const list=factorList(raw);   // the document's own form: a list (up to 3) or a tagged array
   v=Array.isArray(current)&&list.length<=3?list:isObject(current)?{...current,values:list}:{values:list};}
  else if(f.kind==='translation')v=translationRows(raw);
  else v=quantity(raw,f.quantity,what);
  setAt(h,f.path,accepted(current)?{...current,value:v}:v);
 }
 const {e}=entryOf(out),p=e.load_path??{};
 const lengths=[...(factorValues(p.load_factor)?[['load_factor',factorValues(p.load_factor).length]]:[]),...Object.entries(p.translation??{}).map(([q,r])=>[`translation of ${q}`,r.length])];
 if(new Set(lengths.map(([,n])=>n)).size>1)fail(`The load path's columns have one length: ${lengths.map(([k,n])=>`${k} ${n} rows`).join(', ')}.`);
 if(e.load_path&&!Object.keys(e.load_path.translation??{}).length)delete e.load_path.translation;
 if(e.load_path&&!Object.keys(e.load_path).length)delete e.load_path;
 if(!frictional(e))delete e.multipliers;
 return out;
}
export const setType=(doc,type)=>{if(type!==CONTACT)fail(`The contact type is ${CONTACT}.`);return copy(doc);};

/** The tree row a document path names. */
export function rowOfPath(doc,path){
 const parts=String(path??'').split('.').map(x=>x.replace(/\[.*$/,''));
 const have=k=>rows(doc).some(r=>r[0]===k);
 if(parts[0]==='mesh'||parts[0]==='geometry')return 'mesh';
 if(parts[0]==='materials'&&parts[1])return have(`material.${parts[1]}`)?`material.${parts[1]}`:'type';
 if(parts[0]==='physics'){
  const key=parts[2]??'',tag=parts[3];
  if(['sliding','friction_coefficient','multipliers'].includes(key))return 'entry';
  if(key==='contact'){const pairs=Object.keys(entryOf(doc).e.contact??{});   // a refusal of the whole contact: the sole pair's row
   return tag&&have(`contact.${tag}`)?`contact.${tag}`:pairs.length===1?`contact.${pairs[0]}`:'entry';}
  if(key==='load_path'||key==='load_factors')return have('load_path')?'load_path':'entry';
  if(key==='prescribed_displacement'&&tag&&have(`prescribed.${tag}`))return `prescribed.${tag}`;
  if(key==='traction'&&tag&&have(`traction.${tag}`))return `traction.${tag}`;
 }
 return 'type';
}

/** The lines of a load path that did not settle (a refusal's `unsettled`: the step that failed, the last that
 * settled, the steps, the sliding): what failed, the last settled step and one next step; with small sliding, also
 * large sliding. */
export function unsettledLines(u){
 const large=u.sliding==='small'?[W.unsettled_large]:[];
 if(!Number.isInteger(u.step))return [words('unsettled_unknown',{m:u.of}),W.unsettled_next_any,...large];
 return [words('unsettled_step',{k:u.step,m:u.of}),u.last>=1?words('unsettled_last',{k:u.last}):W.unsettled_none,
  words('unsettled_next',{k:u.step}),...large];
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 const row=rows(doc).find(r=>r[0]===selection);if(!row||!row[3].length)return '';
 const fields=row[3].map(f=>{const v=getAt(holder(doc,f),f.path);
  if(Array.isArray(f.kind))return h.select(f.label,f.label,f.kind,shownText(f,v));
  const text=shownText(f,v);
  const menu=menuOf(f.quantity),units=menu&&!(menu.length===1&&menu[0]==='1')?menu:null;   // a bare number lists no unit
  return h.input(f.label,`${f.label}${units?` (${units.join(', ')})`:''}`,text??'');}).join('');
 return h.form(`data-ct-row="${h.esc(selection)}"`,row[1],fields)+h.refusedAt(selection);
}
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 host.querySelectorAll('[data-ct-row]').forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d=new FormData(f);edit(x=>setRow(x,f.dataset.ctRow,Object.fromEntries([...d.entries()])));});
}
export const checkLines=()=>[];

/** The adapter as the shell registers it. */
export const CONTACT_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true,confirmAboveSeconds:CONFIRM_ABOVE_SECONDS,
 menusUrl:MENUS_URL,useMenus,
 unsettledLines});
