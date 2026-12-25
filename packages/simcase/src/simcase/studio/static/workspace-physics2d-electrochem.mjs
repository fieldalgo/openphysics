// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the electrochemistry adapter (server side physics2d_electrochem.py): electrochemistry.secondary2d and
// electrochemistry.tertiary2d, current distributions per metre of depth. Its setters change values only (regions and
// boundaries are edited in the document) and refuse in named words before the document changes. Each tree row lists
// its fields: a quantity (a number and a unit of the row's kind, written as typed, never converted), a number, or a
// choice. One setter, setRow, writes a row's fields. The stoichiometry, the reaction orders and the reference
// concentrations are shown read-only. A type opens from its shipped example. Runs estimated over 30 s ask first (S9).
// The unit spellings accepted are the reader's own (each is checked against Document.validate by the tests).

import {writtenNumber} from './workspace-number.mjs';
export const ID='electrochem2d';
export const SECONDARY='electrochemistry.secondary2d',TERTIARY='electrochemistry.tertiary2d';
export const TYPES=Object.freeze([SECONDARY,TERTIARY]);
export const EXAMPLES_URL='/static/physics2d-electrochem-examples.json';
export const CONFIRM_ABOVE_SECONDS=30;

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Electrochemistry (current distributions)',kind_secondary:'Electrochemistry (secondary)',kind_tertiary:'Electrochemistry (tertiary)',
  temperature:'Temperature',electrode:'Electrode',potential:'Prescribed potential',current_density:'Inward current density',collector:'Collector potential',
  bulk:'Bulk',flux:'Inward species flux',concentration:'Prescribed concentration',porous_electrode:'Porous electrode',porous_medium:'Porous medium',
  species:'Species',initial:'Initial concentration',material:'Material',times:'Study times',mesh:'Element size',
  kinetics:'Kinetics',butler_volmer:'Butler–Volmer',linear:'Linear',exchange_current_density:'Exchange current density',electrode_potential:'Electrode potential',
  anodic:'Anodic transfer coefficient',cathodic:'Cathodic transfer coefficient',equilibrium:'Equilibrium potential',electrons:'Electrons',
  electric_potential:'Electric potential',value:'Value',charge_number:'Charge number',diffusion_coefficient:'Diffusion coefficient',
  specific_interfacial_area:'Specific interfacial area',electrical_conductivity:'Electrical conductivity',porosity:'Porosity',
  effective_transport_factor:'Effective transport factor',end_time:'End time',time_steps:'Time steps',uneven:'uneven times are edited in the document',
  read_only:'edited in the document',transport:'Transport',of:'of {name}'}),
 ko:Object.freeze({title:'전기화학(전류 분포)',kind_secondary:'전기화학(2차)',kind_tertiary:'전기화학(3차)',
  temperature:'온도',electrode:'전극',potential:'지정 전위',current_density:'들어오는 전류 밀도',collector:'집전체 전위',
  bulk:'벌크',flux:'들어오는 화학종 유속',concentration:'지정 농도',porous_electrode:'다공 전극',porous_medium:'다공 매질',
  species:'화학종',initial:'초기 농도',material:'재료',times:'해석 시간',mesh:'요소 크기',
  kinetics:'반응 속도식',butler_volmer:'버틀러–볼머',linear:'선형',exchange_current_density:'교환 전류 밀도',electrode_potential:'전극 전위',
  anodic:'양극 전달 계수',cathodic:'음극 전달 계수',equilibrium:'평형 전위',electrons:'전자 수',
  electric_potential:'전기 전위',value:'값',charge_number:'전하수',diffusion_coefficient:'확산 계수',
  specific_interfacial_area:'비표면적',electrical_conductivity:'전기 전도도',porosity:'공극률',
  effective_transport_factor:'유효 수송 계수',end_time:'끝 시간',time_steps:'시간 걸음 수',uneven:'고르지 않은 시간은 문서에서 고칩니다',
  read_only:'문서에서 고침',transport:'수송',of:'{name}의'}),
});
export const W=STRINGS.en;
const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('An electrochemistry document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`The electrochemistry adapter runs ${TYPES.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>({[SECONDARY]:W.kind_secondary,[TERTIARY]:W.kind_tertiary})[kind]??kind;
const tertiary=e=>e.type===TERTIARY;

// The reader decides: a field names the quantity the kind's reader reads at its path (simcase's slots), the form lists
// that quantity's menu from the server's /api/quantities (no second copy here), and a setter writes a number and a
// unit as typed. The unit, its menu, the sign and the range are the reader's: the check route answers each edit and
// its refusal is shown at the row. So the page refuses nothing the reader accepts, and offers only the reader's units.
let MENUS=null;
/** The reader's menus ({quantity: {unit, menu}}), from /api/quantities; the shell passes them (menusUrl). */
export function useMenus(table){MENUS=table&&typeof table==='object'?table:null;}
export const menuOf=quantity=>MENUS?.[quantity]?.menu??null;
export const MENUS_URL='/api/quantities';
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>", the number as the reader takes it (".5" as "0.5", "5." as "5"); only its form is checked here (a
 * number, then a unit). */
export function quantity(raw,name,what){
 const m=QNUM.exec(String(raw??'')),menu=menuOf(name);
 if(!m)fail(`Enter ${what} as a number and a unit${menu?` such as 1 ${menu[0]}`:''}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit${menu?` (${menu.join(', ')})`:''}.`);
 return `${writtenNumber(m[1])} ${u}`;
}
/** A dimensionless value: a finite number (its range is the reader's). */
function number(raw,what){
 const t=String(raw??'').trim(),v=Number(t);
 if(t===''||!Number.isFinite(v))fail(`Enter ${what} as a number.`);
 return v;
}
const shown=v=>v===undefined||v===null?'—':isObject(v)?Object.entries(v).map(([k,x])=>`${k} ${x}`).join(', '):String(v);
const speciesOf=e=>Object.keys(e.species??{});

/** The rows of the tree: [key, label, text, fields]; a field is {path, label, quantity (the reader's at that path),
 * kind: 'number' (dimensionless) | choice list | none (a number and a unit), optional} with path from the physics entry
 * (or, for a material, from the document). */
export function rows(doc){
 const {e}=entryOf(doc),out=[['type',kindWords(e.type),`${e.type}${tertiary(e)?` · ${e.transport}`:''}`,[]]];
 const add=(key,label,text,fields)=>out.push([key,label,text,fields]);
 add('temperature',W.temperature,shown(e.temperature),[{path:['temperature'],label:W.temperature,quantity:'temperature'}]);
 const reaction=(base,boundary)=>[{path:[...base,'kinetics'],label:W.kinetics,kind:[['butler-volmer',W.butler_volmer],['linear',W.linear]]},
  {path:[...base,'exchange_current_density'],label:W.exchange_current_density,quantity:'exchange_current_density'},
  ...(boundary?[{path:[...base,'electrode_potential'],label:W.electrode_potential,quantity:'electrode_potential'}]:[]),
  {path:[...base,'anodic_transfer_coefficient'],label:W.anodic,kind:'number',quantity:'anodic_transfer_coefficient',optional:true},
  {path:[...base,'cathodic_transfer_coefficient'],label:W.cathodic,kind:'number',quantity:'cathodic_transfer_coefficient',optional:true},
  {path:[...base,'equilibrium_potential'],label:W.equilibrium,quantity:'equilibrium_potential',optional:true},
  ...(tertiary(e)?[{path:[...base,'electrons'],label:W.electrons,kind:'number',quantity:'electron_number',optional:true}]:[])];
 for(const [tag,r] of Object.entries(e.electrodes??{}))add(`electrode.${tag}`,`${W.electrode}: ${tag}`,`${r.kinetics} i0 ${r.exchange_current_density}, E ${r.electrode_potential}`,reaction(['electrodes',tag],true));
 for(const [tag,v] of Object.entries(e.prescribed_electric_potential??{}))add(`potential.${tag}`,`${W.potential}: ${tag}`,shown(v),[{path:['prescribed_electric_potential',tag],label:W.value,quantity:'prescribed_electric_potential'}]);
 for(const [tag,v] of Object.entries(e.inward_current_density??{}))add(`current_density.${tag}`,`${W.current_density}: ${tag}`,shown(v),[{path:['inward_current_density',tag],label:W.value,quantity:'inward_current_density'}]);
 for(const [tag,v] of Object.entries(e.prescribed_electrode_potential??{}))add(`collector.${tag}`,`${W.collector}: ${tag}`,shown(v),[{path:['prescribed_electrode_potential',tag],label:W.value,quantity:'prescribed_electrode_potential'}]);
 for(const [tag,b] of Object.entries(e.bulk??{}))add(`bulk.${tag}`,`${W.bulk}: ${tag}`,`${shown(b.concentration)}; φ ${shown(b.electric_potential)}`,
  [...speciesOf(e).map(sp=>({path:['bulk',tag,'concentration',sp],label:`c(${sp})`,quantity:'concentration'})),{path:['bulk',tag,'electric_potential'],label:W.electric_potential,quantity:'electric_potential',optional:true}]);
 for(const [tag,f] of Object.entries(e.inward_species_flux??{}))add(`flux.${tag}`,`${W.flux}: ${tag}`,shown(f),Object.keys(f).map(sp=>({path:['inward_species_flux',tag,sp],label:sp,quantity:'inward_species_flux'})));
 for(const [tag,c] of Object.entries(e.prescribed_concentration??{}))add(`concentration.${tag}`,`${W.concentration}: ${tag}`,shown(c),Object.keys(c).map(sp=>({path:['prescribed_concentration',tag,sp],label:sp,quantity:'prescribed_concentration'})));
 for(const [region,p] of Object.entries(e.porous_electrodes??{}))add(`porous_electrode.${region}`,`${W.porous_electrode}: ${region}`,`a ${p.specific_interfacial_area}, σ ${p.electrical_conductivity}`,
  [{path:['porous_electrodes',region,'specific_interfacial_area'],label:W.specific_interfacial_area,quantity:'specific_interfacial_area'},
   {path:['porous_electrodes',region,'electrical_conductivity'],label:W.electrical_conductivity,quantity:'electrical_conductivity'},
   {path:['porous_electrodes',region,'porosity'],label:W.porosity,kind:'number',quantity:'porosity',optional:true},
   {path:['porous_electrodes',region,'effective_transport_factor'],label:W.effective_transport_factor,kind:'number',quantity:'effective_transport_factor',optional:true},
   ...reaction(['porous_electrodes',region,'reaction'],false)]);
 for(const [region,p] of Object.entries(e.porous_media??{}))add(`porous_medium.${region}`,`${W.porous_medium}: ${region}`,`ε ${shown(p.porosity)}, ε/τ ${shown(p.effective_transport_factor)}`,
  [{path:['porous_media',region,'porosity'],label:W.porosity,kind:'number',quantity:'porosity',optional:true},
   {path:['porous_media',region,'effective_transport_factor'],label:W.effective_transport_factor,kind:'number',quantity:'effective_transport_factor',optional:true}]);
 for(const [sp,v] of Object.entries(e.species??{}))add(`species.${sp}`,`${W.species}: ${sp}`,`z ${v.charge_number}, D ${v.diffusion_coefficient}`,
  [{path:['species',sp,'charge_number'],label:W.charge_number,kind:'number',quantity:'charge_number'},{path:['species',sp,'diffusion_coefficient'],label:W.diffusion_coefficient,quantity:'diffusion_coefficient'}]);
 if(e.initial_concentration)add('initial',W.initial,shown(e.initial_concentration),speciesOf(e).map(sp=>({path:['initial_concentration',sp],label:`c(${sp})`,quantity:'initial_concentration'})));
 const reads=e.type===SECONDARY||e.transport==='supporting-electrolyte';
 for(const [m,v] of Object.entries(doc.materials??{}))if(reads)add(`material.${m}`,`${W.material}: ${m}`,`σ ${shown(v.electrical_conductivity)}`,
  [{path:['electrical_conductivity'],root:['materials',m],label:W.electrical_conductivity,quantity:'electrical_conductivity'}]);
 if(doc.study?.type==='transient'){const t=evenTimes(doc);add('times',W.times,t?`0 to ${t.end} s, ${t.steps} steps`:W.uneven,[]);}
 add('mesh',W.mesh,shown(doc.mesh?.element_size),[{path:['mesh','element_size'],root:[],label:W.mesh,quantity:'element_size'}]);
 return out;
}
export const treeRows=(doc,refusal=null)=>{const {name}=entryOf(doc);
 return rows(doc).map(([key,label,text])=>[key,label,text+(refusal?.path&&rowOfPath(doc,refusal.path)===key&&key!=='type'?' ⚠':'')]);};
const rowFields=(doc,key)=>(rows(doc).find(r=>r[0]===key)??fail(`No row ${key}.`))[3];
const holder=(out,f)=>{const {e}=entryOf(out);return f.root?(f.root.length?f.root.reduce((o,k)=>o?.[k],out):out):e;};
const getAt=(o,path)=>path.reduce((x,k)=>x?.[k],o);
function setAt(o,path,v){let x=o;for(const k of path.slice(0,-1)){if(!isObject(x[k]))x[k]={};x=x[k];}if(v===undefined)delete x[path.at(-1)];else x[path.at(-1)]=v;}
/** A row's fields: {label: raw}; a blank optional field is removed (the kind's default applies). */
export function setRow(doc,key,values){
 const out=copy(doc),fields=rowFields(out,key);
 for(const f of fields){
  if(!(f.label in values))continue;
  const raw=values[f.label],h=holder(out,f),blank=String(raw??'').trim()==='';
  if(blank&&f.optional){setAt(h,f.path,undefined);continue;}
  const what=`the ${String(f.label).toLowerCase()}`;
  let v;
  if(Array.isArray(f.kind)){if(!f.kind.some(([x])=>x===raw))fail(`${f.label} is ${f.kind.map(([,t])=>t).join(' or ')}.`);v=raw;}
  else if(f.kind==='number')v=number(raw,what);
  else v=quantity(raw,f.quantity,what);
  setAt(h,f.path,v);
 }
 return out;
}
/** Even study times from 0 to the end time in the given number of steps. */
export function setStudyTimes(doc,end,steps){
 const out=copy(doc);if(out.study?.type!=='transient')fail('A steady run has no study times.');
 const m=QNUM.exec(String(end??''));if(!m||(m[2]??'').trim()!=='s'||!(Number(m[1])>0))fail('Enter the end time in s, above 0 (such as 1 s).');
 const T=Number(m[1]),k=Number(steps);
 if(!Number.isInteger(k)||k<1||k>20000)fail('The time steps are a whole number from 1 to 20000.');
 out.study={type:'transient',time:{unit:'s',values:Array.from({length:k+1},(_,i)=>i===k?T:T*i/k)}};return out;
}
export function evenTimes(doc){
 const t=doc.study?.time,v=Array.isArray(t?.values)?t.values:Array.isArray(t)?t:null;if(!v||v.length<2||(t.unit&&t.unit!=='s'))return null;
 const end=v.at(-1),k=v.length-1;return v.every((x,i)=>Math.abs(x-end*i/k)<=1e-12*Math.max(1,Math.abs(end)))?{end,steps:k}:null;
}
export const setType=(doc,type)=>{if(!TYPES.includes(type))fail(`The electrochemistry types are ${TYPES.join(', ')}.`);
 if(entryOf(doc).e.type!==type)fail(`${kindWords(type)} opens from its shipped example: the two types take different keys.`);return copy(doc);};

/** The tree row a document path names. */
export function rowOfPath(doc,path){
 const parts=String(path??'').split('.').map(x=>x.replace(/\[.*$/,''));
 if(parts[0]==='mesh'||parts[0]==='geometry')return 'mesh';
 if(parts[0]==='study')return doc.study?.type==='transient'?'times':'type';
 if(parts[0]==='materials'&&parts[1])return rows(doc).some(r=>r[0]===`material.${parts[1]}`)?`material.${parts[1]}`:'type';
 if(parts[0]==='physics'){
  const key=parts[2]??'',tag=parts[3],have=k=>rows(doc).some(r=>r[0]===k);
  const map={electrodes:'electrode',prescribed_electric_potential:'potential',inward_current_density:'current_density',
   prescribed_electrode_potential:'collector',bulk:'bulk',inward_species_flux:'flux',prescribed_concentration:'concentration',
   porous_electrodes:'porous_electrode',porous_media:'porous_medium',species:'species'};
  if(key==='temperature')return 'temperature';
  if(key==='initial_concentration')return have('initial')?'initial':'type';
  if(map[key]&&tag&&have(`${map[key]}.${tag}`))return `${map[key]}.${tag}`;
 }
 return 'type';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 if(selection==='times'){const t=evenTimes(doc);
  return h.form('data-ec-times',W.times,h.input('end',W.end_time,t?`${t.end} s`:'')+h.input('steps',W.time_steps,t?.steps??''))+(t?'':`<p class="note">${h.esc(W.uneven)}</p>`)+h.refusedAt('times');}
 const row=rows(doc).find(r=>r[0]===selection);if(!row||!row[3].length)return selection==='type'?readOnly(doc,h):'';
 const fields=row[3].map(f=>{const v=getAt(holder(doc,f),f.path);
  return Array.isArray(f.kind)?h.select(f.label,f.label,f.kind,v??f.kind[0][0]):h.input(f.label,`${f.label}${f.kind!=='number'&&menuOf(f.quantity)?` (${menuOf(f.quantity).join(', ')})`:''}`,v??'');}).join('');
 return h.form(`data-ec-row="${h.esc(selection)}"`,row[1],fields)+readOnlyOf(doc,selection,h)+h.refusedAt(selection);
}
function readOnly(doc,h){const {e}=entryOf(doc);return tertiary(e)?`<p class="note">${h.esc(W.transport)}: ${h.esc(e.transport)} (${h.esc(W.read_only)})</p>`:'';}
function readOnlyOf(doc,key,h){
 const {e}=entryOf(doc),[group,...rest]=key.split('.'),name=rest.join('.');
 const r=group==='electrode'?e.electrodes?.[name]:group==='porous_electrode'?e.porous_electrodes?.[name]?.reaction:null;if(!r)return '';
 const fixed=['stoichiometry','anodic_orders','cathodic_orders','reference_concentration'].filter(k=>r[k]!==undefined);
 return fixed.length?`<p class="note" data-ec-read-only>${h.esc(fixed.map(k=>`${k.replaceAll('_',' ')}: ${shown(r[k])}`).join('; '))} (${h.esc(W.read_only)})</p>`:'';
}
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 host.querySelectorAll('[data-ec-row]').forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d=new FormData(f);edit(x=>setRow(x,f.dataset.ecRow,Object.fromEntries([...d.entries()])));});
 host.querySelectorAll('[data-ec-times]').forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d=new FormData(f);edit(x=>setStudyTimes(x,d.get('end'),d.get('steps')));});
}
export const checkLines=()=>[];

/** The adapter as the shell registers it. */
export const ELECTROCHEM_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true,confirmAboveSeconds:CONFIRM_ABOVE_SECONDS,
 menusUrl:MENUS_URL,useMenus});
