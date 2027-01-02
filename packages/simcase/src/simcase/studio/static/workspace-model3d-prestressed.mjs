// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Natural frequencies under load: a mechanics.prestressed_modes3d document, solved by the run route
// (simcase.studio.prestressed_modes3d_runs). Pure functions of the document and of a run's record; the view mounts them.
//   - Inputs: the supports of the vibration and, when the loads act on others, the static supports; tractions, gauge
//     pressures and a body force; the mode count and the element order; the materials. A heat prestress is shown and
//     kept as the file has it.
//   - Results: the frequencies, the mode shapes (relative, without a unit) and the static state under the loads (metres
//     and pascals), which belongs to no mode and is drawn as a view of its own.
//   - A static state that has buckled on its supports (W-PRESTRESS-UNSTABLE) makes the frequencies those of no real
//     state. frequencyWords marks them, and every frequency of this kind goes through it: the table, the mode menu, the
//     words under the view, the probe, Compare, the lists, and the CSV files, whose head has the warnings.
// The words are in STRINGS (English and Korean, equal keys); the page is drawn in the workspace's language.
import {MENUS} from './workspace-unit-menus.mjs';
import {replacePhysics,solidOf} from './workspace-model3d-structure.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';
import {rollerAxis,lengthText,deformation,stressSurface,stressCut,QUANTITIES as STRESS_QUANTITIES} from './workspace-model3d-stress.mjs';
import {DEFAULT_MODE_COUNT,MAXIMUM_MODES,QUANTITIES as MODE_QUANTITIES,frequencyText,modesSurface,modesCut,modeScale,scaleText,
 modeCountOf,frequenciesCsv,modeShapeCsv} from './workspace-model3d-modes.mjs';
import {chosenLanguage} from './workspace-warnings.mjs';
import {writtenNumber,componentsOf} from './workspace-number.mjs';
import {finishedState,stateText,stateHtml} from './workspace-run-state.mjs';

export const PRESTRESSED='mechanics.prestressed_modes3d';
export const PRESTRESSED_RECORD='mechanics-prestressed-modes3d-run-v1';
export const UNSTABLE='W-PRESTRESS-UNSTABLE';
export const RELEASED='W-PRESTRESS-SUPPORT-RELEASED';
export const STRINGS=Object.freeze({
 en:Object.freeze({
  name:'Natural frequencies under load (3D)',add:'Add Natural frequencies under load',remove:'Remove Natural frequencies under load',
  what:'The lowest natural frequencies of a body that a static load has already stressed: tension raises them, compression lowers them.',
  material:'Elastic material and density',from_materials:'from Materials (E, ν, ρ)',not_set_for:'not set for {names}',
  supports:'Supports of the vibration',static_supports:'Static supports',same_supports:'the supports of the vibration',
  static_hint:'What holds the body while it is loaded, when that differs from the vibration. A face that a load acts on must be free here.',
  use_same:'Use the supports of the vibration',no_support:'not set: add a support',no_load:'no load yet: add one',
  support_on:'Support on',static_on:'Static support on',as:'as',fixed:'Fixed',roller:'Roller',all_directions:'all directions',normal:'normal',
  add_support:'Add support',add_static:'Add static support',loads:'Loads',traction_on:'Traction on',pressure_on:'Gauge pressure on',of:'of',
  add_traction:'Add traction',add_pressure:'Add pressure',body_force:'Body force (x, y, z)',body_empty:'empty: none',
  traction:'Traction',pressure:'Gauge pressure',body:'Body force',delete:'Delete',mode_count:'Mode count',order:'Element order',
  order_hint:'1 or 2; 1 is too stiff in bending on a coarse mesh',heat:'Temperature of the prestress',
  heat_note:'This document warms the body as well. These values are kept as the file has them and are edited there.',
  density:'mass density ρ',conductivity:'thermal conductivity k',expansion:'thermal expansion α',
  frequencies:'Natural frequencies under load',not_usable:'not of a real state',mode:'Mode',frequency:'Frequency',residual:'Relative residual',
  close_pair:'close pair',view:'Show',view_mode:'Mode shape',view_static:'Static state under the load',colour:'Colour by',
  unstable:'These loads already buckle the body on the static supports (unstable modes: {count}). The frequencies and the static displacement and stress below are not those of a real state.',
  released:'The static supports hold what the vibration leaves free{where}. The frequencies apply only if the reaction there stays on as a constant load.',
  mode_note:'A mode shape has no size of its own (φᵀMφ = 1), so it has no unit and no stress.',
  drawn:'Drawn × {scale} (largest |φ| as 5 % of the domain diagonal).',corners:'Ten-node tetrahedra: the values at the corner nodes are drawn.',
  static_note:'The static displacement and stress under the loads, on the static supports. They belong to no mode.',
  largest_u:'Largest static displacement |u|',largest_vm:'Largest static von Mises stress',at:'at',in_region:'in',
  unloaded:'Without the load',static_word:'static',run:'Run {run}',shape_title:'Mode shape {label} ({unit})',relative:'relative',
  static_drawn:'Drawn × {scale} (the largest displacement, {largest}, as 1 % of the domain diagonal).',static_still:'No displacement: drawn undeformed.',
  components:'Supports by component',static_components:'Static supports by component',component_note:'Single components held at zero. They are kept as the file has them and are edited there.',
  export:'Export',csv_frequencies:'Frequencies (CSV)',csv_shape:'Mode {mode} shape (CSV)',csv_surface:'Surface {label} (CSV, server)',
  lowest:'The lowest of {count} frequencies under load: {value}.',removed:'Settings of natural frequencies under load removed; Undo restores them.',
  first:'Add Natural frequencies under load first.',name_boundary:'Name one boundary.',support_kind:'A support is fixed or roller.',
  three:'Give {what} three components: x, y and z, such as 0, 0, 1 MPa.',finite:'{value} is not a finite number.',
  number_unit:'Enter {what} as a number and a unit, such as {example}.',not_unit:'{unit} is not a unit of {what} ({units}).',
  order_words:'The element order is 1 or 2.',mode_words:'Enter the mode count as a whole number from 1 to {limit}.',not_there:'{what}: nothing on {name}.',
 }),
 ko:Object.freeze({
  name:'하중을 받는 고유진동수 (3D)',add:'하중을 받는 고유진동수 추가',remove:'하중을 받는 고유진동수 제거',
  what:'정적 하중으로 이미 응력이 생긴 물체의 가장 낮은 고유진동수입니다. 당기면 올라가고 누르면 내려갑니다.',
  material:'탄성 재료와 밀도',from_materials:'재료에서 (E, ν, ρ)',not_set_for:'{names}에 값 없음',
  supports:'진동할 때의 지지',static_supports:'하중을 줄 때의 지지',same_supports:'진동할 때의 지지와 같음',
  static_hint:'하중을 주는 동안 물체를 잡는 것이 진동할 때와 다르면 적습니다. 하중을 주는 면은 여기서 잡으면 안 됩니다.',
  use_same:'진동할 때의 지지를 쓰기',no_support:'미설정: 지지를 추가하세요',no_load:'하중 없음: 하중을 추가하세요',
  support_on:'지지할 면',static_on:'하중을 줄 때 지지할 면',as:'종류',fixed:'고정',roller:'롤러',all_directions:'모든 방향',normal:'법선',
  add_support:'지지 추가',add_static:'하중을 줄 때의 지지 추가',loads:'하중',traction_on:'표면력을 줄 면',pressure_on:'게이지 압력을 줄 면',of:'값',
  add_traction:'표면력 추가',add_pressure:'압력 추가',body_force:'체적력 (x, y, z)',body_empty:'비우면 없음',
  traction:'표면력',pressure:'게이지 압력',body:'체적력',delete:'삭제',mode_count:'모드 수',order:'요소 차수',
  order_hint:'1 또는 2. 거친 메시에서 1은 굽힘에 너무 뻣뻣합니다',heat:'예하중의 온도',
  heat_note:'이 문서는 온도 변화도 줍니다. 아래 값은 파일에 적힌 그대로 지키며, 파일에서 고칩니다.',
  density:'밀도 ρ',conductivity:'열전도율 k',expansion:'열팽창 계수 α',
  frequencies:'하중을 받는 고유진동수',not_usable:'실제 상태의 값이 아님',mode:'모드',frequency:'진동수',residual:'상대 잔차',
  close_pair:'가까운 쌍',view:'보기',view_mode:'모드 모양',view_static:'하중을 받은 정적 상태',colour:'색',
  unstable:'이 하중은 하중을 줄 때의 지지에서 이미 물체를 좌굴시킵니다(불안정한 모드 {count}개). 아래 진동수와 정적 변위, 응력은 실제 상태의 값이 아닙니다.',
  released:'하중을 줄 때 잡은 것을 진동할 때는 놓았습니다{where}. 그 자리의 반력이 일정한 하중으로 남을 때만 이 진동수가 맞습니다.',
  mode_note:'모드 모양에는 정해진 크기가 없습니다(φᵀMφ = 1). 그래서 단위도 응력도 없습니다.',
  drawn:'× {scale}로 그림(|φ|의 최댓값을 영역 대각선의 5 %로).',corners:'10절점 사면체: 꼭짓점 값만 그립니다.',
  static_note:'하중을 줄 때의 지지에서 하중이 만든 정적 변위와 응력입니다. 어느 모드에도 속하지 않습니다.',
  largest_u:'최대 정적 변위 |u|',largest_vm:'최대 정적 von Mises 응력',at:'위치',in_region:'영역',
  unloaded:'하중이 없을 때',static_word:'정적',run:'해석 {run}',shape_title:'모드 모양 {label} ({unit})',relative:'상대값',
  static_drawn:'× {scale}로 그림(최대 변위 {largest}를 영역 대각선의 1 %로).',static_still:'변위가 없어 변형 없이 그림.',
  components:'성분별 지지',static_components:'하중을 줄 때의 성분별 지지',component_note:'성분 하나씩 0으로 잡은 것입니다. 파일에 적힌 대로 두며, 파일에서 고칩니다.',
  export:'내보내기',csv_frequencies:'진동수 (CSV)',csv_shape:'모드 {mode} 모양 (CSV)',csv_surface:'표면 {label} (CSV, 서버)',
  lowest:'하중을 받는 진동수 {count}개 중 가장 낮은 값: {value}.',removed:'하중을 받는 고유진동수 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  first:'먼저 하중을 받는 고유진동수를 추가하세요.',name_boundary:'면 이름 하나를 적으세요.',support_kind:'지지는 fixed(고정) 또는 roller(롤러)입니다.',
  three:'{what}의 세 성분 x, y, z를 적으세요. 예: 0, 0, 1 MPa.',finite:'{value}은(는) 유한한 수가 아닙니다.',
  number_unit:'{what}을(를) 수와 단위로 적으세요. 예: {example}.',not_unit:'{unit}은(는) {what}의 단위가 아닙니다({units}).',
  order_words:'요소 차수는 1 또는 2입니다.',mode_words:'모드 수를 1부터 {limit}까지의 정수로 적으세요.',not_there:'{what}: {name}에는 없습니다.',
 })});
const T=language=>STRINGS[language??chosenLanguage()];
const fill=(text,vars)=>text.replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]));
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const keyOf=doc=>{const p=doc?.physics,keys=isObject(p)?Object.keys(p).filter(k=>isObject(p[k])):[];return keys.length===1?keys[0]:null;};
/** The document's entry of this kind, or null. */
export const prestressedOf=doc=>{const e=doc?.physics?.[keyOf(doc)];return isObject(e)&&e.type===PRESTRESSED?e:null;};
export const isPrestressedRecord=r=>r?.result===PRESTRESSED_RECORD;

// ---- the document ------------------------------------------------------------------------------------

const LOADS=['traction','gauge_pressure','body_force_density'];
/** Add the kind: {doc, notice}. The supports and loads of a structure carry over; ten-node elements. */
export function addPrestressed(doc){
 if(prestressedOf(doc))return {doc,notice:null};
 refuseSwitch(doc,PRESTRESSED);
 const old=solidOf(doc),entry={type:PRESTRESSED,supports:old?copy(old.supports||{}):{}};
 for(const k of LOADS)if(old?.[k]!==undefined)entry[k]=copy(old[k]);
 return replacePhysics(doc,{...entry,mode_count:DEFAULT_MODE_COUNT,element_order:2});
}
export function removePrestressed(doc){
 if(!prestressedOf(doc))return {doc,notice:null};
 const out=copy(doc);delete out.physics[keyOf(out)];
 if(!Object.keys(out.physics).length)delete out.physics;
 return {doc:out,notice:T().removed};
}
const empty=raw=>String(raw??'').trim()==='';
const QNUM=/^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(\S.*)?$/;
function quantity(raw,units,what,example){
 const W=T(),m=QNUM.exec(String(raw??''));if(!m)fail(fill(W.number_unit,{what,example}));
 if(!Number.isFinite(Number(m[1])))fail(fill(W.finite,{value:m[1]}));
 if(m[2]===undefined&&Number(m[1])!==0)fail(fill(W.number_unit,{what,example}));    // only a zero needs no unit
 const unit=(m[2]===undefined?units[0]:m[2].trim()).replace('²','^2').replace('³','^3');
 if(!units.includes(unit))fail(fill(W.not_unit,{unit,what,units:units.join(', ')}));
 return `${writtenNumber(m[1])} ${unit}`;
}
/** Three components, "0, 0, 1 MPa": a component without a unit takes the next one given. */
function vector(raw,units,what){
 const parts=(Array.isArray(raw)?raw.map(String):String(raw??'').split(',')).map(s=>s.trim());
 if(parts.length!==3||parts.some(p=>!p))fail(fill(T().three,{what}));
 let unit='';const out=[];
 for(const p of parts.reverse()){const m=QNUM.exec(p);if(m?.[2]!==undefined)unit=m[2].trim();
  out.unshift(quantity(m&&m[2]===undefined&&unit?`${writtenNumber(m[1])} ${unit}`:p,units,what,`1 ${units[0]}`));}
 return out;
}
const vectorText=v=>componentsOf(v).join(', ');
function boundary(raw){const n=String(raw??'').trim();if(!n)fail(T().name_boundary);return n;}
function withEntry(doc){
 if(!prestressedOf(doc))fail(T().first);
 const out=copy(doc);return {out,e:out.physics[keyOf(out)]};
}
function setOn(doc,key,name,value,what){
 const {out,e}=withEntry(doc),n=boundary(name);
 if(value===null){
  if(e[key]?.[n]===undefined)fail(fill(T().not_there,{what,name:n}));
  delete e[key][n];
  if(!Object.keys(e[key]).length&&key!=='supports')delete e[key];     // without static supports the vibration's hold the loads
  return out;
 }
 e[key]={...(isObject(e[key])?e[key]:{}),[n]:value};return out;
}
/** One field of the pages by its key: modes, order, body, supports:<b>, prestress_supports:<b>, traction:<b> or
 * gauge_pressure:<b>. An empty value removes a support, a load or the body force. */
export function setPrestressedField(doc,key,raw){
 const W=T();
 if(key==='modes'){
  const {out,e}=withEntry(doc),t=String(raw??'').trim();
  if(!/^\d+$/.test(t)||Number(t)<1||Number(t)>MAXIMUM_MODES)fail(fill(W.mode_words,{limit:MAXIMUM_MODES}));
  e.mode_count=Number(t);return out;
 }
 if(key==='order'){
  const {out,e}=withEntry(doc),t=String(raw??'').trim();if(t!=='1'&&t!=='2')fail(W.order_words);
  e.element_order=Number(t);return out;
 }
 if(key==='body'){
  const {out,e}=withEntry(doc);
  if(isObject(e.body_force_density)&&String(raw??'').trim()===vectorText(e.body_force_density))return out;     // as it was: the form stays too
  if(empty(raw))delete e.body_force_density;else e.body_force_density=vector(raw,MENUS.body_force_density,W.body);
  return out;
 }
 const at=key.indexOf(':'),what=key.slice(0,at),name=key.slice(at+1);
 if(what==='supports'||what==='prestress_supports'){
  const t=String(raw??'').trim().toLowerCase();
  if(t&&t!=='fixed'&&t!=='roller')fail(W.support_kind);
  return setOn(doc,what,name,t||null,what==='supports'?W.supports:W.static_supports);
 }
 if(what==='traction'&&isObject(prestressedOf(doc)?.traction?.[name])&&String(raw??'').trim()===vectorText(prestressedOf(doc).traction[name]))return copy(doc);
 if(what==='traction')return setOn(doc,what,name,empty(raw)?null:vector(raw,MENUS.traction,W.traction),W.traction);
 if(what==='gauge_pressure')return setOn(doc,what,name,empty(raw)?null:quantity(raw,MENUS.gauge_pressure,W.pressure,'1 MPa'),W.pressure);
 return fail(`Not a field of this kind: ${key}.`);
}
/** The loads act on the supports of the vibration: the static supports are not given. */
export function useSameSupports(doc){const {out,e}=withEntry(doc);delete e.prestress_supports;delete e.prestress_displacement;return out;}

/** Whether the static solve is held as the vibration is: neither of its two keys is given. */
const sameSupports=e=>e.prestress_supports===undefined&&e.prestress_displacement===undefined;
/** The keys that hold single components, and their words: "z0: x, y". */
const COMPONENTS=Object.freeze({prescribed_displacement:'components',prestress_displacement:'static_components'});
const heldWords=held=>Object.entries(held||{}).map(([b,c])=>`${b}: ${Object.keys(isObject(c)?c:{}).join(', ')}`).join(' · ');
const HEAT_KEYS=['stress_free_temperature','prescribed_temperature','inward_heat_flux','convection','heat_source_density'];
const heatKeys=e=>HEAT_KEYS.filter(k=>e[k]!==undefined);
/** The tree row that a refusal's path belongs to. */
export function rowOf(path){
 const m=/^physics\.[^.]+\.(supports|prestress_supports|traction|gauge_pressure)\.(.+?)(?:\[\d+\]|\.values.*|\.unit)?$/.exec(path||'');
 if(m)return `pre:${m[1]}:${m[2]}`;
 if(/^physics\.[^.]+\.prestress_supports$/.test(path||''))return 'pre:static';
 {const held=/^physics\.[^.]+\.(prescribed_displacement|prestress_displacement)\b/.exec(path||'');if(held)return `pre:${held[1]}`;}
 if(/^physics\.[^.]+\.mode_count$/.test(path||''))return 'pre:modes';
 if(/^physics\.[^.]+\.element_order$/.test(path||''))return 'pre:order';
 if(/^physics\.[^.]+\.body_force_density/.test(path||''))return 'pre:body';
 if(new RegExp(`^physics\\.[^.]+\\.(${HEAT_KEYS.join('|')})`).test(path||''))return 'pre:heat';
 if(/^materials\./.test(path||''))return 'pre:material';
 return /^physics\b/.test(path||'')?'pre':null;
}
const pathOf=(check,failure)=>check?.run?.ok===false?check.run.path:failure?.path;
const shown=v=>String(v).replace(/\^3/g,'³').replace(/\^2/g,'²');
/** What the tree calls each support and load: "Fixed 1", "Static roller 1", "Traction 2". */
function labelsOf(e,W){
 const out={},seen={};
 const name=(key,b,text)=>{seen[text]=(seen[text]??0)+1;out[`${key}:${b}`]=`${text} ${seen[text]}`;};
 for(const [b,kind] of Object.entries(e.supports||{}))name('supports',b,W[kind]??W.supports);
 for(const [b,kind] of Object.entries(e.prestress_supports||{}))name('prestress_supports',b,`${W.static_word} · ${W[kind]??''}`);
 for(const b of Object.keys(e.traction||{}))name('traction',b,W.traction);
 for(const b of Object.keys(e.gauge_pressure||{}))name('gauge_pressure',b,W.pressure);
 return out;
}
/** The tree rows of the kind, in place of Heat transfer's. */
export function prestressedRows(doc,check=null,failure=null,language){
 const e=prestressedOf(doc);if(!e)return [];
 const W=T(language),marked=rowOf(pathOf(check,failure)),labels=labelsOf(e,W);
 const missing=Object.entries(doc.materials||{}).filter(([,p])=>isObject(p)&&['youngs_modulus','poisson_ratio','mass_density'].some(k=>p[k]===undefined)).map(([n])=>n);
 const none=!Object.keys({...e.supports,...e.prescribed_displacement}).length,unloaded=![...LOADS,'stress_free_temperature'].some(k=>e[k]!==undefined);
 const kindNote=(b,kind)=>{const axis=rollerAxis(b);return `${b} · ${kind==='fixed'?W.all_directions:axis?`${W.normal} (${axis})`:W.normal}`;};
 const rows=[{key:'pre',label:W.name,level:2,note:none?W.no_support:unloaded?W.no_load:'',problem:none||unloaded},
  {key:'pre:material',label:W.material,level:3,note:W.from_materials+(missing.length?`; ${fill(W.not_set_for,{names:missing.join(', ')})}`:''),problem:false},
  {key:'pre:modes',label:W.mode_count,level:3,note:String(e.mode_count??''),problem:false},
  {key:'pre:order',label:W.order,level:3,note:String(e.element_order??''),problem:false}];
 Object.entries(e.supports||{}).forEach(([b,kind])=>rows.push({key:`pre:supports:${b}`,label:labels[`supports:${b}`],level:3,note:kindNote(b,kind),problem:false}));
 if(e.prescribed_displacement!==undefined)rows.push({key:'pre:prescribed_displacement',label:W.components,level:3,note:heldWords(e.prescribed_displacement),problem:false});
 rows.push({key:'pre:static',label:W.static_supports,level:3,note:sameSupports(e)?W.same_supports:Object.keys({...e.prestress_supports,...e.prestress_displacement}).join(', '),problem:false});
 for(const [b,kind] of Object.entries(e.prestress_supports||{}))rows.push({key:`pre:prestress_supports:${b}`,label:labels[`prestress_supports:${b}`],level:4,note:kindNote(b,kind),problem:false});
 if(e.prestress_displacement!==undefined)rows.push({key:'pre:prestress_displacement',label:W.static_components,level:4,note:heldWords(e.prestress_displacement),problem:false});
 for(const [b,v] of Object.entries(e.traction||{}))rows.push({key:`pre:traction:${b}`,label:labels[`traction:${b}`],level:3,note:`${b} · (${componentsOf(v).map(shown).join(', ')})`,problem:false});
 for(const [b,v] of Object.entries(e.gauge_pressure||{}))rows.push({key:`pre:gauge_pressure:${b}`,label:labels[`gauge_pressure:${b}`],level:3,note:`${b} · ${shown(v)}`,problem:false});
 if(e.body_force_density!==undefined)rows.push({key:'pre:body',label:W.body,level:3,note:`(${componentsOf(e.body_force_density).map(shown).join(', ')})`,problem:false});
 if(heatKeys(e).length)rows.push({key:'pre:heat',label:W.heat,level:3,note:shown(e.stress_free_temperature??''),problem:false});
 const row=rows.find(r=>r.key===marked)??(marked?rows[0]:null);if(row)row.problem=true;
 return rows;
}
/** The page of a tree node. `field(kind,key,label,value)` draws one field ('pm' is this kind's), `esc` escapes;
 * `refused` is the words of a refusal whose path is `path`; `notes` are lines for the inputs. */
export function prestressedPage(doc,selection,{field,esc,refused='',path='',notes=[],language}){
 const e=prestressedOf(doc);if(!e)return null;
 const W=T(language),labels=labelsOf(e,W),pm=(key,label,value)=>field('pm',key,label,value);
 const line=refused&&(selection==='pre'||rowOf(path)===selection)?`<p class="m3-refused" id="m3-pre-refused">${esc(refused)}</p>`:'';
 const head=t=>`<h3>${esc(t)}</h3>${line}`,remove=key=>`<div class="m3-actions"><button type="button" data-m3-pre-remove="${esc(key)}">${esc(W.delete)}</button></div>`;
 const vec=vectorText,noted=notes.map(t=>`<p class="muted" data-m3-pre-note>${esc(t)}</p>`).join('');
 const supportForm=(key,label,add,name)=>`<form class="m3-heat-add" data-m3-pre-add="${key}"><label>${esc(label)} <input name="name" value="${name}" spellcheck="false" aria-label="${esc(label)}"></label>`+
  `<label>${esc(W.as)} <select name="value" aria-label="${esc(W.as)}"><option value="fixed">${esc(W.fixed)}</option><option value="roller">${esc(W.roller)}</option></select></label><button type="submit">${esc(add)}</button></form>`;
 const loadForm=(key,label,add,name,example)=>`<form class="m3-heat-add" data-m3-pre-add="${key}"><label>${esc(label)} <input name="name" value="${name}" spellcheck="false" aria-label="${esc(label)}"></label>`+
  `<label>${esc(W.of)} <input name="value" value="${example}" spellcheck="false" aria-label="${esc(label)}, ${esc(W.of)}"></label><button type="submit">${esc(add)}</button></form>`;
 const statics=()=>`<p class="muted">${esc(W.static_supports)}: ${esc(sameSupports(e)?W.same_supports:Object.keys({...e.prestress_supports,...e.prestress_displacement}).join(', '))}. ${esc(W.static_hint)}</p>`+
  supportForm('prestress_supports',W.static_on,W.add_static,'z0')+(sameSupports(e)?'':`<div class="m3-actions"><button type="button" data-m3-pre-same>${esc(W.use_same)}</button></div>`);
 const modes=()=>pm('modes',`${W.mode_count} (1–${MAXIMUM_MODES})`,String(e.mode_count??'')),order=()=>pm('order',`${W.order} (${W.order_hint})`,String(e.element_order??''));
 const body=()=>pm('body',`${W.body_force} (${W.body_empty})`,vec(e.body_force_density));
 if(selection==='pre')return `${head(W.name)}<p class="muted">${esc(W.what)}</p>${noted}<h4>${esc(W.supports)}</h4>`+supportForm('supports',W.support_on,W.add_support,'z0')+
  `<h4>${esc(W.static_supports)}</h4>${statics()}<h4>${esc(W.loads)}</h4>`+loadForm('traction',W.traction_on,W.add_traction,'z1','0, 0, 1 MPa')+
  loadForm('gauge_pressure',W.pressure_on,W.add_pressure,'z1','1 MPa')+body()+modes()+order()+
  `<div class="m3-actions"><button type="button" data-m3-solid="remove-prestressed">${esc(W.remove)}</button></div>`;
 if(selection==='pre:static')return head(W.static_supports)+noted+statics();
 {const key=selection.slice(4),word=COMPONENTS[key];
  if(word&&e[key]!==undefined)return head(W[word])+`<p id="m3-pre-components">${esc(heldWords(e[key]))}</p><p class="muted">${esc(W.component_note)}</p>`;}
 if(selection==='pre:modes')return head(W.mode_count)+modes();
 if(selection==='pre:order')return head(W.order)+order();
 if(selection==='pre:body')return head(W.body)+body();
 if(selection==='pre:material'||selection==='materials'){
  const heated=heatKeys(e).length>0;
  return head(W.material)+Object.entries(doc.materials||{}).map(([n,p])=>field('E',n,`${n}, E`,p.youngs_modulus??'')+field('nu',n,`${n}, ν`,p.poisson_ratio??'')+
   field('rho',n,`${n}, ${W.density}`,p.mass_density??'')+(heated||p.thermal_conductivity!==undefined?field('k',n,`${n}, ${W.conductivity}`,p.thermal_conductivity??''):'')+
   (heated||p.linear_expansion_coefficient!==undefined?field('alpha',n,`${n}, ${W.expansion}`,p.linear_expansion_coefficient??''):'')).join('');
 }
 if(selection==='pre:heat')return head(W.heat)+`<p class="muted">${esc(W.heat_note)}</p><table class="m3-values" id="m3-pre-heat"><tbody>`+
  heatKeys(e).map(k=>`<tr><th scope="row" translate="no">${esc(k)}</th><td translate="no">${esc(typeof e[k]==='string'?e[k]:JSON.stringify(e[k]))}</td></tr>`).join('')+`</tbody></table>`;
 const m=/^pre:(supports|prestress_supports|traction|gauge_pressure):(.+)$/.exec(selection);
 if(m&&e[m[1]]?.[m[2]]!==undefined){
  const [,key,b]=m,support=key==='supports'||key==='prestress_supports',what={supports:W.supports,prestress_supports:W.static_supports,traction:W.traction,gauge_pressure:W.pressure}[key];
  return head(labels[`${key}:${b}`])+pm(`${key}:${b}`,`${what}, ${b}${support?' (fixed, roller)':''}`,support?e[key][b]:vec(e[key][b]))+remove(`${key}:${b}`);
 }
 return line;
}

// ---- the results -------------------------------------------------------------------------------------

/** Whether the record's static state has buckled: its frequencies are not those of a real state. */
export const isUnstable=record=>(record?.values?.unstable_static_modes??0)>0||(record?.warnings??[]).some(w=>w.code===UNSTABLE);
/** A frequency of a record in words: the one way this kind writes one. */
export const frequencyWords=(record,hz,language)=>frequencyText(hz)+(isUnstable(record)?` (${T(language).not_usable})`:'');
/** `text`, a value of the static state, marked when that state has buckled. */
const staticWords=(record,text,language)=>text+(isUnstable(record)?` (${T(language).not_usable})`:'');
/** The sentences above the results: what makes the frequencies wrong or conditional. */
export function noticeLines(record,language){
 const W=T(language),out=[],warnings=record?.warnings??[];
 if(isUnstable(record))out.push(fill(W.unstable,{count:record.values?.unstable_static_modes||1}));
 for(const w of warnings.filter(w=>w.code===RELEASED)){const m=/ holds? (.+?) and (?:supports|prescribed_displacement)\b[\w ]* do(?:es)? not/.exec(w.message);out.push(fill(W.released,{where:m?` (${m[1]})`:''}));}
 return out;
}
export const frequenciesTitle=(record,language)=>T(language).frequencies+(isUnstable(record)?` — ${T(language).not_usable}`:'');
/** The frequency table: [mode, frequency, relative residual, note] per mode. */
export function prestressedFrequencyRows(record,language){
 const W=T(language),close=new Set((record.values.close_pairs||[]).flat());
 return record.values.frequencies.map(f=>[String(f.mode),frequencyWords(record,f.frequency.value,language),Number(f.relative_residual).toExponential(2),close.has(f.mode)?W.close_pair:'']);
}
const STATIC=Object.freeze(STRESS_QUANTITIES.filter(q=>q.field!=='temperature').map(q=>({...q,plain:q.field,field:`static_${q.field}`})));
export const VIEWS=Object.freeze(['mode','static']);
/** The quantities of a view: a mode's shape (relative) or the static state (m, Pa). */
export function quantitiesOf(view,language){
 const W=T(language);
 return view==='static'?STATIC.map(q=>({...q,label:`${q.label} (${W.static_word})`,title:`${W.view_static}: ${q.label}`})):MODE_QUANTITIES.map(q=>({...q,unit:W.relative,title:fill(W.shape_title,{label:q.label,unit:W.relative})}));
}
export const viewOfField=field=>String(field).startsWith('static_')?'static':'mode';
/** The quantity of a field; for a `record` whose static state has buckled the title of a static one says so. */
export function quantityOf(field,language,record=null){
 const list=quantitiesOf(viewOfField(field),language),q=list.find(q=>q.field===field)??list[0];
 return viewOfField(field)==='static'&&isUnstable(record)?{...q,title:staticWords(record,q.title,language)}:q;
}
/** The record's static state as a structure run's record, which the structure drawing reads. */
function asStructure(record){
 const s=record.surface,v=record.values.static_state;
 const surface=Object.fromEntries(Object.entries(s).filter(([k])=>!/^(static_|mode_shape|values$|minimum$|maximum$|field$|location$)/.test(k)));
 return {document:record.document,surface:{...surface,displacement:s.static_displacement,von_mises_stress:s.static_von_mises_stress},
  values:{maximum_displacement:v.maximum_displacement}};
}
/** The surface the result view loads: a mode's shape drawn and coloured, or the static state's own deformation. */
export function prestressedSurface(record,mode,field){
 if(typeof record?.surface?.mode_shapes!=='string')return null;
 if(viewOfField(field)==='mode'){
  const out=modesSurface(record,mode,field);
  for(const k of Object.keys(out))if(k.startsWith('static_'))delete out[k];
  return out;
 }
 const plain=field.slice('static_'.length);
 return {...stressSurface(asStructure(record),plain,/^stress_/.test(plain)?{values:record.surface[field]}:null),field};
}
export function prestressedCut(answer){
 return viewOfField(answer.field)==='mode'?modesCut(answer):{...stressCut({...answer,field:answer.field.slice('static_'.length)}),field:answer.field};
}
/** The words under the view. */
export function prestressedText(record,mode,view,language){
 const W=T(language),corners=record.values.element_order===2?` ${W.corners}`:'';
 if(view==='static'){const {scale}=deformation(asStructure(record)),largest=lengthText(record.values.static_state.maximum_displacement.value);
  return `${staticWords(record,W.static_note,language)} ${scale?fill(W.static_drawn,{scale:scaleText(scale),largest}):W.static_still}${corners}`;}
 return `${W.mode} ${mode} · ${frequencyWords(record,record.values.frequencies[mode-1].frequency.value,language)} · ${W.mode_note} ${fill(W.drawn,{scale:scaleText(modeScale(record,mode))})}${corners}`;
}
const listOf=x=>x?.values??x?.value??[];
/** The values table: the static state's largest values, and the engine's note on the unloaded frequencies. */
export function prestressedValueRows(record,language){
 const W=T(language),values=record.values,s=values.static_state,mark=t=>staticWords(record,t,language),where=(p,region)=>` ${W.at} (${listOf(p).map(x=>sig(x,4)).join(', ')}) m${region?`, ${W.in_region} ${region}`:''}`;
 return [[W.largest_u,mark(`${sig(s.maximum_displacement.value)} m${where(s.position)}`)],
  [W.largest_vm,mark(`${sig(s.maximum_von_mises_stress.value)} Pa${where(s.centroid,s.region)}`)],[W.unloaded,values.unloaded_frequencies]];
}
/** The probe's line: the mode there and, under its own name, the static state. */
export function prestressedProbeText(record,answer,unitShown,language){
 const W=T(language),u=answer.mode_shape.value.map(x=>sig(x,4)).join(', ');
 return `${W.mode} ${answer.mode} (${frequencyWords(record,answer.frequency.value,language)}): φ = (${u}) ${W.relative}. ${staticWords(record,W.view_static,language)}: `+
  `u = (${answer.static_displacement.value.map(x=>sig(x,4)).join(', ')}) m, von Mises ${sig(answer.static_von_mises_stress.value,4)} Pa, `+
  `σ = (${Object.entries(answer.static_stress.value).map(([c,x])=>`${c} ${sig(x,4)}`).join(', ')}) Pa. `+
  `${W.at} (${answer.point.map(x=>sig(x,4)).join(', ')}) ${unitShown}, ${W.in_region} ${answer.region}`;
}
/** Compare: the frequencies by mode number, then the static state's largest values. */
export function prestressedCompareRows(a,b,language){
 const W=T(language),fa=a.values.frequencies,fb=b.values.frequencies,rows=[],real=!isUnstable(a)&&!isUnstable(b);
 for(let i=0;i<Math.max(fa.length,fb.length);i++){
  const x=fa[i]?.frequency.value,y=fb[i]?.frequency.value;
  rows.push([`${W.frequency}, ${W.mode} ${i+1}`,x===undefined?'—':frequencyWords(a,x,language),y===undefined?'—':frequencyWords(b,y,language),
   x===undefined||y===undefined||!real?'—':`${sig(y-x)} Hz`]);
 }
 for(const [label,key,unit] of [[W.largest_u,'maximum_displacement','m'],[W.largest_vm,'maximum_von_mises_stress','Pa']]){
  const x=a.values.static_state[key].value,y=b.values.static_state[key].value;rows.push([label,staticWords(a,`${sig(x)} ${unit}`,language),staticWords(b,`${sig(y)} ${unit}`,language),real?`${sig(y-x)} ${unit}`:'—']);}
 return rows;
}
const warningHead=record=>(record.warnings??[]).map(w=>`# WARNING ${w.code} at ${w.path}: ${w.message.replace(/\s+/g,' ')}\n`).join('');
/** The CSV files of a record, the run's warnings in their head as the server writes them. */
export const prestressedFrequenciesCsv=record=>warningHead(record)+frequenciesCsv(record);
export const prestressedShapeCsv=(record,mode)=>warningHead(record)+modeShapeCsv(record,mode);
/** One line for lists: the three lowest frequencies. */
export const prestressedListText=(record,language)=>record.values.frequencies.slice(0,3).map(f=>frequencyWords(record,f.frequency.value,language)).join(', ');
/** How run `n` (1-based) ended, by `say` (stateText or stateHtml): a warning counts, also one that the document accepts. */
function runState(record,n,say,language=chosenLanguage()){
 const count=(record.warnings??[]).length;return say(finishedState(record.warnings??[]),{n,count},language);
}
/** Messages' line when run i (0-based) ends. */
export function prestressedCompleteText(i,record,language=chosenLanguage()){
 const f=record.values.frequencies;
 return `${runState(record,i+1,stateText,language)}. ${fill(T(language).lowest,{count:f.length,value:frequencyWords(record,f[0].frequency.value,language)})}`;
}
/** The page of a run: `foot` is the view's part that every solid kind shares, `live` the server's id of the run or null. */
export function prestressedRunPage(record,{index,mode,field,live,foot,esc,language}){
 const W=T(language),view=viewOfField(field),q=quantityOf(field,language),n=modeCountOf(record),hasMap=typeof record.surface?.mode_shapes==='string';
 const rows=prestressedFrequencyRows(record,language),options=(list,value)=>list.map(([v,l])=>`<option value="${esc(v)}"${String(v)===String(value)?' selected':''}>${esc(l)}</option>`).join('');
 const notices=noticeLines(record,language).map(t=>`<p class="m3-notice" data-m3-pre-warning role="note">${esc(t)}</p>`).join('');
 return `${notices}<h3>${esc(fill(W.run,{run:index+1}))} · ${esc(frequenciesTitle(record,language))}</h3>${runState(record,index+1,stateHtml,language)}`+
  `<label class="m3-field">${esc(W.view)} <select id="m3-pre-view" data-m3-pre-view>${options([['mode',W.view_mode],['static',W.view_static]],view)}</select></label>`+
  (view==='mode'?`<label class="m3-field">${esc(W.mode)} <select id="m3-mode" data-m3-mode>${options(Array.from({length:n},(_,k)=>[k+1,`${k+1} · ${rows[k][1]}`]),mode)}</select></label>`:'')+
  `<label class="m3-field">${esc(W.colour)} <select id="m3-quantity" data-m3-pre-field>${options(quantitiesOf(view,language).map(x=>[x.field,x.label]),field)}</select></label>`+
  (hasMap?`<p id="m3-mode-text">${esc(prestressedText(record,mode,view,language))}</p>`:'')+
  `<table class="m3-values" id="m3-frequencies"><caption>${esc(frequenciesTitle(record,language))}</caption><thead><tr>${[W.mode,W.frequency,W.residual,''].map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>`+
  rows.map(row=>`<tr${view==='mode'&&Number(row[0])===mode?' aria-current="true"':''}>${row.map((c,k)=>k===0?`<th scope="row">${esc(c)}</th>`:`<td>${esc(c)}</td>`).join('')}</tr>`).join('')+`</tbody></table>`+
  `<table class="m3-values" id="m3-values"><tbody>${prestressedValueRows(record,language).map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+foot+
  `<p class="m3-exports">${esc(W.export)}: <button type="button" data-m3-modes-csv="frequencies">${esc(W.csv_frequencies)}</button>`+
  (hasMap?` · <button type="button" data-m3-modes-csv="shape">${esc(fill(W.csv_shape,{mode}))}</button>`:'')+
  (live?` · <a href="/api/model3d/runs/${esc(live)}/export/surface.csv?field=${field}&amp;mode=${mode}" download>${esc(fill(W.csv_surface,{label:q.label}))}</a>`:'')+
  ` · <button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
}
