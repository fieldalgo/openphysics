// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's thermoelectric documents: thermoelectric.steady3d and thermoelectric.transient3d, solved by the run
// route (simcase.studio.thermoelectric3d_runs). Pure functions of the document, a run record and the live answers; the
// view (workspace-model3d-view.mjs) mounts them.
//   - A document is opened and run as written. Four kinds of value can be edited in place: a constant terminal current,
//     a fixed potential, a fixed temperature and a contact's two conductances (setThermoValue). Everything else is
//     shown (inputRows) and edited in the file.
//   - A steady record holds T, V, |J| and |q| at the surface. A transient record holds T at its kept times; V and
//     other times come from a run the server holds. V belongs to an interval, named by the study time it ends at.
//   - The figures of merit are computed here, from the values, for the boundary the reader picks: the document does not
//     say which side is meant to be cold, so they are in neither the summary nor the record (performance).
//   - Every word is in STRINGS, in English and Korean with the same keys. An element carries its English text and its
//     Korean in data-cad-ko, which the page's language switch reads (workspace-cad-language.mjs).
import {listedTimes} from './workspace-number.mjs';
import {showTime} from './workspace-model3d-transient.mjs';
import {frameSurface,keptFrame,lineGraph,tmaxSeries,heatRateSeries} from './workspace-model3d-time.mjs';
import {perTriangle} from './workspace-model3d-fields.mjs';

export const THERMO_STEADY='thermoelectric.steady3d';
export const THERMO_TRANSIENT='thermoelectric.transient3d';
export const THERMO_STEADY_RECORD='thermoelectric-steady3d-run-v1';
export const THERMO_TRANSIENT_RECORD='thermoelectric-transient3d-run-v1';
export const THERMO_RECORDS=Object.freeze([THERMO_STEADY_RECORD,THERMO_TRANSIENT_RECORD]);
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const fail=(en,ko)=>{const e=new Error(en);e.ko=ko;throw e;};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);

const entryOf=doc=>{const list=isObject(doc?.physics)?Object.entries(doc.physics).filter(([,p])=>isObject(p)):[];
 return list.length===1&&[THERMO_STEADY,THERMO_TRANSIENT].includes(list[0][1].type)?list[0]:null;};
/** The document's thermoelectric entry, or null. */
export const thermoOf=doc=>entryOf(doc)?.[1]??null;
export const isThermoRecord=r=>THERMO_RECORDS.includes(r?.result);
/** Whether a record answers at study times. */
export const isThermoTimed=r=>r?.result===THERMO_TRANSIENT_RECORD;
export const thermoTimes=r=>r.values.study.time.values.map(Number);

export const STRINGS=Object.freeze({
 en:Object.freeze({
  kind:'Thermoelectric (3D)',steady:'Steady',transient:'Time dependent',
  what:'Electric and heat conduction solved together, with the Seebeck, Peltier and Thomson effects. Outer faces without a terminal are insulated electrically, and faces without a heat condition thermally.',
  inward_current:'Terminal current',prescribed_electric_potential:'Fixed potential',prescribed_temperature:'Fixed temperature',contact:'Contact resistance',
  electrical_contact_conductance:'Electrical conductance per area',thermal_contact_conductance:'Thermal conductance per area',
  other_inputs:'Other inputs',other_note:'Shown as the file gives them; change them in the file.',materials_note:'The properties come from the file; change them there.',
  stepped:'stepped in time',stepped_note:'This current changes in time; change its steps in the file.',on:'on',between:'between',and:'and',
  current_note:'Positive goes into the model.',contact_note:'It covers the whole interface of the two regions.',
  external_resistor:'External resistor',inward_heat_flux:'Heat flux',convection:'Convection',initial_temperature:'Initial temperature',iteration:'Iteration',times:'Study times',
  electrical_conductivity:'Electrical conductivity',thermal_conductivity:'Thermal conductivity',seebeck_coefficient:'Seebeck coefficient',volumetric_heat_capacity:'Heat capacity',
  table:'temperature table',points:'points',model:'model',study_note:'The mesh is reused when the geometry is unchanged. The solve runs in a process of its own; Cancel ends it.',
  restore:'Restore last valid value',value_form:'Write a number and its unit, such as 0.5 A, 10 mV, 27 degC or 1e8 S/m^2.',
  temperature:'Temperature',electric_potential:'Electric potential',current_density_magnitude:'Current density |J|',heat_flux_magnitude:'Heat flux |q|',
  colour_by:'Colour by',results:'Results',run:'Run',quantity:'Quantity',value:'Value',time:'Time',colours:'Colours',whole_run:'Whole run',this_time:'This time',
  colours_surface:'Colours span the surface.',colours_run:'Colours span the whole run (every time).',colours_time:'Colours span this time.',
  recompute_map:'Recompute this run to show its surface map.',recompute_time:'Recompute this run to show this time.',recompute_field:'Recompute this run to show its electric potential.',
  no_interval:'The potential belongs to an interval. The first study time ends none; choose a later one.',interval:'over the interval that ends here',
  temperature_max:'Temperature, highest',temperature_min:'Temperature, lowest',in:'in',stored_heat:'Stored heat',from_first_step:'Currents and heat rates start with the first interval.',
  terminals:'Terminals',terminal:'Terminal',potential:'Potential',current_in:'Current in',power_in:'Electric power in',resistor_power:'Power in the external resistor',
  heat_rates:'Heat out through each boundary',boundary:'Boundary',heat_out:'Heat rate out',total_out:'All boundaries together',storage:'Heat storage rate',
  contacts:'Contacts',side:'Side',lowest:'Lowest',highest:'Highest',mean:'Mean',contact_current:'Current',contact_joule:'Joule heat of the contacts',area:'Area',from_to:'from the first region to the second',
  imbalance:'Energy balance residual',of_rates:'of the summed heat rates',signs:'Signs',notices:'Notices of this run',
  sign_current:'Current is positive into the model.',
  sign_heat:'Heat is positive out of the body, so the heat a cooler takes from its cold side shows as a negative rate there. The Peltier heat at a terminal is included.',
  sign_power:'Electric power is positive into the model; it is negative for a generator.',
  sign_parts:'Heat is not divided into Joule, Peltier and Thomson parts: the solver gives their total.',
  performance:'Performance',performance_side:'Side the heat is taken from',choose:'choose a boundary',
  performance_why:'Choose the cold side of a cooler or the hot side of a generator. The file does not say which side is meant, so nothing is computed until you choose. The figure is not saved.',
  no_performance_time:'Not given for a run in time: the body also stores and releases heat, so one interval\'s ratio is no performance.',
  cop:'Coefficient of performance (COP)',efficiency:'Efficiency',
  cop_is:'heat taken in through the side ÷ electric power in',efficiency_is:'power in the external resistor ÷ heat taken in through the side',
  p_no_heat:'No heat enters through this side, so there is nothing to divide. Choose the side that takes heat in.',
  p_no_power:'The electric power is almost zero, so the ratio has no meaning.',p_no_load:'The model gives out electric power, but the file has no external resistor that takes it.',
  graph_t:'Highest temperature',graph_q:'Heat rate out, per boundary',
  mesh:'Mesh',nodes:'nodes',tetrahedra:'tetrahedra',same_inputs:'These are the current inputs.',other_inputs_since:'The inputs have changed since this run.',
  use_inputs:'Use this run\'s inputs',recompute:'Recompute',recompute_why:'Recompute this run to cut, probe or export CSV.',
  probe:'Probe',probe_time:'Probe at this time',point:'at',export:'Export',surface_csv:'Surface (CSV)',run_json:'Run (JSON)',done:'done',to:'to',
  page_note:'A thermoelectric document, opened as written. Mesh 1 meshes it, Run solves it.',status:'Thermoelectric (3D) · Mesh 1 and Run',
  sequence:'Run meshes the component and solves electric and heat conduction together.'}),
 ko:Object.freeze({
  kind:'열전(3D)',steady:'정상 상태',transient:'시간 의존',
  what:'전기 전도와 열전도를 제베크·펠티에·톰슨 효과와 함께 풉니다. 단자가 아닌 바깥 면은 전기적으로 절연이고, 열 조건이 없는 면은 단열입니다.',
  inward_current:'단자 전류',prescribed_electric_potential:'고정 전위',prescribed_temperature:'고정 온도',contact:'접촉 저항',
  electrical_contact_conductance:'면적당 전기 전도도',thermal_contact_conductance:'면적당 열 전도도',
  other_inputs:'그 밖의 입력',other_note:'파일에 적힌 그대로 보여 줍니다. 파일에서 고치십시오.',materials_note:'물성은 파일에서 옵니다. 파일에서 고치십시오.',
  stepped:'시간에 따라 계단으로 바뀜',stepped_note:'이 전류는 시간에 따라 바뀝니다. 계단은 파일에서 고치십시오.',on:'위치',between:'사이',and:'·',
  current_note:'모델로 들어가면 양수입니다.',contact_note:'두 영역이 맞닿은 경계 전체에 적용됩니다.',
  external_resistor:'외부 저항',inward_heat_flux:'열유속',convection:'대류',initial_temperature:'처음 온도',iteration:'반복',times:'계산 시각',
  electrical_conductivity:'전기 전도도',thermal_conductivity:'열전도도',seebeck_coefficient:'제베크 계수',volumetric_heat_capacity:'열용량',
  table:'온도 표',points:'점',model:'모델',study_note:'형상이 그대로면 메시를 다시 씁니다. 풀이는 별도 프로세스에서 하며, 취소하면 바로 끝납니다.',
  restore:'마지막 올바른 값으로 되돌리기',value_form:'수와 단위를 함께 적으십시오. 예: 0.5 A, 10 mV, 27 degC, 1e8 S/m^2.',
  temperature:'온도',electric_potential:'전위',current_density_magnitude:'전류 밀도 |J|',heat_flux_magnitude:'열유속 |q|',
  colour_by:'색으로 표시할 값',results:'결과',run:'해석',quantity:'항목',value:'값',time:'시각',colours:'색 범위',whole_run:'전체 시간',this_time:'이 시각',
  colours_surface:'색 범위는 표면의 최솟값부터 최댓값까지입니다.',colours_run:'색 범위는 모든 시각을 포함합니다.',colours_time:'색 범위는 이 시각의 값입니다.',
  recompute_map:'표면 지도를 보려면 다시 계산하십시오.',recompute_time:'이 시각을 보려면 다시 계산하십시오.',recompute_field:'전위를 보려면 다시 계산하십시오.',
  no_interval:'전위는 구간의 값입니다. 첫 시각에서 끝나는 구간은 없으니 뒤의 시각을 고르십시오.',interval:'여기서 끝나는 구간의 값',
  temperature_max:'최고 온도',temperature_min:'최저 온도',in:'영역',stored_heat:'저장된 열',from_first_step:'전류와 열량은 첫 구간부터 있습니다.',
  terminals:'단자',terminal:'단자',potential:'전위',current_in:'들어가는 전류',power_in:'들어가는 전력',resistor_power:'외부 저항의 소비 전력',
  heat_rates:'경계별 나가는 열',boundary:'경계',heat_out:'나가는 열',total_out:'모든 경계의 합',storage:'열 저장률',
  contacts:'접촉',side:'쪽',lowest:'최저',highest:'최고',mean:'평균',contact_current:'전류',contact_joule:'접촉의 줄열',area:'넓이',from_to:'첫 영역에서 둘째 영역으로',
  imbalance:'에너지 수지 오차',of_rates:'열량 크기 합에 대한 비',signs:'부호',notices:'이 해석의 알림',
  sign_current:'전류는 모델로 들어가면 양수입니다.',
  sign_heat:'열은 물체에서 나가면 양수입니다. 따라서 냉각기가 찬 쪽에서 빼내는 열은 그 경계에서 음수로 나옵니다. 단자의 펠티에 열도 들어 있습니다.',
  sign_power:'전력은 모델로 들어가면 양수이며, 발전 소자에서는 음수입니다.',
  sign_parts:'열은 줄열, 펠티에 열, 톰슨 열로 나누지 않습니다. 풀이가 주는 것은 그 합입니다.',
  performance:'성능',performance_side:'열이 들어오는 쪽',choose:'경계를 고르십시오',
  performance_why:'냉각기라면 찬 쪽을, 발전 소자라면 뜨거운 쪽을 고르십시오. 어느 쪽인지 파일에 없으므로 고르기 전에는 계산하지 않습니다. 이 수치는 저장하지 않습니다.',
  no_performance_time:'시간에 따른 해석에서는 주지 않습니다. 물체가 열을 쌓고 내놓으므로 한 구간의 비는 성능이 아닙니다.',
  cop:'성능 계수(COP)',efficiency:'효율',
  cop_is:'이 쪽으로 들어온 열 ÷ 들어간 전력',efficiency_is:'외부 저항의 소비 전력 ÷ 이 쪽으로 들어온 열',
  p_no_heat:'이 쪽으로 들어오는 열이 없어 나눌 값이 없습니다. 열이 들어오는 쪽을 고르십시오.',
  p_no_power:'전력이 거의 0이라 비에 뜻이 없습니다.',p_no_load:'모델이 전력을 내보내지만 파일에 그 전력을 쓰는 외부 저항이 없습니다.',
  graph_t:'최고 온도',graph_q:'경계별 나가는 열',
  mesh:'메시',nodes:'절점',tetrahedra:'사면체',same_inputs:'지금 입력과 같습니다.',other_inputs_since:'이 해석 뒤에 입력이 바뀌었습니다.',
  use_inputs:'이 해석의 입력 쓰기',recompute:'다시 계산',recompute_why:'자르거나 점 값을 보거나 CSV로 내보내려면 다시 계산하십시오.',
  probe:'점 값',probe_time:'이 시각의 점 값',point:'위치',export:'내보내기',surface_csv:'표면(CSV)',run_json:'이 해석(JSON)',done:'완료',to:'~',
  page_note:'파일 그대로 연 열전 문서입니다. 메시 1에서 메시를 만들고 실행을 누르면 풉니다.',status:'열전(3D) · 메시 1 생성 및 해석 실행',
  sequence:'실행을 누르면 메시를 만들고 전기 전도와 열전도를 함께 풉니다.'})});
const LANGS=Object.freeze(['en','ko']);
/** Text of both languages: {en, ko} from a template of the word table. */
export const both=make=>Object.fromEntries(LANGS.map(l=>[l,make(STRINGS[l])]));
/** An element whose text follows the page's language: English content, Korean in data-cad-ko. */
export const say=(text,tag='span',attributes='')=>`<${tag}${attributes?' '+attributes:''} data-cad-ko="${esc(text.ko)}">${esc(text.en)}</${tag}>`;
/** The page's standing lines for a thermoelectric model: 'page_note', 'status' or 'sequence'. */
export const thermoLine=key=>both(w=>w[key]);
/** Write a text to a standing element in both languages; ko null: the page's own translation. */
export function put(node,text,ko=null){if(ko===null)node.removeAttribute('data-cad-ko');else node.setAttribute('data-cad-ko',ko);node.textContent=text;}
const word=(key,tag,attributes)=>say(both(w=>w[key]),tag,attributes);

// ---- the document: what is shown, what can be edited ----------------------------------------------

/** The editable groups, in tree order. */
export const EDITED=Object.freeze(['inward_current','prescribed_electric_potential','prescribed_temperature']);
export const CONDUCTANCES=Object.freeze(['electrical_contact_conductance','thermal_contact_conductance']);
const OTHERS=Object.freeze(['external_resistor','inward_heat_flux','convection','initial_temperature','iteration']);
const VALUE=/^\s*[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?\s+\S.*$/;
/** A value as the page shows it: a quantity as written, a stepped current in words. */
const shown=(v,w)=>isObject(v)?w.stepped:String(v);

/** The tree rows of a thermoelectric document (none for another kind). A refusal marks the row its path names. */
export function thermoRows(doc,check=null,failure=null){
 const found=entryOf(doc);if(!found)return [];
 const [name,p]=found,rows=[],path=check?.run?.ok===false?check.run.path:failure?.path??null,at=`physics.${name}.`;
 const hit=key=>typeof path==='string'&&(path===at+key||path.startsWith(at+key+'.')||path.startsWith(at+key+'['));
 const row=(key,make,note,problem,level=3)=>{const label=both(make),n=note?both(note):{en:'',ko:''};
  rows.push({key,label:label.en,labelKo:label.ko,note:n.en,noteKo:n.ko,level,problem});};
 row('te',w=>w.kind,w=>p.type===THERMO_STEADY?w.steady:w.transient,false,2);
 for(const group of EDITED)for(const [face,v] of Object.entries(p[group]||{}))
  row(`te:${group}:${face}`,w=>w[group],w=>`${face} · ${shown(v,w)}`,hit(`${group}.${face}`));
 for(const [key,c] of Object.entries(p.contact||{}))row(`te:contact:${key}`,w=>w.contact,()=>`${key} · ${(c.between||[]).join(' | ')}`,hit(`contact.${key}`));
 row('te:other',w=>w.other_inputs,null,OTHERS.some(hit));
 if(check?.run?.ok===false||failure){if(!rows.some(r=>r.problem))rows[0].problem=true;}
 return rows;
}
/** The tree's study row: {label, labelKo, note, noteKo}. */
export function thermoStudyRow(doc){
 const p=thermoOf(doc),t=listedTimes(doc.study?.time),label=both(w=>`${w===STRINGS.en?'Study 1':'해석 1'} · ${p.type===THERMO_STEADY?w.steady:w.transient}`);
 const note=t.length?both(w=>w===STRINGS.en?`${t.length} times`:`시각 ${t.length}개`):{en:'',ko:''};
 return {label:label.en,labelKo:label.ko,note:note.en,noteKo:note.ko};
}

/**
 * Set one value: group 'inward_current', 'prescribed_electric_potential' or 'prescribed_temperature' at a boundary, or
 * 'contact:<name>' at one of CONDUCTANCES. The new value is a number and a unit, kept as typed (its ends trimmed); an
 * entry that is not in the document, or a stepped current, is not set here. A unit or a range that does not fit is
 * refused by the reader, in the check's words. The document is not changed; an equal value gives it back.
 */
export function setThermoValue(doc,group,key,raw){
 const [name,p]=entryOf(doc)??[],contact=/^contact:(.+)$/.exec(group)?.[1];
 const holder=contact===undefined?(EDITED.includes(group)?p?.[group]:undefined):(CONDUCTANCES.includes(key)?p?.contact?.[contact]:undefined);
 if(!isObject(holder)||!Object.hasOwn(holder,key)||isObject(holder[key]))throw new Error(`no editable value ${group} ${key}`);
 const text=String(raw??'').trim();
 if(!VALUE.test(text))fail(STRINGS.en.value_form,STRINGS.ko.value_form);
 if(holder[key]===text)return doc;
 const out=JSON.parse(JSON.stringify(doc)),entry=out.physics[name];
 (contact===undefined?entry[group]:entry.contact[contact])[key]=text;return out;
}

const propertyText=(v,w)=>!isObject(v)?String(v):v.model==='temperature_table'?
 `${w.table}, ${v.temperature?.values?.length??'?'} ${w.points}, ${v.temperature?.values?.[0]}–${v.temperature?.values?.at(-1)} ${v.temperature?.unit}`:`${w.model} ${v.model}`;
/** The inputs shown and not edited here: [[{en, ko}, {en, ko}]] of label and value. */
export function inputRows(doc){
 const p=thermoOf(doc),rows=[];
 for(const key of OTHERS){const v=p[key];if(v===undefined)continue;
  if(key==='external_resistor')rows.push([both(w=>w[key]),both(()=>`${v.resistance} · ${(v.boundaries||[]).join(' – ')}`)]);
  else if(key==='convection')for(const [face,c] of Object.entries(v))rows.push([both(w=>`${w[key]} · ${face}`),both(()=>`${c.heat_transfer_coefficient}, ${c.ambient_temperature}`)]);
  else if(isObject(v)&&key!=='iteration')for(const [face,q] of Object.entries(v))rows.push([both(w=>`${w[key]} · ${face}`),both(()=>String(q))]);
  else rows.push([both(w=>w[key]),both(()=>isObject(v)?Object.values(v).join(', '):String(v))]);}
 const t=listedTimes(doc.study?.time);if(t.length)rows.push([both(w=>w.times),both(()=>`${t.length}: ${t[0]}–${t.at(-1)} ${doc.study.time.unit}`)]);
 return rows;
}
export function materialRows(doc){
 const rows=[];
 for(const [name,m] of Object.entries(doc.materials||{}))for(const key of ['electrical_conductivity','thermal_conductivity','seebeck_coefficient','volumetric_heat_capacity'])
  if(m[key]!==undefined)rows.push([both(w=>`${name} · ${w[key]}`),both(w=>propertyText(m[key],w))]);
 return rows;
}
const table=(rows,id='')=>`<table class="m3-values"${id?` id="${id}"`:''}><tbody>${rows.map(([k,v])=>`<tr>${say(k,'th','scope="row"')}${say(v,'td')}</tr>`).join('')}</tbody></table>`;

/** The Settings page of a thermoelectric node, the materials or the study. drafts: field key → {raw, problem, ko}. */
export function thermoSettings(doc,selection,{drafts=new Map(),refused=null,reason=null}={}){
 const p=thermoOf(doc),why=refused?`<p class="m3-refused">${esc(refused)}</p>`:'';
 const field=(group,key,label,value)=>{const id=`m3te-${group}-${key}`.replace(/[^A-Za-z0-9-]/g,'-'),d=drafts.get(`te:${group}|${key}`);
  return `<div class="m3-field"><label id="${id}-label" for="${id}">${say(label)}</label><input id="${id}" data-m3-te="${esc(group)}" data-m3-te-key="${esc(key)}" value="${esc(d?d.raw:value)}" spellcheck="false"${d?` aria-invalid="true" aria-describedby="${id}-note" class="invalid"`:''}>`+
   (d?say({en:d.problem,ko:d.ko??d.problem},'small',`class="m3-si" id="${id}-note"`)+word('restore','button',`type="button" data-m3-restore="${esc(`te:${group}|${key}`)}"`):'')+`</div>`;};
 if(selection==='te')return `<h3>${word('kind')}</h3>${word('what','p','class="muted"')}${why}`+EDITED.flatMap(g=>Object.entries(p[g]||{}).filter(([,v])=>!isObject(v)).map(([f,v])=>field(g,f,both(w=>`${w[g]} · ${f}`),v))).join('')+
  Object.entries(p.contact||{}).flatMap(([n,c])=>CONDUCTANCES.map(k=>field(`contact:${n}`,k,both(w=>`${n} · ${w[k]}`),c[k]))).join('');
 if(selection==='te:other')return `<h3>${word('other_inputs')}</h3>${why}${table(inputRows(doc))}${word('other_note','p','class="muted"')}`;
 if(selection==='materials')return `<h3>${say({en:'Materials',ko:'재료'})}</h3>${table(materialRows(doc))}${word('materials_note','p','class="muted"')}`;
 if(selection==='study'){const r=thermoStudyRow(doc);
  return `<h3>${say({en:r.label,ko:r.labelKo})}</h3>${word('study_note','p')}<p id="m3-study-why">${esc(reason??'')}</p>`;}
 let m=/^te:contact:(.+)$/.exec(selection);
 if(m&&p.contact?.[m[1]]){const c=p.contact[m[1]];
  return `<h3>${say(both(w=>`${w.contact} · ${m[1]}`))}</h3>`+say(both(w=>w===STRINGS.en?`Between ${c.between.join(' and ')}. ${w.contact_note}`:`${c.between.join('와(과) ')} 사이. ${w.contact_note}`),'p')+why+
   CONDUCTANCES.map(k=>field(`contact:${m[1]}`,k,both(w=>w[k]),c[k])).join('');}
 m=/^te:([a-z_]+):(.+)$/.exec(selection);
 if(m&&p[m[1]]?.[m[2]]!==undefined){const v=p[m[1]][m[2]];
  return `<h3>${say(both(w=>`${w[m[1]]} · ${m[2]}`))}</h3>${why}`+(isObject(v)?word('stepped_note','p')+table((v.times?.values||[]).map((t,i)=>[both(()=>`${t} ${v.times.unit}`),both(()=>`${v.values?.values?.[i]} ${v.values?.unit}`)])):
   field(m[1],m[2],both(w=>w[m[1]]),v))+(m[1]==='inward_current'?word('current_note','p','class="muted"'):'');}
 return '';
}

// ---- a run's values ---------------------------------------------------------------------------------

/** A balance entry's number: the steady value, or that of the interval ending at study time i. */
const at=(q,i)=>i===null?q.value:q.values[i-1];
const num=(v,unit,n=6)=>`${sig(v,n)} ${unit}`;
const plain=text=>({en:text,ko:text});

/**
 * The tables of a run at study time i (null: steady): {temperature, terminals, power, heat, contacts, balance}, rows of
 * {en, ko} cells. Every number is the summary's, in at most six digits.
 */
export function thermoTables(values,i=null){
 const b=values.balance,first=i===0,out={temperature:[],terminals:[],power:[],heat:[],contacts:[],balance:[]};
 const place=(v,where)=>both(w=>w===STRINGS.en?`${num(v,'K')} ${w.in} ${where}`:`${num(v,'K')}, ${where}`);
 if(i===null)for(const k of ['temperature_max','temperature_min'])out.temperature.push([both(w=>w[k]),place(values[k].value,values[k].region)]);
 else{for(const [k,q] of [['temperature_max','maximum_temperature'],['temperature_min','minimum_temperature']])
   out.temperature.push([both(w=>w[k]),place(values[q].values[i],values[`${q}_location`][i].regions.join(' / '))]);
  out.temperature.push([both(w=>w.stored_heat),plain(num(values.stored_heat.values[i],'J'))]);}
 if(first)return out;
 for(const face of Object.keys(b.inward_current))
  out.terminals.push([plain(face),plain(num(at(b.terminal_electric_potential[face],i),'V')),plain(num(at(b.inward_current[face],i),'A'))]);
 out.power.push([both(w=>w.power_in),plain(num(at(b.inward_electric_power,i),'W'))]);
 if(b.resistor_power)out.power.push([both(w=>w.resistor_power),plain(num(at(b.resistor_power,i),'W'))]);
 if(b.contact_joule_power)out.power.push([both(w=>w.contact_joule),plain(num(at(b.contact_joule_power,i),'W'))]);
 for(const [face,q] of Object.entries(b.outward_heat_rate_by_boundary))out.heat.push([plain(face),plain(num(at(q,i),'W'))]);
 out.heat.push([both(w=>w.total_out),plain(num(at(b.outward_heat_rate,i),'W'))]);
 if(b.heat_storage_rate)out.heat.push([both(w=>w.storage),plain(num(at(b.heat_storage_rate,i),'W'))]);
 const temp=q=>num(i===null?q.value:q.values[i],'K');
 for(const [name,c] of Object.entries(values.contact||{})){
  out.contacts.push({name,current:num(at(c.contact_current,i),'A'),sides:Object.entries(c.sides).map(([region,s])=>
   [plain(region),plain(temp(s.minimum_temperature)),plain(temp(s.maximum_temperature)),plain(temp(s.mean_temperature))])});}
 out.balance.push([both(w=>w.imbalance),both(w=>`${num(at(b.heat_rate_imbalance,i),'W',3)} (${sig(at(b.relative_conservation_residual,i),3)}, ${w.of_rates})`)]);
 return out;
}

/** |power| at or below this fraction of the heat through the chosen side counts as zero. */
export const ZERO_POWER=1e-9;
/**
 * The figure of merit of a steady run for the side heat is taken in through: {kind: 'cop' | 'efficiency', value, text}
 * with the heat, the power and the definition in the text, or {why} when the ratio would mean nothing.
 */
export function performance(values,side){
 const b=values.balance,q=b.outward_heat_rate_by_boundary?.[side];
 if(!q||q.value===undefined)return null;
 const heat=-q.value,power=b.inward_electric_power.value,floor=ZERO_POWER*Math.abs(heat);
 const why=key=>({why:both(w=>w[key])});
 if(!(heat>0))return why('p_no_heat');
 if(Math.abs(power)<=floor)return why('p_no_power');
 if(power<0&&!b.resistor_power)return why('p_no_load');
 const kind=power>0?'cop':'efficiency',load=b.resistor_power?.value;
 if(kind==='efficiency'&&!(load>floor))return why('p_no_power');
 const value=kind==='cop'?heat/power:load/heat;
 const [over,under]=kind==='cop'?[heat,power]:[load,heat],shownValue=kind==='cop'?String(sig(value)):`${sig(100*value)} %`;
 return {kind,value,text:both(w=>`${w[kind]} = ${shownValue}`),definition:both(w=>`${w[`${kind}_is`]} (${side}): ${num(over,'W')} ÷ ${num(under,'W')}`)};
}

// ---- the surface, the cut and the probe -------------------------------------------------------------

export const FIELDS=Object.freeze([
 {field:'temperature',unit:'K'},{field:'electric_potential',unit:'V'},
 {field:'current_density_magnitude',unit:'A/m²',steady:true},{field:'heat_flux_magnitude',unit:'W/m²',steady:true}]);
export const fieldsOf=record=>FIELDS.filter(f=>!f.steady||!isThermoTimed(record));
export const fieldName=field=>both(w=>w[field]);
const unitOf=field=>FIELDS.find(f=>f.field===field).unit;
function decode(b64){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 return new Float32Array(bytes.buffer,0,bytes.byteLength/4);
}
/**
 * The surface the result view draws: of a steady record any field, of a transient one the temperature at study time i
 * (a kept map or live, the answer of /surface?time=i) and the potential of the interval that ends there (live only).
 * {surface} or {why} in both languages.
 */
export function thermoSurface(record,field,i,{live=null,mode='run'}={}){
 const s=record.surface;if(!s)return {why:both(w=>w.recompute_map)};
 if(isThermoTimed(record)){
  if(field==='temperature'){
   const values={minimum_temperature:record.values.minimum_temperature,maximum_temperature:record.values.maximum_temperature};
   const surface=frameSurface({...record,values},i,{live,mode});
   return surface?{surface}:{why:both(w=>w.recompute_time)};}
  if(i===0)return {why:both(w=>w.no_interval)};
  if(!live)return {why:both(w=>w.recompute_field)};
  const {frames:_f,time:_t,...rest}=s;
  return {surface:{...rest,temperature:live.values,temperature_min:live.minimum,temperature_max:live.maximum,field}};
 }
 if(field==='temperature')return {surface:s};
 const base={...s,temperature_min:s[`${field}_min`],temperature_max:s[`${field}_max`],field};
 return {surface:FIELDS.find(f=>f.field===field).steady?{...base,...perTriangle(s,decode(s[field]))}:{...base,temperature:s[field]}};
}
/** Whether a transient record holds the temperature at study time i. */
export const holdsTime=(record,i)=>keptFrame(record,i)!==null;
/** A cut answer as the view draws it: per point, a field constant in each tetrahedron per triangle. */
export function thermoCut(answer){
 if(!answer.field||answer.field==='temperature')return answer;
 const out={...answer,temperature_min:answer.minimum,temperature_max:answer.maximum};
 return answer.location==='triangles'?{...out,...perTriangle(answer,decode(answer.values))}:{...out,temperature:answer.values};
}
/** The probe's line. */
export function thermoProbeText(a,unit){
 const where=`(${a.point.map(x=>sig(x,4)).join(', ')}) ${unit}, ${a.region}`,parts=[`T = ${num(a.temperature.value,'K')}`];
 if(a.electric_potential)parts.push(`V = ${num(a.electric_potential.value,'V')}`);
 if(a.current_density)parts.push(`|J| = ${num(a.current_density_magnitude.value,'A/m²')}`,`|q| = ${num(a.heat_flux_magnitude.value,'W/m²')}`);
 return both(w=>`${w.point} ${where}: ${parts.join(', ')}`);
}

// ---- the run's page ---------------------------------------------------------------------------------

export const runWords=record=>both(w=>`${w.kind} · ${isThermoTimed(record)?w.transient:w.steady}`);
/** The notice of a finished run. */
export function completeText(n,record){
 const v=record.values,[lo,hi]=isThermoTimed(record)?[Math.min(...v.minimum_temperature.values),Math.max(...v.maximum_temperature.values)]:[v.temperature_min.value,v.temperature_max.value];
 return both(w=>`${w.run} ${n} ${w.done}: ${num(lo,'K')} ${w.to} ${num(hi,'K')}.`);
}
const heads=keys=>`<thead><tr>${keys.map(k=>word(k,'th','scope="col"')).join('')}</tr></thead>`;
const cells=rows=>`<tbody>${rows.map(r=>`<tr>${r.map((c,k)=>say(c,k?'td':'th',k?'':'scope="row"')).join('')}</tr>`).join('')}</tbody>`;

/**
 * The page of run n. state: {i (study time shown, null when steady), field, side, mode, live (the server's run id),
 * same (its inputs are the model's), unit (the length unit shown), probe {point, text}, lang (of the graphs)}.
 */
export function thermoRunPage(n,record,state){
 const {i,field,live}=state,timed=isThermoTimed(record),v=record.values,t=timed?thermoTimes(record):null,x=thermoTables(v,i),W=STRINGS[state.lang]??STRINGS.en;
 const option=(value,text,on)=>`<option value="${esc(value)}"${on?' selected':''} data-cad-ko="${esc(text.ko)}">${esc(text.en)}</option>`;
 const p=!timed&&state.side?performance(v,state.side):null;
 let out=`<h3>${say(both(w=>`${w.run} ${n}`))} · ${say(runWords(record))}</h3>`;
 if(timed)out+=`<div class="m3-time" id="m3-time"><label for="m3-time-slider">${word('time')}</label><input type="range" id="m3-time-slider" data-m3-te-time min="0" max="${t.length-1}" step="1" value="${i}" aria-valuetext="t = ${esc(showTime(t[i],t))}">`+
  `<output id="m3-time-label" for="m3-time-slider">t = ${esc(showTime(t[i],t))} (${i+1}/${t.length})</output>`+
  (field==='temperature'?`<label>${word('colours')} <select id="m3-time-range" data-m3-te-range>${option('run',both(w=>w.whole_run),state.mode==='run')}${option('time',both(w=>w.this_time),state.mode==='time')}</select></label>`:'')+'</div>';      // only the temperature's range over all times is known
 out+=`<label class="m3-field">${word('colour_by')} <select id="m3-quantity" data-m3-te-field>${fieldsOf(record).map(f=>option(f.field,fieldName(f.field),f.field===field)).join('')}</select></label>`;
 out+=table(x.temperature,'m3-values');
 if(i===0)out+=word('from_first_step','p','class="muted" id="m3-te-first"');
 else{
  out+=`<h4>${word('terminals')}</h4><table class="m3-values" id="m3-te-terminals">${heads(['terminal','potential','current_in'])}${cells(x.terminals)}</table>`+table(x.power,'m3-te-power')+
   `<h4>${word('heat_rates')}</h4><table class="m3-values" id="m3-te-heat">${heads(['boundary','heat_out'])}${cells(x.heat)}</table>`;
  for(const c of x.contacts)out+=`<h4>${say(both(w=>`${w.contact} · ${c.name}`))}</h4><table class="m3-values" data-m3-te-contact="${esc(c.name)}">${heads(['side','lowest','highest','mean'])}${cells(c.sides)}</table>`+
   say(both(w=>`${w.contact_current}: ${c.current} (${w.from_to})`),'p','class="muted"');
  out+=table(x.balance,'m3-te-balance');}
 out+=`<details class="m3-te-signs" id="m3-te-signs" open><summary>${word('signs')}</summary>${['sign_current','sign_heat','sign_power','sign_parts'].map(k=>word(k,'p','class="muted"')).join('')}</details>`;
 const notices=(v.diagnostics??[]).filter(d=>d.severity==='info');      // the warnings are above the page (workspace-warnings.mjs)
 if(notices.length)out+=`<details id="m3-te-notices"><summary>${say(both(w=>`${w.notices} (${notices.length})`))}</summary><ul translate="no" lang="en">${notices.map(d=>`<li>${esc(d.code)} · ${esc(d.path)}: ${esc(d.message)}</li>`).join('')}</ul></details>`;
 out+=`<section id="m3-te-performance"><h4>${word('performance')}</h4>`+(timed?word('no_performance_time','p','class="muted"'):
  `<label class="m3-field">${word('performance_side')} <select id="m3-te-side" data-m3-te-side>${option('',both(w=>w.choose),!state.side)}${Object.keys(v.balance.outward_heat_rate_by_boundary).map(f=>`<option value="${esc(f)}"${f===state.side?' selected':''}>${esc(f)}</option>`).join('')}</select></label>`+
  (p===null?word('performance_why','p','class="muted"'):p.why?say(p.why,'p','id="m3-te-figure" data-m3-te-none'):say(p.text,'p','id="m3-te-figure"')+say(p.definition,'p','class="muted" id="m3-te-definition"')))+`</section>`;
 if(timed)out+=`<figure id="m3-graph-tmax">${lineGraph({[W.graph_t]:tmaxSeries({...v,time:v.study.time})},{title:W.graph_t,yUnit:'K',times:t,marker:t[i]})}</figure>`+
  `<figure id="m3-graph-rates">${lineGraph(heatRateSeries({outward_heat_rate_by_boundary:v.balance.outward_heat_rate_by_boundary,time:v.study.time}),{title:W.graph_q,yUnit:'W',times:t,marker:t[i]})}</figure>`;
 out+=say(both(w=>`${w.mesh}: ${record.mesh.nodes} ${w.nodes}, ${record.mesh.tetrahedra} ${w.tetrahedra}. ${state.same?w.same_inputs:w.other_inputs_since}`),'p','class="muted" id="m3-te-mesh"');
 out+=`<div class="m3-actions">${state.same?'':word('use_inputs','button','type="button" data-m3-run-act="inputs"')}${live?'':word('recompute','button','type="button" data-m3-run-act="recompute"')}</div>`+(live?'':word('recompute_why','p','class="muted" id="m3-recompute-why"'))+(record.surface?'':word('recompute_map','p','class="muted" id="m3-map-why"'));
 out+=`<form class="m3-probe" data-m3-probe><fieldset${live?'':' disabled'}><legend>${word('probe')} (${esc(state.unit)})</legend>${['x','y','z'].map((a,k)=>`<label>${a} <input name="${a}" value="${esc(state.probe?.point?.[k]??'')}" inputmode="decimal"></label>`).join('')}${word(timed?'probe_time':'probe','button','type="submit"')}</fieldset></form>`+
  say(state.probe?.text??plain(''),'p','id="m3-probe-result" aria-live="polite"');
 const query=[field==='temperature'?'':`field=${field}`,timed?`time=${i}`:''].filter(Boolean).join('&');
 const exportable=live&&!(timed&&i===0&&field!=='temperature');
 return out+`<p class="m3-exports">${word('export')}: ${exportable?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv${query?`?${esc(query)}`:''}" download>${word('surface_csv')}</a> · `:''}${word('run_json','button','type="button" data-m3-run-act="json"')}</p>`;
}
/** The colour bar's words of a drawn surface: {title, unit, span}. */
export function colourWords(record,surface,mode){
 const field=surface.field??'temperature';
 return {title:fieldName(field),unit:unitOf(field),span:both(w=>!isThermoTimed(record)?w.colours_surface:field==='temperature'&&mode==='run'?w.colours_run:w.colours_time)};
}
