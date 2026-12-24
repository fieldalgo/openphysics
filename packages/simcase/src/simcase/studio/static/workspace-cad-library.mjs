// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The physmat picker of the CAD materials panel. GET /api/model3d/cad/materials lists only what physmat
// holds: each value with its unit, source and the temperature it stands for (studio/cad_library.py).
// Picking a material fills the new material's name and thermal conductivity and lists the other values
// that are added with it; a property physmat lacks stays unset and is named as missing.

/** The document keys a version can hold (cad_document_v10.md and v11.md section 4), in panel order. */
const VERSIONED=[['density',10],['specific_heat',10],['electrical_conductivity',10],['young_modulus',11],['poisson_ratio',11],['thermal_expansion',11]];
export const LIBRARY_WORDS=Object.freeze({
 thermal_conductivity:['Thermal conductivity','열전도율'],density:['Density','밀도'],specific_heat:['Specific heat','비열'],
 electrical_conductivity:['Electrical conductivity','전기 전도율'],young_modulus:["Young's modulus",'영률'],
 poisson_ratio:["Poisson's ratio",'푸아송 비'],thermal_expansion:['Thermal expansion coefficient','열팽창 계수']});
const ORDER=['thermal_conductivity',...VERSIONED.map(([k])=>k)];
const lower=k=>({young_modulus:"Young's modulus",poisson_ratio:"Poisson's ratio"})[k]??LIBRARY_WORDS[k][0].toLowerCase();
const bare=name=>String(name).replace(/^physmat:/,'');
export const formatValue=v=>Number(v.toPrecision(6)).toString();

/**
 * What adding a library material sets on a document of `version`: {set: [[key, value]] in panel order
 * (without the conductivity, which the add itself writes), later: [keys] the version has no field for}.
 */
export function libraryProperties(entry,version){
 const set=[],later=[];
 for(const [key,since] of VERSIONED)if(entry.properties[key])(version>=since?set:later).push(key);
 return {set:set.map(k=>[k,entry.properties[k].value]),later};
}

/** The temperature words of one value: {en, ko}. */
export function temperatureText(p){
 const t=p.temperature_k===null?null:formatValue(p.temperature_k);
 if(p.temperature_basis==='law')return {en:`at ${t} K, from physmat's temperature law`,ko:`${t} K에서, physmat 온도 식으로 계산`};
 if(t!==null)return {en:`stated at ${t} K`,ko:`${t} K 기준 값`};
 return {en:'no temperature stated',ko:'온도가 밝혀져 있지 않음'};
}

/** One line per value: {key, value, unit, temperature: {en, ko}, source} in panel order. */
export function valueRows(entry){
 return ORDER.filter(k=>entry.properties[k]).map(k=>{const p=entry.properties[k];
  return {key:k,value:formatValue(p.value),unit:p.unit,temperature:temperatureText(p),source:p.source};});
}

/** The keys physmat lacks for this material, in panel order. */
export const missingKeys=entry=>ORDER.filter(k=>k in (entry.missing??{}));

/**
 * What the picker says of the values physmat lacks, {en, ko}, or null when none is missing: they are named,
 * left unset, and the line says where to type them; a structural run's two elastic values are named when
 * either is among them.
 */
export function missingText(entry){
 const missing=missingKeys(entry);
 if(!missing.length)return null;
 const elastic=missing.includes('young_modulus')||missing.includes('poisson_ratio');
 return {en:`Not in physmat, left unset: ${missing.map(lower).join(', ')}. Type them in this material's row under Materials after Add material`
   +(elastic?'; a structural study needs Young\'s modulus and Poisson\'s ratio.':'.'),
  ko:`physmat에 없어 비워 둠: ${missing.map(k=>LIBRARY_WORDS[k][1]).join(', ')}. 재료 추가 뒤 재료 목록의 이 재료 줄에 넣으세요`
   +(elastic?'. 구조 스터디에는 영률과 푸아송 비가 필요합니다.':'.')};
}

export const fetchLibrary=t=>fetch(`/api/model3d/cad/materials?temperature_k=${encodeURIComponent(t)}`)
 .then(r=>r.ok?r.json():r.json().then(b=>Promise.reject(new Error(typeof b?.detail==='string'?b.detail:`HTTP ${r.status}`)),()=>Promise.reject(new Error(`HTTP ${r.status}`))));

const el=(tag,props={},...kids)=>{const n=document.createElement(tag);
 for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k.startsWith('aria-'))n.setAttribute(k,v);else n[k]=v;}
 n.append(...kids.filter(k=>k!==null&&k!==undefined&&k!==''));return n;};

/**
 * Mount the picker in `host` (inside the add form). `state.library` keeps {temperature, name} across
 * renders; `pick(entry|null)` is told the chosen material (the caller fills its name and conductivity);
 * `version` is the document version; `load(t)` returns the route's reply (fetchLibrary by default).
 * Returns {picked: () => the chosen entry or null}.
 */
export function mountLibraryPicker(host,{word,state,version,pick=()=>{},load=fetchLibrary,disabled=false}){
 state.library??={temperature:300,name:''};
 const box=el('div',{id:'cad-material-library'});
 const select=el('select',{'aria-label':word('Material from the physmat library','physmat 라이브러리 재료'),disabled});
 const temperature=el('input',{type:'number',step:'any',min:'1',max:'3000',value:String(state.library.temperature),disabled,
  'aria-label':word('Temperature for physmat temperature laws (K)','physmat 온도 식에 쓸 온도 (K)')});
 const values=el('ul',{id:'cad-material-library-values','aria-label':word('Library values','라이브러리 값')});
 const status=el('p',{className:'cad-library-status',role:'status'});
 const leftOut=el('p',{className:'cad-library-left-out'});
 box.append(el('label',{},word('From the library ','라이브러리에서 '),select),' ',
  el('label',{},word(' temperature laws at ',' 온도 식 기준 '),temperature,' K'),values,status,leftOut);
 host.append(box);
 let reply=null;
 const chosen=()=>reply?.materials.find(m=>m.name===select.value)??null;
 const show=()=>{
  const m=chosen();values.replaceChildren();status.textContent='';
  if(!m)return;
  for(const r of valueRows(m))values.append(el('li',{dataset:{property:r.key}},
   `${word(...LIBRARY_WORDS[r.key])} ${r.value}${r.unit?' '+r.unit:''}, ${word(r.temperature.en,r.temperature.ko)} · `,
   // the source folds away: its summary and text read as before ("source: …"), and a click opens it
   el('details',{className:'cad-library-source'},el('summary',{},word('source: ','출처: ')),r.source)));
  const {later}=libraryProperties(m,version);
  const parts=[];
  const gap=missingText(m);if(gap)parts.push(word(gap.en,gap.ko));
  if(later.length)parts.push(word(`A version ${version} document has no field for ${later.map(lower).join(', ')}; it is not added.`,
   `버전 ${version} 문서에는 ${later.map(k=>LIBRARY_WORDS[k][1]).join(', ')} 항목이 없어 넣지 않습니다.`));
  status.textContent=parts.join(' ');
 };
 const fill=r=>{
  reply=r;
  select.replaceChildren(el('option',{value:''},word('— choose —','— 고르기 —')),
   ...r.materials.map(m=>el('option',{value:m.name},bare(m.name))));
  if(r.materials.some(m=>m.name===state.library.name))select.value=state.library.name;
  leftOut.textContent=r.left_out.length?word(`Not offered, physmat has no thermal conductivity for them: ${r.left_out.map(m=>bare(m.name)).join(', ')}.`,
   `physmat에 열전도율이 없어 고를 수 없음: ${r.left_out.map(m=>bare(m.name)).join(', ')}.`):'';
  show();
 };
 const refresh=()=>{
  const t=temperature.valueAsNumber;
  if(!(t>=1&&t<=3000)){status.textContent=word('The temperature is from 1 to 3000 K.','온도는 1 K에서 3000 K 사이입니다.');return Promise.resolve();}
  state.library.temperature=t;
  return Promise.resolve().then(()=>load(t)).then(r=>{fill(r);const m=chosen();if(m)pick(m);},
   e=>{status.textContent=word(`The library could not be read: ${e.message}`,`라이브러리를 읽지 못했습니다: ${e.message}`);});
 };
 select.onchange=()=>{state.library.name=select.value;show();pick(chosen());};
 temperature.onchange=()=>{refresh();};
 const ready=disabled?Promise.resolve():refresh();
 return {picked:chosen,ready};
}

/** While the model is rebuilt every control of the inspector is off; the library picker says why, in the words of
 * the rebuild's status bar. */
export function rebuildingLine(inspector,word){
 const picker=inspector.querySelector('#cad-material-library');
 if(!picker||inspector.querySelector('#cad-material-library-busy'))return null;
 const line=document.createElement('p');line.id='cad-material-library-busy';line.className='muted';line.setAttribute('role','status');
 line.textContent=word('Rebuilding the model… the library can be used again when it is done.','모델을 다시 만드는 중… 끝나면 라이브러리를 다시 쓸 수 있습니다.');
 picker.before(line);return line;
}
