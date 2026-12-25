// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the acoustics adapter (server side physics2d_acoustics.py): acoustics.thermoviscous2d with the boundary
// layers as a wall condition (wall_model "boundary_layer"), with or without porous absorbers, time-harmonic, one solve
// per frequency. Its setters change values only (regions and boundaries are edited in the document) and refuse in
// named words before the document changes. Each field names the quantity the kind's reader reads at its path; its
// label lists that quantity's menu from GET /api/quantities, and the reader decides the rest (the check route's refusal
// is shown at the row), so the page refuses nothing the reader accepts and offers only the reader's units. A field left
// as it is keeps the document's own text: Apply without an edit changes nothing. A resolved document opens read-only
// and the server refuses it at the type row. Runs estimated over 30 s ask first (S9).

import {writtenNumber} from './workspace-number.mjs';
export const ID='acoustics2d';
export const TYPE='acoustics.thermoviscous2d';
export const TYPES=Object.freeze([TYPE]);
export const EXAMPLES_URL='/static/physics2d-acoustics-examples.json';
export const CONFIRM_ABOVE_SECONDS=30;
export const CONDITIONS=Object.freeze(['prescribed_acoustic_pressure','outward_normal_velocity','specific_acoustic_impedance']);
export const MODELS=Object.freeze(['delany_bazley_miki','johnson_champoux_allard']);

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Acoustics with boundary-layer losses',kind:'Acoustics (boundary-layer losses)',
  wall_model:'Wall model',boundary_layer:'boundary layers as a wall condition',resolved_read_only:'This document resolves the boundary layers (wall_model "resolved"): the page shows it read-only; it runs from Python and the command line.',
  gas:'Gas',temperature:'Ambient temperature',frequency:'Frequencies',frequency_values:'Frequencies (a comma-separated list)',unit:'Unit',
  boundary:'Boundary',condition:'Condition',value:'Value',add_boundary:'A condition on a boundary',boundary_name:'Boundary name',
  prescribed_acoustic_pressure:'Prescribed pressure',outward_normal_velocity:'Outward normal velocity',specific_acoustic_impedance:'Specific impedance',
  walls:'Slip walls',walls_list:'Slip walls (comma-separated names; every other wall is no-slip)',
  transmission:'Transmission',from:'From (a driven boundary)',to:'To (an impedance boundary)',none:'none',
  absorption:'Absorption coefficient',at:'At (the driven boundary; blank: none)',
  porous:'Porous region',model:'Model',delany_bazley_miki:'Delany–Bazley–Miki',johnson_champoux_allard:'Johnson–Champoux–Allard',porous_gas:'Gas (a material name)',
  mass_density:'Mass density',speed_of_sound:'Speed of sound',dynamic_viscosity:'Dynamic viscosity',thermal_conductivity:'Thermal conductivity',
  specific_heat_capacity:'Specific heat capacity',bulk_viscosity:'Bulk viscosity',isobaric_expansion_coefficient:'Isobaric expansion coefficient',
  porosity:'Porosity',airflow_resistivity:'Airflow resistivity',tortuosity:'Tortuosity',viscous_characteristic_length:'Viscous characteristic length',
  thermal_characteristic_length:'Thermal characteristic length',static_thermal_permeability:'Static thermal permeability',frame_mass_density:'Frame mass density',
  material:'material {name}',mesh:'Element size',accepted:'acknowledged in the document: {codes}',
  plate:'Perforated plate',plate_read_only:'Perforated plates are shown here, not edited: the document\'s values run as written and Apply keeps them.',
  screen:'Screen',sheet:'Bonded sheet',mounting:'Frame mounting',read_only:'Shown here, not edited: the document\'s values run as written and Apply keeps them.'}),
 ko:Object.freeze({title:'경계층 손실이 있는 음향',kind:'음향(경계층 손실)',
  wall_model:'벽 모델',boundary_layer:'경계층을 벽 조건으로',resolved_read_only:'이 문서는 경계층을 풀어 냅니다(wall_model "resolved"). 화면은 읽기 전용으로 보이며, Python과 명령줄에서 실행합니다.',
  gas:'기체',temperature:'주변 온도',frequency:'주파수',frequency_values:'주파수(쉼표로 나눈 목록)',unit:'단위',
  boundary:'경계',condition:'조건',value:'값',add_boundary:'경계의 조건',boundary_name:'경계 이름',
  prescribed_acoustic_pressure:'지정 압력',outward_normal_velocity:'바깥 법선 속도',specific_acoustic_impedance:'비 임피던스',
  walls:'미끄럼 벽',walls_list:'미끄럼 벽(쉼표로 나눈 이름; 다른 벽은 모두 미끄럼 없음)',
  transmission:'투과',from:'출발(구동 경계)',to:'도착(임피던스 경계)',none:'없음',
  absorption:'흡음 계수',at:'위치(구동 경계; 비우면 없음)',
  porous:'다공성 영역',model:'모델',delany_bazley_miki:'델러니–베일리–미키',johnson_champoux_allard:'존슨–샹푸–알라르',porous_gas:'기체(재료 이름)',
  mass_density:'밀도',speed_of_sound:'음속',dynamic_viscosity:'점성 계수',thermal_conductivity:'열전도도',
  specific_heat_capacity:'비열',bulk_viscosity:'체적 점성',isobaric_expansion_coefficient:'등압 팽창 계수',
  porosity:'공극률',airflow_resistivity:'흐름 저항률',tortuosity:'굴곡도',viscous_characteristic_length:'점성 특성 길이',
  thermal_characteristic_length:'열 특성 길이',static_thermal_permeability:'정적 열 투과도',frame_mass_density:'골격 밀도',
  material:'재료 {name}',mesh:'요소 크기',accepted:'문서에서 확인함: {codes}',
  plate:'타공판',plate_read_only:'타공판은 여기서 보이기만 하고 고치지 않습니다. 문서의 값 그대로 실행되고, 적용해도 그대로 남습니다.',
  screen:'막(스크린)',sheet:'붙은 판',mounting:'골격 지지',read_only:'여기서 보이기만 하고 고치지 않습니다. 문서의 값 그대로 실행되고, 적용해도 그대로 남습니다.'}),
});
export const W=STRINGS.en;
const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('An acoustics document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||e.type!==TYPE)fail(`The acoustics adapter runs ${TYPE}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=()=>W.kind;
const component=doc=>Object.values(doc.geometry?.components??{})[0]??{};
const gasName=doc=>component(doc).background?.material??null;
/** The material of a porous region: the feature of that name, or the background. */
const regionMaterial=(doc,region)=>(component(doc).features??[]).find(f=>f.name===region)?.material??null;

// -- the reader's menus ({quantity: {unit, menu}}), from /api/quantities; the shell passes them (menusUrl)
let MENUS=null;
export function useMenus(table){MENUS=table&&typeof table==='object'?table:null;}
export const menuOf=quantity=>MENUS?.[quantity]?.menu??null;
export const MENUS_URL='/api/quantities';
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>", the number as the reader takes it (".5" as "0.5", "5." as "5"); only its form is checked here (a
 * number, then a unit). */
export function quantity(raw,name,what){
 const m=QNUM.exec(String(raw??'')),menu=menuOf(name);
 if(!m)fail(`Enter ${what} as a number and a unit${menu?` such as 1 ${menu[0]}`:''}.`);
 if(!Number.isFinite(Number(m[1])))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit${menu?` (${menu.join(', ')})`:''}.`);
 return `${writtenNumber(m[1])} ${u}`;
}
function number(raw,what){
 const t=String(raw??'').trim(),v=Number(t);
 if(t===''||!Number.isFinite(v))fail(`Enter ${what} as a number.`);
 return v;
}
const shown=v=>v===undefined||v===null?'—':isObject(v)?(Array.isArray(v.values)?`${v.values.join(', ')} ${v.unit}`:Object.entries(v).map(([k,x])=>`${k} ${x}`).join(', ')):Array.isArray(v)?v.join(', '):String(v);
const conditionOf=(e,tag)=>CONDITIONS.find(k=>tag in (e[k]??{}))??null;
export const boundariesOf=e=>{const out=[];for(const k of CONDITIONS)for(const t of Object.keys(e[k]??{}))if(!out.includes(t))out.push(t);return out;};
const GAS=['mass_density','speed_of_sound','dynamic_viscosity','thermal_conductivity','specific_heat_capacity'];
const GAS_OPTIONAL=['bulk_viscosity','isobaric_expansion_coefficient'];
const POROUS={delany_bazley_miki:[['airflow_resistivity']],
 johnson_champoux_allard:[['porosity','number'],['airflow_resistivity'],['tortuosity','number'],['viscous_characteristic_length'],
  ['thermal_characteristic_length'],['static_thermal_permeability',null,true],['frame_mass_density',null,true]]};

/** The rows of the tree: [key, label, text, fields]; a field is {path, label, quantity, kind: 'number' | choice list
 * | none (a number and a unit), root (from the document instead of the entry), optional}. */
export function rows(doc){
 const {e}=entryOf(doc),out=[['type',W.kind,`${TYPE} · ${e.wall_model??'resolved'}`,[]]];
 const add=(key,label,text,fields)=>out.push([key,label,text,fields]);
 const gas=gasName(doc);
 if(gas)add('gas',`${W.gas}: ${gas}`,`ρ ${shown(doc.materials?.[gas]?.mass_density)}, c ${shown(doc.materials?.[gas]?.speed_of_sound)}`,
  [...GAS.map(k=>({path:[k],root:['materials',gas],label:W[k],quantity:k})),...GAS_OPTIONAL.map(k=>({path:[k],root:['materials',gas],label:W[k],quantity:k,optional:true}))]);
 add('temperature',W.temperature,shown(e.ambient_temperature),[{path:['ambient_temperature'],label:W.temperature,quantity:'ambient_temperature'}]);
 add('frequency',W.frequency,shown(e.frequency),[]);
 for(const tag of boundariesOf(e)){const k=conditionOf(e,tag);
  add(`boundary.${tag}`,`${W.boundary}: ${tag}`,`${W[k]} ${shown(e[k][tag])}`,[{path:[k,tag],label:W.value,quantity:k}]);}
 add('add_boundary',W.add_boundary,'',[]);
 add('walls',W.walls,shown(e.slip_walls??[]),[]);
 add('transmission',W.transmission,e.transmission?`${e.transmission.from} → ${e.transmission.to}`:W.none,[]);
 add('absorption',W.absorption,e.absorption?e.absorption.at:W.none,[]);
 for(const [region,p] of Object.entries(e.porous_regions??{})){const m=regionMaterial(doc,region);
  const params=(POROUS[p.model]??[]).map(([k,kind,optional])=>({path:[k],root:['materials',m],label:W[k],quantity:k,...(kind?{kind}:{}),...(optional?{optional:true}:{})}));
  add(`porous.${region}`,`${W.porous}: ${region}`,`${W[p.model]??p.model}, ${words('material',{name:m})}`,params);}
 for(const [name,p] of Object.entries(e.perforated_plates??{}))   // read-only: no fields, no form
  add(`plate.${name}`,`${W.plate}: ${name}`,plateText(p),[]);
 // read-only too: the screens, the bonded sheets and the frame's mounting (the document's values run as written)
 for(const [name,p] of Object.entries(e.acoustic_screens??{}))add(`screen.${name}`,`${W.screen}: ${name}`,Object.values(p).map(shown).join(', '),[]);
 for(const [name,p] of Object.entries(e.bonded_sheets??{}))add(`sheet.${name}`,`${W.sheet}: ${name}`,Object.values(p).map(shown).join(', '),[]);
 if(e.frame_mounting)add('mounting',W.mounting,Object.entries(e.frame_mounting).map(([k,v])=>`${k} ${v}`).join(', '),[]);
 add('mesh',W.mesh,shown(doc.mesh?.element_size),[{path:['mesh','element_size'],root:[],label:W.mesh,quantity:'element_size'}]);
 return out;
}
/** A perforated plate's row text: its holes, its thickness, its open area. */
const plateText=p=>`⌀ ${shown(p.hole_diameter)}, t ${shown(p.plate_thickness)}, ${shown(p.open_area_ratio)} open`;
export const treeRows=(doc,refusal=null)=>rows(doc).map(([key,label,text])=>[key,label,text+(refusal?.path&&rowOfPath(doc,refusal.path)===key&&key!=='type'?' ⚠':'')]);
const rowFields=(doc,key)=>(rows(doc).find(r=>r[0]===key)??fail(`No row ${key}.`))[3];
const holder=(out,f)=>{const {e}=entryOf(out);if(!f.root)return e;let h=out;for(const k of f.root){if(!isObject(h[k]))h[k]={};h=h[k];}return h;};
const getAt=(o,path)=>path.reduce((x,k)=>x?.[k],o);
function setAt(o,path,v){let x=o;for(const k of path.slice(0,-1)){if(!isObject(x[k]))x[k]={};x=x[k];}if(v===undefined)delete x[path.at(-1)];else x[path.at(-1)]=v;}
/** A quantity's text as written: a string, or the value of {value, accept} (an acknowledged quantity). */
const textOf=v=>isObject(v)&&'value' in v?v.value:v;
const same=(raw,current)=>current!==undefined&&current!==null&&String(raw??'').trim()===String(textOf(current)).trim();
/** Write v at path: into .value of an {value, accept} quantity (its accept kept), else the value itself. */
function put(h,path,v){const old=getAt(h,path);if(isObject(old)&&'value' in old)setAt(h,path,{...old,value:v});else setAt(h,path,v);}
/** A row's fields: {label: raw}; a field whose text is the document's own keeps it; a blank optional one is removed. */
export function setRow(doc,key,values){
 const out=copy(doc),fields=rowFields(out,key);
 for(const f of fields){
  if(!(f.label in values))continue;
  const raw=values[f.label],h=holder(out,f),current=getAt(h,f.path);
  if(same(raw,current)||(current===undefined&&String(raw??'').trim()===''))continue;
  if(String(raw??'').trim()===''&&f.optional){setAt(h,f.path,undefined);continue;}
  const what=`the ${String(f.label).toLowerCase()}`;
  put(h,f.path,f.kind==='number'?number(raw,what):quantity(raw,f.quantity,what));
 }
 return out;
}
/** The frequencies as the form shows them: {list, unit} of a {unit, values} list, a "<number> <unit>" text, or a
 * {value, accept} quantity. */
export function frequencyForm(e){
 const f=textOf(e.frequency);
 if(isObject(f)&&Array.isArray(f.values))return {list:f.values.join(', '),unit:f.unit};
 const m=QNUM.exec(String(f??''));return m?{list:m[1],unit:(m[2]??'').trim()}:{list:String(f??''),unit:''};
}
/** The frequencies as a comma-separated list in one unit, written {unit, values}; the form's own text unchanged keeps
 * the document's frequency as written (its form, spacing and number types). */
export function setFrequencies(doc,list,unit){
 const out=copy(doc),{e}=entryOf(out),now=frequencyForm(e);
 if(String(list??'').trim()===now.list.trim()&&String(unit??'').trim()===now.unit)return out;
 const parts=String(list??'').split(',').map(s=>s.trim()).filter(Boolean);
 if(!parts.length)fail('Enter the frequencies as numbers separated by commas.');
 const values=parts.map(s=>{const v=Number(s);if(!Number.isFinite(v))fail(`${s} is not a number.`);return v;});
 if(!String(unit??'').trim())fail(`Give the frequencies a unit${menuOf('frequency')?` (${menuOf('frequency').join(', ')})`:''}.`);
 e.frequency={unit:String(unit).trim(),values};return out;
}
/** One boundary's condition (pressure, velocity or impedance) and value; the boundary leaves any other condition and
 * the slip walls. A boundary that the document does not name yet is added (the reader checks that the mesh has it). */
export function setBoundary(doc,tag,key,raw){
 const name=String(tag??'').trim();if(!name)fail('Name the boundary.');
 if(!CONDITIONS.includes(key))fail(`A boundary's condition is ${CONDITIONS.map(k=>W[k].toLowerCase()).join(', ')}.`);
 const out=copy(doc),{e}=entryOf(out),current=e[key]?.[name];
 if(same(raw,current))return out;
 if(current!==undefined&&isObject(current)){const value=quantity(raw,key,`the ${W[key].toLowerCase()} of ${name}`);e[key][name]={...current,value};return out;}
 const value=quantity(raw,key,`the ${W[key].toLowerCase()} of ${name}`);
 for(const k of CONDITIONS)if(e[k]&&name in e[k]){delete e[k][name];if(!Object.keys(e[k]).length)delete e[k];}
 if(Array.isArray(e.slip_walls))e.slip_walls=e.slip_walls.filter(w=>w!==name);
 (e[key]??=({}))[name]=value;return out;
}
/** The form that puts a condition on another boundary: left empty (no name and no value), it changes nothing. */
export function addBoundary(doc,tag,key,raw){
 if(!String(tag??'').trim()&&!String(raw??'').trim())return copy(doc);
 return setBoundary(doc,tag,key,raw);
}
const names=raw=>String(raw??'').split(',').map(s=>s.trim()).filter(Boolean);
export function setSlipWalls(doc,raw){const out=copy(doc),{e}=entryOf(out),list=names(raw);
 if(list.join(', ')===(e.slip_walls??[]).join(', '))return out;if(list.length)e.slip_walls=list;else delete e.slip_walls;return out;}
export function setTransmission(doc,from,to){const out=copy(doc),{e}=entryOf(out),a=String(from??'').trim(),b=String(to??'').trim();
 if(!a&&!b){delete e.transmission;return out;}if(!a||!b)fail('Give the transmission both ends, or neither.');
 e.transmission={...(e.transmission??{}),from:a,to:b};return out;}
/** absorption.at: the driven boundary where the coefficient is read; blank removes it. Its accept stays. */
export function setAbsorption(doc,at){const out=copy(doc),{e}=entryOf(out),a=String(at??'').trim();
 if(!a){delete e.absorption;return out;}e.absorption={...(e.absorption??{}),at:a};return out;}
export function setPorousModel(doc,region,model,gas){const out=copy(doc),{e}=entryOf(out),p=e.porous_regions?.[region];
 if(!p)fail(`No porous region ${region}.`);if(!MODELS.includes(model))fail(`A porous model is ${MODELS.map(m=>W[m]).join(' or ')}.`);
 const g=String(gas??'').trim();if(!g)fail('Name the gas of the porous region (a material).');
 p.model=model;p.gas=g;return out;}
export const setType=(doc,type)=>{if(type!==TYPE)fail(`The acoustics type is ${TYPE}.`);return copy(doc);};

/** The tree row a document path names. */
export function rowOfPath(doc,path){
 const parts=String(path??'').split('.').map(x=>x.replace(/\[.*$/,''));
 const have=k=>rows(doc).some(r=>r[0]===k);
 if(parts[0]==='mesh'||parts[0]==='geometry')return 'mesh';
 if(parts[0]==='materials'&&parts[1]){if(parts[1]===gasName(doc))return 'gas';
  const {e}=entryOf(doc),region=Object.keys(e.porous_regions??{}).find(r=>regionMaterial(doc,r)===parts[1]);return region?`porous.${region}`:'type';}
 if(parts[0]==='physics'){
  const key=parts[2]??'',tag=parts[3];
  if(key==='ambient_temperature')return 'temperature';
  if(key==='frequency')return 'frequency';
  if(CONDITIONS.includes(key))return tag&&have(`boundary.${tag}`)?`boundary.${tag}`:'add_boundary';
  if(key==='slip_walls'||key==='adiabatic_walls')return 'walls';
  if(key==='transmission')return 'transmission';
  if(key==='absorption')return 'absorption';
  if(key==='porous_regions'&&tag&&have(`porous.${tag}`))return `porous.${tag}`;
  if(key==='perforated_plates'&&tag&&have(`plate.${tag}`))return `plate.${tag}`;
  if(key==='acoustic_screens'&&tag&&have(`screen.${tag}`))return `screen.${tag}`;
  if(key==='bonded_sheets'&&tag&&have(`sheet.${tag}`))return `sheet.${tag}`;
  if(key==='frame_mounting'&&have('mounting'))return 'mounting';
 }
 return 'type';
}

const labelOf=(h,f)=>`${f.label}${f.kind!=='number'&&menuOf(f.quantity)?` (${menuOf(f.quantity).join(', ')})`:''}`;
const options=(h,list,value)=>list.map(([v,t])=>`<option value="${h.esc(v)}"${v===value?' selected':''}>${h.esc(t)}</option>`).join('');
/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc);
 if(selection==='type')return e.wall_model==='boundary_layer'?`<p class="note">${h.esc(W.wall_model)}: ${h.esc(W.boundary_layer)}</p>`:`<p class="note" data-ac-resolved>${h.esc(W.resolved_read_only)}</p>`;
 if(selection==='frequency'){const now=frequencyForm(e),menu=menuOf('frequency')??[];
  const units=menu.includes(now.unit)||!now.unit?menu:[now.unit,...menu];   // the document's own spelling is offered as written
  return h.form('data-ac-frequency',W.frequency,h.input('list',W.frequency_values,now.list)+
   h.select('unit',W.unit,(units.length?units:[now.unit]).map(u=>[u,u]),now.unit))+h.refusedAt('frequency');}
 if(selection==='add_boundary')return h.form('data-ac-add-boundary data-adds',W.add_boundary,h.input('tag',W.boundary_name,'')+
  h.select('condition',W.condition,CONDITIONS.map(k=>[k,W[k]]),CONDITIONS[1])+h.input('value',W.value,''))+h.refusedAt('add_boundary');
 if(selection.startsWith('boundary.')){const tag=selection.slice(9),k=conditionOf(e,tag);
  return h.form(`data-ac-boundary="${h.esc(tag)}"`,`${W.boundary}: ${tag}`,h.select('condition',W.condition,CONDITIONS.map(x=>[x,W[x]]),k)+
   h.input('value',labelOf(h,{label:W.value,quantity:k}),textOf(e[k][tag])))+h.refusedAt(selection);}
 if(selection==='walls')return h.form('data-ac-walls',W.walls,h.input('walls',W.walls_list,(e.slip_walls??[]).join(', ')))+h.refusedAt('walls');
 if(selection==='transmission')return h.form('data-ac-transmission',W.transmission,h.input('from',W.from,e.transmission?.from??'')+h.input('to',W.to,e.transmission?.to??''))+h.refusedAt('transmission');
 if(selection==='absorption')return h.form('data-ac-absorption',W.absorption,h.input('at',W.at,e.absorption?.at??''))+acceptedNote(e.absorption,h)+h.refusedAt('absorption');
 const readOnly={screen:e.acoustic_screens,sheet:e.bonded_sheets}[selection.split('.')[0]];
 if(readOnly||selection==='mounting'){const p=selection==='mounting'?e.frame_mounting:readOnly[selection.slice(selection.indexOf('.')+1)];if(!p)return '';
  return `<p class="note" data-ac-read-only>${h.esc(W.read_only)}</p><ul class="note">${Object.entries(p).map(([k,v])=>`<li>${h.esc(k)}: ${h.esc(shown(v))}</li>`).join('')}</ul>`+h.refusedAt(selection);}
 if(selection.startsWith('plate.')){const p=e.perforated_plates?.[selection.slice(6)];if(!p)return '';
  return `<p class="note" data-ac-plate>${h.esc(W.plate_read_only)}</p><ul class="note">${Object.entries(p).map(([k,v])=>`<li>${h.esc(k)}: ${h.esc(shown(v))}</li>`).join('')}</ul>`+acceptedNote(p,h)+h.refusedAt(selection);}
 const row=rows(doc).find(r=>r[0]===selection);if(!row)return '';
 let html='';
 if(selection.startsWith('porous.')){const region=selection.slice(7),p=e.porous_regions[region];
  html+=h.form(`data-ac-porous="${h.esc(region)}"`,`${W.porous}: ${region}`,h.select('model',W.model,MODELS.map(m=>[m,W[m]]),p.model)+h.input('gas',W.porous_gas,p.gas??''))+acceptedNote(p,h);}
 if(row[3].length)html+=h.form(`data-ac-row="${h.esc(selection)}"`,row[1],row[3].map(f=>h.input(f.label,labelOf(h,f),textOf(getAt(holder(copy(doc),f),f.path))??'')).join(''));
 return html+h.refusedAt(selection);
}
const acceptedNote=(o,h)=>o?.accept&&Object.keys(o.accept).length?`<p class="note" data-ac-accepted>${h.esc(words('accepted',{codes:Object.entries(o.accept).map(([c,r])=>`${c} (${r})`).join('; ')}))}</p>`:'';
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d=new FormData(f);edit(x=>fn(x,f,d));});
 on('[data-ac-row]',(x,f,d)=>setRow(x,f.dataset.acRow,Object.fromEntries([...d.entries()])));
 on('[data-ac-frequency]',(x,f,d)=>setFrequencies(x,d.get('list'),d.get('unit')));
 on('[data-ac-add-boundary]',(x,f,d)=>addBoundary(x,d.get('tag'),d.get('condition'),d.get('value')));
 on('[data-ac-boundary]',(x,f,d)=>setBoundary(x,f.dataset.acBoundary,d.get('condition'),d.get('value')));
 on('[data-ac-walls]',(x,f,d)=>setSlipWalls(x,d.get('walls')));
 on('[data-ac-transmission]',(x,f,d)=>setTransmission(x,d.get('from'),d.get('to')));
 on('[data-ac-absorption]',(x,f,d)=>setAbsorption(x,d.get('at')));
 on('[data-ac-porous]',(x,f,d)=>setPorousModel(x,f.dataset.acPorous,d.get('model'),d.get('gas')));
}
export const checkLines=()=>[];

/** The adapter as the shell registers it. */
export const ACOUSTICS_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true,confirmAboveSeconds:CONFIRM_ABOVE_SECONDS,
 menusUrl:MENUS_URL,useMenus});
