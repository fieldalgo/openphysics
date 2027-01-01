// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the acoustics adapter (server side physics2d_acoustics.py): acoustics.thermoviscous2d with the boundary
// layers as a wall condition (wall_model "boundary_layer"), with or without porous absorbers, time-harmonic, one solve
// per frequency. Its setters change values; they turn a region of the gas into an absorber and back, and add and remove
// perforated plates and screens at a boundary between two regions, which they name in the geometry's selections. Regions
// are drawn in the document. They refuse in named words
// before the document changes. Each field names the quantity the kind's reader reads at its path; its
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
  gas:'Gas',temperature:'Ambient temperature',frequency:'Frequencies',frequency_values:'Frequencies (a comma-separated list)',by:'Given as',by_list:'single frequencies',by_bands:'one-third octave bands',
  band_from:'From the band (Hz)',band_to:'To the band (Hz)',frequencies_per_band:'Frequencies per band',band_text:'{from} to {to} Hz in one-third octave bands, {n} frequencies each',
  bands_help:'A smooth curve needs about 4 per band; a resonance needs a step no wider than itself. At most 100 frequencies in all: 16 bands with 6 each.',
  bands_note:'A band value is the mean of the transmitted or absorbed power over the band, with the same power in every hertz. With the same power in every octave a wall that follows the mass law comes out 0.04 dB lower. The page warns where a resonance may lie between the frequencies.',
  no_rw:'No single number such as Rw is given: it is defined for sound that arrives from all directions at a wall of building size, and here the sound arrives straight on in a duct.',unit:'Unit',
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
  frame_youngs_modulus:'Young\'s modulus of the frame',poisson_ratio:'Poisson\'s ratio of the frame',mechanical_loss_factor:'Loss factor of the frame',
  frame:'The frame',rigid:'stands still',limp:'drifts with the air',moving:'moves and has stiffness',frame_limp:'frame drifts',frame_moving:'frame moves',
  wall:'How it sits on the wall {name}',bonded:'glued',sliding:'slides (also a symmetry line)',film:'Film glued to its face, {where}: mass per area (blank: none)',
  no_walls:'The walls that the frame touches are not known, since the geometry is refused.',more_fields:'More ({n} optional)',
  region:'Region',no_region:'No region of the gas is left to turn into an absorber: draw it in the document first.',
  sources:'Take the values from your material\'s data sheet or a measurement. Published sets to look at: O. Doutres, N. Dauchez, J.-M. Génevaux, O. Dazel, Acta Polytechnica 48 (3), 2008, table 1 (arXiv:0810.3126); J.-F. Allard, N. Atalla, Propagation of Sound in Porous Media, 2nd edition, Wiley, 2009.',
  remove_absorber:'Removes the absorber from {name}: the region holds the gas again, and its films and its wall mounting go. The material {material} stays. There is no undo.',
  material:'material {name}',mesh:'Element size',accepted:'acknowledged in the document: {codes}',
  plate:'Perforated plate',hole_diameter:'Hole diameter',plate_thickness:'Plate thickness',share_by:'Openness given by',by_share:'the open share',by_spacing:'the hole spacing',
  open_area_ratio:'Open share of the area',hole_spacing:'Hole spacing, centre to centre',hole_pattern:'Hole pattern',square:'square',triangular:'triangular',
  hole_ends:'Hole edges',computed_sharp_edges:'sharp and clean (computed)',given_factors:'by measured or published factors',
  end_resistance_factor:'End resistance factor',end_mass_factor:'End mass factor (blank: the literature\'s)',
  porous_contact:'Does it touch the absorber?',touches:'yes, it touches',gap:'no, a gap of about a hole or more',
  frame_contact:'On the frame that moves',glued:'glued to it',before:'a gap before it: the frame is free',
  screen_on_frame:'The frame carries the cloth, which moves with it. A cloth that lies loose is not modelled. An airtight film is entered at the absorber.',
  plate_level:'The solve is linear: the hole velocity grows with the drive. A run at 1 Pa says nothing about a loud duct; compare the velocity with its limit at the real level.',
  open_text:'{share} open',spacing_text:'holes {spacing} apart, {pattern}',touch_text:'touches the absorber',
  screen:'Screen',screen_impedance:'Flow resistance (blank: airtight)',surface_mass_density:'Mass per area (blank: held still)',
  screen_kinds:'Flow resistance alone: a screen held still. Both: a limp cloth that the sound also moves. Mass alone: an airtight film.',
  held_still:'held still',limp_cloth:'limp cloth',airtight_film:'airtight film',
  add_layer:'Add an absorber, a plate or a screen',absorber:'Absorber',what:'What',choose:'choose',place:'Where',between:'between {a} and {b}',
  no_place:'No free boundary between two regions. A plate or a screen lies between two regions of the gas or on an absorber: split the region in the document first.',
  lies:'Lies {where}.',remove:'Remove',remove_film:'The film {name} lies between two absorbers. A film lies only between a moving frame and the gas, so the run refuses it. This removes the film; its boundary keeps the name {name} in the geometry. There is no undo.',remove_layer:'Removes {name} from the model. Its boundary keeps the name {name} in the geometry. There is no undo.',
  above:'above {v}',at_least:'at least {v}',at_most:'at most {v}',below:'below {v}',usual:'usually {a} to {b}{unit}'}),
 ko:Object.freeze({title:'경계층 손실이 있는 음향',kind:'음향(경계층 손실)',
  wall_model:'벽 모델',boundary_layer:'경계층을 벽 조건으로',resolved_read_only:'이 문서는 경계층을 풀어 냅니다(wall_model "resolved"). 화면은 읽기 전용으로 보이며, Python과 명령줄에서 실행합니다.',
  gas:'기체',temperature:'주변 온도',frequency:'주파수',frequency_values:'주파수(쉼표로 나눈 목록)',by:'주는 방식',by_list:'낱낱의 주파수',by_bands:'1/3 옥타브 대역',
  band_from:'첫 대역(Hz)',band_to:'마지막 대역(Hz)',frequencies_per_band:'대역마다 주파수 개수',band_text:'{from}–{to} Hz, 1/3 옥타브 대역마다 주파수 {n}개',
  bands_help:'매끄러운 곡선은 대역마다 4개쯤, 공진은 그 폭보다 넓지 않은 간격이 필요합니다. 모두 100개까지이며, 16개 대역이면 6개씩입니다.',
  bands_note:'대역 값은 투과하거나 흡수한 파워를 대역에서 평균한 것이며, 헤르츠마다 파워가 같다고 봅니다. 옥타브마다 같다고 보면 질량 법칙을 따르는 벽은 0.04 dB 낮게 나옵니다. 주파수 사이에 공진이 있을 수 있으면 화면이 경고합니다.',
  no_rw:'Rw 같은 단일 수치는 주지 않습니다. Rw는 건물 크기의 벽에 모든 방향에서 오는 소리에 대해 정의되는데, 여기서는 소리가 덕트에서 똑바로 도달합니다.',unit:'단위',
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
  frame_youngs_modulus:'골격의 영률',poisson_ratio:'골격의 푸아송비',mechanical_loss_factor:'골격의 손실 계수',
  frame:'골격',rigid:'움직이지 않음',limp:'공기를 따라 떠다님',moving:'움직이며 강성이 있음',frame_limp:'골격이 떠다님',frame_moving:'골격이 움직임',
  wall:'벽 {name}에 놓인 방식',bonded:'붙임',sliding:'미끄러짐(대칭선도)',film:'면에 붙인 막, {where}: 면적당 질량(비우면 없음)',
  no_walls:'형상이 거부되어 골격이 닿는 벽을 알 수 없습니다.',more_fields:'더 보기(선택 {n}개)',
  region:'영역',no_region:'흡음재로 바꿀 기체 영역이 남아 있지 않습니다. 먼저 문서에서 영역을 그리세요.',
  sources:'값은 쓰는 재료의 자료표나 측정에서 가져오세요. 찾아볼 발표된 값: O. Doutres, N. Dauchez, J.-M. Génevaux, O. Dazel, Acta Polytechnica 48 (3), 2008, 표 1(arXiv:0810.3126); J.-F. Allard, N. Atalla, Propagation of Sound in Porous Media, 2판, Wiley, 2009.',
  remove_absorber:'{name}에서 흡음재를 지웁니다. 영역은 다시 기체가 되고, 붙인 막과 벽에 놓인 방식도 없어집니다. 재료 {material}은(는) 남습니다. 되돌릴 수 없습니다.',
  material:'재료 {name}',mesh:'요소 크기',accepted:'문서에서 확인함: {codes}',
  plate:'타공판',hole_diameter:'구멍 지름',plate_thickness:'판 두께',share_by:'열린 정도를 주는 값',by_share:'열린 면적 비율',by_spacing:'구멍 간격',
  open_area_ratio:'열린 면적 비율',hole_spacing:'구멍 간격(중심에서 중심)',hole_pattern:'구멍 배열',square:'정사각형',triangular:'삼각형',
  hole_ends:'구멍 가장자리',computed_sharp_edges:'날카롭고 깨끗함(계산값)',given_factors:'측정하거나 발표된 계수로',
  end_resistance_factor:'끝 저항 계수',end_mass_factor:'끝 질량 계수(비우면 문헌값)',
  porous_contact:'흡음재에 닿습니까?',touches:'예, 닿습니다',gap:'아니요, 구멍 크기 이상 떨어져 있습니다',
  frame_contact:'움직이는 골격과의 관계',glued:'골격에 붙어 있음',before:'앞에 틈이 있어 골격이 자유로움',
  screen_on_frame:'천은 골격에 실려 함께 움직입니다. 느슨하게 얹은 천은 다루지 않습니다. 공기가 통하지 않는 막은 흡음재에서 입력하십시오.',
  plate_level:'풀이는 선형이므로 구멍 속 속도는 구동에 비례합니다. 1 Pa로 돌린 결과는 시끄러운 덕트에 대해 말해 주지 않습니다. 실제 음압에서의 속도를 한계와 비교하세요.',
  open_text:'열린 비율 {share}',spacing_text:'구멍 간격 {spacing}, {pattern}',touch_text:'흡음재에 닿음',
  screen:'스크린',screen_impedance:'흐름 저항(비우면 공기가 통하지 않음)',surface_mass_density:'면적당 질량(비우면 움직이지 않음)',
  screen_kinds:'흐름 저항만: 고정된 스크린. 둘 다: 소리가 함께 움직이는 늘어진 천. 질량만: 공기가 통하지 않는 막.',
  held_still:'고정됨',limp_cloth:'늘어진 천',airtight_film:'공기가 통하지 않는 막',
  add_layer:'흡음재, 판, 스크린 더하기',absorber:'흡음재',what:'종류',choose:'선택',place:'자리',between:'{a}와 {b} 사이',
  no_place:'두 영역 사이에 빈 경계가 없습니다. 판이나 스크린은 기체의 두 영역 사이나 흡음재 위에 놓입니다. 먼저 문서에서 영역을 나누세요.',
  lies:'자리: {where}.',remove:'지우기',remove_film:'막 {name}이(가) 두 흡음재 사이에 있습니다. 막은 움직이는 골격과 기체 사이에만 놓이므로 실행이 거부합니다. 막을 지우며, 그 경계는 형상에서 {name}이라는 이름을 유지합니다. 되돌릴 수 없습니다.',remove_layer:'모델에서 {name}을(를) 지웁니다. 그 경계는 형상에서 {name}이라는 이름을 유지합니다. 되돌릴 수 없습니다.',
  above:'{v} 초과',at_least:'{v} 이상',at_most:'{v} 이하',below:'{v} 미만',usual:'보통 {a}–{b}{unit}'}),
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
// what an absorber's form asks for: of each model, then of a frame that drifts or moves
const JCA='johnson_champoux_allard',PORES=['porosity','tortuosity','viscous_characteristic_length','thermal_characteristic_length'];
const FRAMES=['rigid','limp','moving'],STIFFNESS=['frame_youngs_modulus','poisson_ratio','mechanical_loss_factor'];
const BARE=['porosity','tortuosity','poisson_ratio','mechanical_loss_factor'],MOUNTINGS=['bonded','sliding'];
/** Poisson's ratio of a moving frame ends here for the reader (its FRAME_BOUNDS), below the registry's usual range. */
export const LARGEST_POISSON=0.45;

/** The rows of the tree: [key, label, text, fields]; a field is {path, label, quantity, kind: 'number' | choice list
 * | none (a number and a unit), root (from the document instead of the entry), optional}. */
export function rows(doc){
 const {e}=entryOf(doc),out=[['type',W.kind,`${TYPE} · ${e.wall_model??'resolved'}`,[]]];
 const add=(key,label,text,fields)=>out.push([key,label,text,fields]);
 const gas=gasName(doc);
 if(gas)add('gas',`${W.gas}: ${gas}`,`ρ ${shown(doc.materials?.[gas]?.mass_density)}, c ${shown(doc.materials?.[gas]?.speed_of_sound)}`,
  [...GAS.map(k=>({path:[k],root:['materials',gas],label:W[k],quantity:k})),...GAS_OPTIONAL.map(k=>({path:[k],root:['materials',gas],label:W[k],quantity:k,optional:true}))]);
 add('temperature',W.temperature,shown(e.ambient_temperature),[{path:['ambient_temperature'],label:W.temperature,quantity:'ambient_temperature'}]);
 add('frequency',W.frequency,bandsOf(e)?words('band_text',{from:hertz(bandsOf(e).from),to:hertz(bandsOf(e).to),n:bandsOf(e).frequencies_per_band}):shown(e.frequency),[]);
 for(const tag of boundariesOf(e)){const k=conditionOf(e,tag);
  add(`boundary.${tag}`,`${W.boundary}: ${tag}`,`${W[k]} ${shown(e[k][tag])}`,[{path:[k,tag],label:W.value,quantity:k}]);}
 add('add_boundary',W.add_boundary,'',[]);
 add('walls',W.walls,shown(e.slip_walls??[]),[]);
 add('transmission',W.transmission,e.transmission?`${e.transmission.from} → ${e.transmission.to}`:W.none,[]);
 add('absorption',W.absorption,e.absorption?e.absorption.at:W.none,[]);
 for(const [region,p] of Object.entries(e.porous_regions??{})){const m=regionMaterial(doc,region);
  add(`porous.${region}`,`${W.porous}: ${region}`,`${W[p.model]??p.model}, ${words('material',{name:m})}${W[`frame_${p.frame}`]?`, ${W[`frame_${p.frame}`]}`:''}`,[]);}
 for(const [name,p] of Object.entries(e.perforated_plates??{}))add(`plate.${name}`,`${W.plate}: ${name}`,plateText(p),[]);
 for(const [name,s] of Object.entries(e.acoustic_screens??{}))add(`screen.${name}`,`${W.screen}: ${name}`,screenText(s),[]);
 add('add_layer',W.add_layer,'',[]);
 add('mesh',W.mesh,shown(doc.mesh?.element_size),[{path:['mesh','element_size'],root:[],label:W.mesh,quantity:'element_size'}]);
 return out;
}
/** A perforated plate's row text: its holes, its thickness, how open it is, whether an absorber touches it. */
const plateText=p=>[`⌀ ${shown(textOf(p.hole_diameter))}`,`t ${shown(textOf(p.plate_thickness))}`,
 p.hole_spacing===undefined?words('open_text',{share:shown(textOf(p.open_area_ratio))}):words('spacing_text',{spacing:shown(textOf(p.hole_spacing)),pattern:W[p.hole_pattern]??p.hole_pattern}),
 ...(p.porous_contact===true?[W.touch_text]:[])].join(', ');
const SCREEN=['specific_acoustic_impedance','surface_mass_density'];
const screenKind=s=>s.surface_mass_density===undefined?W.held_still:s.specific_acoustic_impedance===undefined?W.airtight_film:W.limp_cloth;
const screenText=s=>[...SCREEN.filter(k=>s[k]!==undefined).map(k=>shown(textOf(s[k]))),screenKind(s)].join(', ');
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
/** An entry's own `accept` goes with the values it was given for: when the edit changed the document, the reason is dropped. */
const forValues=(doc,out,entry)=>{if(entry.accept&&JSON.stringify(out)!==JSON.stringify(doc))delete entry.accept;return out;};
/** The bands of a document that gives its frequencies as one-third octave bands, or null. */
export const bandsOf=e=>isObject(e.frequency)&&isObject(e.frequency.bands)?e.frequency.bands:null;
/** A band's frequency text in Hz ("0.25 kHz" is 250), NaN for another unit. */
const hertz=t=>{const m=QNUM.exec(String(t??'')),k={Hz:1,kHz:1e3,MHz:1e6}[(m?.[2]??'').trim()];return m&&k?Number((Number(m[1])*k).toPrecision(12)):NaN;};
/** Nominal midband frequencies in Hz, 10 Hz to 20 kHz. */
export const NOMINAL_BANDS=Object.freeze([1,2,3,4].flatMap(k=>[1,1.25,1.6,2,2.5,3.15,4,5,6.3,8].map(v=>Number((v*10**k).toPrecision(6)))).filter(v=>v<=20000));
/** The frequency row's form: a list, or bands with the number of frequencies in each. */
export function setFrequency(doc,v){
 if((v.by??'list')==='list'){if(bandsOf(entryOf(doc).e)&&!String(v.list??'').trim())fail('Enter the frequencies as numbers separated by commas.');return setFrequencies(doc,v.list,v.unit);}
 const out=copy(doc),{e}=entryOf(out),now=bandsOf(e),b=now??{};
 for(const [k,what] of [['from','the first band'],['to','the last band']]){if(!v[k])fail(`Choose ${what}.`);
  if(!now||hertz(b[k])!==Number(v[k]))b[k]=`${v[k]} Hz`;}
 const n=number(v.frequencies_per_band,'the frequencies per band');if(!Number.isInteger(n)||n<2)fail('The frequencies per band are a whole number, 2 or more.');
 b.frequencies_per_band=n;if(!now)e.frequency={bands:b};return forValues(doc,out,b);
}
/** The frequencies as the form shows them: {list, unit} of a {unit, values} list, a "<number> <unit>" text, or a
 * {value, accept} quantity. */
export function frequencyForm(e){
 if(bandsOf(e))return {list:'',unit:'Hz'};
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
export const setType=(doc,type)=>{if(type!==TYPE)fail(`The acoustics type is ${TYPE}.`);return copy(doc);};

// -- perforated plates and screens
/** The values a quantity can have, or its usual ones, from the registry: "above 0", "at least 1", "usually 1000 to 1e7 Pa". */
export function rangeText(name){
 const q=MENUS?.[name],d=q?.domain,usual=q?.band?.range??q?.band?.abs_range;if(!q)return '';
 const unit=q.unit==='1'?'':` ${q.unit}`,v=x=>`${Number(x)}${Number(x)===0?'':unit}`;
 if(usual)return words('usual',{a:Number(usual[0]),b:Number(usual[1])>=1e5?Number(usual[1]).toExponential().replace('+',''):Number(usual[1]),unit});
 if(!d)return '';
 return [d.min_exclusive!==undefined&&words('above',{v:v(d.min_exclusive)}),d.min!==undefined&&words('at_least',{v:v(d.min)}),
  d.max!==undefined&&words('at_most',{v:v(d.max)}),d.max_exclusive!==undefined&&words('below',{v:v(d.max_exclusive)})].filter(Boolean).join(', ');
}
const porousOf=e=>Object.keys(e.porous_regions??{});
/** The two regions beside the boundary selection `name`: as the geometry writes them, or as the server found them. */
const pairOf=(doc,name,layout)=>component(doc).selections?.[name]?.boundary?.between??layout?.places?.find(p=>p.selection===name)?.between??null;
const pairText=pair=>words('between',{a:pair[0],b:pair[1]});
const placeText=p=>p.between?`${pairText(p.between)}${p.selection?` (${p.selection})`:''}`:p.selection;
/** The server's places that are free for a plate or a screen: nothing on them, and no other absorber against a frame that moves. */
export const freePlaces=(doc,layout)=>{const {e}=entryOf(doc);return (layout?.places??[]).filter(p=>!p.held&&!(movesAt(e,p.between)&&p.between.every(r=>porousOf(e).includes(r))));};
/** A name for a new thing: its kind, then a number, not a name the geometry or the entry uses. */
function freshName(doc,stem){
 const {e}=entryOf(doc),c=component(doc),used=new Set(['left','right','top','bottom','axis','outer','background',...Object.keys(c.selections??{}),...(c.features??[]).map(f=>f.name),
  ...Object.values(c.boundary_tags??{}),...Object.keys(c.boundary_tags??{}),...boundariesOf(e)]);
 let name=stem;for(let n=2;used.has(name);n++)name=`${stem}_${n}`;return name;
}
/** The selection of a place ({between, selection} as JSON): its own name, or a new one written into the geometry. */
function takePlace(out,raw,stem){
 if(!raw)fail('Choose where it lies.');
 const p=JSON.parse(raw);if(p.selection)return p.selection;
 const name=freshName(out,stem),c=component(out);(c.selections??=({}))[name]={boundary:{between:p.between}};return name;
}
/** A quantity of an entry from a form: unchanged text keeps the document's own, blank removes an optional one. */
function putField(h,key,raw,what,{bare=false,optional=false}={}){
 if(same(raw,h[key]))return;
 if(String(raw??'').trim()===''&&optional){delete h[key];return;}
 put(h,[key],bare?number(raw,what):quantity(raw,key,what));
}
const choice=(raw,list,what)=>list.includes(raw)?raw:fail(`Choose ${what}.`);
/** A plate's values from its form. A choice drops what belongs to the other choice; `touching`: an absorber lies beside it; `moves`: one whose frame moves. */
function fillPlate(p,v,touching,moves){
 putField(p,'hole_diameter',v.hole_diameter,'the hole diameter');
 putField(p,'plate_thickness',v.plate_thickness,'the plate thickness');
 if(choice(v.share_by,['open_area_ratio','hole_spacing'],'how the openness is given')==='open_area_ratio'){delete p.hole_spacing;delete p.hole_pattern;putField(p,'open_area_ratio',v.open_area_ratio,'the open share',{bare:true});}
 else{delete p.open_area_ratio;putField(p,'hole_spacing',v.hole_spacing,'the hole spacing');p.hole_pattern=choice(v.hole_pattern,['square','triangular'],'the hole pattern');}
 p.hole_ends=choice(v.hole_ends,['computed_sharp_edges','given_factors'],'the hole edges');
 if(p.hole_ends==='given_factors'){putField(p,'end_resistance_factor',v.end_resistance_factor,'the end resistance factor',{bare:true});
  putField(p,'end_mass_factor',v.end_mass_factor,'the end mass factor',{bare:true,optional:true});}
 else{delete p.end_resistance_factor;delete p.end_mass_factor;}
 if(moves)p.frame_contact=choice(v.frame_contact,['bonded','gap'],'how the plate sits on the frame that moves');else delete p.frame_contact;
 if(touching&&!moves)p.porous_contact=choice(v.porous_contact,['true','false'],'whether the plate touches the absorber')==='true';else delete p.porous_contact;
}
// -- absorbers
/** What the frame does: as written; without the key a frame density makes it drift, as the reader takes it. */
const frameOf=(p,record)=>p.frame??(record?.frame_mass_density!==undefined&&p.model===JCA?'limp':'rigid');
const wallField=(region,name)=>`wall:${region}:${name}`,filmField=(region,p)=>`film:${region}:${p.selection??''}:${(p.between??[]).join('|')}`;
/** The faces of a region that can carry a glued film: towards the gas, with nothing else on them. */
const facesOf=(doc,region,layout)=>{const {e}=entryOf(doc);return (layout?.places??[]).filter(p=>p.between?.includes(region)&&!p.between.some(r=>r!==region&&porousOf(e).includes(r))&&(!p.held||p.held[0]==='bonded_sheets'));};
/** The films on `region` that no longer face the gas (the region before them became an absorber): no field of the form holds them. */
const strandedFilms=(doc,region,layout)=>{const {e}=entryOf(doc);return Object.keys(e.bonded_sheets??{}).filter(name=>{const pair=pairOf(doc,name,layout);return pair?.includes(region)&&pair.every(r=>porousOf(e).includes(r));});};
/** The wall mountings and films of `region` go, but for walls that another moving frame touches too; a plate there that was glued on now
 * touches a frame that does not move, unless the region itself is `gone`. */
function dropMounting(doc,e,region,layout,gone=false){
 const others=porousOf(e).filter(r=>r!==region&&e.porous_regions[r].frame==='moving'),kept=new Set(others.flatMap(r=>layout?.walls?.[r]??Object.keys(e.frame_mounting??{})));
 for(const name of Object.keys(e.frame_mounting??{}))if(!others.length||(layout?.walls?.[region]??[]).includes(name)&&!kept.has(name))delete e.frame_mounting[name];
 for(const name of Object.keys(e.bonded_sheets??{}))if((pairOf(doc,name,layout)??[region]).includes(region))delete e.bonded_sheets[name];
 for(const key of ['perforated_plates','acoustic_screens'])for(const [name,one] of Object.entries(e[key]??{})){
  const pair=pairOf(doc,name,layout);if(!pair?.includes(region)||pair.some(r=>others.includes(r))||one.frame_contact===undefined)continue;
  if(key==='perforated_plates'&&!gone)one.porous_contact=one.frame_contact==='bonded';delete one.frame_contact;}
 for(const key of ['frame_mounting','bonded_sheets'])if(e[key]&&!Object.keys(e[key]).length)delete e[key];
}
/** An absorber's values from its form, into its entry `p` and its material's record; only what its choices need is read. */
function fillAbsorber(out,region,p,record,v,layout){
 const {e}=entryOf(out),before=frameOf(p,record),gas=String(v.gas??'').trim();
 if(!MODELS.includes(v.model))fail(`Choose the model: ${MODELS.map(m=>W[m]).join(' or ')}.`);
 if(!gas)fail('Name the gas in the pores (a material).');
 p.model=v.model;p.gas=gas;
 const set=(key,optional=false)=>putField(record,key,v[key],`the ${W[key].toLowerCase()}`,{bare:BARE.includes(key),optional});
 set('airflow_resistivity');
 let frame='rigid';
 if(p.model===JCA){PORES.forEach(k=>set(k));set('static_thermal_permeability',true);
  frame=choice(v.frame,FRAMES,'what the frame does');
  if(frame!=='rigid')set('frame_mass_density');if(frame==='moving')STIFFNESS.forEach(k=>set(k));}
 if(p.model!==JCA)delete p.frame;else if(frame!==before||(p.frame===undefined&&frame!==frameOf(p,record)))p.frame=frame;
 if(frame!=='moving'){if(before==='moving')dropMounting(out,e,region,layout);return;}
 for(const name of layout?.walls?.[region]??[]){const how=choice(v[wallField(region,name)],MOUNTINGS,`how the frame sits on the wall ${name}`);(e.frame_mounting??=({}))[name]=how;}
 for(const face of facesOf(out,region,layout)){
  const raw=v[filmField(region,face)],held=face.held?.[1],name=held??face.selection;
  if(String(raw??'').trim()===''){if(held&&e.bonded_sheets?.[held]){delete e.bonded_sheets[held];if(!Object.keys(e.bonded_sheets).length)delete e.bonded_sheets;}continue;}
  const sheet=(held&&e.bonded_sheets?.[held])??{};putField(sheet,'surface_mass_density',raw,'the mass per area of the film');
  const at=name??takePlace(out,JSON.stringify({between:face.between}),'film');(e.bonded_sheets??=({}))[at]=sheet;
 }
}
export function setAbsorber(doc,region,v,layout=null){
 const out=copy(doc),p=entryOf(out).e.porous_regions?.[region],m=regionMaterial(out,region);if(!p)fail(`No porous region ${region}.`);
 fillAbsorber(out,region,p,(out.materials??=({}))[m]??=({}),v,layout);return forValues(doc,out,p);}
/** The regions that hold the gas and could hold an absorber: drawn ones, not the background. */
export const gasRegions=doc=>{const {e}=entryOf(doc),gas=gasName(doc);return [...new Set((component(doc).features??[]).filter(f=>f.material===gas&&!porousOf(e).includes(f.name)).map(f=>f.name))];};
function addAbsorber(out,v,layout){
 const {e}=entryOf(out),region=choice(v.region,gasRegions(out),'the region');
 let name='absorber';for(let n=2;out.materials?.[name];n++)name=`absorber_${n}`;
 const p={},record={source:'entered on Studio\'s 2D physics page'};
 (e.porous_regions??=({}))[region]=p;(out.materials??=({}))[name]=record;
 for(const f of component(out).features)if(f.name===region)f.material=name;
 fillAbsorber(out,region,p,record,v,layout);
}
function fillScreen(s,v,moves){
 if(SCREEN.every(k=>String(v[k]??'').trim()===''))fail('Give the flow resistance, the mass per area, or both.');
 putField(s,'specific_acoustic_impedance',v.specific_acoustic_impedance,'the flow resistance',{optional:true});
 putField(s,'surface_mass_density',v.surface_mass_density,'the mass per area',{optional:true});
 if(moves){s.frame_contact=choice(v.cloth_contact,['bonded'],'how the screen sits on the frame that moves');
  if(s.specific_acoustic_impedance===undefined)fail('A screen on a frame that moves needs its flow resistance. An airtight film is entered at the absorber.');}
 else delete s.frame_contact;
}
const touches=(e,pair)=>(pair??[]).some(r=>porousOf(e).includes(r));
const movesAt=(e,pair)=>(pair??[]).some(r=>e.porous_regions?.[r]?.frame==='moving');
export function setPlate(doc,name,v,pair=null){
 const out=copy(doc),{e}=entryOf(out),p=e.perforated_plates?.[name];if(!p)fail(`No perforated plate ${name}.`);
 const at=pairOf(out,name,null)??pair;
 fillPlate(p,v,at?touches(e,at):'porous_contact' in p,at?movesAt(e,at):'frame_contact' in p);return forValues(doc,out,p);}
export function setScreen(doc,name,v,pair=null){const out=copy(doc),{e}=entryOf(out),s=e.acoustic_screens?.[name];if(!s)fail(`No screen ${name}.`);
 const at=pairOf(out,name,null)??pair;fillScreen(s,v,at?movesAt(e,at):'frame_contact' in s);return forValues(doc,out,s);}
/** Add what the form names at the place it names; the form left as it opens changes nothing. */
export function addLayer(doc,v,layout=null){
 if(!v.what)return copy(doc);
 const out=copy(doc),{e}=entryOf(out);
 if(v.what==='plate'){const pair=v.place?JSON.parse(v.place).between:null,p={};fillPlate(p,v,touches(e,pair),movesAt(e,pair));(e.perforated_plates??=({}))[takePlace(out,v.place,'plate')]=p;}
 else if(v.what==='screen'){const s={};fillScreen(s,v,movesAt(e,v.place?JSON.parse(v.place).between:null));(e.acoustic_screens??=({}))[takePlace(out,v.place,'screen')]=s;}
 else if(v.what==='absorber')addAbsorber(out,v,layout);
 else fail('Choose what to add.');
 return out;
}
/** Take an absorber, a plate or a screen out of the entry. A boundary selection stays in the geometry; the region of an
 * absorber holds the gas again, and its material stays, since another region may use it. */
export function removeLayer(doc,key,name,layout=null){
 const out=copy(doc),{e}=entryOf(out);if(!['perforated_plates','acoustic_screens','porous_regions','bonded_sheets'].includes(key)||!e[key]?.[name])fail(`No ${name} in ${key}.`);
 if(key==='porous_regions'){if(e[key][name].frame==='moving')dropMounting(out,e,name,layout,true);
  for(const f of component(out).features??[])if(f.name===name)f.material=gasName(out);
  // a plate that touched it touches gas now, unless another absorber lies on its other side
  for(const [plate,p] of Object.entries(e.perforated_plates??{})){const pair=pairOf(out,plate,layout);if(pair?.includes(name)&&!pair.some(r=>r!==name&&porousOf(e).includes(r)))delete p.porous_contact;}}
 delete e[key][name];if(!Object.keys(e[key]).length)delete e[key];return out;}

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
  // a mounting or a film belongs to the moving frame it touches; a refusal of the whole mounting to the first
  if(key==='frame_mounting'||key==='bonded_sheets'){const {e}=entryOf(doc),pair=key==='bonded_sheets'&&tag?pairOf(doc,tag,null):null;
   const region=porousOf(e).find(r=>e.porous_regions[r].frame==='moving'&&(!pair||pair.includes(r)));return region?`porous.${region}`:'type';}
  if(key==='porous_regions'&&tag&&have(`porous.${tag}`))return `porous.${tag}`;
  if(key==='perforated_plates'&&tag&&have(`plate.${tag}`))return `plate.${tag}`;
  if(key==='acoustic_screens'&&tag&&have(`screen.${tag}`))return `screen.${tag}`;
 }
 return 'type';
}

const labelOf=(h,f)=>`${f.label}${f.kind!=='number'&&menuOf(f.quantity)?` (${menuOf(f.quantity).join(', ')})`:''}`;
const options=(h,list,value)=>list.map(([v,t])=>`<option value="${h.esc(v)}"${v===value?' selected':''}>${h.esc(t)}</option>`).join('');
/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, more, when, refusedAt, layout}). */
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc);
 if(selection==='type')return e.wall_model==='boundary_layer'?`<p class="note">${h.esc(W.wall_model)}: ${h.esc(W.boundary_layer)}</p>`:`<p class="note" data-ac-resolved>${h.esc(W.resolved_read_only)}</p>`;
 if(selection==='frequency'){const now=frequencyForm(e),menu=menuOf('frequency')??[];
  const units=menu.includes(now.unit)||!now.unit?menu:[now.unit,...menu];   // the document's own spelling is offered as written
  const b=bandsOf(e),by={by:b?'bands':'list'},own=k=>{const v=b?hertz(b[k]):NaN;return Number.isFinite(v)?String(v):'';};
  const bandsFor=k=>[['',`— ${W.choose} —`],...[...new Set([...(own(k)?[Number(own(k))]:[]),...NOMINAL_BANDS])].sort((x,y)=>x-y).map(v=>[String(v),String(v)])];
  return h.form('data-ac-frequency',W.frequency,h.select('by',W.by,[['list',W.by_list],['bands',W.by_bands]],by.by)+
   h.when({by:['list']},by,()=>h.input('list',W.frequency_values,now.list)+h.select('unit',W.unit,(units.length?units:[now.unit]).map(u=>[u,u]),now.unit))+
   h.when({by:['bands']},by,()=>h.select('from',W.band_from,bandsFor('from'),own('from'))+h.select('to',W.band_to,bandsFor('to'),own('to'))+
    h.input('frequencies_per_band',W.frequencies_per_band,b?.frequencies_per_band??'')+`<p class="note">${h.esc(W.bands_help)}</p>`))+
   (b?`<p class="note">${h.esc(W.bands_note)}</p><p class="note">${h.esc(W.no_rw)}</p>`+acceptedNote(b,h):'')+h.refusedAt('frequency');}
 if(selection==='add_boundary')return h.form('data-ac-add-boundary data-adds',W.add_boundary,h.input('tag',W.boundary_name,'')+
  h.select('condition',W.condition,CONDITIONS.map(k=>[k,W[k]]),CONDITIONS[1])+h.input('value',W.value,''))+h.refusedAt('add_boundary');
 if(selection.startsWith('boundary.')){const tag=selection.slice(9),k=conditionOf(e,tag);
  return h.form(`data-ac-boundary="${h.esc(tag)}"`,`${W.boundary}: ${tag}`,h.select('condition',W.condition,CONDITIONS.map(x=>[x,W[x]]),k)+
   h.input('value',labelOf(h,{label:W.value,quantity:k}),textOf(e[k][tag])))+h.refusedAt(selection);}
 if(selection==='walls')return h.form('data-ac-walls',W.walls,h.input('walls',W.walls_list,(e.slip_walls??[]).join(', ')))+h.refusedAt('walls');
 if(selection==='transmission')return h.form('data-ac-transmission',W.transmission,h.input('from',W.from,e.transmission?.from??'')+h.input('to',W.to,e.transmission?.to??''))+h.refusedAt('transmission');
 if(selection==='absorption')return h.form('data-ac-absorption',W.absorption,h.input('at',W.at,e.absorption?.at??''))+acceptedNote(e.absorption,h)+h.refusedAt('absorption');
 if(selection==='add_layer')return addForm(doc,h);
 if(selection.startsWith('plate.')){const name=selection.slice(6),p=e.perforated_plates?.[name];if(!p)return '';const pair=pairOf(doc,name,h.layout?.());
  return liesNote(pair,h)+h.form(`data-ac-plate="${h.esc(name)}"`,`${W.plate}: ${name}`,carried(h,'pair',pair)+plateFields(p,h,{contact:pair?touches(e,pair)&&!movesAt(e,pair)&&{}:'porous_contact' in p&&{},frame:pair?movesAt(e,pair)&&{}:'frame_contact' in p&&{}}))+
   `<p class="note">${h.esc(W.plate_level)}</p>`+acceptedNote(p,h)+h.refusedAt(selection)+removeHtml('perforated_plates',name,h);}
 if(selection.startsWith('screen.')){const name=selection.slice(7),s=e.acoustic_screens?.[name];if(!s)return '';
  const pair=pairOf(doc,name,h.layout?.());
  return liesNote(pair,h)+h.form(`data-ac-screen="${h.esc(name)}"`,`${W.screen}: ${name}`,carried(h,'pair',pair)+screenFields(s,h,(pair?movesAt(e,pair):'frame_contact' in s)&&{}))+acceptedNote(s,h)+h.refusedAt(selection)+removeHtml('acoustic_screens',name,h);}
 const row=rows(doc).find(r=>r[0]===selection);if(!row)return '';
 if(selection.startsWith('porous.')){const region=selection.slice(7),p=e.porous_regions[region],m=regionMaterial(doc,region),layout=h.layout?.()??null;
  return h.form(`data-ac-porous="${h.esc(region)}"`,`${W.porous}: ${region}`,carried(h,'layout',layout)+absorberFields(doc,region,p,doc.materials?.[m]??{},h))+
   `<p class="note">${h.esc(W.sources)}</p>`+acceptedNote(p,h)+h.refusedAt(selection)+strandedFilms(doc,region,layout).map(name=>removeHtml('bonded_sheets',name,h,words('remove_film',{name}),null,true)).join('')+removeHtml('porous_regions',region,h,words('remove_absorber',{name:region,material:m}),layout);}
 let html='';
 if(row[3].length)html+=h.form(`data-ac-row="${h.esc(selection)}"`,row[1],row[3].map(f=>h.input(f.label,labelOf(h,f),textOf(getAt(holder(copy(doc),f),f.path))??'')).join(''));
 return html+h.refusedAt(selection);
}
/** What the server found in the geometry, carried by a form as a hidden field. Not an attribute: the page keeps the text typed in
 * a form by the form's attributes, and this changes when a check answers. */
const carried=(h,name,value)=>value?`<input type="hidden" name="${name}" value="${h.esc(JSON.stringify(value))}">`:'';
const liesNote=(pair,h)=>pair?`<p class="note">${h.esc(words('lies',{where:pairText(pair)}))}</p>`:'';
/** Remove, behind one line that says what goes. A button, not a form: Apply never removes. */
const removeHtml=(key,name,h,says=words('remove_layer',{name}),layout=null,open=false)=>h.more(`${W.remove}…`,`<p class="note">${h.esc(says)}</p><button type="button" data-ac-remove="${h.esc(key)}" data-ac-name="${h.esc(name)}"${layout?` data-ac-layout="${h.esc(JSON.stringify(layout))}"`:''}>${h.esc(`${W.remove} ${name}`)}</button>`,open);
const quantityInput=(h,key,label,value)=>h.input(key,labelOf(h,{label,quantity:key}),textOf(value)??'','',rangeText(key));
const bareInput=(h,key,value)=>h.input(key,W[key],textOf(value)??'','',rangeText(key));
const choose=list=>[['',`— ${W.choose} —`],...list.map(k=>[k,W[k]])];
/** A plate's fields; `contact`: null or false where no absorber can touch it, else the choices it needs ({} for always). */
function plateFields(p,h,{contact=null,frame=null}={}){
 const now={share_by:p.hole_spacing===undefined?'open_area_ratio':'hole_spacing',hole_ends:p.hole_ends??''};
 return quantityInput(h,'hole_diameter',W.hole_diameter,p.hole_diameter)+quantityInput(h,'plate_thickness',W.plate_thickness,p.plate_thickness)+
  h.select('share_by',W.share_by,[['open_area_ratio',W.by_share],['hole_spacing',W.by_spacing]],now.share_by)+
  h.when({share_by:['open_area_ratio']},now,()=>bareInput(h,'open_area_ratio',p.open_area_ratio))+
  h.when({share_by:['hole_spacing']},now,()=>quantityInput(h,'hole_spacing',W.hole_spacing,p.hole_spacing)+h.select('hole_pattern',W.hole_pattern,choose(['square','triangular']),p.hole_pattern??''))+
  h.select('hole_ends',W.hole_ends,choose(['computed_sharp_edges','given_factors']),now.hole_ends)+
  h.when({hole_ends:['given_factors']},now,()=>bareInput(h,'end_resistance_factor',p.end_resistance_factor)+bareInput(h,'end_mass_factor',p.end_mass_factor))+
  (contact?h.when(contact,{},()=>h.select('porous_contact',W.porous_contact,[['',`— ${W.choose} —`],['true',W.touches],['false',W.gap]],p.porous_contact===undefined?'':String(p.porous_contact))):'')+
  (frame?h.when(frame,{},()=>contactField(p,h,['bonded','gap'])):'');
}
/** How a plate or a screen sits on a frame that moves; the form that adds either holds both fields, so each has its own name. */
const contactField=(s,h,ways,name='frame_contact')=>h.select(name,W.frame_contact,[['',`— ${W.choose} —`],...ways.map(k=>[k,W[k==='gap'?'before':'glued']])],s.frame_contact??'');
const screenFields=(s,h,frame=null)=>h.input('specific_acoustic_impedance',labelOf(h,{label:W.screen_impedance,quantity:'specific_acoustic_impedance'}),textOf(s.specific_acoustic_impedance)??'','',words('above',{v:0}))+
 quantityInput(h,'surface_mass_density',W.surface_mass_density,s.surface_mass_density)+(frame?h.when(frame,{},()=>contactField(s,h,['bonded'],'cloth_contact')+`<p class="note">${h.esc(W.screen_on_frame)}</p>`):'')+`<p class="note">${h.esc(W.screen_kinds)}</p>`;
/** An absorber's fields: what each choice needs. `region` null: an absorber to be added, whose region is a choice too. */
function absorberFields(doc,region,p,record,h){
 const now={model:p.model??'',frame:p.model?frameOf(p,record):''},jca={model:[JCA]};
 const field=k=>k==='poisson_ratio'?h.input(k,W[k],textOf(record[k])??'','',`${words('at_least',{v:0})}, ${words('at_most',{v:LARGEST_POISSON})}`):
  BARE.includes(k)?bareInput(h,k,record[k]):quantityInput(h,k,W[k],record[k]);
 const optional='static_thermal_permeability',open=record[optional]!==undefined||String(h.refusal?.()?.path??'').endsWith(`.${optional}`);
 return h.select('model',W.model,p.model?MODELS.map(m=>[m,W[m]]):choose(MODELS),now.model)+h.input('gas',W.porous_gas,p.gas??'')+field('airflow_resistivity')+
  h.when(jca,now,()=>PORES.map(field).join('')+h.select('frame',W.frame,(p.model?[]:[['',`— ${W.choose} —`]]).concat(FRAMES.map(f=>[f,W[f]])),now.frame))+
  h.when({...jca,frame:['limp','moving']},now,()=>field('frame_mass_density'))+
  h.when({...jca,frame:['moving']},now,()=>STIFFNESS.map(field).join(''))+
  (region?[region]:gasRegions(doc)).map(r=>h.when({...jca,frame:['moving'],...(region?{}:{region:[r]})},now,()=>mountingFields(doc,r,h))).join('')+
  h.when(jca,now,()=>h.more(words('more_fields',{n:1}),()=>field(optional),open));
}
/** One line per wall the frame touches, and one per face that can carry a film. */
function mountingFields(doc,region,h){
 const {e}=entryOf(doc),layout=h.layout?.()??null;if(!layout)return `<p class="note">${h.esc(W.no_walls)}</p>`;
 return (layout.walls[region]??[]).map(name=>h.select(wallField(region,name),words('wall',{name}),choose(MOUNTINGS),e.frame_mounting?.[name]??'')).join('')+
  facesOf(doc,region,layout).map(p=>h.input(filmField(region,p),`${words('film',{where:placeText(p)})}${menuOf('surface_mass_density')?` (${menuOf('surface_mass_density').join(', ')})`:''}`,
   textOf(e.bonded_sheets?.[p.held?.[1]]?.surface_mass_density)??'','',rangeText('surface_mass_density'))).join('');
}
/** The one form that adds an absorber, a plate or a screen: what, where, then only the fields of that thing. */
function addForm(doc,h){
 const {e}=entryOf(doc),free=freePlaces(doc,h.layout?.()),value=p=>JSON.stringify({between:p.between,selection:p.selection});
 const regions=gasRegions(doc),what=[...(regions.length?['absorber']:[]),...(free.length?['plate','screen']:[])];
 const none=(regions.length?'':`<p class="note" data-ac-no-region>${h.esc(W.no_region)}</p>`)+(free.length?'':`<p class="note" data-ac-no-place>${h.esc(W.no_place)}</p>`);
 if(!what.length)return none+h.refusedAt('add_layer');
 const now={what:''},onAbsorber=free.filter(p=>touches(e,p.between)&&!movesAt(e,p.between)).map(value),onFrame=free.filter(p=>movesAt(e,p.between)).map(value);
 return h.form('data-ac-add-layer data-adds',W.add_layer,carried(h,'layout',h.layout?.()??null)+h.select('what',W.what,choose(what),'')+
  (regions.length?h.when({what:['absorber']},now,()=>h.select('region',W.region,[['',`— ${W.choose} —`],...regions.map(r=>[r,r])],'')+absorberFields(doc,null,{gas:gasName(doc)},{},h)+`<p class="note">${h.esc(W.sources)}</p>`):'')+
  h.when({what:['plate','screen']},now,()=>h.select('place',W.place,[['',`— ${W.choose} —`],...free.map(p=>[value(p),placeText(p)])],''))+
  h.when({what:['plate']},now,()=>plateFields({},h,{contact:onAbsorber.length?{place:onAbsorber}:null,frame:onFrame.length?{place:onFrame}:null}))+
  h.when({what:['screen']},now,()=>screenFields({},h,onFrame.length?{place:onFrame}:null)))+none+h.refusedAt('add_layer');
}
const acceptedNote=(o,h)=>o?.accept&&Object.keys(o.accept).length?`<p class="note" data-ac-accepted>${h.esc(words('accepted',{codes:Object.entries(o.accept).map(([c,r])=>`${c} (${r})`).join('; ')}))}</p>`:'';
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d=new FormData(f);edit(x=>fn(x,f,d));});
 on('[data-ac-row]',(x,f,d)=>setRow(x,f.dataset.acRow,Object.fromEntries([...d.entries()])));
 on('[data-ac-frequency]',(x,f,d)=>setFrequency(x,Object.fromEntries([...d.entries()])));
 on('[data-ac-add-boundary]',(x,f,d)=>addBoundary(x,d.get('tag'),d.get('condition'),d.get('value')));
 on('[data-ac-boundary]',(x,f,d)=>setBoundary(x,f.dataset.acBoundary,d.get('condition'),d.get('value')));
 on('[data-ac-walls]',(x,f,d)=>setSlipWalls(x,d.get('walls')));
 on('[data-ac-transmission]',(x,f,d)=>setTransmission(x,d.get('from'),d.get('to')));
 on('[data-ac-absorption]',(x,f,d)=>setAbsorption(x,d.get('at')));
 on('[data-ac-plate]',(x,f,d)=>setPlate(x,f.dataset.acPlate,Object.fromEntries([...d.entries()]),JSON.parse(d.get('pair')||'null')));
 on('[data-ac-screen]',(x,f,d)=>setScreen(x,f.dataset.acScreen,Object.fromEntries([...d.entries()]),JSON.parse(d.get('pair')||'null')));
 const layoutOf=d=>JSON.parse(d.get('layout')||'null');
 on('[data-ac-add-layer]',(x,f,d)=>addLayer(x,Object.fromEntries([...d.entries()]),layoutOf(d)));
 host.querySelectorAll('[data-ac-remove]').forEach(b=>b.onclick=()=>edit(x=>removeLayer(x,b.dataset.acRemove,b.dataset.acName,JSON.parse(b.dataset.acLayout||'null'))));
 on('[data-ac-porous]',(x,f,d)=>setAbsorber(x,f.dataset.acPorous,Object.fromEntries([...d.entries()]),layoutOf(d)));
}
export const checkLines=()=>[];

/** The adapter as the shell registers it. */
export const ACOUSTICS_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true,confirmAboveSeconds:CONFIRM_ABOVE_SECONDS,
 menusUrl:MENUS_URL,useMenus});
