// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The results of a version 11 structural run (cad_document_v11.md section 10), from its record alone:
// the reaction of each support and the force of each load, the force balance and the work check as the
// record states them, per body the largest displacement and stresses, the overlap of separated pairs,
// the temperature that loads a thermo-structural run, and the maps of the surface (von Mises first,
// the principal stresses, the displacement and the load temperature) drawn on the deformed shape.
// The deformation scale is Studio's (section 14, Q5): automatic unless the user gives one, never stored.
import {keptMapViewer,dropMapViewer} from './workspace-cad-map-viewers.mjs';
import {colourBar,resultHead} from './workspace-cad-result-view.mjs';
import {claimCentre,ownsCentre,releaseCentre} from './workspace-cad-centre.mjs';
import {cadText,STRUCTURAL_KINDS} from './workspace-cad-ko.mjs';
import {timeText} from './workspace-cad-studies.mjs';
import {cadResultName} from './workspace-cad-heat-record.mjs';
import {recordMemoryStopText,recordOrderText,recordShapeText,recordSolverText,straightFaceText,straightFacesWarning,stressReadingText,readsAtNodes} from './workspace-cad-element-order.mjs';
import {cadBodyName,cadFaceLabel} from './workspace-cad-boundaries.mjs';
import {contactRows,contactWarningWords,MAX_PRESSURE_NOTE,stayedClosed,CLOSED_WORDS} from './workspace-cad-contact.mjs';
import {contactFacesOf,contactOverlay,contactPairChoices,CONTACT_FACES_NOTE} from './workspace-cad-contact-faces.mjs';
import {bodyFieldSurface,bodyChoice,shownBodies,partialScaleText,NO_BODY_TEXT,HIDDEN_BODIES} from './workspace-cad-body-surface.mjs';

export const STRUCTURAL_RECORD='cad-structural-v2';
// cad-structural-v1 and, version 14, cad-structural-v3 too
export const isStructuralRecord=r=>typeof r?.result==='string'&&cadResultName(r.result).replace(/-v\d+$/,'')==='cad-structural';
/** The structure part of a record's values: the values of a structural run, `structure` of a thermo-structural one. */
export const structureValues=r=>!isStructuralRecord(r)?null:r.values?.structure??r.values??null;
/** The heat part of a thermo-structural record's values (as version 10 records it), or null. */
export const structureHeat=r=>isStructuralRecord(r)&&r.values?.structure?r.values.heat??null:null;

const g=x=>Number.isFinite(x)?String(Number(x.toPrecision(4))).replaceAll('-','−'):'—';
const norm=v=>Array.isArray(v)?Math.hypot(...v):NaN;
/** A stress in the unit that reads best: "12.3 MPa", "−4.5 kPa", "2.1 GPa". */
export function stressText(pa){
 const a=Math.abs(pa);
 const [s,u]=a>=1e9?[1e-9,'GPa']:a>=1e6?[1e-6,'MPa']:a>=1e3?[1e-3,'kPa']:[1,'Pa'];
 return `${g(pa*s)} ${u}`;
}
/** A force vector and its size: "(0, −500, 0) N · 500 N". */
export const forceText=v=>`(${v.map(g).join(', ')}) N · ${g(norm(v))} N`;
/** A length in mm in the unit that reads best: "0.0123 mm", "4.56 µm", "1.2 nm". */
export function lengthMm(mm){
 const a=Math.abs(mm);
 return a>=1e-2||a===0?`${g(mm)} mm`:a>=1e-5?`${g(mm*1e3)} µm`:`${g(mm*1e6)} nm`;
}

const conditionOf=(r,id)=>(r?.document?.conditions??[]).find(c=>c.id===id)??null;

/**
 * The supports and loads of a record: [{condition, kind, n: [x, y, z], magnitude}], reactions in the
 * order the record gives them (document order), then the applied loads.
 */
export function forceRows(record){
 const v=structureValues(record);if(!v)return {reactions:[],loads:[]};
 const rows=table=>Object.entries(table??{}).map(([id,n])=>({condition:id,kind:conditionOf(record,id)?.kind??null,n,magnitude:norm(n)}));
 return {reactions:rows(v.reactions_n),loads:rows(v.loads_n)};
}

/**
 * The checks the record states (section 10): the largest component of the force balance relative to
 * the force scale (the sum of the sizes of the reactions and loads, plus thermal_force_n), and the gap
 * between the stress work and the load work relative to the work scale (the largest of their sizes and
 * thermal_work_j); the solve refuses either above 10⁻⁹, so a saved record shows how far below it is.
 */
export function structureChecks(record){
 const v=structureValues(record);if(!v)return null;
 const {reactions,loads}=forceRows(record);
 const thermalForce=Number.isFinite(v.thermal_force_n)?v.thermal_force_n:0,thermalWork=Number.isFinite(v.thermal_work_j)?v.thermal_work_j:0;
 const total=[...reactions,...loads].reduce((s,r)=>s+(Number.isFinite(r.magnitude)?r.magnitude:0),0)+thermalForce;
 const balance=v.force_balance_n??[0,0,0],worst=Math.max(...balance.map(Math.abs));
 const lw=v.load_work_j,sw=v.stress_work_j,scale=Math.max(Math.abs(lw),Math.abs(sw),thermalWork);
 return {balance_n:balance,balance_rel:total>0?worst/total:worst===0?0:Infinity,load_work_j:lw,stress_work_j:sw,
  work_rel:scale>0?Math.abs(sw-lw)/scale:0};
}

/** The rows of the bodies: volume, largest displacement, largest von Mises, principal range, strain energy. */
export function bodyRows(record){
 const v=structureValues(record);
 return Object.entries(v?.bodies??{}).map(([body,x])=>({body,...x}));
}

/** The separated pairs that touch, with their largest overlap after the solve: [{tag, bodies, max_overlap_mm}]. */
export function overlapRows(record){
 const v=structureValues(record);
 return Object.entries(v?.overlaps??{}).map(([tag,x])=>({tag,bodies:tag.replace(/^~/,'').split('|'),max_overlap_mm:x.max_overlap_mm}));
}

/** The time whose temperature loads a thermo-structural record ({en, ko}), or null for a structural one. */
export function loadTimeText(record){
 const v=structureValues(record);
 if(!structureHeat(record))return null;
 const t=v?.load_time_s;
 return t===null||t===undefined?{en:'Loaded by the steady temperature of its heat solve.',ko:'열해석의 정상 온도가 하중입니다.'}
  :{en:`Loaded by the temperature of its heat solve at t = ${timeText(t)} (the end time).`,ko:`열해석의 t = ${timeText(t)}(끝 시각) 온도가 하중입니다.`};
}

// ---- maps on the deformed shape -------------------------------------------------------------------------

function decode(b64,Type){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 return new Type(bytes.buffer,bytes.byteOffset,bytes.byteLength/Type.BYTES_PER_ELEMENT);
}
function encode(a){
 const bytes=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let s='';
 for(let k=0;k<bytes.length;k+=0x8000)s+=String.fromCharCode(...bytes.subarray(k,k+0x8000));
 return btoa(s);
}

// version 14 (cad_document_v14.md section 10): a coupled thermo-elastic record keeps one packed array per
// saved time of its heat study (surface temperature, displacement, von_mises, principal_max and
// principal_min), and its range keys (von_mises_min, ...) span all those times; every other record keeps
// one array per map.
const packed=x=>typeof x==='string'||(Array.isArray(x)&&x.length>0&&x.every(v=>typeof v==='string'));
const atTime=(x,i)=>Array.isArray(x)?x[i===undefined||i===null?x.length-1:Math.max(0,Math.min(i,x.length-1))]:x;
/** The saved times of a record's structure: {count, times} (times in s, or null), or null for a record with one state. */
export function structureTimes(record){
 const s=record?.surface;if(!s)return null;
 const series=['displacement','von_mises','principal_max','principal_min','temperature'].map(k=>s[k]).find(Array.isArray);
 if(!series)return null;
 const t=record.field?.saved_s??record.values?.heat?.saved_s??null;
 return {count:series.length,times:Array.isArray(t)&&t.length===series.length?t:null};
}

/**
 * The maps a record keeps (section 10, `surface`): von Mises first (the default), the largest and the
 * smallest principal stress, the displacement's size and, for a thermo-structural run, the load
 * temperature. [{key, en, ko}]; empty when the record keeps no maps.
 */
/**
 * What a structural map's colours are, {en, ko} (stage 8, item 9; version 11 section 8): a stress map holds, at
 * each surface node, the volume-weighted mean of the stresses of the tetrahedra around it, each tetrahedron's
 * stress being its mean; the displacement and the load temperature are nodal values.
 */
export function structureMapValuesText(key){
 if(['von_mises','principal_max','principal_min'].includes(key))return {en:'Colours: at each surface node, the volume-weighted mean of the stresses of the tetrahedra around it (each tetrahedron holds one mean stress). Not a peak at a point.',
  ko:'색: 표면 절점마다 둘레 사면체 응력의 부피 가중 평균(사면체마다 평균 응력 하나). 한 점의 최댓값이 아닙니다.'};
 if(key==='displacement')return {en:'Colours: the displacement at each surface node (nodal values).',ko:'색: 표면 절점마다의 변위(절점 값).'};
 if(key==='temperature')return {en:'Colours: the load temperature at each surface node (nodal values).',ko:'색: 표면 절점마다의 하중 온도(절점 값).'};
 if(key==='contact_pressure')return {en:'Colours: the contact pressure on the outer surface. The touching faces lie between two bodies, so it shows only along their rim; 0 elsewhere.',ko:'색: 바깥 표면의 접촉 압력. 맞닿은 면은 두 바디 사이에 있으므로 그 가장자리에만 보이고, 나머지는 0입니다.'};
 return null;
}

/**
 * Why a von Mises map's top colour is below the table's largest value, {en, ko}, or null when it is not: the table
 * gives the largest tetrahedron mean of the bodies shown, the colours average the tetrahedra around each surface node,
 * so a stress concentration in one tetrahedron is spread and the colours' top is lower. barMax: the map's top, in Pa.
 */
export function nodalAverageText(record,shown,barMax){
 // batch 14: a record read at the nodes ends its bar at the table's nodal values, so there is no gap to explain
 if(readsAtNodes(record))return null;
 const v=structureValues(record),bodies=v?.bodies??{};
 const peaks=(shown??Object.keys(bodies)).map(b=>bodies[b]?.max_von_mises_pa).filter(Number.isFinite);
 if(!peaks.length||!Number.isFinite(barMax))return null;
 const peak=Math.max(...peaks);
 if(!(peak>barMax*(1+1e-6)))return null;
 // version 16 section 22: where the table's largest value sits in a nearly flat element, that element is the first reason
 // the colours are lower; the value without such elements is still one tetrahedron's mean, which the nodes' averaging
 // spreads, so where it is above the colours' top that is said too
 const flat=flatMaximaText(record),holder=(shown??Object.keys(bodies)).find(b=>bodies[b]?.max_von_mises_pa===peak);
 if(flat&&holder&&Object.hasOwn(flat.bodies,holder)){
  const w=flat.bodies[holder].without,first=[`The table's largest value, ${stressText(peak)}, sits in a nearly flat element (see the note by the Bodies table).`,
   `표의 최댓값 ${stressText(peak)}은(는) 거의 납작한 요소에 있습니다(바디 표 옆의 알림).`];
  if(!(Number.isFinite(w)&&w>barMax*(1+1e-6)))return {en:first[0],ko:first[1]};
  return {en:`${first[0]} Without those it is ${stressText(w)}, still one tetrahedron's mean; the colours average the tetrahedra around each surface node, so their top is lower (${stressText(barMax)}).`,
   ko:`${first[1]} 그것을 뺀 ${stressText(w)}도 사면체 하나의 평균이고, 색은 표면 절점마다 둘레 사면체를 평균하므로 색의 최댓값이 더 낮습니다(${stressText(barMax)}).`};
 }
 return {en:`The table's largest von Mises stress, ${stressText(peak)}, is one tetrahedron's mean; the colours average the tetrahedra around each surface node, which spreads such a peak, so their top is lower (${stressText(barMax)}).`,
  ko:`표의 최대 폰 미제스 응력 ${stressText(peak)}은(는) 사면체 하나의 평균입니다. 색은 표면 절점마다 둘레 사면체를 평균하므로 그런 최댓값이 퍼져 색의 최댓값이 더 낮습니다(${stressText(barMax)}).`};
}

export function structureMaps(record){
 const s=record?.surface;if(!isStructuralRecord(record)||record.maps!=='kept'||!s)return [];
 // batch 14: a "nodal_average" record's stress maps are read at the nodes, and say so
 const out=[],[en,ko]=s.stress_reading==='nodal_average'?[' (read at the nodes)',' (절점에서 읽음)']:['',''];
 if(packed(s.von_mises))out.push({key:'von_mises',en:'Von Mises stress'+en,ko:'폰 미제스 응력'+ko});
 if(packed(s.principal_max))out.push({key:'principal_max',en:'Largest principal stress'+en,ko:'최대 주응력'+ko});
 if(packed(s.principal_min))out.push({key:'principal_min',en:'Smallest principal stress'+en,ko:'최소 주응력'+ko});
 if(packed(s.displacement))out.push({key:'displacement',en:'Displacement',ko:'변위'});
 if(packed(s.temperature))out.push({key:'temperature',en:'Load temperature',ko:'하중 온도'});
 // version 17 section 11.8: the contact pressure on both touching faces
 if(packed(s.contact_pressure))out.push({key:'contact_pressure',en:'Contact pressure',ko:'접촉 압력'});
 return out;
}

/**
 * The largest nodal displacement on the surface (m) and the diagonal of its undeformed box (m); over every
 * saved time for a record that keeps several, so that one automatic scale draws them all alike.
 */
export function surfaceSize(record){
 const s=record?.surface;if(typeof s?.positions!=='string'||!packed(s?.displacement))return {umax:0,diagonal:0};
 const p=decode(s.positions,Float32Array),lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<p.length;i+=3)for(let a=0;a<3;a++){if(p[i+a]<lo[a])lo[a]=p[i+a];if(p[i+a]>hi[a])hi[a]=p[i+a];}
 let umax=0;
 for(const one of Array.isArray(s.displacement)?s.displacement:[s.displacement]){
  const u=decode(one,Float32Array);
  for(let i=0;i<u.length;i+=3){const m=Math.hypot(u[i],u[i+1],u[i+2]);if(m>umax)umax=m;}
 }
 return {umax,diagonal:p.length?Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2]):0};
}

/** The fraction of the model's diagonal the largest displacement is drawn as, by default. */
export const AUTO_FRACTION=0.05;
/**
 * The automatic deformation scale (two significant figures): the largest displacement drawn as 5 % of
 * the model's diagonal; 0 when nothing moves.
 */
export function autoScale(record){
 const {umax,diagonal}=surfaceSize(record);
 return umax>0&&diagonal>0?Number((AUTO_FRACTION*diagonal/umax).toPrecision(2)):0;
}

const RANGE_UNITS={von_mises:'Pa',principal_max:'Pa',principal_min:'Pa',displacement:'mm',temperature:'K',contact_pressure:'Pa'};
/**
 * The surface the temperature viewer loads for a map key at a deformation scale: positions moved by
 * scale × displacement, the undeformed ones as rest_positions, the map's values in `temperature` and
 * their range: the record's von Mises range, the one principal range (principal_min_min to
 * principal_max_max) for both principal maps so that they compare, the displacement's size in mm over
 * its own range, and the load temperature's range. Null for a key the record does not keep.
 */
export function structureSurface(record,key,scale=autoScale(record),index=null,shown=null){
 const s=record?.surface;if(!s||!structureMaps(record).some(m=>m.key===key))return null;
 // version 14: the saved time `index` (the last, t_end, by default) and the ranges over every time
 const ranges=s;
 const rest=decode(s.positions,Float32Array),u=decode(atTime(s.displacement,index),Float32Array),n=rest.length/3;
 const positions=new Float32Array(rest.length);for(let k=0;k<rest.length;k++)positions[k]=rest[k]+scale*u[k];
 let values,lo,hi;
 if(key==='displacement'){
  values=new Float32Array(n);lo=0;hi=0;
  for(let i=0;i<n;i++){values[i]=1e3*Math.hypot(u[3*i],u[3*i+1],u[3*i+2]);if(values[i]>hi)hi=values[i];}
 }else{
  values=decode(atTime(s[key],index),Float32Array);
  // the contact pressure from 0 to its largest (section 11.8)
  const r=key==='von_mises'?[ranges.von_mises_min,ranges.von_mises_max]:key==='temperature'?[s.temperature_min,s.temperature_max]
   :key==='contact_pressure'?[{value:0},s.contact_pressure_max]:[ranges.principal_min_min,ranges.principal_max_max];
  lo=r[0]?.value;hi=r[1]?.value;
  // batch 14: read at the nodes, a stress map's bar ends at the table's nodal values of the bodies shown (the paint stays
  // per vertex), so that the table and the bar agree
  if(s.stress_reading==='nodal_average'&&key!=='temperature'&&key!=='contact_pressure'){
   const v=structureValues(record),all=v?.bodies??{},rows=(shown??Object.keys(all)).map(b=>all[b]).filter(Boolean);
   const pick=k=>rows.map(b=>b[k]).filter(Number.isFinite);
   if(key==='von_mises'){const top=pick('max_von_mises_nodal_pa');if(top.length)hi=Math.max(...top);}
   else{const top=pick('max_principal_nodal_pa'),bottom=pick('min_principal_nodal_pa');
    if(top.length&&bottom.length){hi=Math.max(...top);lo=Math.min(...bottom);}}
  }
 }
 if(!(hi>lo))hi=lo+Math.max(1e-12,Math.abs(lo)*1e-12);
 const out={...s,positions:encode(positions),rest_positions:encode(rest),temperature:encode(values),
  temperature_min:{value:lo,unit:RANGE_UNITS[key]},temperature_max:{value:hi,unit:RANGE_UNITS[key]},field:key};
 for(const k of ['displacement','von_mises','principal_max','principal_min','von_mises_min','von_mises_max','principal_min_min','principal_max_max','contact_pressure','contact_pressure_max'])delete out[k];
 return out;
}
const rangeText=(lo,hi,unit)=>unit==='Pa'?`${stressText(lo.value)} — ${stressText(hi.value)}`:unit==='mm'?`${lengthMm(lo.value)} — ${lengthMm(hi.value)}`:`${g(lo.value)} — ${g(hi.value)} ${unit}`;

/**
 * Mount the results of one structural record in `host`. state keeps, per record run ID, the map shown
 * and the deformation scale the user gave (state.map, state.scale). word(en, ko) gives the page's language.
 */
/**
 * The bodies a run of a study that lists its bodies solved, and the structural conditions that took no part (version
 * 16 sections 18.4 and 18.5: the embedded study's `bodies`, `values.unused_conditions`), {en, ko}, or null for a study
 * that solves every body.
 */
export function studyBodiesResultText(record){
 const study=(record?.document?.studies??[]).find(x=>x.id===record?.study);
 if(!Array.isArray(study?.bodies))return null;
 const v=record.values?.structure??record.values,unused=Array.isArray(v?.unused_conditions)?v.unused_conditions:[];
 const list=study.bodies.join(', ');
 const en=`Solved on the bodies the study lists: ${list}; the mesh and the heat are the whole model's.`+
  (unused.length?` Structural conditions on bodies it leaves out took no part: ${unused.join(', ')}.`:'');
 const ko=`스터디가 나열한 바디에서 풀었습니다: ${list}. 메시와 열은 모델 전체의 것입니다.`+
  (unused.length?` 빼낸 바디에 있는 구조 조건은 쓰이지 않았습니다: ${unused.join(', ')}.`:'');
 return {en,ko};
}
/**
 * The loads of a study that lists its bodies which act on a face a left-out body covers (version 16 section 18.2):
 * there the left-out body neither holds nor pushes, so the load acts on all of the face, the part that body covers
 * included, except a part another listed body covers (a contact between solved bodies, which takes no load).
 * [{load, en, ko}], one per load (pressure or force) the run used, in the record's order; empty without a list or
 * without the model's contact pairs. contacts: the `contacts` of the model's reply, given only while the record's
 * geometry is the current model's (version 6 section 8: each pair of touching faces in `faces`).
 */
export function coveredLoadTexts(record,contacts){
 const study=(record?.document?.studies??[]).find(x=>x.id===record?.study);
 if(!Array.isArray(study?.bodies)||!Array.isArray(contacts))return [];
 const listed=new Set(study.bodies),v=structureValues(record),used=Object.keys(v?.loads_n??{});
 const bodyOf=ref=>String(ref).replace(/^\?/,'').split('/')[0];
 const coverOf=face=>{
  const out={left:[],listed:[]};
  for(const c of contacts)for(const pair of c?.faces??[]){
   const k=pair.indexOf(face);if(k<0)continue;
   const other=bodyOf(pair[1-k]);if(other===bodyOf(face))continue;
   const to=listed.has(other)?out.listed:out.left;if(!to.includes(other))to.push(other);
  }
  return out;
 };
 const en=(a,b)=>a,ko=(a,b)=>b;
 const label=(f,w)=>{const l=cadFaceLabel(f,w,record.document);return l===f?f:`${bodyOf(f)} · ${l}`;};
 const names=(list,and)=>list.length<2?list.join(''):`${list.slice(0,-1).join(', ')}${and}${list.at(-1)}`;
 const rows=[];
 for(const id of used){
  const c=conditionOf(record,id);if(!c||!['pressure','force'].includes(c.kind))continue;
  const parts=(c.faces??[]).filter(f=>listed.has(bodyOf(f))).map(f=>({face:f,...coverOf(f)})).filter(p=>p.left.length);
  if(!parts.length)continue;
  const clauseEn=p=>{const cover=p.left.length>1?`including the parts ${names(p.left,' and ')} cover`:`including the part ${p.left[0]} covers`;
   return p.listed.length?`face ${label(p.face,en)} except ${p.listed.length>1?`the parts ${names(p.listed,' and ')} cover`:`the part ${p.listed[0]} covers`} (a contact between solved bodies, which takes no load), ${cover}`
    :`all of face ${label(p.face,en)}, ${cover}`;};
  const clauseKo=p=>{const cover=`빼낸 바디 ${names(p.left,', ')}이(가) 덮은 부분도 포함합니다`;
   return p.listed.length?`면 ${label(p.face,ko)}에서 함께 푼 바디 ${names(p.listed,', ')}이(가) 덮은 부분(하중을 받지 않는 푼 바디 사이의 접촉)을 뺀 나머지에 작용하며, ${cover}.`
    :`면 ${label(p.face,ko)} 전체에 작용하며, ${cover}.`;};
  rows.push({load:id,en:`Load ${id} acts on ${parts.map(clauseEn).join('; and on ')}: a body the study leaves out neither holds nor pushes.`,
   ko:`하중 ${id}은(는) ${parts.map(clauseKo).join(' ')} 스터디가 빼낸 바디는 붙잡지도 밀지도 않습니다.`});
 }
 return rows;
}
/**
 * The weight a record applied (version 16 section 19.5), [{key, en, ko}], empty without `weight_n`: `weight`, the
 * vector and the total in N, to compare with the part's known weight (a vector entered in mm/s² gives a thousand times
 * too much, section 19.4); `left_out`, with listed bodies, that the bodies left out were not weighed (section 19.3);
 * `coupled`, a thermo-structural run whose heat has a time, that the weight acts from t = 0.
 */
export function weightTexts(record){
 const v=structureValues(record),w=v?.weight_n;
 if(!Array.isArray(w)||w.length!==3)return [];
 const study=(record?.document?.studies??[]).find(x=>x.id===record?.study),a=study?.acceleration_m_s2;
 const vec=x=>`(${x.map(g).join(', ')})`,size=Math.hypot(...w);
 const by=Array.isArray(a)?[` under ${vec(a)} m/s²`,`(${vec(a)} m/s²)`]:['',''];
 const out=[{key:'weight',en:`Weight of the solved bodies${by[0]}: ${vec(w)} N · ${g(size)} N. Compare it with the part's known weight: a vector entered in mm/s² gives a thousand times too much.`,
  ko:`푼 바디의 무게${by[1]}: ${vec(w)} N · ${g(size)} N. 부품의 알려진 무게와 비교하세요. 벡터를 mm/s²로 넣으면 천 배가 됩니다.`}];
 if(Array.isArray(study?.bodies))out.push({key:'left_out',en:'The weight of the bodies the study leaves out was not applied.',ko:'스터디가 뺀 바디의 무게는 가하지 않았습니다.'});
 if(study?.kind==='thermo_structural'&&(study.heat!==undefined||study.coupling))out.push({key:'coupled',
  en:'The weight acts from t = 0: the first saved state already holds the sag, and a thermal movement is the change from it.',
  ko:'무게는 t = 0부터 작용합니다. 첫 저장 상태에 이미 처짐이 들어 있고, 열에 의한 움직임은 그로부터의 변화입니다.'});
 return out;
}
const listWords=(xs,and)=>xs.length<2?xs.join(''):and==='와'?`${xs.slice(0,-1).join(', ')}와 ${xs.at(-1)}`:`${xs.slice(0,-1).join(', ')} ${and} ${xs.at(-1)}`;
/** How many times as far a too-stiff part really bends, from its ratio, in words: "3.7", or null for a ratio of 0. */
export const stiffFactor=r=>r>0?Number((1/r).toPrecision(2)).toLocaleString('en-US',{maximumFractionDigits:1}):null;
/**
 * What a first-order structural record's `stiff_cells` (version 16 section 20) says, {key, bodies, en, ko}, or null
 * without it. Of "deflection": the result bends too little, and the part really bends about 1 / ratio times as far
 * (an estimate), and its bending stresses are usually too low as well, by how much is not said; of "energy": the elements are too stiff and stresses and displacements may be off, nothing of a
 * deflection. Both name the bodies and advise second-order elements or a finer mesh. No key gives no words: its
 * absence is no proof of accuracy (the guide says so).
 */
/**
 * Batch 13 (the five-part walk, finding 8): a map's canvas, below its header, legend and notes, fits the room left in
 * the pane that scrolls it (or the window), so that the whole shape shows without scrolling; `least` px at the least,
 * the pane then scrolled to show the canvas's bottom, and the stylesheet's own limit where there is more room. Returns
 * the height set, or null.
 */
export function fitMapCanvas(canvas,{least=260,gap=8}={}){
 if(!canvas?.isConnected||typeof getComputedStyle!=='function')return null;
 let pane=canvas.parentElement;
 while(pane&&pane!==document.body&&!/(auto|scroll)/.test(getComputedStyle(pane).overflowY))pane=pane.parentElement;
 const bottom=Math.min(window.innerHeight,pane&&pane!==document.body?pane.getBoundingClientRect().bottom:window.innerHeight);
 const room=Math.floor(bottom-canvas.getBoundingClientRect().top-gap);
 canvas.style.maxHeight=room>=least?`${room}px`:`${least}px`;
 // the walk of batch 13: long header lines leave less than the least height; the pane is scrolled so that the canvas's
 // bottom is in view, rather than the shape running below the pane
 if(room<least&&pane&&pane!==document.body&&Number.isFinite(pane.scrollTop))pane.scrollTop+=least-room;
 return room>=least?room:least;
}

/** Version 16 section 22.4: the advice that ends the note of a largest stress in a nearly flat element; the one place it
 * is set. A smaller size on the faces at that place, not only overall: a smaller overall size can leave the elements
 * beside a thin wall as they are, so a largest stress there seems to settle while it grows with the faces' size. */
export const FLAT_MAXIMA_ADVICE=Object.freeze({en:'To check a largest stress, give the faces at that place a smaller mesh size and solve again. A smaller overall size may leave the elements beside a thin wall as they are. At a sharp inner corner the stress keeps growing as the mesh gets finer and has no final value: give the corner its real radius.',
 ko:'최대 응력을 확인하려면 그 자리의 면에 더 작은 메시 크기를 주고 다시 푸세요. 전체 크기만 줄이면 얇은 벽 곁의 요소는 그대로일 수 있습니다. 날카로운 안쪽 모서리에서는 줄일수록 계속 커지며 정해진 값이 없습니다. 모서리에 실제 반지름을 넣으세요.'});

/**
 * Version 16 section 22: the bodies whose largest von Mises stress sits in a nearly flat element (the record's
 * flat_maxima), {bodies: {body: {without}}, en, ko}, or null. The shown largest value stays; beside it the largest
 * value without nearly flat elements, never called the right one, and the advice to check with a smaller mesh size.
 * The shape limit is the record's, not written here.
 */
/**
 * Version 16 section 26 (batch 14): when the table's largest von Mises stress (read at the nodes where the table lists
 * it, else the element mean) belongs to a body that `held_edge_maxima` names, the line that says so, with the supports
 * holding that face; {en, ko} or null. A record without the key says nothing.
 */
export function heldEdgeText(record){
 const named=record?.held_edge_maxima?.bodies;if(!named)return null;
 const v=structureValues(record),bodies=Object.entries(v?.bodies??{});
 const value=b=>Number.isFinite(b.max_von_mises_nodal_pa)?b.max_von_mises_nodal_pa:b.max_von_mises_pa;
 const top=bodies.filter(([,b])=>Number.isFinite(value(b))).sort((x,y)=>value(y[1])-value(x[1]))[0];
 if(!top||!Object.hasOwn(named,top[0]))return null;
 const ids=named[top[0]]?.conditions??[],by=ids.length?` (${ids.join(', ')})`:'',byKo=ids.length?`(${ids.join(', ')})`:'';
 return {en:`The largest stress is on the edge of a held face${by}. The value there may not settle on one number as the mesh is refined, so look at the stress away from it as well.`,
  ko:`가장 큰 응력이 고정한 면${byKo}의 가장자리에 있습니다. 이곳의 값은 메시를 줄여도 한 값에 모이지 않을 수 있으니, 떨어진 곳의 응력도 함께 보세요.`};
}

export function flatMaximaText(record){
 const noted=record?.flat_maxima?.bodies;
 if(!noted||typeof noted!=='object')return null;
 const v=structureValues(record),names=Object.keys(noted).filter(b=>Number.isFinite(v?.bodies?.[b]?.max_von_mises_pa));
 if(!names.length)return null;
 const en=[],ko=[];
 for(const b of names){
  const peak=stressText(v.bodies[b].max_von_mises_pa),w=noted[b]?.max_von_mises_without_flat_pa;
  const without=Number.isFinite(w)?[` Without nearly flat elements its largest value is ${stressText(w)}.`,` 납작한 요소를 빼면 ${stressText(w)}입니다.`]
   :[` All its elements are nearly flat, so there is no value without them.`,` 모든 요소가 거의 납작해 그것을 뺀 값이 없습니다.`];
  en.push(`The largest von Mises stress of ${b}, ${peak}, is in a nearly flat element and may not be reliable; other stresses in such elements, principal stresses included, may not be either.${without[0]}`);
  ko.push(`${b}의 최댓값 ${peak}이(가) 거의 납작한 요소에 있어 믿기 어렵습니다(그런 요소의 응력은 주응력도 믿기 어렵습니다).${without[1]}`);
 }
 return {bodies:Object.fromEntries(names.map(b=>[b,{without:noted[b]?.max_von_mises_without_flat_pa??null}])),
  en:`${en.join(' ')} ${FLAT_MAXIMA_ADVICE.en}`,ko:`${ko.join(' ')} ${FLAT_MAXIMA_ADVICE.ko}`};
}

export function stiffCellsText(record){
 const s=record?.stiff_cells;
 if(!s||typeof s!=='object'||!Array.isArray(s.bodies)||!s.bodies.length||!Number.isFinite(s.ratio))return null;
 const en=listWords(s.bodies,'and'),ko=listWords(s.bodies,'와'),f=stiffFactor(s.ratio);
 const advice={en:'Solve the study with second-order elements, or with a finer mesh.',ko:'스터디를 2차 요소로, 또는 더 촘촘한 메시로 푸세요.'};
 if(s.of==='deflection')return {key:'deflection',bodies:s.bodies,
  en:`First-order elements are too stiff on this mesh, so this result bends too little: ${en} really ${s.bodies.length>1?'bend':'bends'} ${f?`about ${f} times as far`:'much farther'} (an estimate, from the jumps of the stress between elements). Its bending stresses are usually too low as well. ${advice.en}`,
  ko:`이 메시에서는 1차 요소가 너무 뻣뻣해 이 결과는 덜 휩니다. ${ko}은(는) 실제로 ${f?`약 ${f}배만큼`:'훨씬 더'} 휩니다(요소 사이 응력의 끊김으로 낸 추정). 굽힘 응력도 대개 실제보다 낮게 나옵니다. ${advice.ko}`};
 if(s.of==='energy')return {key:'energy',bodies:s.bodies,
  en:`First-order elements are too stiff on this mesh in ${en}, so the stresses and displacements of this result may be off (an estimate, from the jumps of the stress between elements). ${advice.en}`,
  ko:`이 메시에서는 ${ko}의 1차 요소가 너무 뻣뻣해, 이 결과의 응력과 변위가 틀릴 수 있습니다(요소 사이 응력의 끊김으로 낸 추정). ${advice.ko}`};
 return null;
}
export function mountStructureResults(host,record,state,{word,render=()=>{},title='',stale=null,onFaces=null,contacts=null,toSecondOrder=null,flatSize=null}){
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const table=(caption,head,rows)=>{const t=el('table',{},el('caption',{},caption));t.append(el('tr',{},...head.map(h=>el('th',{},h))));
  for(const r of rows)t.append(el('tr',{},...r.map(c=>el('td',{translate:false},c))));return t;};
 const kindWord=kind=>{const w=STRUCTURAL_KINDS[kind];return w?word(w[0],w[1]):String(kind??'');};
 // stage 13: a support or load reads by its kind, its id after it ("fixed (bc9)"); the id alone where the kind is unknown
 const byKind=r=>r.kind?`${kindWord(r.kind)} (${r.condition})`:r.condition;
 const shown=b=>cadBodyName(record.document,b),bodyName=shown;
 const key=record.run??'run';
 const box=el('div',{className:'cad-structure-results',dataset:{run:key}});
 // version 16 section 15.5: a run at second order says so
 const order=recordOrderText(record);
 if(order){const p=el('p',{className:'cad-structure-order'});cadText(p,order);box.append(p);}
 // version 16 section 17: a curved run says how it placed its nodes, and names the faces left with straight edges; a
 // face is shown in the model by its button, a contact area (~a|b) is named by its two bodies
 const shape=recordShapeText(record);
 if(shape){const p=el('p',{className:'cad-structure-shape'});cadText(p,shape);box.append(p);}
 const warning=straightFacesWarning(record);
 if(warning){
  const div=el('div',{className:'cad-structure-straight',role:'note'}),p=el('p',{});cadText(p,warning);div.append(p);
  const label=f=>f.startsWith('~')?word(`the contact between ${f.slice(1).split('|').join(' and ')}`,`${f.slice(1).split('|').join('와 ')} 사이의 접촉면`)
   :cadFaceLabel(f,word,record.document)===f?f:`${f.split('/')[0]} · ${cadFaceLabel(f,word,record.document)}`;
  const ul=el('ul',{});
  for(const e of record.mesh.straight_faces){
   const li=el('li',{dataset:{face:e.face,kept:e.kept,reason:e.reason}}),t=straightFaceText(e,label),span=el('span',{});cadText(span,t);li.append(span);
   if(onFaces&&!e.face.startsWith('~')&&!e.face.startsWith('?')){
    const b=el('button',{type:'button',className:'cad-structure-straight-show'},word('Show','보기'));b.onclick=()=>onFaces([e.face]);li.append(' ',b);
   }
   ul.append(li);
  }
  div.append(ul);box.append(div);
 }
 // section 15.5: a run whose first solve was stopped at the memory limit says why it was solved again
 const stop=recordMemoryStopText(record);
 if(stop){const p=el('p',{className:'cad-structure-memory-stop'});cadText(p,stop);box.append(p);}
 const solver=recordSolverText(record);
 if(solver){const p=el('p',{className:'cad-structure-solver'});cadText(p,solver);box.append(p);}
 const load=loadTimeText(record);
 if(load){const p=el('p',{className:'cad-structure-load'});cadText(p,load);box.append(p);}
 // version 16 section 18: the bodies a study that lists them solved, and the conditions that took no part
 const listed=studyBodiesResultText(record);
 if(listed){const p=el('p',{className:'cad-structure-bodies'});cadText(p,listed);box.append(p);}
 // section 18.2: a load on a face a left-out body covers acts on that part too, while the record's model is current
 // version 16 section 19.5: the weight applied, and what it leaves out
 for(const t of weightTexts(record)){const p=el('p',{className:'cad-structure-weight',dataset:{note:t.key}});cadText(p,t);box.append(p);}
 for(const t of coveredLoadTexts(record,contacts)){const p=el('p',{className:'cad-structure-covered',dataset:{load:t.load}});cadText(p,t);box.append(p);}
 const {reactions,loads}=forceRows(record);
 box.append(table(word('Reactions at the supports (the force each support exerts on the solid)','지지 반력(지지 조건이 입체에 주는 힘)'),
  [word('Support','지지'),word('Force','힘')],reactions.map(r=>[byKind(r),forceText(r.n)])));
 if(loads.length)box.append(table(word('Applied loads','가한 하중'),[word('Load','하중'),word('Force','힘')],
  loads.map(r=>[byKind(r),forceText(r.n)])));
 const c=structureChecks(record);
 if(c){
  const p=el('p',{className:'cad-structure-checks'});
  cadText(p,{en:`Force balance (${c.balance_n.map(g).join(', ')}) N, ${g(c.balance_rel)} of the forces · work of the loads ${g(c.load_work_j)} J, of the stresses ${g(c.stress_work_j)} J, differing by ${g(c.work_rel)} (the solve refuses above 1e−9)`,
   ko:`힘 평형 (${c.balance_n.map(g).join(', ')}) N, 힘 크기의 ${g(c.balance_rel)} · 하중이 한 일 ${g(c.load_work_j)} J, 응력의 일 ${g(c.stress_work_j)} J, 차이 ${g(c.work_rel)} (1e−9를 넘으면 해석이 거부함)`});
  box.append(p);
 }
 // version 16 section 20: a first-order structure too stiff on its mesh says so beside the displacements, with the advice
 // and, when the study can take it, second order in one click
 const stiff=stiffCellsText(record);
 if(stiff){
  const div=el('div',{className:'cad-structure-stiff validation-warning',role:'note',dataset:{of:stiff.key}}),p=el('p',{});cadText(p,stiff);div.append(p);
  if(toSecondOrder){const b=el('button',{type:'button',className:'cad-structure-second-order'},word('Solve at second order','2차로 풀기'));b.onclick=toSecondOrder;div.append(b);}
  box.append(div);
 }
 const bendsLittle=new Set(stiff?.key==='deflection'?stiff.bodies:[]);
 // version 16 section 22: a largest stress in a nearly flat element, beside the table; the value stays
 const flat=flatMaximaText(record);
 // and, where the record names the faces at that place, a count and a mesh size on them (workspace-cad-flat-size.mjs)
 if(flat){const div=el('div',{className:'cad-structure-flat validation-warning',role:'note'}),p=el('p',{});cadText(p,flat);div.append(p);flatSize?.(div);box.append(div);}
 // version 16 section 26: the table's largest von Mises on the outline of a held face; information, after the warning
 const held=heldEdgeText(record);
 if(held){const p=el('p',{className:'cad-structure-held',role:'note'});cadText(p,held);box.append(p);}
 const flatCell=b=>{const f=flat?.bodies?.[b.body];if(!f)return '';
  return Number.isFinite(f.without)?' '+word(`(in a nearly flat element; without them ${stressText(f.without)})`,`(거의 납작한 요소; 빼면 ${stressText(f.without)})`)
   :' '+word('(in a nearly flat element)','(거의 납작한 요소)');};
 const bodies=bodyRows(record),energy=bodies.some(b=>Number.isFinite(b.strain_energy_j));
 const weighs=bodies.some(b=>Array.isArray(b.weight_n));
 // version 16 section 17.4: on curved edges each body also has its largest von Mises read at the nodes, and where
 const nodal=bodies.some(b=>Number.isFinite(b.max_von_mises_nodal_pa)),reading=readsAtNodes(record);
 const at=p=>Array.isArray(p)?`(${p.map(x=>g(x)).join(', ')}) mm`:'';
 box.append(table(word('Bodies','바디'),[word('Body','바디'),word('Largest displacement','최대 변위'),nodal?word('Largest von Mises (element mean)','최대 폰 미제스(요소 평균)'):word('Largest von Mises','최대 폰 미제스'),
  ...nodal?[word('Largest von Mises read at the nodes','절점에서 읽은 최대 폰 미제스')]:[],
  reading?word('Principal stress range (element mean)','주응력 범위(요소 평균)'):word('Principal stress range','주응력 범위'),...reading?[word('Principal stress range read at the nodes','절점에서 읽은 주응력 범위')]:[],...energy?[word('Strain energy','변형 에너지')]:[],...weighs?[word('Weight','무게')]:[]],
  bodies.map(b=>[shown(b.body),lengthMm(b.max_displacement_mm)+(bendsLittle.has(b.body)?' '+word('(bends too little)','(덜 휨)'):''),stressText(b.max_von_mises_pa)+flatCell(b),
   ...nodal?[Number.isFinite(b.max_von_mises_nodal_pa)?`${stressText(b.max_von_mises_nodal_pa)} ${word('at','위치')} ${at(b.max_von_mises_nodal_at_mm)}`:'—']:[],
   `${stressText(b.min_principal_pa)} — ${stressText(b.max_principal_pa)}`,
   ...reading?[Number.isFinite(b.min_principal_nodal_pa)?`${stressText(b.min_principal_nodal_pa)} — ${stressText(b.max_principal_nodal_pa)}`:'—']:[],...energy?[`${g(b.strain_energy_j)} J`]:[],...weighs?[Array.isArray(b.weight_n)?`${g(Math.hypot(...b.weight_n))} N`:'—']:[]])));
 // section 15.5 (Q15): the stresses listed are element means, at either order; on curved edges the nodal value is beside
 // them, and the colours still come from the means
 {const p=el('p',{className:'cad-structure-means'});cadText(p,stressReadingText(record,nodal));box.append(p);}
 const overlaps=overlapRows(record);
 if(overlaps.length){
  const over=overlaps.filter(o=>o.max_overlap_mm>0);
  const p=el('p',{className:'cad-structure-overlap',dataset:{overlap:String(over.length>0)}});
  cadText(p,over.length?{en:`Separated bodies pass no force in this version, and under this load they overlap: ${over.map(o=>`${o.bodies.map(shown).join(' · ')} by up to ${lengthMm(o.max_overlap_mm)}`).join('; ')}. Bond them, or read the result as if they could pass through each other.`,
   ko:`이 버전에서 분리된 바디는 힘을 전하지 않으며, 이 하중에서 서로 겹칩니다: ${over.map(o=>`${o.bodies.map(shown).join('·')} 최대 ${lengthMm(o.max_overlap_mm)}`).join(', ')}. 접합하거나, 서로 통과할 수 있는 것으로 보고 결과를 읽으세요.`}
   :{en:`Separated bodies that touch (${overlaps.map(o=>o.bodies.map(shown).join(' · ')).join(', ')}) part under this load; they do not overlap.`,
    ko:`맞닿은 분리 바디(${overlaps.map(o=>o.bodies.map(shown).join('·')).join(', ')})는 이 하중에서 떨어지며 겹치지 않습니다.`});
  box.append(p);
 }
 // version 17 section 11.8: each pair in contact that touches, its forces, areas, largest pressure and gap, and the
 // warnings of the contact solve
 const sv=structureValues(record),pressing=contactRows(sv);
 if(pressing.length){
  const area=x=>`${g(x)} mm²`,force=x=>`${g(x)} N`,vector=f=>`(${f.map(g).join(', ')}) N`;
  // a largest gap at rounding (section 11.6's floor against the largest displacement) reads as closed
  const largest=Math.max(0,...Object.values(sv?.bodies??{}).map(b=>b.max_displacement_mm).filter(Number.isFinite));
  const gapText=x=>stayedClosed(x,largest)?word(CLOSED_WORDS.en,CLOSED_WORDS.ko):lengthMm(x);
  const t=table(word('Bodies in contact','접촉한 바디'),[word('Pair','쌍'),word('Pressing force','누르는 힘'),word('Force on the first body','첫 바디가 받는 힘'),
   word('Pressing area','누르는 면적'),word('Touching area at the start','처음 맞닿은 면적'),word('Largest pressure','최대 압력'),word('Largest gap','최대 틈'),word('Vertices pressing','누르는 꼭짓점')],
   pressing.map(c=>[`${shown(c.first)} · ${shown(c.second)}`,force(c.normal_force_n),`${shown(c.first)}: ${vector(c.force_n)}`,area(c.area_mm2),area(c.paired_area_mm2),
    stressText(c.max_pressure_pa),gapText(c.max_gap_mm),word(`${c.pressing} of ${c.vertices}`,`${c.vertices}개 중 ${c.pressing}개`)]));
  t.className='cad-contact-table';box.append(t);
  {const p=el('p',{className:'cad-contact-note'});cadText(p,MAX_PRESSURE_NOTE);box.append(p);}
  for(const w of sv?.warnings??[]){const words=contactWarningWords(w.code,w.params,shown);if(!words)continue;
   const p=el('p',{className:'cad-contact-warning validation-warning',dataset:{code:w.code}});cadText(p,words);p.title=w.message;box.append(p);}
 }
 // the maps on the deformed shape, von Mises first; the scale is automatic unless the user gives one
 const maps=structureMaps(record);
 if(maps.length){
  state.map??={};state.scale??={};
  const auto=autoScale(record);
  const choose=el('select',{id:`cad-structure-map-${key}`,'aria-label':word('Map','지도')});
  choose.add(new Option(word('No map','지도 없음'),''));
  for(const m of maps)choose.add(new Option(word(m.en,m.ko),m.key));
  // von Mises is the default map (section 14, Q5); 'No map' stays a choice. Stage 8 (item 9): the map is drawn in
  // the centre Graphics view, and only the run that holds that view shows its choice
  choose.value=ownsCentre('structure',key)?(state.map[key]||maps[0].key):'';
  const scale=el('input',{type:'number',step:'any',min:'0',id:`cad-structure-scale-${key}`,value:String(state.scale[key]??auto),
   'aria-label':word('Deformation scale','변형 배율')});
  const autoButton=el('button',{type:'button'},word('Automatic','자동'));
  const scaleNote=el('span',{className:'cad-structure-scale'});
  // version 14: a coupled thermo-elastic record's structure at each saved time, t_end first shown
  const series=structureTimes(record);state.time??={};
  const time=series?el('input',{type:'range',min:'0',max:String(series.count-1),step:'1',id:`cad-structure-time-${key}`,
   value:String(state.time[key]??series.count-1),'aria-label':word('Saved time','저장 시각')}):null;
  const timeLabel=el('span',{className:'cad-structure-time-label'});
  const timeWords=()=>{if(!time)return;const i=time.valueAsNumber,t=series.times?.[i];
   cadText(timeLabel,t!==undefined&&t!==null?{en:`t = ${g(t)} s (${i+1} of ${series.count})`,ko:`t = ${g(t)} s (${series.count}개 중 ${i+1}번째)`}:{en:`saved time ${i+1} of ${series.count}`,ko:`저장 시각 ${series.count}개 중 ${i+1}번째`});};
  const shownScale=()=>Number.isFinite(scale.valueAsNumber)&&scale.valueAsNumber>=0?scale.valueAsNumber:auto;
  const words=()=>{
   const s=shownScale(),isAuto=state.scale[key]===undefined;
   cadText(scaleNote,s===0?{en:'nothing moves',ko:'움직임 없음'}:s===1?{en:'true scale',ko:'실제 크기'}
    :{en:`displacements drawn × ${s.toLocaleString('en-US')}${isAuto?' (automatic: the largest as 5 % of the model)':''}`,ko:`변위를 ${s.toLocaleString('ko-KR')}배로 그림${isAuto?'(자동: 가장 큰 변위를 모델의 5 %로)':''}`});
  };
  // the run's map viewer is kept in state across renders (workspace-cad-map-viewers.mjs)
  state.viewers??={};
  // stage 8: the bodies drawn. All: the run's outer surface. Some: their own boundary from the kept field, each
  // stress averaged over their tetrahedra, coloured over that surface's range, which the legend says
  // stage 8 (item 9, step d): one set of hidden bodies for every result shown
  const hidden=HIDDEN_BODIES;
  const choice=bodyChoice(record,hidden,{word,onChange:()=>show(choose.value)});
  const show=async k=>{
   words();timeWords();
   const host=document.getElementById('canvas');
   if(!host||!k||!ownsCentre('structure',key))return;
   state.map[key]=k;
   const legend=el('p',{className:'cad-structure-legend'}),view=el('div',{className:'cad-structure-map'});
   const name=maps.find(m=>m.key===k),mapName=name?word(name.en,name.ko):k;
   const s=shownScale(),scaleWords=s===0?word('undeformed','변형 없음'):s===1?word('true scale','실제 크기'):`× ${s.toLocaleString(word('en-US','ko-KR'))}`;
   const head=resultHead({stale,title:`${title} · ${mapName} · ${scaleWords}`,word,pick:t=>word(t.en,t.ko),records:[record],
    onModel:()=>{releaseCentre('structure',key);render();}});
   // stage 8 (item 9, step c): the deformation scale is set in the header, beside what it draws
   head.append(el('p',{className:'cad-result-controls'},el('label',{},word('Deformation scale ','변형 배율 '),scale),' ',autoButton,' ',scaleNote));
   // version 17 section 11.8: a record that keeps the touching faces draws the contact pressure on them, over the
   // model as a see-through shell, every pair or the one chosen
   const faces=k==='contact_pressure'&&contactFacesOf(record)?.length>0;
   const valuesNote=faces?CONTACT_FACES_NOTE:structureMapValuesText(k),values=valuesNote?el('p',{className:'cad-structure-values'}):null;if(values)cadText(values,valuesNote);
   const {shown,partial}=shownBodies(record,hidden);
   const index=time?time.valueAsNumber:null;
   const sub=partial&&shown.length?bodyFieldSurface(record,shown):null;
   let surface=partial&&!sub?null:structureSurface(partial?{...record,surface:sub}:record,faces?'displacement':k,shownScale(),index,partial?shown:null);
   state.pair??={};
   const pairs=faces?contactPairChoices(record,b=>bodyName(b)):[];
   if(!pairs.some(p=>p.value===state.pair[key]))delete state.pair[key];
   const overlay=faces?contactOverlay(record,{scale:shownScale(),pair:state.pair[key]||null,hidden}):null;
   if(faces&&surface)surface={...surface,temperature_min:{value:0,unit:'Pa'},temperature_max:{value:record.surface.contact_pressure_max.value,unit:'Pa'},field:k};
   if(pairs.length){
    const pick=el('select',{id:`cad-structure-pair-${key}`,'aria-label':word('Pair in contact','접촉 쌍')});
    for(const p of pairs)pick.add(new Option(word(p.en,p.ko),p.value));
    pick.value=state.pair[key]??'';
    pick.onchange=()=>{if(pick.value)state.pair[key]=pick.value;else delete state.pair[key];show(k);};
    head.append(el('p',{className:'cad-result-controls cad-contact-pair'},el('label',{},word('Pair ','쌍 '),pick)));
   }
   if(!surface){dropMapViewer(state.viewers,key);if(partial)cadText(legend,NO_BODY_TEXT);
    host.replaceChildren(head,legend,...values?[values]:[],...choice?[choice]:[]);return;}
   const {TemperatureView3D}=await import('./workspace-model3d-results.mjs');
   const {canvas,viewer}=await keptMapViewer(state.viewers,key,()=>{
    const canvas=document.createElement('canvas');canvas.tabIndex=0;canvas.className='cad-structure-map-canvas';
    return {canvas,viewer:new TemperatureView3D(canvas,{})};});
   if(!ownsCentre('structure',key)||state.map[key]!==k)return;      // another result took the view while loading
   canvas.setAttribute('aria-label',word('Saved field of the run on the deformed shape','변형된 형상 위의 실행 장'));
   view.replaceChildren(canvas);
   const unit=surface.temperature_min.unit;
   const whole=partial&&!faces?structureSurface(record,k,shownScale(),index):null;
   const tail=whole?partialScaleText(shown,rangeText(whole.temperature_min,whole.temperature_max,unit).replace(' — ','–')):{en:'',ko:''};
   cadText(legend,{en:`Blue ${rangeText(surface.temperature_min,surface.temperature_max,unit).replace(' — ',' — Red ')}${tail.en}`,
    ko:`파랑 ${rangeText(surface.temperature_min,surface.temperature_max,unit).replace(' — ',' — 빨강 ')}${tail.ko}`});
   legend.dataset.unit=unit;
   const end=v=>unit==='Pa'?stressText(v.value):unit==='mm'?lengthMm(v.value):`${g(v.value)} ${unit}`,loText=end(surface.temperature_min),hiText=end(surface.temperature_max);
   // why the top colour is below the table's largest von Mises (the nodes average the tetrahedra around them)
   const peakNote=k==='von_mises'?nodalAverageText(record,partial?shown:null,surface.temperature_max.value):null;
   if(values&&peakNote)cadText(values,{en:`${valuesNote.en} ${peakNote.en}`,ko:`${valuesNote.ko} ${peakNote.ko}`});
   host.replaceChildren(head,colourBar({lo:surface.temperature_min.value,hi:surface.temperature_max.value,unit,title:mapName,word,loText,hiText}),
    legend,...values?[values]:[],...choice?[choice]:[],view);
   fitMapCanvas(canvas);
   // a pair whose first body is hidden draws no face: the shell alone
   viewer.setOverlay(faces?(overlay??{positions:new Float32Array(0),indices:new Uint32Array(0),pressure:new Float32Array(0),lo:0,hi:1,centre:[0,0,0],half:[0,0,0]}):null);
   viewer.load(surface);
   if(overlay&&state.pair[key])viewer.frameOverlay();
   canvas.dataset.contactFaces=faces?String(overlay?.indices.length/3||0):'';
  };
  choose.onchange=()=>{
   const k=choose.value;
   if(k){state.map[key]=k;claimCentre({kind:'structure',key,map:k});}else{releaseCentre('structure',key);dropMapViewer(state.viewers,key);}
   render();
  };
  scale.onchange=()=>{if(Number.isFinite(scale.valueAsNumber)&&scale.valueAsNumber>=0)state.scale[key]=scale.valueAsNumber;show(choose.value);};
  autoButton.onclick=()=>{delete state.scale[key];scale.value=String(auto);show(choose.value);};
  if(time)time.oninput=()=>{state.time[key]=time.valueAsNumber;show(choose.value);};
  words();
  box.append(el('p',{},el('label',{},word('Map ','지도 '),choose),' ',el('span',{className:'cad-study-map-where'},word('(drawn in the Graphics view)','(그래픽 보기에 그림)'))),
   ...time?[el('p',{className:'cad-structure-time'},el('label',{},word('Time ','시각 '),time),' ',timeLabel)]:[]);
  timeWords();
  // a closed run (a <details> host) draws its map when first opened
  if(!choose.value)dropMapViewer(state.viewers,key);else show(choose.value);
 }
 host.append(box);
 return box;
}
