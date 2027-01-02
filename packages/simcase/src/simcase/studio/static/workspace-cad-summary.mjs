// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The summary of a CAD run record, the comparison of two records, the tables of a record and the
// sweep record (docs/packages/simcase/cad_document_v12.md sections 9 and 10). These functions are the
// reference the server's Python twins are tested against: the same records give the same summary and
// the same bytes.
import {validateCadDocument,conditionCategory,CadDocumentError,CAD_SUPPORT_KINDS,CAD_THERMAL_KINDS} from './workspace-cad-schema.mjs';
import {isCadDocument} from './workspace-cad-document.mjs';
import {CAD_STUDY_VERSIONS,CAD_HEAT_V3_VERSIONS,cadResultName,cadMeasuredFactors,cadMeasuredReuse,withoutUnconfirmed} from './workspace-cad-heat-record.mjs';

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const exactly=(o,keys)=>isObject(o)&&Object.keys(o).length===keys.length&&keys.every(k=>Object.hasOwn(o,k));
const last=x=>Array.isArray(x)?x.at(-1):x;
/** -0 is written as 0 (section 10). */
const plain=x=>x===0?0:x;
const max=list=>list.reduce((a,b)=>b>a?b:a);
const min=list=>list.reduce((a,b)=>b<a?b:a);

/** The heat part: whole-model extremes, thermal conditions in document order, contact tags and bodies
 * in the record's key order, the balance; the last entry of a transient list. */
function heatPart(v,doc){
 const out=[],bodies=Object.keys(v.bodies);
 out.push(['maximum_k',max(bodies.map(b=>last(v.bodies[b].maximum_k)))],['minimum_k',min(bodies.map(b=>last(v.bodies[b].minimum_k)))]);
 for(const c of doc.conditions)if(CAD_THERMAL_KINDS.includes(c.kind)&&Object.hasOwn(v.conditions_w,c.id))out.push([`conditions_w/${c.id}`,last(v.conditions_w[c.id])]);
 for(const [tag,x] of Object.entries(v.interfaces))out.push([`interfaces_w/${tag}`,last(x.w)]);
 for(const b of bodies)out.push([`bodies/${b}/minimum_k`,last(v.bodies[b].minimum_k)],[`bodies/${b}/maximum_k`,last(v.bodies[b].maximum_k)]);
 out.push(['balance_w',last(v.balance_w)]);
 return out;
}
/** The electric part: the resistance of a two-electrode study, the power, the potential conditions in
 * document order, contact tags and conducting bodies in the record's key order. */
function electricPart(v,doc){
 const out=[],potentials=doc.conditions.filter(c=>conditionCategory(c.kind)==='electric');
 if(potentials.length===2&&potentials[0].volts!==potentials[1].volts)
  out.push(['resistance_ohm',(potentials[0].volts-potentials[1].volts)/v.conditions[potentials[0].id].a]);
 out.push(['power_w',v.power_w]);
 for(const c of potentials)if(Object.hasOwn(v.conditions,c.id))out.push([`conditions_a/${c.id}`,v.conditions[c.id].a]);
 for(const [tag,x] of Object.entries(v.interfaces))out.push([`interfaces_a/${tag}`,x.a]);
 for(const b of Object.keys(v.bodies))out.push([`bodies/${b}/minimum_v`,v.bodies[b].minimum_v],[`bodies/${b}/maximum_v`,v.bodies[b].maximum_v]);
 return out;
}
/** The structure part: whole-model maxima, supports and loads in document order, overlaps and bodies
 * in the record's key order, the load work. */
function structurePart(v,doc){
 const out=[],bodies=Object.keys(v.bodies);
 out.push(['max_displacement_mm',max(bodies.map(b=>v.bodies[b].max_displacement_mm))],['max_von_mises_pa',max(bodies.map(b=>v.bodies[b].max_von_mises_pa))]);
 for(const c of doc.conditions)if(CAD_SUPPORT_KINDS.includes(c.kind)&&Object.hasOwn(v.reactions_n,c.id)){
  const [x,y,z]=v.reactions_n[c.id];
  out.push([`reactions_n/${c.id}/x`,x],[`reactions_n/${c.id}/y`,y],[`reactions_n/${c.id}/z`,z],[`reactions_n/${c.id}/magnitude`,Math.sqrt(x*x+y*y+z*z)]);
 }
 for(const c of doc.conditions)if(Object.hasOwn(v.loads_n,c.id)){
  const [x,y,z]=v.loads_n[c.id];
  out.push([`loads_n/${c.id}/x`,x],[`loads_n/${c.id}/y`,y],[`loads_n/${c.id}/z`,z]);
 }
 for(const [tag,x] of Object.entries(v.overlaps))out.push([`overlaps_mm/${tag}`,x.max_overlap_mm]);
 // version 17 section 11.8: each pair in contact that touches, after the overlaps
 for(const [tag,x] of Object.entries(v.contacts??{}))for(const k of ['normal_force_n','area_mm2','max_pressure_pa','max_gap_mm'])out.push([`contacts/${tag}/${k}`,x[k]]);
 for(const b of bodies)for(const k of ['max_displacement_mm','max_von_mises_pa','min_principal_pa','max_principal_pa'])out.push([`bodies/${b}/${k}`,v.bodies[b][k]]);
 out.push(['load_work_j',v.load_work_j]);
 return out;
}

/** The coupled iterations (version 14 section 10): the count of a steady run, the largest per-interval
 * count of a transient one. */
const couplingPart=c=>c?[['coupling/iterations',Array.isArray(c.iterations)?max(c.iterations):c.iterations]]:[];
/** The thermal strain extremes of a cad-structural-v3 structure part (version 14 section 10). */
const strainPart=v=>Object.hasOwn(v,'thermal_strain_min')?[['thermal_strain_min',v.thermal_strain_min],['thermal_strain_max',v.thermal_strain_max]]:[];

/** Version 16 section 22, last: for a record's `flat_maxima`, the largest von Mises stress without the near-flat elements of
 * the noted bodies, of the whole model when its own largest is a noted body's, then of each one. */
function flatPart(noted,v){
 if(!noted)return [];
 const key='max_von_mises_without_flat_pa',bodies=Object.keys(noted.bodies),without=bodies.filter(b=>Object.hasOwn(noted.bodies[b],key));
 const all=Object.keys(v.bodies),out=[];
 // a noted body with no other element has no such value, and then the whole model has none either
 if(without.length===bodies.length){
  const whole=max(all.map(b=>Object.hasOwn(noted.bodies,b)?noted.bodies[b][key]:v.bodies[b].max_von_mises_pa));
  if(whole<max(all.map(b=>v.bodies[b].max_von_mises_pa)))out.push([key,whole]);
 }
 return [...out,...without.map(b=>[`bodies/${b}/${key}`,noted.bodies[b][key]])];
}

/**
 * The summary of a run record (section 10): [name, value] pairs in the contract's order. Takes the
 * records of versions 6 to 13 (`cad-steady-heat-v4`, `cad-transient-heat-v2`, `cad-electric-v2`,
 * `cad-joule-v2`, `cad-structural-v2`, and the earlier names they replaced, version 13 section 10) and the
 * coupled records of version 14 (`cad-joule-v3`, `cad-structural-v3`), which add `coupling/iterations`
 * after the heat part and the thermal strain extremes after the structure part; the record is assumed to
 * have been read by its reader.
 */
export function cadRecordSummary(record){
 const v=record.values,doc=record.document;
 let out;
 switch(cadResultName(record.result)){
  case 'cad-steady-heat-v4':case 'cad-transient-heat-v2':out=heatPart(v,doc);break;
  case 'cad-electric-v2':out=electricPart(v,doc);break;
  case 'cad-joule-v2':case 'cad-joule-v3':out=[...electricPart(v.electric,doc),...heatPart(v.heat,doc),...couplingPart(v.coupling)];break;
  case 'cad-structural-v2':case 'cad-structural-v3':
   out=Object.hasOwn(v,'structure')?[...(v.electric?electricPart(v.electric,doc):[]),...heatPart(v.heat,doc),...couplingPart(v.coupling),
    ...structurePart(v.structure,doc),...strainPart(v.structure)]
    :structurePart(v,doc);
   out=[...out,...flatPart(record.flat_maxima,v.structure??v)];
   break;
  // version 17 section 4: each frequency by its place in the list, then the mass
  case 'cad-modes-v1':out=[...v.modes.map((m,i)=>[`mode_${i+1}_hz`,m.frequency_hz]),['mass_kg',v.mass_kg]];break;
  // version 17 section 17.7: each factor by its place in the list, then the stress at the first
  case 'cad-buckling-v1':out=[...v.factors.map((f,i)=>[`factor_${i+1}`,f.load_factor]),['stress_at_factor_1_pa',v.factors[0].stress_at_factor_pa]];break;
  default:throw new CadDocumentError('CAD_COMPARE','',`No summary for ${JSON.stringify(record.result)}.`,{reason:'kind'});
 }
 // version 17 section 13: the share of an electrode's current that goes over a contact without an area
 if(record.contacts_without_area)out=[...out,['contact_without_area_share',record.contacts_without_area.share]];
 // version 16 section 15.5: the study's element_order first, when the document gives it
 const study=(doc?.studies??[]).find(s=>s&&s.id===record.study);
 if(study&&Object.hasOwn(study,'element_order'))out=[['element_order',study.element_order],...out];
 // version 16 section 28.4: a steady heat run at order 2 (no study), from its record's mesh
 else if(record.study==null&&record.mesh?.element_order===2)out=[['element_order',2],...out];
 return out.map(([name,value])=>[name,plain(value)]);
}

/** The units of the quantity parts of summary names (section 10). */
const UNITS=[['_mm2','mm²'],['_hz','Hz'],['_kg','kg'],['_ohm','Ω'],['_mm','mm'],['_pa','Pa'],['_k','K'],['_w','W'],['_a','A'],['_v','V'],['_n','N'],['_j','J']];
/**
 * The unit of a summary name: that of its quantity part, the third part of `bodies/<body>/<quantity>`
 * and the first part otherwise (`reactions_n/<support>/x` is in N). Null for a name without one.
 */
export function cadSummaryUnit(name){
 // version 17 section 11.8: contacts/<tag>/<quantity> names its quantity third, as bodies/<body>/<quantity> does
 const parts=String(name).split('/'),quantity=parts[0]==='bodies'||parts[0]==='contacts'?parts[2]??'':parts[0];
 return UNITS.find(([suffix])=>quantity.endsWith(suffix))?.[1]??null;
}

/** The study kind a record runs: its document's study, or the steady heat run. */
const studyKind=r=>r.study===undefined?'steady_heat':r.document.studies.find(x=>x.id===r.study)?.kind??null;
/** The field arrays a comparison takes the difference of (the mesh arrays are compared, not differenced). */
const FIELD_ARRAYS=['temperature_k','potential_v','current_density_a_m2','displacement_m','von_mises_pa','principal_stress_pa'];
function packed(text){
 const bin=atob(text),bytes=new Uint8Array(bin.length);
 for(let i=0;i<bin.length;i++)bytes[i]=bin.charCodeAt(i);
 return new Float64Array(bytes.buffer);
}
const subtract=(a,b)=>{const x=packed(a),y=packed(b);return x.length===y.length?y.map((v,i)=>v-x[i]):null;};

/**
 * Compare two records of the same study (section 9): `{summary}` with one {name, a, b, difference} per
 * name in either summary (in a's order, then b's new names), `difference` b − a when both have the name
 * and null otherwise; with `fields`, also `{fields}`: per field array present in both, the differences
 * b − a (a Float64Array, or one per saved time). Refused with CAD_COMPARE and params.reason `kind`
 * (another result type, study kind or sweep parameter), `maps` (a record without maps) or `mesh` (another
 * mesh key, or other nodes or tetrahedra, or other `meshes`: version 15 section 10 compares runs with equal
 * `meshes` and treats a different `meshes` as a different mesh, each entry's parts and mesh key; a record
 * without `meshes`, a run on one mesh, has none).
 */
/** A record's meshes as version 15 section 10 compares them: each entry's parts and mesh key, in order; none
 * for a run on one mesh. */
const meshesOf=r=>(Array.isArray(r.meshes)?r.meshes:[]).map(m=>[m.parts,m.mesh_key]);
export function compareCadRecords(a,b,{fields=false}={}){
 const refuse=(reason,message)=>{throw new CadDocumentError('CAD_COMPARE','',message,{reason});};
 // a record of an earlier result name compares as one of its new name (version 13 section 10)
 const kind=r=>cadResultName(r.result),sweep=r=>kind(r)==='cad-sweep-v2';
 if(kind(a)!==kind(b)||studyKind(a)!==studyKind(b))refuse('kind','These runs are of different kinds and cannot be compared.');
 if(sweep(a)&&JSON.stringify(a.values.parameter)!==JSON.stringify(b.values.parameter))
  refuse('kind','These sweeps vary different parameters.');
 const of=r=>sweep(r)?[]:cadRecordSummary(r);
 const sa=new Map(of(a)),sb=new Map(of(b)),names=[...sa.keys(),...[...sb.keys()].filter(k=>!sa.has(k))];
 const summary=names.map(name=>{
  const x=sa.has(name)?sa.get(name):null,y=sb.has(name)?sb.get(name):null;
  return {name,a:x,b:y,difference:x!==null&&y!==null?plain(y-x):null};
 });
 if(!fields)return {summary};
 if(a.maps!=='kept'||b.maps!=='kept')refuse('maps','A run without saved fields has no field to compare.');
 if(a.mesh_key!==b.mesh_key||a.field.nodes_m!==b.field.nodes_m||a.field.tetrahedra!==b.field.tetrahedra
  ||JSON.stringify(meshesOf(a))!==JSON.stringify(meshesOf(b)))
  refuse('mesh','These runs have different meshes; only their summaries compare.');
 const out={};
 for(const key of FIELD_ARRAYS){
  const x=a.field[key],y=b.field[key];
  if(x===undefined||y===undefined)continue;
  if(Array.isArray(x)||Array.isArray(y)){
   if(Array.isArray(x)&&Array.isArray(y)&&x.length===y.length)out[key]=x.map((t,i)=>subtract(t,y[i]));
  }else out[key]=subtract(x,y);
 }
 return {summary,fields:out};
}

// ---- tables ---------------------------------------------------------------------------------------
/** A number as ECMAScript's Number::toString writes it, -0 as 0 (section 10). */
const number=x=>String(plain(x));
/** A cell, quoted as RFC 4180 asks when it holds a comma, a quote or a line break. */
const cell=x=>{const s=x===null||x===undefined?'':typeof x==='number'?number(x):String(x);return /[",\r\n]/.test(s)?`"${s.replaceAll('"','""')}"`:s;};
const table=rows=>rows.map(r=>r.map(cell).join(',')+'\n').join('');

/** A record's summary as CSV: the columns name,value (section 10). */
export const cadSummaryCsv=record=>table([['name','value'],...cadRecordSummary(record)]);

/** A sweep record's points as CSV: value, status, code, then every summary name in first-seen order. */
export function cadSweepCsv(record){
 const points=record.values.points,names=[];
 for(const p of points)for(const [name] of p.summary??[])if(!names.includes(name))names.push(name);
 return table([['value','status','code',...names],...points.map(p=>{
  const values=new Map(p.summary??[]);
  return [p.value,p.status,p.status==='refused'?p.code:null,...names.map(n=>values.has(n)?values.get(n):null)];
 })]);
}

/** The transient heat part of a record, or null. */
const transientHeat=r=>{const v=r.values,h=v.heat??v;return Array.isArray(h?.times_s)?h:null;};
/**
 * A transient heat part as CSV (section 10): time_s, the rate of each thermal condition over the interval
 * that ends at the row's time (empty in the first row), and each body's minimum, maximum and stored heat.
 */
export function cadTimeSeriesCsv(record){
 const h=transientHeat(record);
 if(!h)throw new CadDocumentError('CAD_EXPORT','',"This run has no time series.",{reason:'maps'});
 const conditions=record.document.conditions.filter(c=>CAD_THERMAL_KINDS.includes(c.kind)&&Object.hasOwn(h.conditions_w,c.id));
 const bodies=Object.keys(h.bodies);
 const header=['time_s',...conditions.map(c=>`conditions_w/${c.id}`),...bodies.flatMap(b=>[`bodies/${b}/minimum_k`,`bodies/${b}/maximum_k`,`bodies/${b}/stored_j`])];
 return table([header,...h.times_s.map((t,k)=>[t,...conditions.map(c=>k?h.conditions_w[c.id][k-1]:null),
  ...bodies.flatMap(b=>[h.bodies[b].minimum_k[k],h.bodies[b].maximum_k[k],h.bodies[b].stored_j[k]])])]);
}

// ---- the sweep record -----------------------------------------------------------------------------
const POINT_KEYS={done:['value','status','mesh_key','mesh','summary'],refused:['value','status','code','path','params'],cancelled:['value','status']};
// a sweep's own measured has no reuse; each point's may (stage 7d-2 section 5)
const isMeasured=(m,points)=>exactly(m,['elapsed_s','phases','max_rss_mb',...(isObject(m)&&Object.hasOwn(m,'factors')?['factors']:[]),
  ...(!points&&isObject(m)&&Object.hasOwn(m,'reuse')?['reuse']:[]),...(points?['points']:[])])
 &&(!Object.hasOwn(m,'factors')||cadMeasuredFactors(m.factors))&&(!Object.hasOwn(m,'reuse')||cadMeasuredReuse(m.reuse))&&Number.isFinite(m.elapsed_s)&&m.elapsed_s>=0&&(m.max_rss_mb===null||(Number.isFinite(m.max_rss_mb)&&m.max_rss_mb>=0))
 &&isObject(m.phases)&&Object.entries(m.phases).every(([k,x])=>['mesh','electric','heat','structure'].includes(k)&&Number.isFinite(x)&&x>=0)
 &&(!points||(Array.isArray(m.points)&&m.points.every(x=>isMeasured(x,false))));
/**
 * A cad-sweep-v2 record, or one of the earlier name cad-sweep-v1 in the same shape (version 13 section 10,
 * version 12 section 10): exactly its fields; a valid version 12 or 13 document holding the sweep;
 * the settings and the versions of the base study's records; the parameter as the sweep writes it and one
 * point per value, in order, each done (a mesh key, the mesh's counts and a summary of named finite
 * numbers), refused (a CAD_ code, a path or null, params or null) or cancelled; cancelled points come
 * last and at least one point is not; an optional well-formed `measured` with one entry per point, and an
 * optional `unconfirmed_contacts` (cad_stage7c.md section 1.6).
 */
export function isCadSweepRecord(r){
 // stage 7c section 1.6: an optional `unconfirmed_contacts` after `versions`, not part of what it means
 r=withoutUnconfirmed(r);
 if(!isObject(r)||cadResultName(r.result)!=='cad-sweep-v2')return false;
 if(Object.hasOwn(r,'measured')){if(!isMeasured(r.measured,true)||r.measured.points.length!==r.values?.points?.length)return false;}
 const keys=['result','run','document','study','settings','versions','values',...(Object.hasOwn(r,'measured')?['measured']:[])];
 if(!exactly(r,keys)||typeof r.run!=='string'||!r.run)return false;
 const d=r.document;
 if(!isCadDocument(d)||![12,13,14,15,16,17].includes(d.version))return false;
 try{validateCadDocument(d,d.version);}catch{return false;}
 const sweep=d.studies.find(x=>x.id===r.study);
 if(!sweep||sweep.kind!=='sweep')return false;
 const s=r.settings;
 if(!exactly(s,Object.hasOwn(s??{},'curve_tolerance_mm')?['h_mm','curve_tolerance_mm']:['h_mm'])||!(s.h_mm>0)
    ||(Object.hasOwn(s,'curve_tolerance_mm')&&!(s.curve_tolerance_mm>0&&s.curve_tolerance_mm<=s.h_mm)))return false;
 const ver=r.versions,base=sweep.study===undefined?null:d.studies.find(x=>x.id===sweep.study);
 const versions=base?CAD_STUDY_VERSIONS:CAD_HEAT_V3_VERSIONS;
 if(!exactly(ver,versions)||!Object.values(ver).every(x=>typeof x==='string'||Number.isSafeInteger(x)))return false;
 const v=r.values;
 if(!exactly(v,['parameter','points'])||JSON.stringify(v.parameter)!==JSON.stringify(sweep.parameter))return false;
 if(!Array.isArray(v.points)||v.points.length!==sweep.values.length)return false;
 let cancelled=false;
 const ok=v.points.every((p,k)=>{
  if(!isObject(p)||!Object.hasOwn(POINT_KEYS,p.status)||!exactly(p,POINT_KEYS[p.status])||p.value!==sweep.values[k])return false;
  if(cancelled&&p.status!=='cancelled')return false;
  if(p.status==='cancelled'){cancelled=true;return true;}
  if(p.status==='refused')return typeof p.code==='string'&&/^CAD_[A-Z_]+$/.test(p.code)&&(p.path===null||typeof p.path==='string')
   &&(p.params===null||isObject(p.params));
  const names=new Set();
  return typeof p.mesh_key==='string'&&/^[0-9a-f]{64}$/.test(p.mesh_key)&&exactly(p.mesh,['nodes','tetrahedra'])
   &&[p.mesh.nodes,p.mesh.tetrahedra].every(x=>Number.isSafeInteger(x)&&x>0)&&Array.isArray(p.summary)
   &&p.summary.every(e=>Array.isArray(e)&&e.length===2&&typeof e[0]==='string'&&!names.has(e[0])&&names.add(e[0])&&Number.isFinite(e[1])&&!Object.is(e[1],-0));
 });
 return ok&&v.points.some(p=>p.status!=='cancelled');
}
