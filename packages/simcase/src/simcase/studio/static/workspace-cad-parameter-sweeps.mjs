// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Parameter sweeps of a version 12 CAD document (cad_document_v12.md sections 5, 9 and 10), Studio's
// pure part: the parameters a sweep may vary and their current values and units, the values a user
// types or asks for (sorted, distinct, 2 to 16; even and logarithmic spacing rounded to six significant
// digits), a sweep's one line, and the rows and series of a cad-sweep-v1 record. The document edits and
// the point documents are track A's (addStudy, editStudy, cadSweepPoint).

export const SWEEP_MIN=2,SWEEP_MAX=16;
/** The dimension constraint kinds a sweep may vary (version 5 section 5). */
export const DIMENSION_KINDS=Object.freeze(['length','coordinate','distance','radius','diameter','angle']);
/** The numeric command fields a sweep may vary (section 5); pitch and turns of a helix path. */
export const FEATURE_KEYS=Object.freeze(['depth','angle','diameter','radius','distance','thickness','spacing','count','pitch','turns']);
const HELIX_KEYS=['pitch','turns'];
/** The material properties a sweep may vary: thermal conductivity, then those of versions 10 and 11. */
export const MATERIAL_KEYS=Object.freeze(['thermal_conductivity','density','specific_heat','electrical_conductivity','young_modulus','poisson_ratio','thermal_expansion']);
/** The value fields of each condition kind (version 6 section 6, version 10 and 11); a displacement's components where it has them. */
// not a mesh_size condition, whose size changes the mesh key (section 5)
const CONDITION_KEYS={fixed_temperature:['kelvin'],convection:['coefficient','ambient_kelvin'],heat_flux:['flux'],
 potential:['volts'],pressure:['pa'],force:['fx','fy','fz'],displacement:['dx','dy','dz']};
// the SI unit of a physical field (versions 6, 10 and 11 section 3); null for a length (the document unit)
const UNITS={thermal_conductivity:'W/(m·K)',density:'kg/m³',specific_heat:'J/(kg·K)',electrical_conductivity:'S/m',young_modulus:'Pa',
 poisson_ratio:'',thermal_expansion:'1/K',kelvin:'K',coefficient:'W/(m²·K)',ambient_kelvin:'K',flux:'W/m²',volts:'V',pa:'Pa',
 fx:'N',fy:'N',fz:'N',heat_source_density:'W/m³',angle:'°',count:'',turns:'',size:null,dx:null,dy:null,dz:null};

/** The unit of a parameter in a document of `unit`: a length in the document unit, an angle in degrees, a count none. */
export function parameterUnit(parameter,unit='mm',doc=null){
 if(parameter?.kind==='dimension'){
  const c=constraintOf(doc,parameter);
  return c?.kind==='angle'?'°':unit;
 }
 const u=UNITS[parameter?.key];
 return u===undefined||u===null?unit:u;
}
const constraintOf=(doc,p)=>(doc?.commands??[]).find(c=>c.op==='sketch'&&c.id===p.sketch)?.constraints?.find(x=>x.id===p.constraint)??null;

/** The current value of a parameter's field in a document, or null when it has none. */
export function parameterValue(doc,p){
 switch(p?.kind){
  case 'dimension':return num(constraintOf(doc,p)?.value);
  case 'feature':{const c=(doc?.commands??[]).find(x=>x.id===p.feature);return num(HELIX_KEYS.includes(p.key)?c?.path?.[p.key]:c?.[p.key]);}
  case 'material':return num((doc?.materials??[]).find(m=>m.id===p.material)?.[p.key]);
  case 'condition':return num((doc?.conditions??[]).find(c=>c.id===p.condition)?.[p.key]);
  case 'body':{const e=(doc?.bodies??[]).find(b=>b.body===p.body);return e?num(e[p.key]??0):null;}
  default:return null;
 }
}
const num=v=>Number.isFinite(v)?v:null;

/** A parameter's words, {en, ko}: "sketch1 · length", "extrude2 · depth", "mat4 (Copper) · electrical conductivity". */
const WORDS={depth:['depth','깊이'],angle:['angle','각도'],diameter:['diameter','지름'],radius:['radius','반지름'],distance:['distance','거리'],
 thickness:['thickness','두께'],spacing:['spacing','간격'],count:['count','개수'],pitch:['pitch','피치'],turns:['turns','회전 수'],
 thermal_conductivity:['thermal conductivity','열전도율'],density:['density','밀도'],specific_heat:['specific heat','비열'],
 electrical_conductivity:['electrical conductivity','전기 전도율'],young_modulus:["Young's modulus",'영률'],poisson_ratio:["Poisson's ratio",'푸아송 비'],
 thermal_expansion:['thermal expansion coefficient','열팽창 계수'],kelvin:['temperature','온도'],coefficient:['convection coefficient','대류 계수'],
 ambient_kelvin:['ambient temperature','주변 온도'],flux:['heat flux','열유속'],size:['mesh size','메시 크기'],volts:['potential','전위'],
 pa:['pressure','압력'],fx:['force x','힘 x'],fy:['force y','힘 y'],fz:['force z','힘 z'],dx:['displacement x','변위 x'],dy:['displacement y','변위 y'],
 dz:['displacement z','변위 z'],heat_source_density:['heat source density','열원 밀도']};
export function parameterText(doc,p){
 const w=WORDS[p?.key]??[String(p?.key??''),String(p?.key??'')];
 switch(p?.kind){
  case 'dimension':{const c=constraintOf(doc,p);return {en:`${p.sketch} · ${p.constraint}${c?` (${c.kind})`:''}`,ko:`${p.sketch} · ${p.constraint}${c?`(${c.kind})`:''}`};}
  case 'material':{const m=(doc?.materials??[]).find(x=>x.id===p.material),n=m?.name;return {en:`${p.material}${n?` (${n})`:''} · ${w[0]}`,ko:`${p.material}${n?`(${n})`:''} · ${w[1]}`};}
  case 'feature':case 'condition':return {en:`${p.feature??p.condition} · ${w[0]}`,ko:`${p.feature??p.condition} · ${w[1]}`};
  case 'body':return {en:`${p.body} · ${w[0]}`,ko:`${p.body} · ${w[1]}`};
  default:return {en:'',ko:''};
 }
}

/**
 * Every parameter of a document that a sweep may vary (section 5), in document order: dimensions per
 * sketch, then feature fields, materials, conditions and body entries. [{parameter, value}], value the
 * current one (null for a material property not set yet, which a sweep may still take).
 */
export function parameterChoices(doc){
 const out=[],push=parameter=>out.push({parameter,value:parameterValue(doc,parameter)});
 for(const c of doc?.commands??[])if(c.op==='sketch')for(const k of c.constraints??[])
  if(DIMENSION_KINDS.includes(k.kind)&&Number.isFinite(k.value))push({kind:'dimension',sketch:c.id,constraint:k.id});
 for(const c of doc?.commands??[])if(c.op!=='sketch')for(const key of FEATURE_KEYS)
  if(Number.isFinite(HELIX_KEYS.includes(key)?c.path?.[key]:c[key]))push({kind:'feature',feature:c.id,key});
 for(const m of doc?.materials??[])for(const key of MATERIAL_KEYS)push({kind:'material',material:m.id,key});
 for(const c of doc?.conditions??[])for(const key of CONDITION_KEYS[c.kind]??[])
  if(c.kind!=='displacement'||Object.hasOwn(c,key))push({kind:'condition',condition:c.id,key});
 for(const e of doc?.bodies??[])push({kind:'body',body:e.body,key:'heat_source_density'});
 return out;
}
/** A parameter as a stable string, for a select's value. */
export const parameterKey=p=>JSON.stringify(p);

/** A number rounded to six significant digits, as the helpers write it. */
export const six=x=>Number(Number(x).toPrecision(6));
/** n values evenly spaced from a to b, rounded to six significant digits. */
export function evenValues(a,b,n){
 if(!Number.isFinite(a)||!Number.isFinite(b)||!Number.isInteger(n)||n<SWEEP_MIN||n>SWEEP_MAX)return null;
 return Array.from({length:n},(_,k)=>six(k===n-1?b:a+(b-a)*k/(n-1)));
}
/** n values in geometric progression from a to b (both above 0), rounded to six significant digits. */
export function logValues(a,b,n){
 if(!(a>0)||!(b>0)||!Number.isInteger(n)||n<SWEEP_MIN||n>SWEEP_MAX)return null;
 return Array.from({length:n},(_,k)=>six(k===n-1?b:a*Math.pow(b/a,k/(n-1))));
}

/**
 * The values a user typed (numbers separated by commas, semicolons or spaces) as a sweep takes them
 * (section 5): {values, sorted, problem}. values are increasing; sorted says the order was changed;
 * problem ({en, ko}) names what is wrong: a word that is not a number, a repeated value, fewer than 2 or
 * more than 16 values. Rounded values that become equal count as repeated.
 */
export function readValues(text){
 const words=String(text??'').split(/[\s,;]+/).filter(Boolean),bad=words.find(w=>!Number.isFinite(Number(w)));
 if(bad!==undefined)return {values:null,sorted:false,problem:{en:`"${bad}" is not a number.`,ko:`"${bad}"은(는) 숫자가 아닙니다.`}};
 const typed=words.map(Number),values=[...typed].sort((x,y)=>x-y);
 const sorted=typed.some((v,i)=>v!==values[i]);
 const dup=values.find((v,i)=>i>0&&v===values[i-1]);
 if(dup!==undefined)return {values:null,sorted,problem:{en:`The value ${dup} is given twice; each value must differ.`,ko:`값 ${dup}이(가) 두 번 있습니다. 값은 서로 달라야 합니다.`}};
 if(values.length<SWEEP_MIN||values.length>SWEEP_MAX)return {values:null,sorted,problem:{en:`A sweep takes 2 to 16 values; ${values.length} ${values.length===1?'is':'are'} given.`,ko:`훑기 값은 2~16개여야 합니다. 지금은 ${values.length}개입니다.`}};
 return {values,sorted,problem:null};
}
/** Values as the editor shows them: "10, 20, 40, 80". */
export const valuesText=values=>(values??[]).map(v=>String(v)).join(', ');

/** A sweep's one line, {en, ko}: "Length sweep · Sweep of Resistance · sketch1 · length (length) over 10, 20, 40, 80 mm". */
export function sweepText(s,doc){
 const base=s.study?(doc?.studies??[]).find(x=>x.id===s.study):null,bn=s.study?(base?.name??s.study):null;
 const p=parameterText(doc,s.parameter),u=parameterUnit(s.parameter,doc?.unit,doc),vals=valuesText(s.values);
 return {en:`${s.name} · Sweep of ${bn??'the steady heat'} · ${p.en} over ${vals}${u?` ${u}`:''}`,
  ko:`${s.name} · ${bn??'정상 열'} 훑기 · ${p.ko}: ${vals}${u?` ${u}`:''}`};
}

// ---- a sweep record (section 10) ------------------------------------------------------------------------

/** The rows of a cad-sweep-v1 record: [{index, value, status, code, path, params, mesh_key, nodes, tetrahedra, summary: Map}]. */
export function sweepRows(record){
 return (record?.values?.points??[]).map((p,index)=>({index,value:p.value,status:p.status,code:p.code??null,path:p.path??null,params:p.params??null,
  mesh_key:p.mesh_key??null,nodes:p.mesh?.nodes??null,tetrahedra:p.mesh?.tetrahedra??null,summary:new Map(p.summary??[])}));
}
/** Every summary name that any point has, in first-seen order (the CSV's columns, section 10). */
export function sweepNames(record){
 const seen=new Set();
 for(const p of record?.values?.points??[])for(const [n] of p.summary??[])seen.add(n);
 return [...seen];
}
/** One summary name over the parameter: [[value, number or null]], null at a point without it (refused, cancelled). */
export const sweepSeries=(record,name)=>sweepRows(record).map(r=>[r.value,r.summary.has(name)?r.summary.get(name):null]);
/** How many points of each status: {done, refused, cancelled}. */
export function sweepCounts(record){
 const out={done:0,refused:0,cancelled:0};
 for(const r of sweepRows(record))if(Object.hasOwn(out,r.status))out[r.status]++;
 return out;
}
/** Whether the points share one mesh (a material, condition or body sweep meshes once). */
export const sameMesh=record=>new Set(sweepRows(record).filter(r=>r.status==='done').map(r=>r.mesh_key)).size<=1;
