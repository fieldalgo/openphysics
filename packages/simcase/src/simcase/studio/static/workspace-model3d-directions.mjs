// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Values along the material axes on the 3D page: the axes of each region (physics.<name>.material_axes), the
// orthotropic record of a material (E, ν, G, α, three values each) and three values given at once (a conductivity or a
// diffusion coefficient). One module for the Structure, Solid mechanics, Swelling stress, Moisture and Heat pages.
//   - Pure functions of the document: each edit is a new document, one Undo step, and changes its own keys only.
//   - A setter refuses a value the document reader refuses before the document changes. What several values decide
//     together (the limit of a Poisson ratio) stays the reader's, whose words the page shows.
//   - A material made orthotropic is the same material: three equal values and G = E / (2 (1 + ν)). One made isotropic
//     again has no elastic values: the page does not choose one of three.
import {writtenNumber} from './workspace-number.mjs';
import {unitsOf} from './workspace-units.mjs';

export const STRINGS=Object.freeze({
 en:Object.freeze({
  axes:'Material axes',axes_note:'Values given three at a time follow the material axes 1, 2, 3. A region without an entry has them along x, y, z. One entry turns every such value of its region.',
  region:'Region',turn:'Turned about z by (degrees)',set_turn:'Turn about z',axis_1:'Axis 1 (x, y, z)',axis_2:'Axis 2 (x, y, z)',set_axes:'Set axes',remove:'Delete',
  third:'Axis 3 is axis 1 × axis 2.',turned:'turned {angle}° about z',
  orthotropic:'orthotropic (different values along the material axes)',
  youngs_modulus:'E1, E2, E3',poisson_ratio:'ν12, ν13, ν23',shear_modulus:'G12, G13, G23',linear_expansion_coefficient:'thermal expansion α1, α2, α3',
  isotropic_note:'{name} is isotropic now; its orthotropic values were removed. Give it E and ν; Undo restores them.',
  one_or_three:'one value, or three along the material axes',
  unread:'This physics reads no orthotropic values: make {name} isotropic.',
 }),
 ko:Object.freeze({
  axes:'재료 축',axes_note:'셋씩 준 값은 재료 축 1, 2, 3을 따릅니다. 축을 주지 않은 영역은 x, y, z를 따릅니다. 한 항목이 그 영역의 이런 값을 모두 돌립니다.',
  region:'영역',turn:'z축 둘레로 돌린 각도 (도)',set_turn:'z축 둘레로 돌리기',axis_1:'축 1 (x, y, z)',axis_2:'축 2 (x, y, z)',set_axes:'축 설정',remove:'삭제',
  third:'축 3은 축 1 × 축 2입니다.',turned:'z축 둘레로 {angle}°',
  orthotropic:'직교이방성 (재료 축마다 값이 다름)',
  youngs_modulus:'E1, E2, E3 (영률)',poisson_ratio:'ν12, ν13, ν23 (푸아송비)',shear_modulus:'G12, G13, G23 (전단 탄성 계수)',linear_expansion_coefficient:'열팽창 계수 α1, α2, α3',
  isotropic_note:'{name}은(는) 이제 등방성입니다. 직교이방성 값을 지웠습니다. E와 ν를 주세요. 실행 취소로 되돌립니다.',
  one_or_three:'값 하나, 또는 재료 축을 따른 값 셋',
  unread:'이 물리는 직교이방성 값을 읽지 않습니다. {name}을(를) 등방성으로 바꾸세요.',
 })});
const W=STRINGS.en,MOISTURE='moisture.transient3d',HYGROTHERMAL='mechanics.hygrothermal3d';
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const empty=raw=>String(raw??'').trim()==='';
const keyOf=doc=>{const p=doc?.physics,keys=isObject(p)?Object.keys(p).filter(k=>isObject(p[k])):[];return keys.length===1?keys[0]:null;};
const entryOf=doc=>doc?.physics?.[keyOf(doc)]??null;

/** The kinds that read a material's orthotropic record. */
export const RECORD_KINDS=Object.freeze(['mechanics.elasticity3d','mechanics.thermoelastic3d',HYGROTHERMAL]);
/** The kinds that read a thermal conductivity of three values. */
export const CONDUCTIVITY_KINDS=Object.freeze(['thermal.steady3d','thermal.transient3d','mechanics.thermoelastic3d']);
const DIFFUSION_KINDS=[MOISTURE,HYGROTHERMAL];
/** Whether the kind `type` reads a value of `material` along the material axes. */
const turns=(type,m)=>isObject(m)&&(RECORD_KINDS.includes(type)&&isObject(m.orthotropic)||
 CONDUCTIVITY_KINDS.includes(type)&&Array.isArray(m.thermal_conductivity)||DIFFUSION_KINDS.includes(type)&&Array.isArray(m.diffusion_coefficient));
/** The regions whose axes mean something: `regions` are the check's ({name, material}). */
export const turnableRegions=(doc,regions=[])=>regions.filter(r=>!r.void&&turns(entryOf(doc)?.type,doc.materials?.[r.material])).map(r=>r.name);

// ---- three values at once ---------------------------------------------------------------------------

const NUMBER=String.raw`[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?`;
const QNUM=new RegExp(String.raw`^\s*(${NUMBER})\s*(\S.*)?$`);
/** Three values from "a, b, c unit", each read by `one`; a value without a unit takes the next one given. */
export function threeValues(raw,one,words){
 const parts=String(raw).split(',').map(s=>s.trim());
 if(parts.length!==3||parts.some(p=>!p))fail(words);
 let unit='';
 return parts.reverse().map(p=>{const found=QNUM.exec(p)?.[2];if(found)unit=found;return one(found||!unit?p:`${p} ${unit}`);}).reverse();
}
/** A document's value as a field shows it. */
export const shownValue=v=>v===undefined||v===null?'':Array.isArray(v)?v.join(', '):String(v);

// ---- the orthotropic record -------------------------------------------------------------------------

const MODULI=Object.keys(unitsOf(['youngs_modulus','shear_modulus'],['Pa','kPa','MPa','GPa']));
const SPECS=Object.freeze({
 youngs_modulus:{units:MODULI,what:"Young's moduli E1, E2, E3",example:'140, 10, 10 GPa',positive:true},
 poisson_ratio:{what:'the Poisson ratios ν12, ν13, ν23',example:'0.3, 0.3, 0.45'},
 shear_modulus:{units:MODULI,what:'the shear moduli G12, G13, G23',example:'5, 5, 3.4 GPa',positive:true},
 linear_expansion_coefficient:{units:Object.keys(unitsOf(['linear_expansion_coefficient'],['1/K','ppm/K'])),what:'the expansion coefficients α1, α2, α3',example:'0.5, 30, 30 ppm/K'}});
export const RECORD_KEYS=Object.freeze(Object.keys(SPECS));
function material(out,name){
 if(!isObject(out.materials?.[name]))fail(`No material ${name}.`);
 return out.materials[name];
}
const readsRecord=doc=>{if(!RECORD_KINDS.includes(entryOf(doc)?.type))fail('Orthotropic values belong to Structure, Solid mechanics and Swelling stress.');};
/** Three values of a material's record; empty removes the expansion, which only a temperature change needs. */
export function setRecordValue(doc,name,key,raw){
 const spec=SPECS[key];if(!spec)fail(`Not a value of an orthotropic material: ${key}.`);
 readsRecord(doc);
 const out=copy(doc),m=material(out,name);if(!isObject(m.orthotropic))fail(`${name} is isotropic.`);
 if(empty(raw)&&key==='linear_expansion_coefficient'){delete m.orthotropic[key];return out;}
 const words=`Enter ${spec.what} as three values, such as ${spec.example}.`;
 m.orthotropic[key]=threeValues(raw,text=>{
  const q=QNUM.exec(text);if(!q||!Number.isFinite(Number(q[1])))fail(words);
  if(!spec.units){if(q[2]!==undefined)fail(words);return Number(q[1]);}
  const unit=q[2]?.trim();if(unit===undefined)fail(`Give ${spec.what} their unit (${spec.units.join(', ')}), such as ${spec.example}.`);
  if(!spec.units.includes(unit))fail(`${unit} is not a unit of ${spec.what} (${spec.units.join(', ')}).`);
  if(spec.positive&&!(Number(q[1])>0))fail(`Enter ${spec.what} above zero.`);
  return `${writtenNumber(q[1])} ${unit}`;
 },words);
 return out;
}
/** Make a material orthotropic (the same material: three equal values and its G) or isotropic: {doc, notice}. */
export function setOrthotropic(doc,name,on){
 const out=copy(doc),m=material(out,name);
 if(!on){
  if(m.orthotropic===undefined)return {doc,notice:null};
  delete m.orthotropic;return {doc:out,notice:W.isotropic_note.replace('{name}',name)};
 }
 if(isObject(m.orthotropic))return {doc,notice:null};
 readsRecord(doc);
 const e=QNUM.exec(String(m.youngs_modulus??'')),nu=m.poisson_ratio,unit=e?.[2]?.trim();
 if(!e||!MODULI.includes(unit)||!(Number(e[1])>0)||typeof nu!=='number'||!(nu>-1&&nu<0.5))fail(`Give ${name} its E and ν first; the orthotropic values start from them.`);
 const same=v=>[v,v,v],alpha=m.linear_expansion_coefficient;
 m.orthotropic={youngs_modulus:same(m.youngs_modulus),poisson_ratio:same(nu),shear_modulus:same(`${Number(e[1])/(2*(1+nu))} ${unit}`),
  ...(alpha===undefined?{}:{linear_expansion_coefficient:same(alpha)})};
 for(const k of ['youngs_modulus','poisson_ratio','linear_expansion_coefficient'])delete m[k];
 return {doc:out,notice:null};
}

// ---- the axes ---------------------------------------------------------------------------------------

const PERPENDICULAR=1e-9;                                      // the reader's largest |cosine| between the two axes
const QUARTERS=[[1,0],[0,1],[-1,0],[0,-1]];
/** Axes 1 and 2 turned by `degrees` about z, counterclockwise seen from +z: a multiple of 90 gives exact directions. */
export function axesFromAngle(degrees){
 const d=((degrees%360)+360)%360,[c,s]=d%90===0?QUARTERS[d/90]:[Math.cos(d*Math.PI/180),Math.sin(d*Math.PI/180)];
 return {axis_1:[c,s,0],axis_2:[s===0?0:-s,c,0]};
}
/** The angle about z that gives these axes, or null when they are turned another way. */
export function angleOf(axes){
 const [a,b]=[axes?.axis_1,axes?.axis_2];
 if(![a,b].every(v=>Array.isArray(v)&&v.length===3&&v.every(x=>typeof x==='number'))||a[2]!==0||b[2]!==0||!(a[0]*b[1]-a[1]*b[0]>0))return null;
 return Number((Math.atan2(a[1],a[0])*180/Math.PI).toPrecision(9))+0;
}
/** The directions of a region's axes 1 and 2, to six digits. */
export function axesWords(axes){
 const short=v=>(Array.isArray(v)?v:[]).map(x=>typeof x==='number'?String(Number(x.toPrecision(6))):String(x)).join(', ');
 return `1 (${short(axes?.axis_1)}), 2 (${short(axes?.axis_2)})`;
}
/** The same as an angle about z where it is one. */
const turnWords=axes=>{const angle=angleOf(axes);return angle===null?axesWords(axes):W.turned.replace('{angle}',String(angle));};
function direction(raw,what){
 const parts=(Array.isArray(raw)?raw.map(String):String(raw??'').split(',')).map(s=>s.trim());
 if(parts.length!==3||parts.some(p=>!new RegExp(`^${NUMBER}$`).test(p)||!Number.isFinite(Number(p))))fail(`Enter ${what} as three numbers x, y, z, such as 0, 1, 0.`);
 const v=parts.map(Number);if(!v.some(x=>x!==0))fail(`${what[0].toUpperCase()}${what.slice(1)} must not be 0, 0, 0.`);
 return v;
}
function withAxes(doc,region,axes){
 const name=String(region??'').trim();if(!name)fail('Choose a region.');
 const type=entryOf(doc)?.type;
 if(![...RECORD_KINDS,...CONDUCTIVITY_KINDS,...DIFFUSION_KINDS].includes(type))fail('This physics has no material axes.');
 const out=copy(doc),e=out.physics[keyOf(out)];
 if(!isObject(e.material_axes))e.material_axes={};
 e.material_axes[name]=axes;return out;
}
/** The material axes 1 and 2 of a region, two perpendicular directions of any length. */
export function setAxes(doc,region,oneRaw,twoRaw){
 const one=direction(oneRaw,'axis 1'),two=direction(twoRaw,'axis 2');
 const unit=v=>{const m=Math.max(...v.map(Math.abs)),w=v.map(x=>x/m),n=Math.hypot(...w);return w.map(x=>x/n);};
 const [a,b]=[unit(one),unit(two)],cosine=a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
 if(Math.abs(cosine)>PERPENDICULAR)fail(`Axis 1 and axis 2 must be perpendicular; the angle between them is ${Number((Math.acos(Math.min(1,Math.max(-1,cosine)))*180/Math.PI).toPrecision(9))} degrees.`);
 return withAxes(doc,region,{axis_1:one,axis_2:two});
}
/** A region's axes turned about z by an angle in degrees: "90" or "30 deg". */
export function setTurn(doc,region,raw){
 const m=QNUM.exec(String(raw??''));
 if(!m||!Number.isFinite(Number(m[1]))||(m[2]!==undefined&&!['deg','°'].includes(m[2].trim())))fail('Enter the angle in degrees, such as 90.');
 return withAxes(doc,region,axesFromAngle(Number(m[1])));
}
/** Take a region's axes away: they are then x, y, z. */
export function removeAxes(doc,region){
 const out=copy(doc),e=out.physics?.[keyOf(out)];
 if(e?.material_axes?.[region]===undefined)fail(`No material axes for ${region}.`);
 delete e.material_axes[region];if(!Object.keys(e.material_axes).length)delete e.material_axes;
 return out;
}

/** After the physics changed from `before` to `doc` (written in place): the values along the axes that the new kind does
 * not read go, because the reader refuses them, and the axes stay with the values they still turn. What went:
 * {records, conductivities}. `regions` are the check's; without them the axes stay when anything is turned. */
export function keepDirections(before,doc,regions=[]){
 const e=entryOf(doc),type=e?.type,gone={records:false,conductivities:false};
 if(type===undefined)return gone;                              // a model without physics keeps its materials
 for(const m of Object.values(doc.materials||{}))if(isObject(m)){
  if(m.orthotropic!==undefined&&!RECORD_KINDS.includes(type)){delete m.orthotropic;gone.records=true;}
  if(Array.isArray(m.thermal_conductivity)&&!CONDUCTIVITY_KINDS.includes(type)){delete m.thermal_conductivity;gone.conductivities=true;}
 }
 const axes=e.material_axes??entryOf(before)?.material_axes,known=new Map(regions.map(r=>[r.name,r.material]));
 const any=Object.values(doc.materials||{}).some(m=>turns(type,m));
 const left=Object.entries(isObject(axes)?axes:{}).filter(([r])=>any&&(!known.has(r)||turns(type,doc.materials?.[known.get(r)])));
 delete e.material_axes;
 if(left.length)e.material_axes=copy(Object.fromEntries(left));
 return gone;
}

// ---- the page ---------------------------------------------------------------------------------------

/** What a material row of the tree adds: the regions with axes, or ''. */
export const axesNote=doc=>{const a=Object.entries(entryOf(doc)?.material_axes||{});return a.length?`; ${a.map(([r,v])=>`${r} ${turnWords(v)}`).join(', ')}`:'';};
/** The switch between isotropic and orthotropic, and the record's fields; '' for a kind that reads no record and a
 * material without one. `field(key,label,value)` draws one field. */
export function recordFields(doc,name,{field,esc}){
 const o=doc.materials?.[name]?.orthotropic,on=isObject(o),reads=RECORD_KINDS.includes(entryOf(doc)?.type);
 if(!reads&&!on)return '';
 return `<label><input type="checkbox" data-m3-orthotropic="${esc(name)}"${on?' checked':''}> ${esc(name)}: ${esc(W.orthotropic)}</label>`+
  (!on?'':!reads?`<p class="muted">${esc(W.unread.replace('{name}',name))}</p>`:RECORD_KEYS.map(k=>field(`${name}:${k}`,`${name}, ${W[k]}`,shownValue(o[k]))).join(''));
}
/** The axes of every region that has them or could have them ('' without one); `only` shows one region's. */
export function axesSection(doc,regions,{esc},only=null){
 const axes=entryOf(doc)?.material_axes||{},given=Object.keys(axes).filter(r=>only===null||r===only),could=only===null?turnableRegions(doc,regions):[only];
 if(!given.length&&!could.length)return '';
 const names=[...new Set([...could,...(only===null?given:[])])];
 const select=`<label>${esc(W.region)} <select name="region">${names.map(r=>`<option value="${esc(r)}">${esc(r)}</option>`).join('')}</select></label>`;
 const directions=(one,two)=>['axis_1','axis_2'].map((k,i)=>`<label>${esc(W[k])} <input name="${k}" value="${esc([one,two][i])}" spellcheck="false" placeholder="${i?'0, 1, 0':'1, 0, 0'}"></label>`).join('')+`<button type="submit">${esc(W.set_axes)}</button>`;
 return `<section class="m3-axes"><h4>${esc(W.axes)}</h4><p class="muted">${esc(W.axes_note)} ${esc(W.third)}</p>`+
  given.map(r=>`<form class="m3-heat-add" data-m3-axes="${esc(r)}"><fieldset><legend>${esc(r)}: ${esc(turnWords(axes[r]))}</legend>${directions(shownValue(axes[r]?.axis_1),shownValue(axes[r]?.axis_2))}`+
   `<button type="button" data-m3-axes-remove="${esc(r)}">${esc(W.remove)}</button></fieldset></form>`).join('')+
  `<form class="m3-heat-add" data-m3-turn>${select}<label>${esc(W.turn)} <input name="angle" value="" spellcheck="false" placeholder="90"></label><button type="submit">${esc(W.set_turn)}</button></form>`+
  (names.some(r=>axes[r]===undefined)?`<form class="m3-heat-add" data-m3-axes="">${select}${directions('','')}</form>`:'')+`</section>`;
}
