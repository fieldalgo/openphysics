// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model in the workspace (slice B of the Studio 3D view; docs/packages/simcase/workspace.md,
// "3D models"): pure helpers, no DOM and no network, so Node tests them. The model is a format 0.3
// document with one 3d component of boxes, slab layers, extrudes, cylinders and spheres; every edit returns a new document, which
// the page sends to /api/model3d/check, so the server's exact complex decides coverage and refusals.
// The ranges here are Studio's own guards against unusable sizes (design 5.2), not contract rules: a
// document opened from a file with other values is read as written.
import {writtenNumber,writtenQuantity} from './workspace-number.mjs';
import {CAD_BLANK,CAD_CARD,isCadDocument} from './workspace-cad-document.mjs';
import {BLANK3D} from './workspace-sketch-solid.mjs';
import {betweenText} from './workspace-inputs.mjs';
import {canonicalJson,RUN_RECORD,TRANSIENT_RECORD,JOULE_RECORD} from './workspace-model3d-session.mjs';
import {runWords} from './workspace-model3d-save.mjs';
import {meshTimeText} from './workspace-mesh-time.mjs';
import {JOULE,jouleRows,isJoule} from './workspace-model3d-joule.mjs';   // J1
import {CONDUCTIVITY_KINDS,threeValues,axesNote} from './workspace-model3d-directions.mjs';
import {STRESS,STRESS_RECORD,stressRows,isStress} from './workspace-model3d-stress.mjs';   // S1
import {ELASTIC_RECORD,solidRows,solidOf,STRINGS as SOLID_WORDS} from './workspace-model3d-structure.mjs';   // E1, M1
import {MODES_RECORD} from './workspace-model3d-modes.mjs';   // M1
import {PRESTRESSED_RECORD,prestressedOf,prestressedRows,isPrestressedRecord,frequenciesTitle} from './workspace-model3d-prestressed.mjs';
import {NONLINEAR_RECORDS,nonlinearRows,nonlinearOf,isNonlinearRecord,runWords as nonlinearRunWords,stoppedOf,stoppedText} from './workspace-model3d-nonlinear.mjs';   // N1
import {THERMO_RECORDS,thermoOf,isThermoRecord,thermoRows,thermoStudyRow,runWords as thermoRunWords} from './workspace-model3d-thermoelectric.mjs';
import {WAVE_RECORDS,waveRows,waveOf,isWaveRecord,runWords as waveRunWords} from './workspace-model3d-wave.mjs';   // W1
import {EXPLICIT_RECORD,explicitRows,explicitOf,isExplicitRecord,runWords as explicitRunWords,costText as explicitCostText,studyRowOf as explicitStudyRow} from './workspace-model3d-explicit.mjs';   // X1
import {isRotatingRecord,rotatingRunWords} from './workspace-model3d-rotating.mjs';
import {TRANSIENT,transientRows,studyRow,windowNote,isTransient} from './workspace-model3d-transient.mjs';   // T1 (H1)
import {extrudeFields,extrudeSummary,newExtrude,profileProblem,profileWords} from './workspace-model3d-extrude.mjs';
import {unitsOf,inSi} from './workspace-units.mjs';
import {recordKind,cellCount,cellWords} from './workspace-model3d-cells.mjs';
// Slice C's mesh words (estimateText, meshBlocked) live in /model3d-assets/model3d-mesh-model.mjs;
// the page passes them in (words), so this module keeps to the workspace assets and Node tests it.

/** The Library card of the 3D group (not an application card: it has its own group). */
export const CARD3D=Object.freeze({id:'layer-stack-3d',kind:'model3d',title:'Via in a layer stack (3D heat)',
 asset:'/model3d-assets/model3d-layer-stack-3d.json',sessionFile:'via-in-a-layer-stack-3d.json',status:'3D steady heat (experimental)',
 note:'Square via: a box through the oxide, in a layer stack · Preset: heat source 1e12 W/m³ in Si (top) (4 W)',
 description:'A silicon substrate, an oxide layer and top silicon, with a copper via through the oxide. Build the 3D geometry, mesh it and solve steady heat. The via is meshed at 4 µm and the rest at 40 µm: the highest temperature rise is about 2 % below a converged solve.'});
/** Card 2: a copper via (one cylinder) through a slab, in meshloom's via_in_slab builder shape. */
export const CARD3D_SLAB=Object.freeze({id:'via-slab-3d',kind:'model3d',title:'Copper via through a slab (3D heat)',
 asset:'/model3d-assets/model3d-via-slab-3d.json',sessionFile:'copper-via-through-a-slab-3d.json',status:'3D steady heat (experimental)',
 note:'Round via: one cylinder through the slab, in a meshloom builder shape',
 description:'A copper via through a slab, 300 K at the bottom and 301 K at the top. The curved shape is drawn for display; the mesh follows it to within its size.'});
/** The Library's 3D group, in order. */
export const CARDS3D=Object.freeze([CARD3D,CARD3D_SLAB]);
/** V2: the line on another 3D card while the project holds a 3D model. */
export const otherCardReason=title=>`This project holds ${title}; a project holds one 3D model.`;
/** V2: what Replace drops, from the state Studio holds: saved 'saved' | 'mapless' (saved, but without the maps of the runs mapless, 1-based, that the tab holds; S16) | 'changed' | 'none', file the project file's name. */
export function replaceLines({from,runs,saved,file,mapless=[]}){
 const what=runs?`its document and its ${runs} ${runs===1?'run':'runs'}`:'its document (no runs)';
 return [`Replacing drops ${from} from this project: ${what}.`,
  saved==='saved'?`It is saved in ${file} with no changes since.`
   :saved==='mapless'?`It is saved in ${file} without the surface maps of ${runWords(mapless)}; if you replace this model, reopening that file gives ${runWords(mapless)} with values only, and Recompute brings ${mapless.length>1?'their maps':'its map'} back.`:saved==='changed'?`It has changes since the last File › Save to ${file}; those changes are lost unless you save first.`
   :'It is not saved to any file, so all of it is lost unless you save first.',
  'Browser recovery keeps its last copy; Library › Continue where you left off brings it back.',
  'The other models of the project stay as they are.'];
}
/** X3: the action another 3D card reads while the project holds a 3D model (it opens the question below). */
export const OTHER_CARD_ACTION='Open model';
/** X3: Messages when Save and replace did not write the project file. */
export const NOT_SAVED_NOT_REPLACED='Not replaced: the project file was not saved.';
/**
 * X3: the question another 3D card opens: its title, its lines (the held model, then what Replace drops,
 * from replaceLines) and its buttons, in order.
 */
export function openOtherQuestion({from,to,runs,saved,file,mapless=[]}){
 return {title:`Open ${to}?`,lines:[otherCardReason(from),...replaceLines({from,runs,saved,file,mapless})],
  buttons:[{act:'save',label:'Save and replace'},{act:'replace',label:'Replace without saving'},{act:'tab',label:'Open in a new tab'},{act:'cancel',label:'Cancel'}]};
}
/** U6: the address that opens a 3D card in a fresh workspace (a new tab), beside a project that holds another. */
export const newTabUrl=card=>`/workspace?card=${encodeURIComponent(card.id)}&fresh=1`;
/** U6: the 3D card a fresh workspace's address asks for (?card=<id>&fresh=1), or null. */
export function freshCard(search){
 const q=new URLSearchParams(search||'');
 return q.get('fresh')==='1'?[BLANK3D,CAD_BLANK,CAD_CARD,...CARDS3D].find(c=>c.id===q.get('card'))??null:null;
}
/** The card a document came from (its name is the card's title), or null. */
export const card3dOf=doc=>CARDS3D.find(c=>c.title===doc?.name)||null;
/** The workspace note under a 3D model: every feature type a 3d component takes. */
export const MODEL3D_NOTE='A 3D model of boxes, slab layers, extrudes, cylinders and spheres: Mesh 1 meshes it, Run solves steady heat.';
/** The capability card under the 3D model builder: the same feature types as MODEL3D_NOTE. */
export const MODEL3D_CAPABILITY='Boxes, slab layers, extrudes, cylinders and spheres, checked by the server, meshed and solved in a separate process.';
/** The heading of a 3D model opened from a session file: its card's title, its own name, else the file's name. */
export const fileHeading=(doc,fileName)=>card3dOf(doc)?.title??(typeof doc?.name==='string'&&doc.name?doc.name:fileName);

/** Add feature: Box, Layers, Extrude, Cylinder and Sphere are taken. */
export const FEATURE_TYPES=Object.freeze([
 {type:'box',label:'Box',available:true},
 {type:'layers',label:'Layers',available:true},
 {type:'extrude',label:'Extrude',available:true},
 {type:'cylinder',label:'Cylinder',available:true},
 {type:'sphere',label:'Sphere',available:true},
]);
const TYPE_LABEL={box:'Box',layers:'Layers',extrude:'Extrude',cylinder:'Cylinder',sphere:'Sphere'};

const copy=doc=>JSON.parse(JSON.stringify(doc));
const fail=message=>{throw new Error(message);};

/** The name of the document's one 3d component (the first). */
export function componentName(doc){
 const comps=doc?.geometry?.components||{};
 return Object.keys(comps).find(n=>comps[n]?.dimension==='3d')??null;
}
const component=doc=>doc.geometry.components[componentName(doc)];

// ---- fields ------------------------------------------------------------------------------------

/** Metres per unit of the length units a 3D component uses. */
export const UNITS=Object.freeze({m:1,mm:1e-3,um:1e-6,'µm':1e-6,nm:1e-9});
const MESH_UNITS=Object.freeze({...UNITS,...unitsOf(['element_size'],[])});
/** A unit as shown: um → µm. */
export const shownUnit=unit=>unit==='um'?'µm':unit;
/** U8: document text as shown where it cannot be edited (a note, a label): um → µm. Inputs keep what was written. */
export const shownText=text=>String(text).replace(/\bum\b/g,'µm');
const num=v=>Number(Number(v).toPrecision(6));
const MAX_LAYERS=32;
const NAME=/^[A-Za-z_][A-Za-z0-9_]*$/;
const NUMBER=/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/;

/**
 * A length field as typed: a bare number (in the component's unit), a quantity ("12 um"), a
 * parameter name or an expression ("100 - w / 2"). Returns {value, si} with value as the document
 * stores it (a number, or the text) and si in metres when it can be known here (null for a name or
 * an expression, which the server evaluates), or {problem} for text that cannot be one.
 * rule: {positive} for a thickness.
 */
export function parseLength(raw,unit,rule={}){
 const text=String(raw??'').trim();
 if(!text)return {problem:'Enter a length: a number, a quantity such as 12 um, a parameter name or an expression.'};
 if(NUMBER.test(text)){
  const v=Number(text);if(!Number.isFinite(v))return {problem:`${text} is not a finite number.`};
  if(rule.positive&&!(v>0))return {problem:'positive'};
  return {value:v,si:v*UNITS[unit]};
 }
 const q=/^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s+(\S+)$/.exec(text);
 const units=rule.meshSize?MESH_UNITS:UNITS;       // the reader takes more units for a mesh size than for the geometry
 if(q&&q[2] in units){
  const v=Number(q[1]);if(!Number.isFinite(v))return {problem:`${q[1]} is not a finite number.`};
  if(rule.positive&&!(v>0))return {problem:'positive'};
  return {value:`${writtenNumber(q[1])} ${q[2]}`,si:v*units[q[2]]};
 }
 if(q)return {problem:`${q[2]} is not a length unit (m, mm, um, nm).`};
 if(/^[A-Za-z0-9_+\-*/(). ]+$/.test(text))return {value:text,si:null};
 return {problem:`${text} is not a number, a quantity, a parameter name or an expression.`};
}

/** The SI text shown beside a field: "= 1.2e-4 m", or "" when the server evaluates it. */
export function siText(si){return si===null||si===undefined?'':`= ${Number(si.toPrecision(6))} m`;}

/**
 * The note beside a field: "= t_ox (10 µm)" for a parameter name (with its value as written),
 * "= 0.00009 m" for a number or a quantity, "" for an expression (the server evaluates it).
 */
export function fieldNote(doc,key){
 const value=getField(doc,key);if(value===null||value===undefined||value==='')return '';
 const params=doc.geometry.parameters||{},text=String(value).trim();
 if(NAME.test(text)&&text in params)return `= ${text} (${shownText(params[text].value)})`;
 const p=parseLength(text,component(doc).length_unit);
 return p.problem?'':siText(p.si);
}

const escHtml=v=>String(v??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
/** Q2: whether the component's unit shows beside a length box: an empty box or a bare number, the values the
 * component's unit applies to ("40 um", "0.02 mm", a parameter and an expression carry their own; their note
 * says the value). */
export const unitBeside=value=>{const t=String(value??'').trim();return t===''||/^[+-]?(\d+\.?\d*|\.\d+)(e[+-]?\d+)?$/i.test(t);};
/**
 * Q2: a length field's markup. The input is named by its label's span alone (getByLabel('cx') finds it) and
 * described (aria-describedby) by the unit beside the box, when unitBeside shows it, and by the note under it:
 * the SI value ("= 4e-05 m") or a draft's problem. {id, key, label, optional, value, unit (shown), note, problem, invalid}
 */
export function lengthFieldHtml({id,key,label,optional=false,value,unit,note='',problem='',invalid=false}){
 const unitShown=unitBeside(value),text=invalid?problem:note,described=[unitShown?`${id}-unit`:'',text?`${id}-note`:''].filter(Boolean).join(' ');
 const input=`<input id="${id}" aria-labelledby="${id}-label"${described?` aria-describedby="${described}"`:''} data-m3-field="${escHtml(key)}" value="${escHtml(value)}" spellcheck="false"${invalid?' aria-invalid="true" class="invalid"':''}>`;
 const box=unitShown?`<span class="m3-input-unit">${input}<small class="m3-unit" id="${id}-unit">${escHtml(unit)}</small></span>`:input;
 return `<label class="m3-field" for="${id}"><span><span id="${id}-label">${escHtml(label)}</span>${optional?' (optional)':''}</span>${box}`+
  `<small class="m3-si" id="${id}-note">${escHtml(text)}</small>${invalid?`<button type="button" data-m3-restore="${escHtml(key)}">Restore last valid value</button>`:''}</label>`;
}

/** Q4: the Regions box on a key: Escape while it is open closes it and returns focus to its summary
 * ('close-and-focus'); any other key, or a closed box, does nothing (null). */
export const regionsKeyAction=(key,open)=>key==='Escape'&&open?'close-and-focus':null;
/** Q4: the Regions box on a pointer press anywhere on the page: a press outside the open box closes it. */
export const regionsPressAction=(open,inside)=>open&&!inside?'close':null;

const isDriven=doc=>Object.values(doc?.physics||{}).some(p=>p?.type==='em.driven3d');
/** Whether a driven guide holds a perfect conductor: a feature or a layer without a material. */
export const hasConductor=doc=>isDriven(doc)&&(component(doc).features||[]).some(f=>f.material===null||(f.layers||[]).some(l=>l.material===null));
/** What an empty material field says in a driven guide; '' in every other model, where it is void. */
export const conductorNote=(doc,value)=>value===null&&isDriven(doc)?'No material: a perfect conductor in this guide.':'';

/** The fields of a node, in table order: [{key, label, kind, rule, optional}] (kind: length | name | material | fixed, shown read-only). */
export function fieldsOf(doc,node){
 if(node==='mesh')return [{key:'mesh.element_size',label:'Element size',kind:'length',rule:{meshSize:true}},
  ...(hasConductor(doc)||doc.mesh?.conductor_edge_size!==undefined?[{key:'mesh.conductor_edge_size',label:'Size at sharp metal edges',kind:'length',optional:true,rule:{meshSize:true}}]:[])];
 if(node==='domain')return ['xmin','xmax','ymin','ymax','zmin','zmax'].map(k=>({key:`domain.${k}`,label:k,kind:'length'}));
 const m=/^feature:(\d+)$/.exec(node);if(!m)return [];
 const i=+m[1],f=component(doc).features[i];if(!f)return [];
 const base=`features[${i}]`;
 if(f.type==='box')return [{key:`${base}.name`,label:'name',kind:'name'},
  ...['xmin','xmax','ymin','ymax','zmin','zmax'].map(k=>({key:`${base}.${k}`,label:k,kind:'length'})),
  {key:`${base}.material`,label:'material',kind:'material'},{key:`${base}.element_size`,label:'Element size',kind:'length',optional:true,rule:{meshSize:true}}];
 if(f.type==='layers')return [{key:`${base}.name`,label:'name',kind:'name'},{key:`${base}.z0`,label:'z0',kind:'length'},
  ...f.layers.flatMap((lay,j)=>[{key:`${base}.layers[${j}].name`,label:`layer ${j+1} name`,kind:'name'},
   {key:`${base}.layers[${j}].thickness`,label:`layer ${j+1} thickness`,kind:'length',rule:{positive:true}},
   {key:`${base}.layers[${j}].material`,label:`layer ${j+1} material`,kind:'material'}]),
  {key:`${base}.element_size`,label:'Element size',kind:'length',optional:true,rule:{meshSize:true}}];
 // a cylinder or sphere in a builder shape takes one size only (mesh.element_size): no element_size here
 if(f.type==='cylinder'||f.type==='sphere')return [{key:`${base}.name`,label:'name',kind:'name'},
  ...(f.type==='cylinder'?[{key:`${base}.axis`,label:'axis',kind:'fixed',value:'z (fixed)'}]:[]),
  ...(f.type==='cylinder'?['cx','cy','r','zmin','zmax']:['cx','cy','cz','r']).map(k=>({key:`${base}.${k}`,label:k,kind:'length'})),
  {key:`${base}.material`,label:'material',kind:'material'}];
 if(f.type==='extrude')return extrudeFields(f,base);
 return [{key:`${base}.name`,label:'name',kind:'name'}];
}

const STEP=/([A-Za-z_][A-Za-z0-9_]*)|\[(\d+)\]/g;
const steps=key=>[...key.matchAll(STEP)].map(m=>m[2]!==undefined?+m[2]:m[1]);
/** The value at a component-relative key ("features[1].xmin"). */
const rootOf=(doc,key)=>key.startsWith('mesh.')?doc:component(doc);     // the mesh block is the document's
export function getField(doc,key){let at=rootOf(doc,key);for(const s of steps(key)){if(at==null)return undefined;at=at[s];}return at;}
/** A copy of doc with the value at key set (no checks: see editField); undefined removes the key. */
export function setField(doc,key,value){
 const out=copy(doc),path=steps(key);let at=rootOf(out,key);
 for(const s of path.slice(0,-1))at=at[s];
 if(value===undefined)delete at[path.at(-1)];else at[path.at(-1)]=value;return out;
}

// ---- ranges (design 5.2) ----
const AXES=['x','y','z'];
const cap=s=>s.charAt(0).toUpperCase()+s.slice(1);
/** A length in the component's unit, when the field's text gives one here (a number or a quantity). */
function inUnit(value,unit){const p=parseLength(value,unit);return p.problem||p.si===null?null:p.si/UNITS[unit];}
function rangeProblem(doc,key,v,evaluated=null){
 const comp=component(doc),unit=comp.length_unit,u=shownUnit(unit),d=comp.domain||{};
 const between=(label,lo,hi)=>{
  const below=lo!==null&&!(v>lo.v||(lo.eq&&v===lo.v)),above=hi!==null&&!(v<hi.v||(hi.eq&&v===hi.v));
  if(!below&&!above)return null;
  if(lo!==null&&hi!==null)return betweenText(label,num(lo.v),num(hi.v),u);
  return lo!==null?`${label} must be greater than ${num(lo.v)} ${u}.`:`${label} must be less than ${num(hi.v)} ${u}.`;
 };
 // a bound written as a parameter or an expression: the domain the server's check evaluated, if any
 const at=k=>{const x=inUnit(d[k],unit);return x!==null?x:typeof evaluated?.[k]==='number'?evaluated[k]:null;};
 let m=/^domain\.([xyz])(min|max)$/.exec(key);
 if(m){const other=at(m[1]+(m[2]==='min'?'max':'min'));if(other===null)return null;
  return between(`Domain ${m[1]} ${m[2]}`,m[2]==='max'?{v:other,eq:false}:null,m[2]==='min'?{v:other,eq:false}:null);}
 m=/^features\[(\d+)\]\.([xyz])(min|max)$/.exec(key);
 if(m){const f=comp.features[+m[1]],axis=m[2];
  // a cylinder's or an extrude's zmin < zmax only: its extent against the domain is the server's
  const free=f.type==='cylinder'||f.type==='extrude',other=inUnit(f[axis+(m[3]==='min'?'max':'min')],unit),dmin=free?null:at(axis+'min'),dmax=free?null:at(axis+'max');
  const lo=m[3]==='min'?(dmin===null?null:{v:dmin,eq:true}):(other===null?null:{v:other,eq:false});
  const hi=m[3]==='min'?(other===null?null:{v:other,eq:false}):(dmax===null?null:{v:dmax,eq:true});
  return between(`${cap(f.name)} ${axis} ${m[3]}`,lo,hi);}
 // a cylinder's or sphere's radius: above 0. Its centre and radius against the domain are a
 // combination, which the server checks (the engine's stems, such as "crosses the side ...")
 m=/^features\[(\d+)\]\.profile\./.exec(key);if(m)return profileProblem(comp.features[+m[1]],key,v,u);     // an extrude's profile (candidate set by editField)
 m=/^features\[(\d+)\]\.r$/.exec(key);
 if(m)return between(`${cap(comp.features[+m[1]].name)} r`,{v:0,eq:false},null);
 m=/^(?:features\[(\d+)\]|mesh)\.element_size$/.exec(key);
 if(m){const ext=AXES.map(a=>{const lo=at(a+'min'),hi=at(a+'max');return lo===null||hi===null?null:hi-lo;});
  if(ext.includes(null))return null;
  const diag=Math.hypot(...ext),lo=Number((diag/400).toPrecision(3)),hi=Number((diag/4).toPrecision(3));
  const label=m[1]===undefined?'Mesh':cap(comp.features[+m[1]].name);
  return v<diag/400||v>diag/4?betweenText(`${label} element size`,lo,hi,u):null;}
 return null;
}
const thicknessLabel=(doc,key)=>{const m=/^features\[(\d+)\]\.layers\[(\d+)\]/.exec(key),f=component(doc).features[+m[1]];
 return `${cap(f.name)} ${f.layers[+m[2]].name} thickness`;};

/**
 * One field edit: {doc} with the field set, or {problem} when the text cannot be stored (the page
 * keeps it as a highlighted draft, which blocks Save, Mesh and Run until it is fixed or restored).
 */
export function editField(doc,field,raw,{domain=null}={}){
 const unit=component(doc).length_unit;
 if(field.kind==='length'){
  if(field.optional&&String(raw??'').trim()==='')return {doc:setField(doc,field.key,undefined),si:null};
  const p=parseLength(raw,unit,field.rule);
  if(p.problem==='positive')return {problem:`${thicknessLabel(doc,field.key)} must be greater than 0 ${shownUnit(unit)}.`};
  if(field.rule?.meshSize&&(p.problem||p.si===null))return {problem:'A mesh size is a number or a quantity such as 20 um.'};
  if(p.problem)return {problem:p.problem};
  if(p.si!==null){const problem=rangeProblem(/\.profile\./.test(field.key)?setField(doc,field.key,p.value):doc,field.key,p.si/UNITS[unit],domain);if(problem)return {problem};}
  // the document mesh block takes quantities: a bare number is in the component's unit
  const stored=field.rule?.meshSize&&typeof p.value==='number'?`${p.value} ${unit}`:p.value;
  return {doc:setField(doc,field.key,stored),si:p.si};
 }
 const text=String(raw??'').trim();
 if(field.kind==='name'){
  if(!NAME.test(text))return {problem:'A name starts with a letter or _ and holds letters, digits and _.'};
  const comp=component(doc),lm=/^features\[(\d+)\]\.layers\[(\d+)\]\.name$/.exec(field.key),fm=/^features\[(\d+)\]\.name$/.exec(field.key);
  if(lm){const f=comp.features[+lm[1]];if(f.layers.some((l,j)=>j!==+lm[2]&&l.name===text))return {problem:`${text} is already the name of another layer of ${f.name}.`};}
  if(fm&&comp.features.some((f,i)=>i!==+fm[1]&&f.name===text))return {problem:`${text} is already the name of another feature.`};
  if(fm&&text==='background')return {problem:'background is the name of the region outside the features; a feature takes another name.'};
  // a name the engine gives to something else: a face tag of the domain, void, the domain; and, for a feature that
  // is not a layers feature, a named selection or a boundary tag of the component (a layers feature may share a
  // selection's name: the engine takes that, and such a rename was taken before)
  if(fm&&(TAGS.has(text)||text==='domain'))return {problem:text==='void'?'void is the name of the empty space the features leave; a feature takes another name.'
   :text==='domain'?'domain is the name of the component\'s domain; a feature takes another name.'
   :`${text} is the name of a face of the domain; a feature takes another name.`};
  if(fm&&comp.features[+fm[1]].type!=='layers'){
   if(Object.hasOwn(comp.selections||{},text))return {problem:`${text} is already the name of a selection; a feature takes another name.`};
   if((comp.boundary_tags||[]).some(t=>t?.tag===text))return {problem:`${text} is already the name of a boundary tag; a feature takes another name.`};
  }
  const out=setField(doc,field.key,text);
  if(fm){const f=component(out).features[+fm[1]],from=comp.features[+fm[1]].name;
   if(f.id===from)f.id=text;               // an id written equal to the name (its default) stays so
   renameControls(out,from,text);          // a mesh control follows its feature's name
   const told=renameReferences(out,comp,comp.features[+fm[1]],text);   // and so do the boundary and region names that name it
   if(told)return {doc:out,notice:`${comp.features[+fm[1]].name} renamed ${text}; Undo restores it.${told}`};}
  if(lm){const f=comp.features[+lm[1]],from=f.layers[+lm[2]].name;renameLayerReferences(out,f,from,text);}
  return {doc:out};
 }
 if(field.kind==='material'){
  if(text!==''&&!(text in (doc.materials||{})))return {problem:`${text} is not a material of this model (${Object.keys(doc.materials||{}).join(', ')||'none'}).`};
  // a mesh control left selecting nothing (the feature made void, the last part of a material) goes in the same edit
  const out=setField(doc,field.key,text===''?null:text),left=prunedControls(doc,out);
  const lead=`${fieldWords(doc,field.key).replace(/ material$/,'')} is ${text===''?'void':text} now`;
  const shared=layerRegionSplit(doc,out,field.key,text);
  const notice=shared?`${lead}; Undo restores ${left.gone+left.cut?'them all':'it'}.${prunedText(left)}${shared}`:editedText(lead,left);
  return notice?{doc:out,notice}:{doc:out};
 }
 return {problem:'This field cannot be edited here.'};
}

// ---- the tree --------------------------------------------------------------------------------

/** A feature's row label: "1 Layers stack", "2 Box via". */
export const featureLabel=(f,i)=>`${i+1} ${TYPE_LABEL[f.type]||f.type} ${f.name}`;

/** What a feature's row says beside its label: its layers, or a box's size (from its numbers, else
 * the size the server's check evaluated, for extents that are parameters or expressions). */
function featureSummary(comp,f,checked=null){
 if(f.type==='layers'){const u=shownUnit(comp.length_unit);
  // each layer's z range: from the document's numbers, else (a parameter or an expression) as the check evaluated it
  let z=inUnit(f.z0,comp.length_unit),ranges=f.layers.map(l=>{const t=inUnit(l.thickness,comp.length_unit);
   if(z===null||t===null){z=null;return null;}const r=[z,z+t];z+=t;return r;});
  if(ranges.includes(null))ranges=Array.isArray(checked?.layers)&&checked.layers.length===f.layers.length?checked.layers:null;
  return f.layers.map((l,j)=>ranges?`${l.name} · ${num(ranges[j][0])}–${num(ranges[j][1])} ${u}`:l.name).join(' · ');}
 if(f.type==='box'){let size=AXES.map(a=>{const lo=inUnit(f[a+'min'],comp.length_unit),hi=inUnit(f[a+'max'],comp.length_unit);return lo===null||hi===null?null:num(hi-lo);});
  if(size.includes(null)&&Array.isArray(checked?.size))size=checked.size.map(num);
  return size.includes(null)?'':`${size.join(' × ')} ${shownUnit(comp.length_unit)}`;}
 if(f.type==='cylinder'||f.type==='sphere'){
  const v=k=>{const x=inUnit(f[k],comp.length_unit);return x===null?null:num(x);},u=shownUnit(comp.length_unit),r=v('r');
  if(r===null)return '';
  if(f.type==='sphere')return `r ${r} ${u}`;
  const z0=v('zmin'),z1=v('zmax');return z0===null||z1===null?`r ${r} ${u}`:`r ${r} ${u} · z ${z0}–${z1} ${u}`;}
 if(f.type==='extrude')return extrudeSummary(f,shownUnit(comp.length_unit),x=>inUnit(x,comp.length_unit),checked);
 return '';
}
/** Q6: "1 feature", "2 features": a count with its noun in the singular for one. */
export const plural=(n,one)=>`${n} ${one}${n===1?'':'s'}`;
/**
 * The tree rows (design 5.2, for this step): Component 1 · 3D · <unit>, with Parameters, Geometry 1
 * (Domain, the numbered features and Form result) and Materials. check: the last /api/model3d/check
 * answer for this document (or null); refused: the last refusal ({feature_index}) or null.
 * Each row: {key, label, level, note, problem}.
 */
export function treeRows(doc,check=null,refused=null,words=null,{runs=[],checking=false,failure=null}={}){
 const comp=component(doc),rows=[],u=shownUnit(comp.length_unit),d=comp.domain||{};
 const params=Object.entries(doc.geometry.parameters||{});
 rows.push({key:'component',label:`Component 1 · 3D · ${u}`,level:1,note:'',problem:false});
 rows.push({key:'parameters',label:'Parameters',level:2,note:params.map(([n,p])=>`${n} = ${shownText(p.value)}`).join(' · '),problem:!!refused&&/^geometry\.parameters\b/.test(refused.path||'')});
 rows.push({key:'geometry',label:'Geometry 1',level:2,note:'',problem:false});
 // a bound written as a parameter or an expression: the domain the check evaluated, once it has answered
 const bound=k=>{const x=inUnit(d[k],comp.length_unit);return x!==null?x:typeof check?.domain?.[k]==='number'?check.domain[k]:null;};
 // U8: each axis's coordinate range, "x 0–200 · y 0–200 · z 0–610 µm" (a minus sign for negative bounds)
 const signed=x=>String(num(x)).replace('-','−');
 const ranges=AXES.map(a=>{const lo=bound(a+'min'),hi=bound(a+'max');return lo===null||hi===null?null:`${a} ${signed(lo)}–${signed(hi)}`;});
 const zFree=d.zmin===undefined&&d.zmax===undefined;
 rows.push({key:'domain',label:'Domain',level:3,note:ranges[0]===null||ranges[1]===null?'':zFree?`${ranges[0]} · ${ranges[1]} ${u}, z from the features`:ranges[2]===null?`${ranges[0]} · ${ranges[1]} ${u}`:`${ranges.join(' · ')} ${u}`,problem:false});
 const meshOff=meshRefusal(check);
 comp.features.forEach((f,i)=>{
  const cover=check?.features?.[i]?.text||'',summary=featureSummary(comp,f,check?.features?.[i]);
  rows.push({key:`feature:${i}`,label:featureLabel(f,i),level:3,note:[summary,cover&&`(${cover})`].filter(Boolean).join(' '),
   problem:refused?.feature_index===i||meshOff?.feature_index===i});
 });
 const faces=check?.display?.faces?.length;
 rows.push({key:'form',label:'Form result',level:3,note:refused?'refused':check?`${plural(check.regions.length,'region')}${faces===undefined?'':' · '+plural(faces,'face')}`:'',
  problem:!!refused&&refused.feature_index===null&&!/^geometry\.parameters\b/.test(refused.path||'')});
 // Y6b-1: each named selection is a node under Form result, with the faces it resolves to in the check's display
 for(const name of Object.keys(comp.selections||{}))
  rows.push({key:`selection:${name}`,label:name,level:4,problem:false,      // a region selection names cells, not faces
   note:check?.display&&!checking?(selectionRefusal(check,name)??((check.selections||[]).find(s=>s.name===name)?.kind==='region'?'region':plural(resolvedFaces(check.display,doc,check,name).length,'face'))):''});
 rows.push({key:'materials',label:'Materials',level:2,note:Object.keys(doc.materials||{}).join(' · '),problem:false});
 const size=doc.mesh?.element_size,sizeText=size===undefined?'':`size ${shownText(size)}`;
 const est=!refused&&check?.mesh?.ok&&words?words.estimateText(check.mesh.estimate):'';
 if(!solidOf(doc)&&!nonlinearOf(doc)&&!waveOf(doc)&&!explicitOf(doc)&&!thermoOf(doc)&&!prestressedOf(doc))rows.push(...heatRows(doc,check,refused,checking));
 rows.push(...solidRows(doc,check));             // E1, M1: Structure or Natural frequencies, in place of heat
 rows.push(...prestressedRows(doc,check,failure));   // Natural frequencies under load
 rows.push(...nonlinearRows(doc,check,runs[keptRunFor(doc,runs)]??null));   // N1: Contact, Plasticity or Large deformation; the kept run's warnings
 rows.push(...waveRows(doc,check));              // W1: Driven guide, Induction heating, Acoustic pressure or modes
 rows.push(...explicitRows(doc,check,runs[keptRunFor(doc,runs)]??null));   // X1: explicit dynamics; the kept run's warnings
 rows.push(...thermoRows(doc,refused||meshRefusal(check)?null:check,failure));   // thermoelectric devices, in place of heat
 rows.push(...jouleRows(doc,check,failure));     // J1: Electric currents and Multiphysics
 rows.push(...stressRows(doc,check,failure));    // S1: Solid mechanics and Multiphysics
 rows.push({key:'mesh',label:'Mesh 1',level:2,note:meshOff?(meshOff.code==='E-MESH-ESTIMATE'&&!meshOff.covered_strips?'too fine':'refused'):[sizeText,est].filter(Boolean).join(' · '),
  problem:!!meshOff&&(meshOff.feature_index===null||meshOff.feature_index===undefined)});
 const study=explicitOf(doc)?explicitStudyRow(doc):thermoOf(doc)?thermoStudyRow(doc):studyRow(doc);rows.push({key:'study',level:2,problem:false,...study});   // T1: Steady or Time dependent
 rows.push({key:'results',label:'Results',level:2,note:runs.length?`${runs.length} ${runs.length===1?'run':'runs'}`:'no run yet',problem:false});
 runs.forEach((r,i)=>rows.push({key:`run:${i+1}`,...(isThermoRecord(r)?{labelKo:`해석 ${i+1} · ${thermoRunWords(r).ko}`}:isRotatingRecord(r)?{labelKo:`해석 ${i+1} · ${rotatingRunWords('ko')}`}:{}),label:isThermoRecord(r)?`Run ${i+1} · ${thermoRunWords(r).en}`:isPrestressedRecord(r)?`Run ${i+1} · ${frequenciesTitle(r)}`:isExplicitRecord(r)?`Run ${i+1} · ${explicitRunWords(r)}`:isWaveRecord(r)?`Run ${i+1} · ${waveRunWords(r)}`:isNonlinearRecord(r)?(stoppedOf(r)?`Run ${i+1} · ${stoppedText(stoppedOf(r))}`:`Run ${i+1} · ${nonlinearRunWords(r)}`):r?.result===STRESS_RECORD||recordKind(r?.result)===ELASTIC_RECORD?`Run ${i+1} · Displacement (deformed) · von Mises stress`:recordKind(r?.result)===MODES_RECORD?`Run ${i+1} · ${SOLID_WORDS.en.run_modes}`:`Run ${i+1} · Temperature (surfaces)`,level:3,note:'',problem:false}));   // S1: a stress run's row
 return rows;
}

/** What Run solves, in the model tree's words: its physics rows between Materials and Mesh 1 ("Heat transfer (3D)",
 * "Stokes flow (3D)", "Heat transfer (3D) and Electric currents (3D)"). */
export function solvedPhysics(doc){
 let rows;try{rows=treeRows(doc);}catch{return 'Heat transfer (3D)';}   // a document whose tree this module does not draw
 const from=rows.findIndex(r=>r.key==='materials'),to=rows.findIndex(r=>r.key==='mesh');
 const names=rows.slice(from+1,to).filter(r=>r.level===2).map(r=>r.label);
 return names.length?names.join(' and '):'Heat transfer (3D)';
}

// ---- feature operations (each a new document) ---------------------------------------------------

function uniqueName(comp,base){
 const taken=new Set([...comp.features.map(f=>f.name),...Object.keys(comp.selections||{})]);
 if(!taken.has(base))return base;
 for(let k=2;;k++)if(!taken.has(`${base}_${k}`))return `${base}_${k}`;
}

/** Move feature i up (-1) or down (+1); later features win, so the order is the model. */
export function moveFeature(doc,i,delta){
 const out=copy(doc),list=component(out).features,j=i+delta;
 if(j<0||j>=list.length)fail(delta<0?'The first feature cannot move up.':'The last feature cannot move down.');
 [list[i],list[j]]=[list[j],list[i]];return out;
}
/** Duplicate feature i right after it, named <name>_2 (or the next free number). */
export function duplicateFeature(doc,i){
 const out=copy(doc),comp=component(out),f=copy(comp.features[i]);
 f.name=uniqueName(comp,f.name);comp.features.splice(i+1,0,f);return out;
}
/** A select (one region expression) with each part passed through fn: a part is a name, {"feature": id} or
 * {"material": name}; fn gives the part, its replacement or undefined for a part taken out. Inside {"any": [...]}, at
 * any depth, only the parts taken out go; undefined when nothing is left; the select itself when nothing changed. */
function mapSelect(s,fn){
 if(!s||typeof s!=='object'||Array.isArray(s)||Object.keys(s).length!==1||!Array.isArray(s.any))return fn(s);
 const parts=s.any.map(part=>mapSelect(part,fn));
 if(parts.every((part,k)=>part===s.any[k]))return s;
 const kept=parts.filter(part=>part!==undefined);return kept.length?{any:kept}:undefined;
}
/** A mesh control's select (one region expression) with feature `from` renamed to `to`, or taken out when `to` is
 * null: its name ("via", or a name under it, "via.z1"), {"feature": name}, and either of them in {"any": [...]}, at any
 * depth. undefined when nothing is left; the select itself when it does not name the feature. */
function reselect(s,from,to){
 return mapSelect(s,part=>{
  if(typeof part==='string')return part===from||part.startsWith(`${from}.`)?(to===null?undefined:to+part.slice(from.length)):part;
  if(part&&typeof part==='object'&&!Array.isArray(part)&&Object.keys(part).length===1&&part.feature===from)return to===null?undefined:{feature:to};
  return part;
 });
}
/** What a component's regions answer to: the features that are not all void (by name and id; a layers feature with
 * one layer of a material), the region names (a feature's `region`, else its name; a layer's `region`, else its
 * material: layers of one material are one region) and the materials meshed (the background's too). A void feature or
 * layer (material null) adds none. */
function meshedNames(comp){
 const features=new Set(),regions=new Set(),materials=new Set(),known=new Set();
 const bg=comp.background?.material;if(typeof bg==='string')materials.add(bg);
 for(const f of comp.features||[]){const ids=[f.name,f.id??f.name];ids.forEach(n=>known.add(n));
  if(f.type==='layers'){const full=(f.layers||[]).filter(l=>l&&l.material!==null&&l.material!==undefined);
   if(full.length)ids.forEach(n=>features.add(n));for(const l of full){regions.add(l.region??l.material);materials.add(l.material);}}
  else if(f.material!==null){ids.forEach(n=>features.add(n));regions.add(f.region??f.name);if(typeof f.material==='string')materials.add(f.material);}}
 return {features,regions,materials,known,selections:new Set(Object.keys(comp.selections||{}))};
}
/** Whether a part of a select finds something in a component (meshedNames): true, false, or null for a part these
 * rules do not judge (a named selection, a name of no feature or region, any other form). A part that found something
 * before an edit and does not after it is gone. */
function partFinds(part,m){
 if(typeof part==='string'){
  if(m.selections.has(part))return null;
  if(m.features.has(part)||m.regions.has(part))return true;
  const head=part.split('.')[0];
  return m.known.has(head)?m.features.has(head):null;
 }
 if(!part||typeof part!=='object'||Array.isArray(part)||Object.keys(part).length!==1)return null;
 if(typeof part.feature==='string')return m.known.has(part.feature)?m.features.has(part.feature):null;
 if(typeof part.material==='string')return m.materials.has(part.material);
 return null;
}
/** In place: the parts of out's mesh.controls entries that found a region in `before` (a feature, a layers region
 * named by its material, {"material": name}) and find none in out go, as the engine refuses an entry that selects
 * nothing; a material changed is not followed. {gone, cut, names}: the entries gone, those kept for their other
 * parts, and the names (the material, the region or the feature) that are left with nothing. */
function prunedControls(before,out){
 const mesh=out.mesh;if(!mesh||!Array.isArray(mesh.controls))return {gone:0,cut:0,names:[]};
 const was=meshedNames(component(before)),now=meshedNames(component(out)),names=[];
 const lost=part=>{if(partFinds(part,was)!==true||partFinds(part,now)===true)return false;
  const name=typeof part==='string'?part:part.feature??part.material;if(!names.includes(name))names.push(name);return true;};
 const kept=[];let cut=0;
 for(const c of mesh.controls){
  if(!c||typeof c!=='object'||!('select' in c)){kept.push(c);continue;}
  const left=mapSelect(c.select,part=>lost(part)?undefined:part);
  if(left===c.select)kept.push(c);else if(left!==undefined){kept.push({...c,select:left});cut++;}
 }
 const gone=mesh.controls.length-kept.length;
 if(gone||cut){if(kept.length)mesh.controls=kept;else delete mesh.controls;}
 return {gone,cut,names};
}
/** The sentences of the mesh controls an edit took along because what they selected is gone ({gone, cut, names}):
 * "The mesh control that selected Cu went too: nothing of Cu is left." */
function prunedText({gone,cut,names}){
 let text='';
 if(gone)text+=` ${gone===1?'The mesh control':`The ${gone} mesh controls`} that selected ${listed(names)} went too: nothing of ${names.length===1?names[0]:'them'} is left.`;
 if(cut)text+=` ${cut===1?'One mesh control stays':`${cut} mesh controls stay`} for the other parts selected with ${names.length===1?names[0]:'them'}.`;
 return text;
}
/** A component the engine meshes by meshine.extrude: one layers feature, not a guide with a matched layer. It takes
 * no mesh.controls entry (thermal3d.refuse_extrude_controls). */
const lonelyLayers=(doc,comp)=>comp.features.length===1&&comp.features[0].type==='layers'
 &&!Object.values(doc.physics||{}).some(p=>p&&p.pml&&p.pml.pml_thickness&&Object.keys(p.pml.pml_thickness).length);
/** Feature i deleted from doc, with the mesh.controls entries that select it and, when only a layers feature is left,
 * every other entry (that route refuses each one by name): {doc, own, rest, cut, left}, the entries gone for each reason
 * and those kept for the other parts they select; `left` ({gone, cut, names}) the entries gone or cut because what
 * else they selected (a material, a layers region) went with the feature. An empty list takes the key with it. The
 * input is not changed. */
export function featureDeletion(doc,i){
 const out=copy(doc),comp=component(out),[gone]=comp.features.splice(i,1),mesh=out.mesh;
 if(!mesh||!Array.isArray(mesh.controls))return {doc:out,own:0,rest:0,cut:0,left:{gone:0,cut:0,names:[]}};
 let kept=[],cut=0;
 for(const c of mesh.controls){const left=reselect(c?.select,gone.name,null);
  if(left===c?.select)kept.push(c);else if(left!==undefined){kept.push({...c,select:left});cut++;}}
 const own=mesh.controls.length-kept.length;
 if(own||cut){if(kept.length)mesh.controls=kept;else delete mesh.controls;}
 const left=prunedControls(doc,out);
 const rest=lonelyLayers(out,comp)&&Array.isArray(mesh.controls)?mesh.controls.length:0;
 if(rest){delete mesh.controls;cut=0;left.cut=0;}
 return {doc:out,own,rest,cut,left};
}
/** In place: the mesh.controls entries of doc that select feature `from` select `to` instead. */
function renameControls(doc,from,to){
 if(from===to||!Array.isArray(doc.mesh?.controls))return;
 for(const c of doc.mesh.controls)if(c&&typeof c==='object'&&'select' in c)c.select=reselect(c.select,from,to);
}
// Where a reader takes a face or region name: the paths under a physics entry (of any type that has them), in
// slot_table.json's syntax. "x.*" is a map whose keys are names; "x[]" and "x.y" hold names as string values. A map
// keyed by the physics' own items (a motion, a coil, a contact, a bolt, a load case, ...) is walked through, its keys
// left as they are. The list was derived from slot_table.json and the readers (each key or string of the shipped 3D
// examples replaced by an unknown name, and the reader's refusal read); studio_model3d_rename_slots.cjs fails when a
// 3D slot of the table is neither here nor in its commented exclusions. A name elsewhere is left as it was: the
// engine then refuses it by name, where a wrong rename would change the answer.
export const NAME_PATHS=Object.freeze([
 // maps keyed by boundary names
 'prescribed_temperature.*','convection.*','radiation.*','enclosure_radiation.*','natural_convection.*','inward_heat_flux.*',
 'supports.*','prescribed_displacement.*','traction.*','gauge_pressure.*','prestress_supports.*','prestress_displacement.*',
 'harmonic_load.gauge_pressure.*','harmonic_load.traction.*','static_load.convection.*','static_load.gauge_pressure.*',
 'static_load.inward_heat_flux.*','static_load.prescribed_temperature.*','static_load.traction.*',
 'load_cases.*.gauge_pressure.*','load_cases.*.prescribed_displacement.*','load_cases.*.traction.*',
 'load_path.prescribed_displacement.*','load_pattern.*','control_pattern.*','wheel_traction.*',
 'prescribed_velocity.*','flow.prescribed_velocity.*','flow.traction.*','prescribed_electric_potential.*',
 'electric_potential.*','surface_charge_density.*','inward_current.*','prescribed_relative_humidity.*',
 'prescribed_acoustic_pressure.*','outward_normal_velocity.*','specific_acoustic_impedance.*','frame_mounting.*',
 'wall_sheet_conductance.*','wall_actions.*','boundary.electrical_conductivity.*',
 // maps keyed by region names
 'heat_source_density.*','static_load.heat_source_density.*','material_axes.*','initial_temperature.*',
 'initial_velocity.*','initial_displacement.*','wheel_body_force_density.*','narrow_ducts.*','porous_regions.*',
 // string values that are boundary or region names
 'conductors.*.region','conductors.*.terminals[]','motion.*.region','flux_walls[]','magnetic_walls[]','ports[]',
 'absorbing[]','absorption.at','acoustic_screens.*.between[]','bonded_sheets.*.between[]','perforated_plates.*.between[]',
 'contact.*.between[]','contact.*.boundary','contact.*.master','contact.*.slave','external_resistor.boundaries[]',
 'bolts.*.between[]','joints.*.between[]','connections.links.*.boundaries[]',
 'capacitance_matrix.ground[]','admittance_matrix.ground[]','floating_electrodes[]','floating_electrodes[][]',
 'ground_electrodes[]','terminal_electrode','velocity_symmetry[]','initial_cracks[].lower_region',
 'initial_cracks[].upper_region','interface.lower_regions[]','interface.upper_regions[]','inputs.*.boundary',
 'inputs.*.region','outputs.*.boundary','outputs.*.region','interfaces.*.boundary']);
const pathSegments=p=>p.match(/\[\]|[^.[\]]+/g);
// The maps of NAME_PATHS keyed by region names whose values hold per region (a density, an initial field, an
// orientation, a region's own settings): one value at two names means the same in each region, so a region name
// that two regions shared can be split into both names with no change of the answer.
const REGION_MAPS=Object.freeze(['heat_source_density','static_load.heat_source_density','material_axes',
 'initial_temperature','initial_velocity','initial_displacement','wheel_body_force_density','narrow_ducts','porous_regions']);
// The REGION_MAPS whose values belong to the region's material (a porous frame, a narrow duct's gas, the axes of an
// anisotropic record): a layer that changes its material does not take them to its new region name.
const MATERIAL_MAPS=Object.freeze(['material_axes','narrow_ducts','porous_regions']);
// The strings of NAME_PATHS that name a region: one string cannot name two, so these are told, not split.
const REGION_STRINGS=Object.freeze(['conductors.*.region','motion.*.region','initial_cracks[].lower_region',
 'initial_cracks[].upper_region','interface.lower_regions[]','interface.upper_regions[]','inputs.*.region','outputs.*.region']);
/** The region names of comp, but for feature `f` (and, in a layers feature, for its layer `skip`): each layer's region
 * (its own, else its material), each other feature's region (its own, else its name), and the background. */
function regionNamesBut(comp,f,skip=null){
 const out=new Set(['background']);
 for(const g of comp.features||[]){
  if(g.type==='layers'){for(const l of g.layers||[])if(l!==skip){const r=l?.region??l?.material;if(typeof r==='string')out.add(r);}continue;}
  if(g!==f)out.add(g.region??g.name);
 }
 return out;
}
/** In place: every REGION_MAPS entry of doc's physics at region name `from` is given to `to` too, with the same value
 * (a key `to` already there is left and listed in `kept`); the REGION_STRINGS that name `from` are listed in `told`.
 * Returns {split, kept, told} as "<map> <name>" and "<path>" words. */
function splitRegion(doc,from,to,maps=REGION_MAPS){
 const split=[],kept=[],told=[];
 for(const [k,entry] of Object.entries(doc.physics||{})){
  if(!entry||typeof entry!=='object'||Array.isArray(entry))continue;
  for(const path of maps){
   const segs=path.split('.');let at=entry;for(const s of segs)at=at&&typeof at==='object'?at[s]:undefined;
   if(!at||typeof at!=='object'||Array.isArray(at)||!Object.hasOwn(at,from))continue;
   if(Object.hasOwn(at,to)){if(JSON.stringify(at[to])!==JSON.stringify(at[from]))kept.push(`${path} ${to}`);continue;}
   at[to]=JSON.parse(JSON.stringify(at[from]));split.push(path);
  }
  for(const path of REGION_STRINGS){
   const segs=pathSegments(path);
   const walk=(x,i,where)=>{
    if(i===segs.length){if(x===from)told.push(`${k}.${where}`);return;}
    const s=segs[i];
    if(s==='[]'){if(Array.isArray(x))x.forEach((v,j)=>walk(v,i+1,`${where}[${j}]`));return;}
    if(!x||typeof x!=='object'||Array.isArray(x))return;
    if(s==='*'){for(const [n,v] of Object.entries(x))walk(v,i+1,where?`${where}.${n}`:n);return;}
    if(Object.hasOwn(x,s))walk(x[s],i+1,where?`${where}.${s}`:s);
   };
   walk(entry,0,'');
  }
 }
 return {split,kept,told};
}
/** In place on out (doc after a layer's material edit): a layer whose region is its material moves from region
 * `from` (the old material) to the new one. When another region still has the name `from`, the per-region values of
 * `from` no longer reach the layer: they are given to the new region name too when no other region has that name (a
 * region of its own, as `from` was); when the new name is another region's (the layer merges with it) or void, they
 * are not, and the notice says so. "" when the layer did not share its region. */
function layerRegionSplit(doc,out,key,text){
 const m=/^features\[(\d+)\]\.layers\[(\d+)\]\.material$/.exec(key);if(!m)return '';
 const comp=component(doc),f=comp.features[+m[1]],layer=f?.layers?.[+m[2]];
 if(!layer||layer.region!==undefined||typeof layer.material!=='string')return '';
 const from=layer.material,others=regionNamesBut(comp,f,layer);
 for(const l of f.layers)if(l!==layer){const r=l?.region??l?.material;if(typeof r==='string')others.add(r);}
 if(!others.has(from)||from===text)return '';
 const who=`the layer ${layer.name} and another region`;
 if(text!==''&&!others.has(text)){
  // the values of the old material's region that belong to that material (MATERIAL_MAPS) stay with it: the new
  // material is another one, and they are told instead
  const moved=splitRegion(out,from,text,REGION_MAPS.filter(p=>!MATERIAL_MAPS.includes(p))),own=regionValues(out,from,MATERIAL_MAPS);
  return splitText(from,text,who,moved)+(own.length?` ${listed(own)} of ${from} ${own.length===1?'belongs':'belong'} to ${from}'s material and no longer ${own.length===1?'reaches':'reach'} the layer ${layer.name}, which is ${text} now.`:'');
 }
 const {told}=splitRegion(JSON.parse(JSON.stringify(out)),from,'\u0000'),maps=regionValues(out,from);
 if(!maps.length&&!told.length)return '';
 return ` ${listed([...maps,...told])} of ${from} no longer reach${maps.length+told.length===1?'es':''} the layer ${layer.name}: ${text===''?'a void layer takes none':`${text} is another region's name, and giving it those values would change that region`}.`;
}
/** The REGION_MAPS of doc's physics that hold region name `name`. */
function regionValues(doc,name,maps=REGION_MAPS){
 const out=[];
 for(const entry of Object.values(doc.physics||{})){if(!entry||typeof entry!=='object'||Array.isArray(entry))continue;
  for(const path of maps){let at=entry;for(const s of path.split('.'))at=at&&typeof at==='object'?at[s]:undefined;
   if(at&&typeof at==='object'&&!Array.isArray(at)&&Object.hasOwn(at,name))out.push(path);}}
 return [...new Set(out)];
}
/** The words of a region name that two regions shared and that an edit split: "" when nothing was split or told. */
function splitText(from,to,who,{split,kept,told}){
 let text='';
 if(split.length)text+=` ${listed([...new Set(split)])} of ${from} now also name${split.length===1?'s':''} ${to}, with the same value${split.length===1?'':'s'}: ${from} named ${who} together.`;
 if(kept.length)text+=` ${listed(kept)} already had ${kept.length===1?'a value':'values'} of ${to}, kept as ${kept.length===1?'it was':'they were'}: ${to} does not take the values of ${from}.`;
 if(told.length)text+=` ${listed(told)} still name${told.length===1?'s':''} ${from}, which no longer holds ${to}: change ${told.length===1?'it':'them'} if ${to} belongs there.`;
 return text;
}
/** x with the names at path segments segs renamed by fn: a map's keys at a last "*" (a key whose new name another key
 * already has stays), the strings at a last "[]" or key; anything of another shape is left as it is. */
function renamedAt(x,segs,fn){
 if(!segs.length)return typeof x==='string'?fn(x):x;
 const [s,...rest]=segs;
 if(s==='[]')return Array.isArray(x)?x.map(v=>renamedAt(v,rest,fn)):x;
 if(!x||typeof x!=='object'||Array.isArray(x))return x;
 if(s!=='*')return Object.hasOwn(x,s)?{...x,[s]:renamedAt(x[s],rest,fn)}:x;
 const out={};
 for(const [k,v] of Object.entries(x)){const key=rest.length?k:fn(k);
  if(key!==k&&Object.hasOwn(x,key))out[k]=v;else out[key]=rest.length?renamedAt(v,rest,fn):v;}
 return out;
}
/** A selector (a named selection's region or boundary, a boundary tag's select) with its names renamed: a string,
 * and the parts of {"any"}, {"of"}, {"between"} and {"provenance"}; {"feature": id} by renameId; a material stays. */
function renamedSelector(e,fn,renameId){
 if(typeof e==='string')return fn(e);
 if(Array.isArray(e))return e.map(v=>renamedSelector(v,fn,renameId));
 if(!e||typeof e!=='object')return e;
 const out={};
 for(const [k,v] of Object.entries(e))out[k]=k==='material'?v:k==='feature'?(typeof v==='string'?renameId(v):v)
  :k==='between'&&Array.isArray(v)?v.map(s=>s==='exterior'?s:renamedSelector(s,fn,renameId)):renamedSelector(v,fn,renameId);
 return out;
}
// The face tags of a component: the domain's sides, the extrude route's footprint sides, and void.
const TAGS=new Set(['x0','x1','y0','y1','z0','z1','left','right','bottom','top','void']);
/** The names other than feature f's own that a plain name can mean in comp: the named selections, the regions of the
 * other features and of every layer (a layer's region, else its material), the background, the face tags and the
 * other features' ids. */
function otherNames(comp,f){
 const out=new Set(['background',...TAGS,...Object.keys(comp.selections||{})]);
 for(const e of comp.boundary_tags||[])if(typeof e?.tag==='string')out.add(e.tag);
 for(const g of comp.features||[]){
  if(g.type==='layers')for(const l of g.layers||[]){const r=l?.region??l?.material;if(typeof r==='string')out.add(r);}
  if(g===f)continue;
  out.add(g.id??g.name);if(g.type!=='layers')out.add(g.region??g.name);
 }
 return out;
}
/** In place: the names of feature f (as it was; comp the component before the edit) in doc's named selections,
 * boundary tags and physics entries follow its new name `to`: its name and the names under it ("via.z1" becomes
 * "post.z1"; a layers side face "stack.oxide.via.x0" too), at the places NAME_PATHS lists and in the selectors. A name
 * that only shares its start ("via_2") is not the feature's. The names under a feature follow its id, so they stay
 * when it has an id of its own. A plain "via" follows only when it means the feature alone: it stays when neither its
 * id nor its region followed, and when "via" or the new name is also a selection, a region, a layer's region
 * (a layers feature "silicon" over a layer of silicon), a tag or another feature's id, as it then means that. */
function renameReferences(doc,comp,f,to){
 const from=f.name;if(from===to)return;
 const others=otherNames(comp,f),idFollows=f.id===undefined||f.id===from;
 const plain=(f.region===undefined||idFollows&&f.region!==from)&&!others.has(from)&&!others.has(to);
 const layered=new Map(comp.features.filter(g=>g.type==='layers').map(g=>[g.id??g.name,new Set((g.layers||[]).map(l=>l.name))]));
 const rename=n=>{
  if(n===from)return plain?to:n;
  if(!idFollows)return n;
  if(n.startsWith(`${from}.`))return to+n.slice(from.length);
  const p=n.split('.');        // <layers id>.<layer>.<footprint feature id>.<part>
  if(p.length>3&&p[2]===from&&layered.get(p[0])?.has(p[1])){p[2]=to;return p.join('.');}
  return n;
 };
 renameNames(doc,rename,n=>idFollows&&n===from?to:n);
 // a region name the feature shared with another region (a box "SiO2" beside a layer of SiO2) stays, as it names both;
 // its per-region values are given to the new name too, so the renamed feature keeps what it had
 const own=f.type!=='layers'&&(f.region??f.name)===from,regions=regionNamesBut(comp,f);
 if(!own||!regions.has(from)||regions.has(to))return '';
 return splitText(from,to,`${to} and another region`,splitRegion(doc,from,to));
}
/** In place: fn (and renameId for {"feature": id}) applied to doc's names in its named selections, boundary tags
 * and physics entries (NAME_PATHS); `controls` adds the mesh.controls selects. */
function renameNames(doc,fn,renameId,controls=false){
 const c=component(doc);
 for(const [n,sel] of Object.entries(c.selections||{}))
  if(sel&&typeof sel==='object')c.selections[n]=renamedSelector(sel,fn,renameId);
 for(const e of c.boundary_tags||[])if(e&&typeof e==='object'&&'select' in e)e.select=renamedSelector(e.select,fn,renameId);
 if(controls&&Array.isArray(doc.mesh?.controls))
  for(const e of doc.mesh.controls)if(e&&typeof e==='object'&&'select' in e)e.select=renamedSelector(e.select,fn,renameId);
 for(const [k,entry] of Object.entries(doc.physics||{})){
  if(!entry||typeof entry!=='object'||Array.isArray(entry))continue;
  let out=entry;for(const p of NAME_PATHS)out=renamedAt(out,pathSegments(p),fn);
  doc.physics[k]=out;
 }
}
/** In place: the names under layer `from` of layers feature f follow its new name `to`: "stack.sub" and the names
 * under it ("stack.sub.x0", a side face "stack.sub.via.x0"; the feature's id leads them), wherever renameNames looks
 * and in mesh.controls. The layer's region (its own, else its material) is not its name and stays. */
function renameLayerReferences(doc,f,from,to){
 if(from===to)return;
 const head=`${f.id??f.name}.${from}`,now=`${f.id??f.name}.${to}`;
 renameNames(doc,n=>n===head||n.startsWith(`${head}.`)?now+n.slice(head.length):n,n=>n,true);
}
/** The notice after deleting feature i of doc: "via deleted; Undo restores it.", and what went with it:
 * "via deleted, and its mesh control with it; Undo restores both." */
export function deletedText(doc,i){
 const name=component(doc).features[i].name,{own,rest,cut,left}=featureDeletion(doc,i),total=own+rest+cut+left.gone+left.cut;
 if(!total)return `${name} deleted; Undo restores it.`;
 let text=`${name} deleted${own?(own===1?', and its mesh control with it':`, and its ${own} mesh controls with it`):''}; Undo restores ${total===1?'both':'them all'}.`;
 if(rest)text+=` ${rest===1?'The other mesh control went':`The other ${rest} mesh controls went`} too: a component that holds only a layers feature takes no mesh control.`;
 if(cut)text+=` ${cut===1?'One mesh control stays':`${cut} mesh controls stay`} for the other parts selected with it.`;
 return text+prunedText(left);
}
/** Add a layer row at the top of layers feature i (1 to 32 rows). */
export function addLayer(doc,i){
 const out=copy(doc),f=component(out).features[i];
 if(f.layers.length>=MAX_LAYERS)fail('A layers feature holds 1 to 32 layers.');
 const taken=new Set(f.layers.map(l=>l.name));let name='layer',k=2;while(taken.has(name))name=`layer_${k++}`;
 const last=f.layers.at(-1);f.layers.push({name,thickness:typeof last?.thickness==='number'?last.thickness:1,material:last?.material??null});return out;
}
/** Layer row j of layers feature i removed (at least one stays), with the mesh.controls entries left selecting
 * nothing (a layers region whose material no other layer or feature has, {"material": name}): {doc, left}. */
export function layerRemoval(doc,i,j){
 const out=copy(doc),f=component(out).features[i];
 if(f.layers.length<=1)fail('A layers feature holds 1 to 32 layers.');
 f.layers.splice(j,1);return {doc:out,left:prunedControls(doc,out)};
}
/** Remove layer row j of layers feature i (at least one stays). */
export function removeLayer(doc,i,j){return layerRemoval(doc,i,j).doc;}
/** The notice after removing layer j of layers feature i when mesh controls went with it, else null:
 * "stack.oxide removed; Undo restores both. The mesh control that selected SiO2 went too: nothing of SiO2 is left." */
export function removedLayerText(doc,i,j){
 const f=component(doc).features[i],{left}=layerRemoval(doc,i,j);
 return editedText(`${f.name}.${f.layers[j].name} removed`,left);
}
/** The notice of an edit that took mesh controls along ({gone, cut, names}), or null when it took none. */
function editedText(lead,left){
 const total=left.gone+left.cut;
 return total?`${lead}; Undo restores ${total===1?'both':'them all'}.${prunedText(left)}`:null;
}
/** Delete feature i (Undo restores it). */
export function deleteFeature(doc,i){return featureDeletion(doc,i).doc;}
/**
 * A new feature at the end: a box in the middle of the domain, a layers feature with one slab, a
 * cylinder through the whole domain height at the x-y centre (r a quarter of the smaller x-y extent),
 * a sphere at the centre (r a quarter of the smallest extent). Whether a builder takes it is the
 * check's answer, in the engine's words.
 */
export function addFeature(doc,type,{domain=null}={}){
 const kind=FEATURE_TYPES.find(t=>t.type===type);
 if(!kind)fail(`Unknown feature type ${type}.`);
 if(!kind.available)fail(kind.reason);
 // the domain's numbers: as written, else (a parameter or an expression) as the check evaluated them
 const out=copy(doc),comp=component(out),d=Object.fromEntries(['xmin','xmax','ymin','ymax','zmin','zmax']
  .map(k=>[k,typeof comp.domain?.[k]==='number'?comp.domain[k]:typeof domain?.[k]==='number'?domain[k]:comp.domain?.[k]]));
 const num=v=>typeof v==='number'?v:null;
 const mid=(a,b)=>num(d[a])!==null&&num(d[b])!==null?[(3*d[a]+d[b])/4,(d[a]+3*d[b])/4]:[0,1];
 const material=Object.keys(out.materials||{})[0]??null;
 if(type==='box'){const [x0,x1]=mid('xmin','xmax'),[y0,y1]=mid('ymin','ymax'),[z0,z1]=mid('zmin','zmax');
  comp.features.push({name:uniqueName(comp,'box'),type:'box',xmin:x0,xmax:x1,ymin:y0,ymax:y1,zmin:z0,zmax:z1,material});}
 else if(type==='extrude')comp.features.push(newExtrude(uniqueName(comp,'extrude'),mid('xmin','xmax'),mid('ymin','ymax'),mid('zmin','zmax'),material));
 else if(type==='cylinder'||type==='sphere'){
  const axes=type==='cylinder'?['x','y']:AXES,known=AXES.every(a=>num(d[a+'min'])!==null&&num(d[a+'max'])!==null);
  const c=a=>known?(d[a+'min']+d[a+'max'])/2:0,r=known?Math.min(...axes.map(a=>d[a+'max']-d[a+'min']))/4:0.25;
  comp.features.push(type==='cylinder'
   ?{name:uniqueName(comp,'cylinder'),type:'cylinder',cx:c('x'),cy:c('y'),r,zmin:known?d.zmin:0,zmax:known?d.zmax:1,material}
   :{name:uniqueName(comp,'sphere'),type:'sphere',cx:c('x'),cy:c('y'),cz:c('z'),r,material});}
 else{const [z0,z1]=mid('zmin','zmax');
  comp.features.push({name:uniqueName(comp,'layers'),type:'layers',z0,layers:[{name:'layer',thickness:z1-z0,material}]});}
 return out;
}

// ---- parameters ------------------------------------------------------------------------------

/** Add a parameter (a quantity such as "20 um", a number or an expression). */
export function addParameter(doc,name,value){
 if(!NAME.test(name))fail('A parameter name starts with a letter or _ and holds letters, digits and _.');
 const out=copy(doc),params=out.geometry.parameters||(out.geometry.parameters={});
 if(name in params)fail(`A parameter ${name} already exists.`);
 if(String(value??'').trim()==='')fail('A parameter value cannot be empty.');
 params[name]={value:NUMBER.test(String(value).trim())?Number(value):writtenQuantity(value)};return out;
}
/** Set a parameter's value as typed. */
export function setParameter(doc,name,value){
 const out=copy(doc),params=out.geometry.parameters||{};
 if(!(name in params))fail(`Unknown parameter ${name}.`);
 if(String(value??'').trim()==='')fail('A parameter value cannot be empty.');
 params[name].value=NUMBER.test(String(value).trim())?Number(value):writtenQuantity(value);return out;
}
/** The words of a field key for a person: "features[0].layers[1].thickness" → "stack.oxide thickness". */
export function fieldWords(doc,key){
 const comp=component(doc);
 let m=/^features\[(\d+)\]\.layers\[(\d+)\]\.(\w+)$/.exec(key);
 if(m){const f=comp.features[+m[1]],l=f?.layers?.[+m[2]];return f&&l?`${f.name}.${l.name} ${m[3]}`:key;}
 m=/^features\[(\d+)\]\.profile\./.exec(key);if(m&&comp.features[+m[1]])return profileWords(comp.features[+m[1]],key)??key;
 m=/^features\[(\d+)\]\.(\w+)$/.exec(key);
 if(m){const f=comp.features[+m[1]];return f?`${f.name} ${m[2]}`:key;}
 const p=/^parameters\.(\w+)$/.exec(key);if(p)return `parameter ${p[1]}`;
 return key.replace(/^domain\./,'domain ');
}
/** Field keys in the model's order: the domain, the features in order (each in table order), then the rest. */
function fieldOrder(doc,keys){
 const all=[...fieldsOf(doc,'domain'),...component(doc).features.flatMap((f,i)=>fieldsOf(doc,`feature:${i}`))].map(f=>f.key);
 const rank=k=>{const i=all.indexOf(k);return i<0?all.length:i;};
 return [...keys].sort((a,b)=>rank(a)-rank(b)||(a<b?-1:a>b?1:0));
}
/**
 * Delete a parameter; refused while it is used. usedBy: the check's list for it (field keys).
 * The refusal names its users in feature order: "t_ox is used by stack.oxide thickness."
 */
export function deleteParameter(doc,name,usedBy=[]){
 const out=copy(doc),params=out.geometry.parameters||{};
 if(!(name in params))fail(`Unknown parameter ${name}.`);
 if(usedBy.length)fail(`${name} is used by ${fieldOrder(doc,usedBy).map(k=>fieldWords(doc,k)).join(', ')}.`);
 delete params[name];if(!Object.keys(params).length)delete out.geometry.parameters;return out;
}

// ---- undo: one history of documents for the 3D model (no view state) ----------------------------
// The history keeps one copy of each STEP text of a version 7 CAD document (workspace-model3d-history.mjs).
export {Model3dHistory} from './workspace-model3d-history.mjs';

// ---- refusals and messages -------------------------------------------------------------------

/** The engine's refusal of a component that meshes through meshloom while meshloom is not installed
 * (geometry_engine3d.need_meshloom): Studio keeps its words and adds that Studio is restarted after the install. */
export const MESHER_MISSING_RE=/needs meshloom, which is not installed \(install it with [^)]*\)/;
export const MESHER_RESTART='Restart Studio once it is installed.';
/** The Messages entry of a refusal: the engine's words as written, the code and path under Details; a missing
 * meshloom adds MESHER_RESTART. */
export function refusalMessage(refusal){
 const missing=refusal.code==='E-CONTRACT'&&MESHER_MISSING_RE.test(refusal.refused??'');
 const text=missing?`${String(refusal.refused).replace(/\.?$/,'.')} ${MESHER_RESTART}`:refusal.refused;
 return {text,details:refusal.code?`${refusal.code}${refusal.path?' at '+refusal.path:''}`:(refusal.path||''),
  feature:refusal.feature_index??null};
}
/** The refusal that blocks meshing in a check answer (the shape formed), or null. */
export const meshRefusal=check=>check?.mesh&&check.mesh.ok===false?check.mesh:null;
/**
 * Why Mesh is not offered, or null: a draft, the shape's refusal, the mesh refusal in the
 * engine's words, a running job (slice C's words), no check yet.
 */
/** True for an estimate refusal Studio words itself (Messages shows it once; Mesh and Run point there). */
const plainEstimate=off=>off?.code==='E-MESH-ESTIMATE'&&typeof off.tetrahedra==='number';
const thousands=n=>Number(n).toLocaleString('en-US');
/**
 * A refusal that blocks meshing, as Messages shows it: an estimate refusal in plain words, with the
 * smallest element size the server's estimate accepts; any other refusal in the engine's words.
 */
/** Y2: the one formatter of an estimated mesh time in Studio 3D (Messages, Mesh 1, the header), shared
 * with the geometry lab page: rounded up, never down ("about 45 s" for 44.4 s, "about 2 min" for 60.1 s). */
export {meshTimeText};
/** A count to two significant figures with separators (slice C's rounding): 74830 -> "75,000". */
const twoFigures=n=>{if(!(n>=0))return '0';if(n<100)return String(Math.round(n));const e=Math.pow(10,Math.floor(Math.log10(n))-1);return (Math.round(n/e)*e).toLocaleString('en-US');};
/** Q11: a document's mesh settings as one text: Mesh 1's block and each feature's own element size, as written
 * (a feature without one writes null). Equal texts: the estimate can change only through the geometry. */
export function meshSettings(doc){
 const comp=doc?.geometry?.components?.[Object.keys(doc?.geometry?.components||{})[0]];
 return JSON.stringify([doc?.mesh??null,(comp?.features||[]).map(f=>f.element_size??null)]);
}
/** Q11: the change of Mesh 1's estimate at the same mesh settings ({from, to}), or null: prev and now are
 * {settings, tetrahedra}, settings meshSettings(doc). Nothing is said when the settings differ (an element size
 * changed, Mesh 1's or a feature's) or when both estimates read the same to two figures. The estimate gives no
 * breakdown by term, so the words say only that the geometry changed it (estimateChangeText), not which part. */
export function estimateChange(prev,now){
 if(!prev||!now||prev.settings!==now.settings||twoFigures(prev.tetrahedra)===twoFigures(now.tetrahedra))return null;
 return {from:prev.tetrahedra,to:now.tetrahedra};
}
export const estimateChangeText=c=>c?` · changed from ${twoFigures(c.from)} at the same element size because the geometry changed`:'';
/**
 * Q11r-2: whether two runs' values (their records' values) are on one mesh: 'same', 'different' or 'unknown'.
 * The mesh digest (values.mesh.digest, the server's SHA-256 of the nodes, tetrahedra and regions) decides when
 * both runs have one. A run kept by an older Studio has none: then other node or tetrahedron counts are
 * 'different', an equal key (geometry and mesh text) is 'same', and anything else is 'unknown'. A different
 * mesh is said; the surface ΔT is drawn only on the same one.
 */
export function meshRelation(va,vb){
 const a=va?.mesh,b=vb?.mesh;if(!a||!b)return 'unknown';
 if(typeof a.digest==='string'&&typeof b.digest==='string')return a.digest===b.digest?'same':'different';
 if(a.nodes!==b.nodes||cellCount(a)!==cellCount(b)||a.nodes_per_cell!==b.nodes_per_cell)return 'different';
 return a.key===b.key?'same':'unknown';
}
/** Q11: on Run N's page, the other kept runs whose mesh is different from this one's (meshRelation), with the
 * counts: "Run 1 has a different mesh: 6,774 tetrahedra (this run 19,571)."; '' when none is. */
export function otherMeshText(records,i){
 const m=records[i]?.values?.mesh;if(!m)return '';
 const n=x=>Number(x).toLocaleString('en-US');
 const others=records.map((r,j)=>({j,mesh:r.values?.mesh,values:r.values})).filter(o=>o.j!==i&&o.mesh&&meshRelation(records[i].values,o.values)==='different');
 return others.map(o=>`Run ${o.j+1} has a different mesh: ${n(cellCount(o.mesh))} ${cellWords(o.mesh)} (this run ${n(cellCount(m))}${cellWords(m)===cellWords(o.mesh)?'':` ${cellWords(m)}`}).`).join(' ');
}
/** Q11: above Compare's table when the two runs' meshes are different (meshRelation): the heat-rate rows compare runs on different meshes. */
export const rateMeshText=(a,b)=>{const n=x=>Number(x).toLocaleString('en-US');
 return `Different meshes (A: ${n(cellCount(a.values.mesh))} ${cellWords(a.values.mesh)}, B: ${n(cellCount(b.values.mesh))}${cellWords(a.values.mesh)===cellWords(b.values.mesh)?'':` ${cellWords(b.values.mesh)}`}): the heat-rate rows compare runs on different meshes.`;};
/** Y2: Mesh 1's estimate line: "Estimate 75,000 tetrahedra · about 45 s"; on hexahedra the count is exact:
 * "200 hexahedra of 27 nodes · about 2 s". */
export const studioEstimateText=e=>`${e.hexahedra===undefined?`Estimate ${twoFigures(e.tetrahedra)}`:thousands(e.hexahedra)} ${cellWords(e)} · ${meshTimeText(e.seconds)}`;
/** Y2: the header's meshing step: "Meshing (expected about 45 s)". */
export const meshingLabel=status=>`Meshing (expected ${meshTimeText(status.expected_s)})`;
/** Y2: the header's mesh line while the mesh is refused (no stale Ready or Meshing). */
export const MESH_REFUSED_STATUS='Mesh is not available: see Messages.';
export function meshRefusalText(off,unit){
 if(!plainEstimate(off))return off?.refused??'';
 const u=shownUnit(unit),size=h=>`${Number(Number(h).toPrecision(3))} ${u}`;
 let advice=typeof off.suggested_size==='number'?`Use an element size of at least ${size(off.suggested_size)}.`:'Increase the element size.';
 // V3: with the estimates of both sizes, the smallest the limit takes and one that meshes in about a minute
 if(typeof off.suggested_size==='number'&&typeof off.suggested_tetrahedra==='number'){
  // X4: the server's "under a minute" size (estimated at most 45 s); Q9: it comes first, and the smallest size the
  // limit takes is labelled for what it is, "Finest allowed"
  const finest=`about ${thousands(off.suggested_tetrahedra)} tetrahedra (estimated ${meshTimeText(off.suggested_seconds)}).`;
  advice=minuteOffered(off)
   ?`Element size ${size(off.suggested_minute)}: under a minute (estimated ${meshTimeText(off.minute_seconds)}). Finest allowed: ${size(off.suggested_size)}, ${finest}`
   :`Element size ${size(off.suggested_size)}: ${finest}`;
 }
 return `Component 1 needs about ${thousands(off.tetrahedra)} tetrahedra; the limit is ${thousands(off.limit)}. ${advice}`;
}
// the "under a minute" size is offered beside the finest allowed only when it is another size and the finest
// reads a minute or more (no "about 50 s" beside "under a minute")
const minuteOffered=off=>typeof off.suggested_minute==='number'&&off.suggested_minute!==off.suggested_size
 &&!(typeof off.suggested_seconds==='number'&&off.suggested_seconds<60);
/** X4: a "Use N µm" button per size the estimate refusal names (Q9: the under-a-minute size first, as the text names
 * them); [] for any other refusal. */
export function meshSizeOffers(off,unit){
 if(!plainEstimate(off))return [];
 const u=shownUnit(unit),sizes=[minuteOffered(off)?off.suggested_minute:null,off.suggested_size].filter(h=>typeof h==='number');
 return [...new Set(sizes)].map(h=>({size:h,label:`Use ${Number(Number(h).toPrecision(3))} ${u}`}));
}
export function meshReason({drafts=0,refused=null,check=null,running=false}={},words){
 if(drafts||refused)return blockReason({drafts,refused});
 const off=meshRefusal(check);
 if(plainEstimate(off))return 'Fix 1 problem in Messages to mesh';
 return words.meshBlocked({estimate:check?.mesh?.ok?check.mesh.estimate:null,refused:off?off.refused:null,running});
}
/** Why Mesh and Run are not offered: a refusal, a draft, or (in this step) that they come later. */
export function blockReason({refused=null,drafts=0}={}){
 if(drafts)return `Correct the highlighted ${drafts===1?'field':'fields'} or restore ${drafts===1?'its':'their'} last valid ${drafts===1?'value':'values'} first.`;
 if(refused)return 'Fix 1 problem in Messages to mesh';
 return 'Heat comes in a later step of the 3D model.';
}

// ---- heat transfer (slice D): the thermal.steady3d block of the document ------------------------
export const HEAT='thermal.steady3d';
/** The document's thermal.steady3d block, or null. */
// Q12: the document's one physics entry, whatever its key, as Run reads it (run_kinds.kind_of): the heat block
// when it is of type thermal.steady3d, else null; heatKey is that entry's key, or 'heat' for a new one
const onlyPhysics=doc=>{const p=doc?.physics,keys=p&&typeof p==='object'?Object.keys(p).filter(k=>p[k]&&typeof p[k]==='object'):[];return keys.length===1?keys[0]:null;};
export const heatOf=doc=>{const k=onlyPhysics(doc);return k!==null&&[HEAT,TRANSIENT,JOULE,STRESS].includes(doc.physics[k].type)?doc.physics[k]:null;};   // T1, J1, S1: any heat kind
const heatKey=doc=>heatOf(doc)?onlyPhysics(doc):'heat';
const shownQuantity=v=>String(v).replace(/\^3/g,'³');
/** The materials whose conductivity is three values, and the axes that turn them (on the stress page's own row there). */
function conductivityNote(doc){
 const three=Object.entries(doc.materials||{}).filter(([,m])=>Array.isArray(m?.thermal_conductivity)).map(([n])=>n);
 return three.length?`; ${three.join(', ')}: along the material axes${isStress(doc)?'':axesNote(doc)}`:'';
}
function heatRows(doc,check,refused,checking=false){
 // no heat block: the note says so, no mark; a shape or mesh refusal comes first in Run's reasons, so it is not marked here
 const h=heatOf(doc),off=!!h&&!refused&&!meshRefusal(check)&&check?.run&&check.run.ok===false&&!((isJoule(doc)||isStress(doc))&&check.run.path);   // J1, S1: a path marks its own row
 const rows=[{key:'heat',label:'Heat transfer (3D)',level:2,note:h?'':'not set: Add a fixed temperature',problem:!!off}];
 if(!h)return rows;
 rows.push({key:'heat:k',label:'Thermal conductivity',level:3,note:'from Materials'+conductivityNote(doc),problem:check?.run?.ok===false&&!isStress(doc)&&/^materials\.[^.]+\.thermal_conductivity|^physics\.[^.]+\.material_axes/.test(check.run.path||'')});
 rows.push(...transientRows(doc));            // T1: heat capacity and initial temperature
 // Y6b: one row per fixed-temperature feature; a feature of several faces counts them (Fixed temperature 1 · 3 faces · 300 K)
 // Y6b-4: the count is the server's for a named selection; while a check runs no count is shown (the value only)
 for(const f of fixedFeatures(doc,editRoute(answeredRoute(check,checking,refused),check),check?.display||null,check))
  rows.push({key:`heat:fixed:${f.key}`,label:`Fixed temperature ${f.n}`,level:3,
   // one entry: a selection name the user gave is shown as given; a generated one shows its entry
   note:f.names.length===1?`${f.selection&&!GENERATED.test(f.selection)?f.selection:f.names[0]} · ${shownQuantity(f.value)}`:checking?shownQuantity(f.value):`${plural(f.faces?f.faces.length:f.names.length,'face')} · ${shownQuantity(f.value)}`,problem:false});
 const src=h.heat_source_density;
 if(src!==undefined){
  const list=typeof src==='object'&&src!==null?Object.entries(src):[['every region',src]];
  list.forEach(([region,v],i)=>rows.push({key:`heat:source:${region}`,label:`Heat source ${i+1}`,level:3,note:`${region} · ${shownQuantity(v)}${isTransient(doc)?` · ${windowNote(doc)}`:''}`,problem:false}));
 }
 rows.push({key:'heat:insulated',label:'Insulated',level:3,note:'every other outer face',problem:false});
 return rows;
}
const QNUM=/^([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)(?:\s*(\S.*))?$/;
// a quantity typed in a heat field: a number (in the field's unit) or a number and that unit
function quantity(raw,spec){
 const {label,unit,units,aliases,min,max,shown}=spec;
 const m=QNUM.exec(String(raw??'').trim());
 if(!m)return fail(`Enter ${label.toLowerCase()} as a number or a quantity such as ${min>0?min*100:1} ${shown}.`);
 if(!Number.isFinite(Number(m[1])))return fail(`${m[1]} is not a finite number.`);
 const given=m[2]===undefined||aliases.includes(m[2])?unit:m[2];
 if(!(given in units))return fail(`${m[2]} is not a ${label==='Fixed temperature'?'temperature':label==='Heat source'?'heat source density':'conductivity'} unit (${Object.keys(units).join(', ')}).`);
 const v=inSi(Number(m[1]),given);
 if(v<min||v>max)return fail(betweenText(label,spec.minText??min,spec.maxText??max,shown));
 return `${writtenNumber(m[1])} ${given}`;
}
const T_FIELD={label:'Fixed temperature',unit:'K',units:unitsOf(['prescribed_temperature'],['K']),aliases:['K'],min:1,max:2000,shown:'K'};
const Q_FIELD={label:'Heat source',unit:'W/m^3',units:unitsOf(['heat_source_density'],['W/m^3']),aliases:['W/m^3','W/m³'],min:-1e15,max:1e15,minText:'-1e15',maxText:'1e15',shown:'W/m³'};
const K_FIELD={label:'Thermal conductivity',unit:'W/(m K)',units:unitsOf(['thermal_conductivity'],['W/(m K)']),aliases:['W/(m K)','W/(m·K)','W/m/K'],min:1e-3,max:1e4,shown:'W/(m K)'};
function withHeat(doc){
 const out=copy(doc);out.physics=out.physics||{};
 if(!heatOf(out))out.physics.heat={type:HEAT};
 return out;
}
const heatIn=out=>out.physics[heatKey(out)];
/** Set (or add) the fixed temperature on a boundary name: "300" or "300 K", 1 to 2000 K. */
export function setFixedTemperature(doc,name,raw){
 const value=quantity(raw,T_FIELD),out=withHeat(doc),h=heatIn(out);
 h.prescribed_temperature={...(h.prescribed_temperature||{}),[name]:value};return out;
}
// X1: two-significant-digit grid values strictly beyond a bound, three of them, moving away from it
const sig2=x=>Number(Number(x).toPrecision(2));
function stepAway(v,dir){                         // the next 2-significant-digit value from v in direction dir (+1 up, −1 down)
 if(v===0)return null;
 const a=Math.abs(v),down=(dir<0)===(v>0);       // toward zero in magnitude?
 const e=Math.floor(Math.log10(a)+1e-12),pow=Math.abs(a-10**e)<1e-12*a;
 const step=down&&pow?10**(e-2):10**(e-1);
 let m=down?Math.floor(a/step+1e-9)*step:Math.ceil(a/step-1e-9)*step;
 if(down?m>=a-1e-12*a:m<=a+1e-12*a)m=down?m-step:m+step;
 return Math.sign(v)*sig2(m);
}
/** Y3: v rounded to 2 significant digits toward dir (−1 down, +1 up), so it stays on the inside of v. */
function sig2Toward(v,dir){const r=sig2(v);if(Math.abs(r-v)<=1e-9*Math.abs(v)||(r-v)*dir>=0)return r;return stepAway(r,dir);}   // a value within rounding of the grid is on it
export function gridInside(bound,dir){
 const out=[];let v=bound;
 for(let k=0;k<3;k++){v=stepAway(v,dir);if(v===null)break;out.push(v);}
 return out;
}
/**
 * V10/X1: plain words for "cylinder 'via' crosses the side domain.x1 …" and "… touches domain.x1 at one
 * line …": keep the cylinder strictly inside that side (beyond a domain side it leaves the model), from the
 * side's coordinate (as written, or as the check evaluated it) and r. {text, tries}: tries are grid values
 * one step and more inside the bound, for the view to confirm with the server before it names one
 * (adviceText). Null for other refusals.
 */
export function crossingAdvice(refused,doc,evaluated=null){
 const m=/^cylinder '(.+?)' (crosses the side|touches) domain\.([xy])([01])\b/.exec(refused?.refused||'');
 if(!m)return null;
 const comp=component(doc),unit=comp.length_unit,u=shownUnit(unit),f=comp.features.find(x=>x.name===m[1]);
 const axis=m[3],hi=m[4]==='1',key=`${axis}${hi?'max':'min'}`,c=`c${axis}`;
 const X=inUnit(comp.domain?.[key],unit)??(typeof evaluated?.[key]==='number'?evaluated[key]:null);
 if(!f||X===null)return null;
 const t=x=>`${String(num(x)).replace('-','−')} ${u}`,r=inUnit(f.r,unit),centre=inUnit(f[c],unit);
 const side=m[2]==='touches'?`Cylinder ${f.name} touches the domain side ${axis} = ${t(X)} along a line.`:`Cylinder ${f.name} crosses the domain side ${axis} = ${t(X)}.`;
 const parts=[],tries=[];
 if(r!==null){const b=hi?X-r:X+r;
  parts.push({field:c,head:`Keep ${c} ${hi?'<':'>'} ${t(b)} (${c} ${hi?'+':'−'} r ${hi?'<':'>'} ${t(X)})`});
  tries.push({field:c,values:gridInside(b,hi?-1:1)});}
 else parts.push({field:null,head:`Keep ${c} ${hi?'+':'−'} r ${hi?'<':'>'} ${t(X)}`});
 const room=centre===null?null:hi?X-centre:centre-X;
 if(r!==null&&room!==null&&room>0){parts.push({field:'r',head:`Or r < ${t(room)}`});tries.push({field:'r',values:gridInside(room,-1)});}
 // Y3: a value that leaves one element size between the cylinder and the side, where there is room
 const h=inUnit(doc?.mesh?.element_size,unit),gaps=[];
 if(h!==null&&h>0){
  if(r!==null){const b=hi?X-r:X+r,g=sig2Toward(hi?b-h:b+h,hi?-1:1);gaps.push({field:c,value:g});}
  if(r!==null&&room!==null&&room>h){gaps.push({field:'r',value:sig2Toward(room-h,-1)});}
 }
 const a={side,parts,tries,gaps,size:h!==null&&h>0?t(h):null,unit:u,text:''};a.text=adviceText(a,{});return a;
}
/**
 * Q10: the first line of a geometry or mesh refusal's Details, in the words the page shows: the feature by its
 * kind and name, the side as the main message names it, the component as the tree does ("Component 1", never
 * its key). The engine's code, path and sentence (with its formula) follow under "For support".
 */
export function refusalLead(refusal,doc,evaluated=null){
 if(!refusal)return '';
 const a=crossingAdvice(refusal,doc,evaluated);
 if(a)return a.side.replace(/^Cylinder (.+?) (crosses|touches) /,(m,n,v)=>`Cylinder ${n} in Component 1 ${v} `);
 if(plainEstimate(refusal))return `Mesh 1 of Component 1: its element size gives more tetrahedra than the limit, ${thousands(refusal.limit)}.`;
 if(/has nothing to mesh/.test(refusal.refused||''))return 'Component 1 has nothing to mesh: every region is void (no material).';
 const i=refusal.feature_index??/features\[(\d+)\]/.exec(refusal.path||'')?.[1],f=i===undefined||i===null?null:component(doc)?.features?.[+i];
 const words=String(refusal.refused||'').replace(/component '[^']*'/g,'Component 1');
 return `${f?`${TYPE_LABEL[f.type]||f.type} ${f.name} in Component 1`:'Component 1'}: ${words}`;
}
export const FOR_SUPPORT='For support';
/**
 * X1/Y3: the advice with the values the server confirmed: "Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m leaves
 * one element size (0.1 m) to the side; cx = 0.69 m forms." (gap: the confirmed Y3 values, by field).
 */
export function adviceText(a,confirmed,gap={}){
 const t=x=>`${String(num(x)).replace('-','−')} ${a.unit}`;
 const named=p=>[p.field&&gap[p.field]!==undefined?`${p.field} = ${t(gap[p.field])} leaves one element size (${a.size}) to the side`:null,
  p.field&&confirmed[p.field]!==undefined?`${p.field} = ${t(confirmed[p.field])} forms`:null].filter(Boolean).join('; ');
 return [a.side,...a.parts.map(p=>{const n=named(p);return p.head+(n?`: ${n}`:'')+'.';})].join(' ');
}
/** Y3: a "Use cx = 0.6 m" button per confirmed value, the gap value first in each field. */
export function adviceOffers(a,confirmed,gap={}){
 const t=x=>`${String(num(x)).replace('-','−')} ${a.unit}`,out=[];
 for(const p of a.parts){if(!p.field)continue;
  for(const v of [gap[p.field],confirmed[p.field]])if(v!==undefined&&!out.some(o=>o.field===p.field&&o.value===v))out.push({field:p.field,value:v,label:`Use ${p.field} = ${t(v)}`});}
 return out;
}
/** V1: why Use for → Fixed temperature cannot apply yet (no value, or the field's own problem), or null. */
export function useTemperatureProblem(raw){
 if(!String(raw??'').trim())return 'Type a temperature in K to apply.';
 try{quantity(raw,T_FIELD);return null;}catch(e){return e.message;}
}
/** V1: the Messages line for a fixed temperature as the document holds it. */
export const fixedNoticeText=(name,doc)=>`Fixed temperature ${heatOf(doc)?.prescribed_temperature?.[name]} on ${name}.`;
export function removeFixedTemperature(doc,name){
 const out=copy(doc),h=heatOf(out);if(!h?.prescribed_temperature)return out;
 delete h.prescribed_temperature[name];return out;
}
/** Set (or add) a heat source on a meshed region: W/m^3, -1e15 to 1e15. */
export function setHeatSource(doc,region,raw){
 const value=quantity(raw,Q_FIELD),out=withHeat(doc),h=heatIn(out);
 const src=typeof h.heat_source_density==='object'&&h.heat_source_density!==null?h.heat_source_density:{};
 h.heat_source_density={...src,[region]:value};return out;
}
export function removeHeatSource(doc,region){
 const out=copy(doc),h=heatOf(out);if(!h||h.heat_source_density===undefined)return out;
 if(typeof h.heat_source_density==='object')delete h.heat_source_density[region];
 if(typeof h.heat_source_density!=='object'||!Object.keys(h.heat_source_density).length)delete h.heat_source_density;
 return out;
}
/** A material's thermal conductivity: W/(m K), 0.001 to 10000; three values, "18, 18, 0.35 W/(m K)", follow the material
 * axes in the kinds that read them. */
export function setConductivity(doc,material,raw){
 const three=String(raw??'').includes(','),type=heatOf(doc)?.type;
 if(three&&type!==undefined&&!CONDUCTIVITY_KINDS.includes(type))return fail('This physics takes one thermal conductivity per material.');
 const one=text=>quantity(text,K_FIELD),out=copy(doc);
 const value=three?threeValues(raw,one,'Enter one thermal conductivity, or three along the material axes, such as 18, 18, 0.35 W/(m K).'):one(raw);
 out.materials={...(out.materials||{})};out.materials[material]={...(out.materials[material]||{}),thermal_conductivity:value};return out;
}
/** The meshed regions a heat source can name (the check's display regions). */
export const editableRegions=check=>(check?.display?.regions||[]).map(r=>r.name);

const BUSY='Studio is already running one 3D heat model; wait for it or cancel it.';
/**
 * Why Run is not offered, or null, in this order: a draft, the shape's refusal, the mesh refusal,
 * the reader's refusal (the check's run part), a run going, and the refusal the last run of this
 * very document ended with (the unanchored group, known only on the mesh).
 */
export function runReason({drafts=0,refused=null,check=null,running=false,doc=null,failure=null}={},words){
 if(drafts)return blockReason({drafts});
 if(refused)return 'Fix 1 problem in Messages to run';
 if(!check)return 'Show a 3d component first.';
 const off=meshRefusal(check);if(off)return plainEstimate(off)?'Fix 1 problem in Messages to run':off.refused;
 if(check.run&&check.run.ok===false)return check.run.refused;
 if(running)return BUSY;
 if(failure&&doc&&canonicalJson(failure.document)===canonicalJson(doc))return failure.message;
 return null;
}
/** The index of the latest kept run whose document equals doc (key order aside), or -1. */
export function keptRunFor(doc,records){
 const text=canonicalJson(doc);
 for(let i=records.length-1;i>=0;i--)if([RUN_RECORD,TRANSIENT_RECORD,JOULE_RECORD,STRESS_RECORD,ELASTIC_RECORD,MODES_RECORD,PRESTRESSED_RECORD,...NONLINEAR_RECORDS,...WAVE_RECORDS,EXPLICIT_RECORD,...THERMO_RECORDS].includes(recordKind(records[i].result))&&canonicalJson(records[i].document)===text)return i;
 return -1;
}
export const noNeedText=i=>`No need to run: Run ${i+1} already has these results.`;
/**
 * What Run's reason says when the document equals kept run i: "Run N is up to date with these inputs."
 * when it is the run just finished here (fresh: its index, cleared by any edit), else noNeedText.
 */
/** Z1 across tabs: the server keeps the newest 10 done runs, so a run another tab pushed out answers 404 in these words. */
export const RUN_GONE='no such 3D heat run';
export const runGoneText=n=>`Run ${n} is no longer on the server (the server keeps the newest 10 runs); recompute it to cut, probe or export.`;
/** The record ids after an answer for record i's run id: a 404 for that id marks the record not live (its
 * actions would 404; it offers Recompute). {live, gone}: live a new array when gone, else the same one. */
export function afterRunAnswer(live,i,id,error){
 if(!id||live[i]!==id||error?.message!==RUN_GONE)return {live,gone:false};
 const next=live.slice();next[i]=null;return {live:next,gone:true};
}
export const keptRunText=(i,fresh)=>i===fresh?`Run ${i+1} is up to date with these inputs.`:noNeedText(i);
/** Q1: the dock heading of the 3D model, as the multiphysics model words it: the default before any run;
 * "Run N · solved from the current model" when kept run N holds the document; else the latest run,
 * "Run N · the model changed since; press Run to update". */
export const NOTHING_COMPUTED='Nothing is computed until you press Run';
export function model3dSequenceHeading(doc,records){
 if(isCadDocument(doc))return 'CAD';
 if(!records?.length||!doc)return NOTHING_COMPUTED;
 const i=keptRunFor(doc,records);
 return i>=0?`Run ${i+1} · solved from the current model`:`Run ${records.length} · the model changed since; press Run to update`;
}

/**
 * Y4: one colour map for the surface and the cut, each over its own range (Compare's ΔT keeps deltaColor): blue at the
 * minimum through cyan, green, amber and orange to red at the maximum, saturated all the way (V8: a
 * cut's temperatures often cluster mid-range, where a light-centred map reads as white).
 */
const MAP_STOPS=[[0.231,0.298,0.753],[0.100,0.600,0.850],[0.200,0.720,0.400],[0.950,0.800,0.200],[0.920,0.450,0.120],[0.706,0.016,0.150]];
/** The colour of a node the map has no value for (NaN: the potential of an insulating body), a neutral grey. */
export const NO_VALUE_COLOR=Object.freeze([0.62,0.62,0.62]);
export function temperatureColor(t,tmin,tmax){
 if(!Number.isFinite(t))return [...NO_VALUE_COLOR];
 const u=tmax>tmin?Math.min(1,Math.max(0,(t-tmin)/(tmax-tmin))):0.5,n=MAP_STOPS.length-1,x=u*n,i=Math.min(n-1,Math.floor(x)),f=x-i;
 return MAP_STOPS[i].map((c,k)=>Number((c+(MAP_STOPS[i+1][k]-c)*f).toFixed(3)));
}
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
/** The cut's colours: the same map as the surface (Y4). */
export const cutColor=temperatureColor;
/** Compare's ΔT keeps its earlier cool–warm map over its own range (blue, light grey, red), as before Y4. */
const DELTA_STOPS=[[0.231,0.298,0.753],[0.865,0.865,0.865],[0.706,0.016,0.150]];
export function deltaColor(t,tmin,tmax){
 const u=tmax>tmin?Math.min(1,Math.max(0,(t-tmin)/(tmax-tmin))):0.5,x=u*2,i=Math.min(1,Math.floor(x)),f=x-i;
 return DELTA_STOPS[i].map((c,k)=>Number((c+(DELTA_STOPS[i+1][k]-c)*f).toFixed(3)));
}
/** V8: an sRGB component (0–1) as linear light: three.js treats vertex colours as linear and converts to sRGB on output. */
export const srgbToLinear=c=>c<=0.04045?c/12.92:((c+0.055)/1.055)**2.4;
const sci=v=>Math.abs(v)<1e-3&&v!==0?Number(v).toPrecision(3):String(sig(v));
/** The values table of a run: [label, text] rows. */
/** X7: the regions a document's heat source is set in (its heat_source_density keys), in order; [] without one. */
export const heatSourceRegions=doc=>Object.keys(doc?.physics?.heat?.heat_source_density||{});
/**
 * Q12: the Study step's one line of the active conditions and sources: "Conditions: z0 at 300 K; heat source
 * 1e12 W/m³ in Si (top); every other outer face insulated." Each source is its density and its key as the
 * document writes them. The line states no power: which regions a key takes and their meshed volume are the
 * server's, and the power is the run's Total heat source (total_source), computed on the mesh. check is unused
 * and kept for the caller.
 */
export function studyConditionsText(doc,check){
 const h=heatOf(doc);if(!h)return 'Conditions: none yet; add a fixed temperature under Heat transfer (3D).';
 const parts=Object.entries(h.prescribed_temperature||{}).map(([name,v])=>`${name} at ${shownQuantity(v)}`);
 const src=h.heat_source_density,list=src===undefined?[]:typeof src==='object'&&src!==null?Object.entries(src):[[null,src]];
 for(const [region,v] of list)parts.push(`heat source ${shownQuantity(v)} in ${region===null?'every region':region}`);
 parts.push('every other outer face insulated');
 return `Conditions: ${parts.join('; ')}.`;
}
/** The note of a run saved before heat rates split shared edges (its values have no heat_rate_rule): there a
 * fixed temperature that shares an edge with another took all of the edge's heat, so its row may differ from a
 * new run's ([3D steady heat](thermal_steady3d.md#heat-rate-per-fixed-temperature-name)). */
export const EARLIER_HEAT_RATES='saved before heat rates split shared edges: a fixed temperature that shares an edge with another took all of it. Run again for the current values.';
export function valuesRows(values,unit,{expected=null,sources=[],document=null}={}){
 const per=UNITS[unit]||1,u=shownUnit(unit);
 // a node on an interface (the live run's values name the regions around it): "at the A / B interface"
 const at=t=>`(${t.position_m.map(x=>sig(x/per,3)).join(', ')}) ${u}`;
 const place=t=>Array.isArray(t.regions)&&t.regions.length>1?`${sig(t.value)} ${t.unit} at the ${t.regions.join(' / ')} interface, ${at(t)}`
  :`${sig(t.value)} ${t.unit} in ${t.region} at ${at(t)}`;
 const rows=[['Temperature, max (whole model)',place(values.temperature_max)],['Temperature, min (whole model)',place(values.temperature_min)]];
 // X7: where the heat comes from: "4 W in Si (top)" (the run's total source, the regions of its document)
 if(sources.length)rows.push(['Heat source',`${sig(values.total_source.value)} ${values.total_source.unit} in ${sources.join(', ')}`]);
 for(const [name,q] of Object.entries(values.heat_rate_by_selection||{})){
  // a generated key names its feature in that run's document: "Fixed temperature 2 (fixed_temperature_7)"
  const f=document?fixedFeatures(document,'meshloom',null).find(x=>x.selection===name):null;
  rows.push([`Heat rate through ${f?`Fixed temperature ${f.n} (${name})`:name}`,`${sig(q.value)} ${q.unit}`]);
  if(name==='z0'&&expected)rows.push(['Expected heat rate',`${expected.shown} (parallel formula)`]);
 }
 if(Object.keys(values.heat_rate_by_selection||{}).length>1&&!values.heat_rate_rule)rows.push(['Heat rates',EARLIER_HEAT_RATES]);
 rows.push(['Total heat source',`${sig(values.total_source.value)} ${values.total_source.unit}`]);
 rows.push(['Energy balance residual',`${sci(values.balance_residual.value)} ${values.balance_residual.unit} (${sci(values.relative_balance_residual.value)} of the summed heat rates)`]);
 return rows;
}
/** V7: a duration as people read it: "1.2 s", "1 min 24 s". */
export function durationText(seconds){
 const s=Math.max(0,Number(seconds)||0);
 if(s<60)return `${Number(s.toFixed(s<10?1:0))} s`;
 const r=Math.round(s);return `${Math.floor(r/60)} min ${r%60} s`;
}
/** V7: the Messages line when a mesh is ready: "Meshed Component 1 in 1.2 s: 1,551 nodes, …". */
export function meshDoneText(view,status){
 const s=view.stats,n=x=>Number(x).toLocaleString('en-US');
 const how=status?.reused?' (the kept mesh of this geometry and mesh block)':` in ${durationText(status?.elapsed_s)}`;
 return `Meshed Component 1${how}: ${n(s.nodes)} nodes, ${n(cellCount(s))} ${cellWords(s)}, ${plural(s.regions,'region')}.`;
}
/** V7: the label over the Mesh 1 page's stats when they are no longer the document's mesh, or null. */
export const keptMeshLabel=(view,check)=>!view||!check?.mesh?null:check.mesh.ok&&check.mesh.key===view.key?null:'Kept mesh (before the last change)';
/** V5: where an extreme is, in the Settings table's words without coordinates: "at the A / B interface" or "in A". */
export const placeWords=t=>Array.isArray(t.regions)&&t.regions.length>1?`at the ${t.regions.join(' / ')} interface`:`in ${t.region}`;
/** V5: the Messages line after a run: "Run 1 complete: maximum 336.05 K at the SiO2 / Si (top) interface. …". */
export const runCompleteText=(i,values)=>{const t=values.temperature_max;
 return `Run ${i+1} complete: maximum ${sig(t.value)} ${t.unit||'K'} ${placeWords(t)}. Its results belong to that run; editing the model does not change them.`;};
/** The sign of a heat rate (galerkin: a reaction heat rate is positive when it injects heat). */
export const HEAT_RATE_SIGN='Heat rate: positive into the model, negative out of it (a fixed temperature that removes heat shows a negative rate).';
/** The colour bar's title: it spans the surface temperatures; the table's Tmax and Tmin are the whole model's. */
export const colourBarTitle='Surface temperature';
/** U7: the view toolbar's Regions control: each region that is drawn (not void), shown unless hidden. */
export const regionToggles=(view,hidden)=>(view?.regions||[]).filter(r=>!r.void).map(r=>({name:r.name,shown:!hidden.has(r.name)}));
/** V9: each of a face's names with its reach: [name, "only this face" | "also selects face 3, face 7"] (from the check's display). */
export function nameScopes(view,face){
 return face.names.map(n=>{const others=(view?.faces||[]).filter(f=>f.id!==face.id&&f.names.includes(n)).map(f=>`face ${f.id}`);
  return [n,others.length?`also selects ${others.join(', ')}`:'only this face'];});
}
/** Q3: the Names panel's lists: {own: the names that select only this face (shown first, in bold),
 * shared: [name, "also selects face 3"] for the names other faces share}. */
export function namesPanel(view,face){
 const scopes=nameScopes(view,face);
 return {own:scopes.filter(([,s])=>s==='only this face').map(([n])=>n),shared:scopes.filter(([,s])=>s!=='only this face')};
}
export const OWN_NAMES_HEAD='Selects only this face:';
export const SHARED_NAMES_HEAD='Shared with other faces:';
export const NO_OWN_NAME='No name selects only this face.';
/** V9: for an interior face, how to see it: hide the region on its + side (above it for a z face) with Regions. */
export function interiorHint(face){
 if(face.exterior||!face.plus?.length)return null;
 // a face with no axis (a sloped extrude side, a curved face) has no + side to name
 const where=face.axis==='z'?'the region above it':face.axis==null?'the region on one side of it':`the region on its +${face.axis} side`;
 return `Interior face: hide ${face.plus.join(', ')}, ${where}, with Regions in the view toolbar to see it.`;
}
/** U7: the line under a face's names: each one picks this face (some also pick others). */
const sig6=x=>Number(Number(x).toPrecision(6));
/** U5: the cut's own legend, for its own colour range: "Cut z = 505 µm: 300–336.051 K". */
/** X6: the line under the surface bar: the colours' span (the surface's) and the whole model's Tmax (the record's values). */
// Y5: the whole model's Tmax is named only when it differs from the surface maximum as shown (6 significant digits)
// Q8: when the two differ, the region the hottest point is inside, so the colours' top end is explained. Only a
// node inside one region can differ: the surface map holds every interface node (Q8r), so a Tmax at an interface
// is on the map and equals the surface maximum
export const surfaceSpanText=(surface,values)=>{const hi=sig6(surface.temperature_max.value),t=values.temperature_max,top=sig6(t.value);
 return `Colours span the surface, ${sig6(surface.temperature_min.value)}–${hi} K.`+(top===hi?'':` Hottest point ${top} K is inside ${t.region}, not on the outer surface.`);};
/** Y5: the surface bar's right end is marked as the surface's maximum. */
export const SURFACE_END='(surface)';
/**
 * Y4: the line under the cut legend: a cut's own range is often a few kelvin, so its colours stretch the
 * P1 field's mesh-scale variation (it halves or better when the element size halves); the line says so.
 */
/**
 * P1: the middle of each layer of every layers feature, for the Section box: [{feature, layer, z0, z1, middle,
 * label, value}] bottom first, from the check's evaluated z ranges (pm-exact on the server, in the component's
 * unit). middle is (z0 + z1) / 2; value is String(middle), the shortest decimal that reads back to that double.
 * [] until the check has answered, or without a layers feature.
 */
export function layerMiddles(doc,check){
 const comp=component(doc),d=check?.domain;if(!comp||!Array.isArray(check?.features)||!Number.isFinite(d?.zmin)||!Number.isFinite(d?.zmax))return [];
 const u=shownUnit(comp.length_unit),out=[];
 comp.features.forEach((f,i)=>{
  const ranges=check.features[i]?.layers;
  if(f.type!=='layers'||!Array.isArray(ranges)||ranges.length!==f.layers.length)return;
  // P10: the part of each layer the model holds, its range clipped to the check's domain; none, not offered
  f.layers.forEach((l,j)=>{const z0=Math.max(ranges[j][0],d.zmin),z1=Math.min(ranges[j][1],d.zmax);if(!(z1>z0))return;
   const middle=(z0+z1)/2;
   out.push({feature:f.name,layer:l.name,z0,z1,middle,value:String(middle),label:`${l.name} (${f.name}) · ${num(z0)}–${num(z1)} ${u}`});});
 });
 return out;
}
/** P10: the select of the layers' middles beside the Section box. state: 'checking' (no answer yet), 'refused'
 * (the geometry is refused) or 'checked'; without rows its one disabled option says which. */
export function layerSelectHtml(rows,state){
 const first=rows.length?'Middle of a layer…':state==='refused'?'No layers to offer: the geometry is refused (see Messages)':state==='checked'?'No layer lies inside the domain':'Checking…';
 return `<select id="m3-section-layer" aria-label="middle of a layer"${rows.length?'':' disabled'}><option value="">${escHtml(first)}</option>`+
  rows.map(r=>`<option value="${escHtml(r.value)}">${escHtml(r.label)}</option>`).join('')+`</select>`;
}
/** P10: the section after the server's /section answer (an outline, {ok:false, refused} or a thrown error): a
 * refused section is not applied, so the drawn one stays (the box shows it) and Messages carries the words. */
export function sectionAnswer(before,asked,answer){
 if(answer instanceof Error)return {section:before,notice:answer.message};
 if(!answer||answer.ok===false)return {section:before,notice:answer?.refused??'The section could not be drawn.'};
 return {section:{...asked,outline:answer},notice:null};
}
export const hasLayers=doc=>!!component(doc)?.features?.some(f=>f.type==='layers');
/** Q5: the accessible names of the two Cut (CSV) links: the run page's names the run and the cut, the
 * view toolbar's the section it shows. */
export const runCutName=(i,cut,unit)=>`Cut (CSV) of Run ${i+1} at ${cut.axis} = ${cut.at} ${shownUnit(unit)}`;
export const SECTION_CUT_NAME='Cut (CSV) of the section shown';
// Q7: in plain words; why mesh-scale steps show goes under the line's Details (CUT_STEPS_HELP)
/** The unit of a cut's values after a number: " K", " Pa"; '' for a plain number. */
export const cutUnit=cut=>{const unit=cut.temperature_min.unit??'K';return unit===''||unit==='1'?'':` ${unit}`;};
export const cutSpanText=(cut,axis,at,unit)=>{const lo=cut.temperature_min.value,hi=cut.temperature_max.value;
 return `Colours use this cut's range, ${sig6(lo)}–${sig6(hi)}${cutUnit(cut)} (${String(Number((hi-lo).toPrecision(3)))}${cutUnit(cut)}).`;};
export const CUT_STEPS_SUMMARY='Why steps show';
export const CUT_STEPS_HELP='The colours stretch the cut\'s own range, so the mesh-scale steps of the P1 field show; they halve or better when the element size halves.';
export const cutLegend=(cut,unit)=>`Cut ${cut.axis} = ${cut.at} ${shownUnit(unit)}: ${sig6(cut.temperature_min.value)}–${sig6(cut.temperature_max.value)}${cutUnit(cut)}`;
/** U5: a saved cut's file name, with the model and the plane: "via-in-a-layer-stack-3d-heat-cut-z-505um.csv"
 * (the unit as the document writes it, in ASCII). The CSV's columns stay in metres (F7). */
export function cutFileName(model,axis,at,unit){
 const slug=String(model||'').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-+|-+$/g,'')||'model';
 return `${slug}-cut-${axis}-${at}${unit}.csv`;
}

// ---- card 2's expected heat rate (the parallel formula) ------------------------------------------
/** A quantity "<number> <unit>" with exactly that unit (spaces aside), or null. */
function quantityIn(text,unit){
 if(typeof text==='number')return null;
 const m=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*?)\s*$/.exec(String(text??''));
 return m&&m[2].replace(/\s+/g,' ')===unit?Number(m[1]):null;
}
/**
 * The design's expected heat rate of a cylinder through a slab, from the document:
 * Q = ΔT/L · (k_v·πr² + k_s·(A − πr²)), with A and L the domain's area and height, r the cylinder's
 * radius, k_v and k_s the cylinder's and the background's conductivity and ΔT the difference of the
 * fixed temperatures on z0 and z1. It applies only to one cylinder through the whole slab height,
 * fixed temperatures on exactly z0 and z1 and no heat source, with every value a number or a
 * quantity here (a parameter or an expression is the server's to evaluate): else null.
 * {value (W), shown ("31.99 W"), text ("Expected heat rate 31.99 W (parallel formula)")}.
 */
export function expectedHeatRate(doc){
 const h=heatOf(doc);if(!h||h.heat_source_density!==undefined)return null;
 const fixed=h.prescribed_temperature||{},names=Object.keys(fixed).sort();
 if(names.length!==2||names[0]!=='z0'||names[1]!=='z1')return null;
 const comp=component(doc),unit=comp.length_unit,d=comp.domain||{},feats=comp.features||[];
 if(feats.length!==1||feats[0].type!=='cylinder')return null;
 const f=feats[0],len=v=>{const x=inUnit(v,unit);return x===null?null:x*UNITS[unit];};
 if(typeof f.r!=='number'||[d.xmin,d.xmax,d.ymin,d.ymax,d.zmin,d.zmax,f.zmin,f.zmax].some(v=>typeof v!=='number'))return null;
 if(f.zmin!==d.zmin||f.zmax!==d.zmax)return null;
 const k=name=>quantityIn(doc.materials?.[name]?.thermal_conductivity,'W/(m K)');
 const kv=k(f.material),ks=k(comp.background?.material);
 const t0=quantityIn(fixed.z0,'K'),t1=quantityIn(fixed.z1,'K');
 if([kv,ks,t0,t1].some(v=>v===null))return null;
 const A=len(d.xmax-d.xmin)*len(d.ymax-d.ymin),L=len(d.zmax-d.zmin),disc=Math.PI*len(f.r)**2;
 const value=Math.abs(t1-t0)/L*(kv*disc+ks*(A-disc)),shown=`${Number(value.toPrecision(4))} W`;
 return {value,shown,text:`Expected heat rate ${shown} (parallel formula)`};
}

const clock=s=>`${Math.floor(s/60)}:${String(Math.floor(s%60)).padStart(2,'0')}`;
/** The one-line progress of a run status answer. */
export function runProgress(s){
 if(s.status==='cancelled')return 'Run cancelled; nothing kept.';
 if(s.status==='error')return 'Run failed: '+(s.error?.message||'unknown error');
 if(s.status==='confirm')return 'Waiting for you to confirm the solve'+solveEstimateText(s.error?.estimate??s.solve_estimate);
 if(s.status==='done')return 'Done';
 if(s.status==='stopped')return 'Stopped: '+(s.error?.message||'the load path stopped');   // a load path's converged part is kept
 return `${{mesh:'Meshing',solve:'Solving',done:'Done'}[s.step]||'Running'} · ${clock(s.elapsed_s||0)}`+(s.longer_than_estimate?' · taking longer than the estimate':'')+solveEstimateText(s.solve_estimate);
}
/** A time for people: whole seconds below 90 s, else whole minutes. */
const duration=t=>t<90?`${Math.max(1,Math.round(t))} s`:`${Math.round(t/60)} min`;
/** A time range: "about 20–40 s", "about 2–9 min", "about 40 s–3 min". */
export function durationRange(lo,hi){
 const a=duration(lo),b=duration(hi);
 if(a===b)return `about ${a}`;
 const [an,au]=a.split(' '),[bn,bu]=b.split(' ');
 return au===bu?`about ${an}–${bn} ${bu}`:`about ${a}–${b}`;
}
/** 3D flow: the solve's estimate (a time range from a slender duct to a compact block, and the memory of a compact
 * one; fitted to runs on one machine), or ''. */
export function solveEstimateText(e){
 if(!e)return '';
 if(e.element_steps!==undefined)return ` · ${explicitCostText(e)}`;   // X1: the explicit kind's cost
 if(e.edges!==undefined)return ` · estimate for ${e.edges.toLocaleString('en-US')} edges: ${durationRange(e.seconds_low,e.seconds_high)} and up to `+   // moving conductors
  `${e.memory_gib} GiB (${e.note})`;
 return ` · estimate for ${e.tetrahedra.toLocaleString('en-US')} tetrahedra: ${durationRange(e.seconds_low,e.seconds_high)} and up to `+
  `${e.memory_mb.toLocaleString('en-US')} MB (${e.note}${e.newton?'; more Newton steps take longer':''})`;
}
/**
 * The boundary name "Use for → Fixed temperature" writes for a picked face: of the names that select
 * it alone, the one of the latest feature (later features win where they meet), else the first.
 */
/** Y6b-1: the boundary name an open tree node stands for (a fixed temperature or a selection), or null. */
export function nodeBoundary(key){const m=/^(?:heat:fixed|selection):(.+)$/.exec(key||'');return m?m[1]:null;}
/**
 * Y6b-1: the faces (ids, ascending) a boundary name resolves to in the check's display: a selection of the
 * document by its boundary (a name, or {"any": [...]}), else the faces whose names or tag include the name.
 */
export function boundaryFaces(view,doc,name,depth=0){
 const comp=doc?.geometry?.components?.[componentName(doc)]||{},out=new Set();
 const add=sel=>{
  if(typeof sel==='string'){
   if(depth<4&&comp.selections?.[sel]&&sel!==name)for(const id of boundaryFaces(view,doc,sel,depth+1))out.add(id);
   else for(const f of view?.faces||[])if(f.tag===sel||(f.names||f.alone||[]).includes(sel))out.add(f.id);
  }else if(Array.isArray(sel?.any))sel.any.forEach(add);
 };
 const own=comp.selections?.[name];
 add(own&&depth<4?own.boundary:name);
 return [...out].sort((a,b)=>a-b);
}
/**
 * Y6b-4: the faces a name resolves to: the server's (check.selections[].entries) for a named boundary
 * selection the check answered; otherwise the client's own resolution from the display faces
 * (boundaryFaces): a check not answered yet, a plain boundary key, or the builder and extrude routes,
 * whose check answers no selections.
 */
/** The server's words for a named selection it does not resolve (the builder and extrude routes take none), or null. */
export function selectionRefusal(check,name){const s=(check?.selections||[]).find(x=>x.name===name);return typeof s?.refused==='string'?s.refused:null;}
export function resolvedFaces(view,doc,check,name,route=null){
 const s=(check?.selections||[]).find(x=>x.name===name);
 if(s&&s.kind!=='boundary')return [];      // a region selection names no face
 if(s)return Array.isArray(s.entries)?[...s.entries].sort((a,b)=>a-b):[];      // a route that takes no selections: none
 // the server's faces for a prescribed key (check.boundary_keys), resolved on the document's own route
 const k=(check?.boundary_keys||[]).find(x=>x.key===name);
 if(k&&Array.isArray(k.faces))return [...k.faces].sort((a,b)=>a-b);
 return boundaryFaces(view,doc,route==='extrude'?EXTRUDE_TAG[name]||name:name);
}
const faceList=ids=>ids.join(', ');
/**
 * The words that refuse an edit whose written name the server resolves to other faces than the edit
 * means (Use for → Fixed temperature: the picked face, or on the extrude route its side; Add picked face:
 * the feature's faces with it), or null when they are the same.
 */
export function writtenFacesProblem({name,faceId,expected,server,feature=null}){
 const e=[...new Set(expected)].sort((a,b)=>a-b),s=[...new Set(server)].sort((a,b)=>a-b);
 if(e.length===s.length&&e.every((x,i)=>x===s[i]))return null;
 const extra=s.filter(x=>!e.includes(x));
 if(feature!==null&&extra.length)return `Adding face ${faceId} to Fixed temperature ${feature} would also take faces ${faceList(extra)}; nothing was changed.`;
 return `The name ${name} written for face ${faceId} covers ${s.length?`faces ${faceList(s)}`:'no face'} on the server, not face ${faceId} alone; nothing was changed.`;
}
/** The extrude route's side, as Messages states it after a fixed temperature on it. */
export const sideText=(name,faces,tag)=>`${name} covers faces ${faceList(faces)} (the ${tag} side).`;
/** The display tag an extrude-route side name stands for (left → x0, …), or null. */
export const extrudeTagOf=name=>({left:'x0',right:'x1',bottom:'y0',top:'y1',z0:'z0',z1:'z1'})[name]??null;
/** Y6b-2: a domain-side tag (x0 … z1). */
const SIDE_TAG=/^[xyz][01]$/;
/**
 * Y6b-2: the boundary name to fill for a picked face, in the model's own style: when the model already
 * names a boundary by a domain-side tag (a fixed temperature key, or a selection whose boundary is one)
 * and the face carries a tag no other face carries, that tag ("z1"); otherwise boundaryNameFor's name.
 * Y6b-3: on the extrude route, the face's side (left, right, bottom, top, z0, z1), else null.
 */
export function styledBoundaryName(face,doc,view,featureIds,route){
 if(route==='extrude')return EXTRUDE_NAME[face?.tag]||null;      // Y6b-3: the route takes its sides' names only
 const comp=doc?.geometry?.components?.[componentName(doc)]||{};
 const used=[...Object.keys(doc?.physics?.heat?.prescribed_temperature||{}),
  ...Object.values(comp.selections||{}).flatMap(s=>typeof s?.boundary==='string'?[s.boundary]:Array.isArray(s?.boundary?.any)?s.boundary.any:[])].some(n=>typeof n==='string'&&SIDE_TAG.test(n));
 const tag=face?.tag;
 if(used&&tag&&SIDE_TAG.test(tag)&&(view?.faces||[]).filter(f=>f.tag===tag).length===1)return tag;
 return boundaryNameFor(face,featureIds);
}
export function boundaryNameFor(face,featureIds){
 const alone=face?.alone||[];if(!alone.length)return null;
 const rank=n=>featureIds.indexOf(n.split('.')[0]);
 return [...alone].sort((a,b)=>rank(b)-rank(a))[0];
}

// ---- Y6b: selection lists from picked faces (§4.1) ----
// the 3D component the check names (componentName), not the first component of the document
const comp0=d=>d?.geometry?.components?.[componentName(d)]||{};
const GROUPED=route=>route==='builder'||route==='extrude';
// the extrude route's faces carry its tags only: z0, z1 and the footprint's sides (thermal_steady3d.md)
const EXTRUDE_NAME={x0:'left',x1:'right',y0:'bottom',y1:'top',z0:'z0',z1:'z1'};
const EXTRUDE_TAG={left:'x0',right:'x1',bottom:'y0',top:'y1'};
const anyOf=s=>Array.isArray(s?.boundary?.any)&&s.boundary.any.every(x=>typeof x==='string')?s.boundary.any:null;
/**
 * The mesh route of the current document (extrude, builder or meshloom): the route the check answer names
 * (the run's own choice, simcase.thermal3d_mesh_route, answered also when the mesh estimate is refused),
 * only from an answer for the current document; null while a check runs or after a refusal.
 */
export function answeredRoute(check,checking=false,refused=null){return !checking&&!refused&&check?.ok?check.route??null:null;}
/**
 * Whether the current component takes named selections, from the check's selections_taken (the rule the run's
 * refusal uses: not with a cylinder or a sphere); true when the answer does not say.
 */
export function takesSelections(check){return check?.selections_taken!==false;}
export const NO_SELECTIONS='A component with cylinders or spheres takes no selections yet.';
/**
 * The rule the page edits fixed temperatures by: the route, except that a meshloom-route component that takes no
 * selections (general cylinders and spheres) is edited as on the builder route, one key per face, so a document
 * the page writes is one the run takes.
 */
export function editRoute(route,check){return route==='meshloom'&&!takesSelections(check)?'builder':route;}
/** What the page says where it needs the route and has none yet. */
export const ROUTE_WAIT='Wait for the check to answer, then use the face.';
/**
 * What the Fixed temperature page says while the current document has no route: a check is running, or the
 * geometry is refused (null once the check has answered). The page keeps the key's Temperature meanwhile.
 */
export const FIXED_WAIT='The check is running: adding or removing faces and Delete wait for its answer.';
export const FIXED_REFUSED='The geometry is refused (see Messages): fix it, then add or remove faces or delete this fixed temperature.';
export function fixedWaitText({checking=false,refused=null}={}){return checking?FIXED_WAIT:refused?FIXED_REFUSED:null;}
/**
 * What decides a document's mesh route (simcase.thermal3d_mesh_route): the 3D component's name and the types of its
 * features, in order (one lone layers feature: extrude; any cylinder or sphere: builder; else meshloom). Nothing else
 * (lengths, parameters, materials, the mesh block, physics) does.
 */
export function routeBasis(doc){return JSON.stringify([componentName(doc),(comp0(doc).features||[]).map(f=>f?.type??null)]);}
/** A route remembered from an answer ({route, basis}) counts only for a document of the same basis. */
export function rememberedRoute(memo,doc){return memo&&doc&&memo.basis===routeBasis(doc)?memo.route:null;}
export const FIXED_ONE_KEY=key=>`Only ${key} is set here; the fixed temperature's other keys, if any, appear when the check answers.`;
/**
 * The Fixed temperature page while the current document has no route (a check running, or the geometry refused):
 * {route, key, keys, names, value, selection, words, oneKey}. Its keys are grouped by a route remembered for this
 * document's basis; without one the page sets the open key alone and says so (oneKey), so a split is never silent.
 */
export function fixedPageWithoutRoute(doc,key,memo,state={}){
 const route=rememberedRoute(memo,doc),value=heatOf(doc)?.prescribed_temperature?.[key];
 const f=(route?fixedFeatures(doc,route,null).find(x=>x.keys.includes(key)):null)||{key,keys:[key],names:[key],value,selection:null};
 return {route,key:f.key,keys:f.keys,names:f.names,value:f.value,selection:f.selection,words:fixedWaitText(state),oneKey:route?null:FIXED_ONE_KEY(key)};
}
/**
 * The commit guard of an edit that waited for the server (Add picked face, Use for → Fixed temperature, Add fixed
 * temperature, Use for → New selection): null when the model is still the object the edit was built from, else
 * the words that nothing was done. Each edit makes a new model object, so identity is the test.
 */
export const CHANGED_WHILE_CHECKING='The model changed while the check ran;';
export const SELECTION_NOT_MADE='no selection was made. Use the face again.';
export function staleEdit(built,now,what){return built===now?null:`${CHANGED_WHILE_CHECKING} ${what}`;}
export const ROUTE_REFUSED='The geometry is refused (see Messages): fix it, then use the face.';
/** Why a picked face cannot be placed in a fixed temperature now: no route yet (ROUTE_WAIT), or the current document
 * refused while no check runs (ROUTE_REFUSED); null with a route. */
export function faceRouteProblem(route,{checking=false,refused=null}={}){return route?null:!checking&&refused?ROUTE_REFUSED:ROUTE_WAIT;}
/**
 * Y6b: the fixed-temperature features of a document, in order: {n, key (its tree node), keys, names (one per
 * listed face), value, selection, readOnly, faces}. On the meshloom route each key is a feature. A key that names a
 * selection holds that selection, whatever its name and form (selection: the name): an any-list of
 * names lists its entries, a plain name is a one-entry list, and any other form is readOnly (names: the key; its
 * faces are the server's). The builder and extrude routes take no selections: there a feature is one key per face,
 * and keys with equal values are one feature (the format has no feature id, so two features added separately with
 * equal values show as one).
 */
export function fixedFeatures(doc,route,view,check=null){
 const comp=comp0(doc),out=[];
 for(const [k,v] of Object.entries(heatOf(doc)?.prescribed_temperature||{})){
  const g=GROUPED(route)?out.find(f=>f.value===v):null;
  if(g){g.keys.push(k);g.names.push(k);continue;}
  const s=!GROUPED(route)?comp.selections?.[k]:undefined;      // a key that names a selection holds it, whatever its name
  const list=s===undefined?null:anyOf(s)||(typeof s?.boundary==='string'?[s.boundary]:null);
  out.push({n:out.length+1,key:k,keys:[k],names:list?[...list]:[k],value:v,selection:s===undefined?null:k,readOnly:s!==undefined&&!list});
 }
 const facesOf=n=>resolvedFaces(view,doc,check,n,route);
 for(const f of out)f.faces=!view?null:f.selection&&(check?.selections||[]).some(s=>s.name===f.selection)?resolvedFaces(view,doc,check,f.selection)
  :[...new Set(f.names.flatMap(facesOf))].sort((a,b)=>a-b);
 return out;
}
function featureOf(doc,route,view,key,check=null){
 const all=fixedFeatures(doc,route,view,check),f=all.find(x=>x.key===key);
 if(!f)throw new Error(`No fixed temperature on ${key}.`);
 return [f,all];
}
const renamed=(obj,from,to)=>Object.fromEntries(Object.entries(obj).map(([k,v])=>[k===from?to:k,v]));
function pickedName(doc,view,faceId,featureIds,route){
 const face=(view?.faces||[]).find(x=>x.id===faceId);
 if(route==='extrude'){                // a domain side by its extrude name: all of that side's faces
  const name=EXTRUDE_NAME[face?.tag];
  if(!name)throw new Error(`On the extrude route a fixed temperature takes a domain side; face ${faceId} is not on one.`);
  return name;
 }
 const name=face?styledBoundaryName(face,doc,view,featureIds):null;
 if(!name)throw new Error(`No single name selects face ${faceId} alone.`);
 return name;
}
/**
 * Y6b: Add picked face on Fixed temperature N: {doc, key} with the face's name (Y6b-2's rule) added. Meshloom:
 * a second face turns the key into selections[fixed_temperature_N] = {"boundary": {"any": [...]}} with one key
 * on it, in the key's place. Builder and extrude: one key per face, same value, after the feature's keys;
 * on the extrude route the key is the face's side (left, right, bottom, top, z0, z1), which holds all its faces.
 * A face already in a fixed temperature is refused ("Face 5 is already in Fixed temperature 1.").
 */
/**
 * The node an open page follows to after an edit, Undo or Redo: {selection, names}, where names are the face names
 * of the feature the page last showed. A Fixed temperature follows its key: the feature that now holds the key,
 * else the one with a name the open feature had, else Heat transfer (3D). A generated selection's page follows its
 * feature the same way once the selection is gone; a gone selection of the user's own opens Form result. Without
 * a route (no answer for the current document yet) the page stays.
 */
export function followedNode(selection,doc,route,view,check,openNames=[]){
 const fixed=/^heat:fixed:(.+)$/.exec(selection),sel=/^selection:(.+)$/.exec(selection);
 if((!fixed&&!sel)||!doc||!route)return {selection,names:openNames};
 const all=fixedFeatures(doc,route,view,check);
 const holding=key=>all.find(f=>f.keys.includes(key))||all.find(f=>f.names.some(n=>n===key||openNames.includes(n)));
 if(sel){
  if(comp0(doc).selections?.[sel[1]]!==undefined)return {selection,names:all.find(f=>f.selection===sel[1])?.names??[]};
  const to=openNames.length?all.find(f=>f.names.some(n=>openNames.includes(n))):null;
  return to?{selection:`heat:fixed:${to.key}`,names:to.names}:{selection:'form',names:[]};
 }
 const own=all.find(f=>f.key===fixed[1]);
 if(own)return {selection,names:own.names};
 const to=holding(fixed[1]);
 return to?{selection:`heat:fixed:${to.key}`,names:to.names}:{selection:'heat',names:openNames};
}
/** The sentence of a generated selection in a form the page does not edit. */
export function fixedReadOnlyText(sel){return `${sel} is written in a form this page does not edit; it is shown as the server resolves it.`;}
export function addFaceToFixed(doc,route,key,faceId,view,featureIds,check=null){
 const [f,all]=featureOf(doc,route,view,key,check);
 if(f.readOnly)throw new Error(fixedReadOnlyText(f.selection));
 const owner=all.find(x=>x.faces?.includes(faceId));
 if(owner)throw new Error(`Face ${faceId} is already in Fixed temperature ${owner.n}.`);
 const name=pickedName(doc,view,faceId,featureIds,route),out=copy(doc),h=heatOf(out);
 if(GROUPED(route)){
  const list=Object.entries(h.prescribed_temperature),at=list.findIndex(([k])=>k===f.keys.at(-1));
  list.splice(at+1,0,[name,f.value]);h.prescribed_temperature=Object.fromEntries(list);
  return {doc:out,key:f.key};
 }
 const comp=comp0(out);
 // the feature's own selection (generated or named by the user): its list gains the name (a plain name becomes a list of two)
 if(f.selection){const s=comp.selections[f.selection];s.boundary={any:[...f.names,name]};return {doc:out,key:f.key};}
 // a key that names no selection: the key is the first entry
 const first=[f.key];
 const taken=new Set([...Object.keys(comp.selections||{}),...Object.keys(h.prescribed_temperature),...(featureIds||[])]);
 // a generated name is an identity, never renumbered. A new one is fixed_temperature_N: N is the feature's number
 // when that name is unused, otherwise one more than the largest number in use
 let sel=`fixed_temperature_${f.n}`;
 if(taken.has(sel)){let k=1+Math.max(0,...[...taken].map(x=>/^fixed_temperature_(\d+)$/.exec(x)).filter(Boolean).map(m=>Number(m[1])));
  for(sel=`fixed_temperature_${k}`;taken.has(sel);)sel=`fixed_temperature_${++k}`;}
 comp.selections={...(comp.selections||{}),[sel]:{boundary:{any:[...first,name]}}};
 h.prescribed_temperature=renamed(h.prescribed_temperature,f.key,sel);
 return {doc:out,key:sel};
}
/** Each face that two fixed temperatures hold, in words (a document saved before the per-face rule, or written by hand). */
export function facesInTwo(doc,route,view,check=null){
 if(!route)return [];
 const all=fixedFeatures(doc,route,view,check),seen=new Map(),out=[];
 for(const f of all)for(const id of f.faces||[]){
  const first=seen.get(id);
  if(first&&first!==f)out.push(`Face ${id} is in Fixed temperature ${first.n} and Fixed temperature ${f.n}; a face takes one fixed temperature: remove it from one of them.`);
  else seen.set(id,f);
 }
 return out;
}
const GENERATED=/^fixed_temperature_\d+(?:_\d+)?$/;
/**
 * One fixed temperature per face: why the key `name` may not be added to `doc` (a face it covers is already in a
 * fixed temperature), from the server's check answer for the edited document, or null. The words are Add picked
 * face's ("Face 6 is already in Fixed temperature 2."); the features are numbered in `doc`, on the answer's route.
 * A name the answer gives no faces for is left to the run's own check.
 */
export function fixedOwnerProblem(doc,name,answer){
 const faces=(answer?.boundary_keys||[]).find(k=>k.key===name)?.faces;
 if(!faces?.length||!answer?.route)return null;
 const owners=fixedFeatures(doc,answer.route,answer.display,answer);
 for(const id of faces){const o=owners.find(f=>f.faces?.includes(id));if(o)return `Face ${id} is already in Fixed temperature ${o.n}.`;}
 return null;
}
/** Y6b: Remove one listed face of Fixed temperature N: {doc, key}; back to one face, meshloom's key is that face's name again. */
export function removeFaceFromFixed(doc,route,key,name){
 const [f]=featureOf(doc,route,null,key);
 if(f.readOnly)throw new Error(fixedReadOnlyText(f.selection));
 if(!f.names.includes(name))throw new Error(`${name} is not in Fixed temperature ${f.n}.`);
 if(f.names.length<2)throw new Error(`Fixed temperature ${f.n} keeps at least one face; Delete removes it.`);
 const out=copy(doc),h=heatOf(out);
 if(GROUPED(route)){delete h.prescribed_temperature[name];return {doc:out,key:f.keys.find(k=>k!==name)};}
 const comp=comp0(out),left=f.names.filter(n=>n!==name);
 if(left.length>1){comp.selections[f.selection].boundary.any=left;return {doc:out,key:f.key};}
 h.prescribed_temperature=renamed(h.prescribed_temperature,f.key,left[0]);
 // the selection goes with the feature unless something else still names it
 if(!selectionUsers(out,f.selection).length){delete comp.selections[f.selection];if(!Object.keys(comp.selections).length)delete comp.selections;}
 return {doc:out,key:left[0]};
}
/** Y6b: the value of Fixed temperature N, on every key of the feature. */
export function setFixedFeatureValue(doc,route,key,raw){
 const [f]=featureOf(doc,route,null,key);
 return f.keys.reduce((d,k)=>setFixedTemperature(d,k,raw),doc);
}
/** Y6b: Delete Fixed temperature N: its keys, and on meshloom its selection. */
export function removeFixedFeature(doc,route,key){
 const [f]=featureOf(doc,route,null,key);
 let out=f.keys.reduce((d,k)=>removeFixedTemperature(d,k),doc);
 if(f.selection&&!selectionUsers(out,f.selection).length){out=copy(out);const comp=comp0(out);delete comp.selections[f.selection];if(!Object.keys(comp.selections).length)delete comp.selections;}
 return out;
}
/**
 * A selection that a prescribed_temperature key names (generated as fixed_temperature_N or named by the user,
 * whatever its selector's form) belongs to its fixed temperature: its faces are added and removed there, through
 * the server-checked edit under one fixed temperature per face, and it is deleted with the feature. The sentence
 * that refuses any other edit of it, or null for a selection no key names.
 */
export function selectionLock(doc,sel){
 const f=selectionOwner(doc,sel);
 return f?`${sel} belongs to Fixed temperature ${f.n}${f.selection===sel?'':` (through ${f.selection})`}; add or remove its faces there.`:null;
}
/** The fixed-temperature feature a selection belongs to ({n, key, selection}: reached from its key's selection), or null. */
export function selectionOwner(doc,sel){
 const comp=comp0(doc);
 return fixedFeatures(doc,'meshloom',null).find(f=>f.selection&&reachedSelections(comp,f.selection).has(sel))||null;
}
/** The names a value mentions: every string in it, at any depth. */
function namesIn(x,out=new Set()){
 if(typeof x==='string')out.add(x);else if(Array.isArray(x))x.forEach(e=>namesIn(e,out));
 else if(x&&typeof x==='object')Object.values(x).forEach(v=>namesIn(v,out));
 return out;
}
/** The selections of a component reachable from a name through selection names (the name itself when it is one); a cycle ends. */
export function reachedSelections(comp,name){
 const sels=comp?.selections||{},seen=new Set(),todo=[name];
 while(todo.length){const n=todo.pop();if(seen.has(n)||sels[n]===undefined)continue;seen.add(n);for(const m of namesIn(sels[n]))todo.push(m);}
 return seen;
}
/** The heat entry's maps keyed by boundary names. */
const BOUNDARY_MAPS=['prescribed_temperature','inward_heat_flux','convection'];
/** What names a selection: another selection of its component ("selection lid"), a key of a boundary-name map of the
 * heat entry ("physics.heat.prescribed_temperature.lid"; also inward_heat_flux and convection, which thermal.steady3d
 * refuses and thermal.transient3d, joule.steady3d and mechanics.thermoelastic3d take), or a port of a physics entry
 * ("physics.guide.ports": a driven guide's ordered list of boundary names). A region-keyed map (heat_source_density)
 * and any other value equal to the name are not uses. */
export function selectionUsers(doc,sel){
 const comp=comp0(doc),out=[],h=heatOf(doc);
 for(const [n,s] of Object.entries(comp.selections||{}))if(n!==sel&&namesIn(s).has(sel))out.push(`selection ${n}`);
 for(const map of BOUNDARY_MAPS){const m=h?.[map];if(m&&typeof m==='object'&&Object.hasOwn(m,sel))out.push(`physics.${heatKey(doc)}.${map}.${sel}`);}
 for(const [k,e] of Object.entries(doc?.physics||{}))if(Array.isArray(e?.ports)&&e.ports.includes(sel))out.push(`physics.${k}.ports`);
 return out;
}
const listed=a=>a.length<3?a.join(' and '):`${a.slice(0,-1).join(', ')} and ${a.at(-1)}`;
/** Why a selection's Delete is refused (something still names it), or null. */
export function deleteSelectionProblem(doc,sel){
 const u=selectionUsers(doc,sel);
 return u.length?`${sel} is used by ${listed(u)}; remove ${u.length>1?'those uses':'that use'} first.`:null;
}
/** Selection sel deleted from doc with the mesh.controls entries that select it (the engine refuses a select that
 * names no selection), as they select it by its name alone: {doc, sizes, cut}, the element sizes of the entries gone
 * (as written) and the number kept for the other parts they select in {"any": [...]}. An empty list takes the key,
 * and an empty selections map its key. The input is not changed; deleteSelectionProblem says when it is refused. */
export function selectionDeletion(doc,sel){
 const out=copy(doc),comp=component(out);
 if(!comp.selections||!Object.hasOwn(comp.selections,sel))fail(`${sel} is not a selection.`);
 delete comp.selections[sel];if(!Object.keys(comp.selections).length)delete comp.selections;
 const mesh=out.mesh,sizes=[];let cut=0;
 if(mesh&&Array.isArray(mesh.controls)){
  const kept=[];
  for(const c of mesh.controls){
   if(!c||typeof c!=='object'||!('select' in c)){kept.push(c);continue;}
   const left=mapSelect(c.select,part=>part===sel?undefined:part);
   if(left===c.select)kept.push(c);else if(left!==undefined){kept.push({...c,select:left});cut++;}else sizes.push(c.element_size);
  }
  if(sizes.length||cut){if(kept.length)mesh.controls=kept;else delete mesh.controls;}
 }
 return {doc:out,sizes,cut};
}
/** Delete selection sel (Undo restores it). */
export function deleteSelection(doc,sel){return selectionDeletion(doc,sel).doc;}
/** The notice after deleting selection sel when mesh controls went with it, else null: "cu deleted, and the mesh size
 * 4 um that selected it; Undo restores both." */
export function deletedSelectionText(doc,sel){
 const {sizes,cut}=selectionDeletion(doc,sel),total=sizes.length+cut;
 if(!total)return null;
 const shown=sizes.map(v=>String(v??'').trim()||'(no size)');
 let text=`${sel} deleted${sizes.length?`, and the mesh size${sizes.length===1?'':'s'} ${listed(shown)} that selected it`:''}; Undo restores ${total===1?'both':'them all'}.`;
 if(cut)text+=` ${cut===1?'One mesh control stays':`${cut} mesh controls stay`} for the other parts selected with it.`;
 return text;
}
/** Y6b (PX2): Add picked face on a boundary selection: {"boundary": name} becomes {"boundary": {"any": [name, ...]}}. */
export function addFaceToSelection(doc,sel,faceId,view,featureIds,check=null){
 const locked=selectionLock(doc,sel);if(locked)throw new Error(locked);
 const s=comp0(doc).selections?.[sel],list=listedNames(s);
 if(!list)throw new Error(`Add picked face takes a boundary selection of names; ${sel} is not one.`);
 if(resolvedFaces(view,doc,check,sel).includes(faceId))throw new Error(`Face ${faceId} is already in ${sel}.`);
 const name=pickedName(doc,view,faceId,featureIds),out=copy(doc);
 comp0(out).selections[sel]={...s,boundary:{any:[...list,name]}};
 return out;
}
/** The names a selection lists one by one ({"boundary": name} or {"boundary": {"any": [names]}}), or null for any
 * other selector ({"of": …}, {"feature": …}, nested any, a region selection): its page shows the entry and the server's faces. */
export function listedNames(sel){const b=sel?.boundary;return typeof b==='string'?[b]:Array.isArray(b?.any)&&b.any.every(x=>typeof x==='string')?[...b.any]:null;}
/** Y6b: Remove one entry of a boundary selection; back to one entry, the plain {"boundary": name}. */
export function removeFromSelection(doc,sel,name){
 const locked=selectionLock(doc,sel);if(locked)throw new Error(locked);
 const s=comp0(doc).selections?.[sel],list=anyOf(s);
 if(!list||!list.includes(name))throw new Error(`${name} is not in ${sel}.`);
 const left=list.filter(n=>n!==name),out=copy(doc);
 comp0(out).selections[sel]={...s,boundary:left.length===1?left[0]:{any:left}};
 return out;
}
