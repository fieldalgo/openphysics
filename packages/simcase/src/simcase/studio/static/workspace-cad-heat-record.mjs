// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {isCadDocument} from './workspace-cad-document.mjs';
import {readCadDocument,validateCadDocument,conditionCategory,CAD_DOCUMENT_VERSION,CAD_SUPPORT_KINDS,CAD_THERMAL_KINDS} from './workspace-cad-schema.mjs';
import {liveBodies} from './workspace-cad-physics.mjs';
import {isAcceptedBodies} from './workspace-cad-accept.mjs';
import {contactFacesOk} from './workspace-cad-contact-faces.mjs';

/** The condition categories and material properties each run reads (cad_document_v10.md section 10,
 * cad_document_v11.md section 10); a run without a study is the steady heat of version 6. Required
 * properties stay; `unused` lists the optional ones a run does not read. */
const ELASTIC=['young_modulus','poisson_ratio','thermal_expansion'];
const READS={steady_heat:{categories:['thermal','mesh_size'],unused:['density','specific_heat','electrical_conductivity',...ELASTIC]},
 transient_heat:{categories:['thermal','mesh_size'],unused:['electrical_conductivity',...ELASTIC]},
 electric:{categories:['electric','mesh_size'],unused:['density','specific_heat',...ELASTIC]},
 joule:{categories:['thermal','electric','mesh_size'],unused:ELASTIC},
 transient_joule:{categories:['thermal','electric','mesh_size'],unused:ELASTIC},
 structural:{categories:['structural','mesh_size'],unused:['density','specific_heat','electrical_conductivity','thermal_expansion']}};
const readsKind=run=>!run?null:run.kind==='joule'&&Object.hasOwn(run,'time')?'transient_joule':run.kind;
/** What a run of `run` reads, and the studies it reads: a thermo_structural study reads the structural
 * conditions, the elastic properties and what its heat solve reads (the study `heat` names, or the
 * steady heat of version 6). */
function runReads(d,run){
 // a sweep reads what its study (or the steady heat run) reads, and itself (cad_document_v12.md section 10)
 if(run?.kind==='sweep'){
  const base=Object.hasOwn(run,'study')?(d.studies??[]).find(x=>x.id===run.study)??null:null;
  if(Object.hasOwn(run,'study')&&!base)return {reads:null,studies:[run.id]};
  const inner=base?runReads(d,base):{reads:READS.steady_heat,studies:[]};
  return {reads:inner.reads,studies:[run.id,...inner.studies]};
 }
 if(run?.kind!=='thermo_structural')return {reads:READS[readsKind(run)]??null,studies:run?[run.id]:[]};
 const heat=Object.hasOwn(run,'heat')?(d.studies??[]).find(x=>x.id===run.heat)??null:null;
 const base=READS[Object.hasOwn(run,'heat')?readsKind(heat):'steady_heat'];
 if(!base)return {reads:null,studies:[run.id]};
 return {reads:{categories:[...base.categories,'structural'],unused:base.unused.filter(k=>!ELASTIC.includes(k))},
  studies:heat?[run.id,heat.id]:[run.id]};
}
/**
 * The part of a document that a run of `study` (an ID, or null for the steady heat route) reads, for
 * deciding whether a saved run is current (cad_document_v10.md section 10, cad_document_v11.md
 * section 10): the document without the model `name`, every material and study `name`, `next_id`,
 * every import's display `name` and `appearance` (version 16 section 4.1), every study the run does not read, the conditions of categories the run does not read, and the
 * optional material properties it does not use. A record is current when this view of its document
 * equals this view of the current document (and its settings equal the run settings shown). A document
 * of an older version is read as the current version first (an upgrade adds nothing a run reads), so a
 * run saved before an upgrade compares as it was. The input is left unchanged.
 */
/**
 * Whether a run's record holds a temperature field, from its content alone (no list of kinds, so a later kind needs
 * no edit here): its field or surface has the temperature, or, saved without its maps, its values give kelvin (a key
 * ending in _k, as maximum_k). The run list offers "Show temperature field" only for such a run.
 */
export function holdsTemperature(r){
 if(!isObject(r))return false;
 if(isObject(r.field)&&'temperature_k' in r.field)return true;
 if(isObject(r.surface)&&'temperature' in r.surface)return true;
 if(r.maps==='kept')return false;
 const kelvin=x=>Array.isArray(x)?x.some(kelvin):isObject(x)&&Object.entries(x).some(([k,v])=>/_k$/.test(k)||kelvin(v));
 return kelvin(r.values);
}
export function cadRecordView(doc,study=null){
 let d;
 try{d=doc?.version<CAD_DOCUMENT_VERSION?readCadDocument(doc):structuredClone(doc);}catch{d=structuredClone(doc);}
 delete d.name;delete d.next_id;
 // version 16 section 4.1: an import's name and appearance are display only (no mesh key, no record)
 for(const commands of [d.commands,...(d.parts??[]).map(p=>p?.commands)])
  if(Array.isArray(commands))for(const c of commands)if(c?.op==='import'){delete c.name;delete c.appearance;}
 const run=study===null?null:(d.studies??[]).find(x=>x.id===study)??null;
 const found=study===null?{reads:READS.steady_heat,studies:[]}:runReads(d,run);
 const reads=found.reads??{categories:['thermal','electric','structural','mesh_size'],unused:[]};
 for(const m of d.materials??[]){delete m.name;for(const k of reads.unused)delete m[k];}
 if(Array.isArray(d.conditions))d.conditions=d.conditions.filter(c=>reads.categories.includes(conditionCategory(c.kind)));
 if(Array.isArray(d.studies)){
  d.studies=d.studies.filter(x=>x.id===study||found.studies.includes(x.id)).map(({name,...x})=>x);
  if(study===null)delete d.studies;
 }
 return d;
}

/** The phases a run's `measured` may time (cad_document_v12.md section 10). */
const MEASURED_PHASES=['mesh','electric','heat','structure'];
/** Whether `f` is a measured `factors` (version 14 section 10): per phase that factored, {count, max_nnz,
 * sum_nnz}, whole numbers, count at least 1 and max_nnz at most sum_nnz. */
export const cadMeasuredFactors=f=>isObject(f)&&Object.entries(f).every(([k,x])=>['electric','heat','structure'].includes(k)
 &&exactly(x,['count','max_nnz','sum_nnz'])&&Number.isSafeInteger(x.count)&&x.count>=1
 &&Number.isSafeInteger(x.max_nnz)&&x.max_nnz>=0&&Number.isSafeInteger(x.sum_nnz)&&x.max_nnz<=x.sum_nnz);
const HEX64=/^[0-9a-f]{64}$/,isKey=k=>typeof k==='string'&&HEX64.test(k);
const REUSE_UNITS=['electric','heat','structure','coupled'];
const REUSE_STAGES=['geometry','mesh','solve','transfer','factorization'];
const REUSE_REASONS=['disabled','not_kept','check_failed','upstream','no_entry'];
const isIndex=s=>typeof s==='string'&&/^(0|[1-9][0-9]*)$/.test(s);
/** Whether `of` names a thing of `stage` (stage 7d-2 section 5): a physics part for a solve or a factorization,
 * a decimal index for a mesh or a transfer, a part definition's ID for geometry. */
const reuseOf=(stage,of)=>['solve','factorization'].includes(stage)?REUSE_UNITS.includes(of)
 :['mesh','transfer'].includes(stage)?isIndex(of):typeof of==='string'&&of.length>0;
/** Whether `u` is a run's measured `reuse` (CAD stage 7d-2 section 5): {keys, reused, recomputed}, `keys` with
 * `meshes`, `units`, `transfers` and optionally `geometry`, each a SHA-256 in hex; `reused` entries {stage, of,
 * key, saved_s} and `recomputed` entries {stage, of, reason}, no stage and `of` listed twice. */
export function cadMeasuredReuse(u){
 if(!exactly(u,['keys','reused','recomputed']))return false;
 const k=u.keys;
 if(!exactly(k,['meshes','units','transfers',...(isObject(k)&&Object.hasOwn(k,'geometry')?['geometry']:[])]))return false;
 if(!Array.isArray(k.meshes)||!k.meshes.length||!k.meshes.every(isKey)||!Array.isArray(k.transfers)||!k.transfers.every(isKey))return false;
 if(!isObject(k.units)||!Object.entries(k.units).every(([n,x])=>REUSE_UNITS.includes(n)&&isKey(x)))return false;
 if(Object.hasOwn(k,'geometry')&&!(isObject(k.geometry)&&Object.entries(k.geometry).every(([n,x])=>n.length>0&&isKey(x))))return false;
 if(!Array.isArray(u.reused)||!Array.isArray(u.recomputed))return false;
 const seen=new Set(),once=e=>{const id=e.stage+'\u0000'+e.of;if(seen.has(id))return false;seen.add(id);return true;};
 return u.reused.every(e=>exactly(e,['stage','of','key','saved_s'])&&REUSE_STAGES.includes(e.stage)&&reuseOf(e.stage,e.of)
   &&isKey(e.key)&&Number.isFinite(e.saved_s)&&e.saved_s>=0&&once(e))
  &&u.recomputed.every(e=>exactly(e,['stage','of','reason'])&&REUSE_STAGES.includes(e.stage)&&reuseOf(e.stage,e.of)
   &&REUSE_REASONS.includes(e.reason)&&once(e));
}
/** Whether `m` is a run's measured cost: {elapsed_s, phases, max_rss_mb}, optionally `factors` (version 14
 * section 10) and `reuse` (stage 7d-2 section 5), and `points` (one such entry per point) for a sweep, whose
 * own entry has no `reuse` (each point's has). */
function isMeasured(m,sweep=false){
 const has=k=>isObject(m)&&Object.hasOwn(m,k);
 const keys=['elapsed_s','phases','max_rss_mb',...(has('factors')?['factors']:[]),...(!sweep&&has('reuse')?['reuse']:[]),...(sweep?['points']:[])];
 if(!exactly(m,keys)||(Object.hasOwn(m,'factors')&&!cadMeasuredFactors(m.factors))||(Object.hasOwn(m,'reuse')&&!cadMeasuredReuse(m.reuse)))return false;
 if(!(Number.isFinite(m.elapsed_s)&&m.elapsed_s>=0)||!(m.max_rss_mb===null||(Number.isFinite(m.max_rss_mb)&&m.max_rss_mb>=0)))return false;
 if(!isObject(m.phases)||!Object.entries(m.phases).every(([k,x])=>MEASURED_PHASES.includes(k)&&Number.isFinite(x)&&x>=0))return false;
 return !sweep||(Array.isArray(m.points)&&m.points.every(x=>isMeasured(x)));
}
/**
 * A run record without its optional `measured` (cad_document_v12.md section 10), which is not part of what
 * the record means: the record itself when it has none, null when it has one that is malformed.
 */
function unmeasured(r,sweep=false){
 r=withoutUnconfirmed(r);
 if(!isObject(r)||!Object.hasOwn(r,'measured'))return r;
 if(!isMeasured(r.measured,sweep))return null;
 const {measured,...rest}=r;
 return rest;
}
/** Stage 7c sections 1.3 and 1.5 (cad_stage7c.md): the statuses a run may use unconfirmed, and its states. */
const UNCONFIRMED_STATUSES=['changed','ambiguous','inert'],UNCONFIRMED_STATES=['bonded','separated','contact','none'];
/** Whether `pairs` is a record's `unconfirmed_contacts` (section 1.6): the warning's non-empty list of
 * {contact, status, state}, each contact a tag `~a|b`. */
export function isUnconfirmedContacts(pairs){
 return Array.isArray(pairs)&&pairs.length>0&&pairs.every(p=>exactly(p,['contact','status','state'])
  &&typeof p.contact==='string'&&p.contact.startsWith('~')&&p.contact.includes('|')
  &&UNCONFIRMED_STATUSES.includes(p.status)&&UNCONFIRMED_STATES.includes(p.state));
}
/**
 * A run record without its optional `unconfirmed_contacts` (stage 7c section 1.6), which, like `measured`,
 * is not part of what the record means: the record itself when it has none, null when it has a malformed
 * one or holds it anywhere but right after `versions`.
 */
export function withoutUnconfirmed(r){
 r=withoutInstances(r);
 r=withoutAccepted(r);
 if(!isObject(r)||!Object.hasOwn(r,'unconfirmed_contacts'))return withoutStiffCells(r);
 const keys=Object.keys(r),at=keys.indexOf('unconfirmed_contacts');
 if(!isUnconfirmedContacts(r.unconfirmed_contacts)||keys[at-1]!=='versions')return null;
 const {unconfirmed_contacts,...rest}=r;
 return withoutStiffCells(rest);
}
/**
 * Whether `f` is a record's `flat_maxima` (version 16 section 22) beside the bodies' values `bodies`: {shape_limit, bodies}, the
 * noted bodies in the values' order, each {shape, elements, faces, touched, longest_edge_mm, shortest_edge_mm,
 * max_von_mises_without_flat_pa}: the faces of the body near that element, the first `touched` of
 * them its own, and its edges (an older record has none of the four),
 * and the last lower than the body's max_von_mises_pa and left out when all its elements are near-flat.
 */
export function isFlatMaxima(f,bodies){
 if(!exactly(f,['shape_limit','bodies'])||!(f.shape_limit>0&&f.shape_limit<1)||!isObject(f.bodies)||!isObject(bodies))return false;
 const names=Object.keys(f.bodies),key='max_von_mises_without_flat_pa';
 return names.length>0&&JSON.stringify(names)===JSON.stringify(Object.keys(bodies).filter(b=>Object.hasOwn(f.bodies,b)))
  &&names.every(b=>{const e=f.bodies[b];
   const near=isObject(e)&&Object.hasOwn(e,'faces');
   return exactly(e,['shape','elements',...(near?['faces','touched','longest_edge_mm','shortest_edge_mm']:[]),...(isObject(e)&&Object.hasOwn(e,key)?[key]:[])])&&Number.isFinite(e.shape)&&e.shape>=0&&e.shape<f.shape_limit
    &&Number.isSafeInteger(e.elements)&&e.elements>0
    &&(!near||(Array.isArray(e.faces)&&new Set(e.faces).size===e.faces.length&&e.faces.every(f=>typeof f==='string'&&f.startsWith(`${b}/`))
     &&Number.isSafeInteger(e.touched)&&e.touched>=0&&e.touched<=e.faces.length
     &&Number.isFinite(e.longest_edge_mm)&&e.shortest_edge_mm>0&&e.longest_edge_mm>=e.shortest_edge_mm))
    &&(!Object.hasOwn(e,key)||(Number.isFinite(e[key])&&e[key]>=0&&e[key]<bodies[b].max_von_mises_pa));});
}
/**
 * A run record without its optional `flat_maxima` (version 16 section 22), which says how far to trust the values, not what
 * they are: the record itself when it has none, null when it has a malformed one, holds it anywhere but right after
 * `stiff_cells`, or `versions` in a record without that, or is not of a structure. `unconfirmed_contacts` is out by then.
 */
function withoutFlatMaxima(r){
 if(!isObject(r)||!Object.hasOwn(r,'flat_maxima'))return r;
 const keys=Object.keys(r),v=r.values?.structure??r.values,study=r.document?.studies?.find(x=>x.id===r.study);
 if(keys[keys.indexOf('flat_maxima')-1]!==(Object.hasOwn(r,'stiff_cells')?'stiff_cells':'versions')
    ||!['structural','thermo_structural'].includes(study?.kind)||!isFlatMaxima(r.flat_maxima,v?.bodies))return null;
 const {flat_maxima,...rest}=r;
 return rest;
}
/**
 * Whether `h` is a record's `held_edge_maxima` (version 16 section 26) beside the bodies' values `bodies`: {bodies}, the noted
 * bodies in the values' order, each {conditions}, the ids of supports of `document` in its order.
 */
export function isHeldEdgeMaxima(h,bodies,document){
 if(!exactly(h,['bodies'])||!isObject(h.bodies)||!isObject(bodies))return false;
 const names=Object.keys(h.bodies),ids=(document?.conditions??[]).filter(c=>['fixed','displacement','symmetry'].includes(c.kind)).map(c=>c.id);
 return names.length>0&&JSON.stringify(names)===JSON.stringify(Object.keys(bodies).filter(b=>Object.hasOwn(h.bodies,b)))
  &&names.every(b=>{const e=h.bodies[b];
   return exactly(e,['conditions'])&&Array.isArray(e.conditions)&&e.conditions.length>0
    &&JSON.stringify(e.conditions)===JSON.stringify(ids.filter(i=>e.conditions.includes(i)));});
}
/** A run record without its optional `held_edge_maxima` (version 16 section 26), which says where a largest stress stands: as
 * `withoutFlatMaxima`, and right after `flat_maxima` where there is one. */
function withoutHeldEdgeMaxima(r){
 if(!isObject(r)||!Object.hasOwn(r,'held_edge_maxima'))return r;
 const keys=Object.keys(r),v=r.values?.structure??r.values,study=r.document?.studies?.find(x=>x.id===r.study);
 const before=['flat_maxima','stiff_cells','versions'].find(k=>Object.hasOwn(r,k));
 if(keys[keys.indexOf('held_edge_maxima')-1]!==before
    ||!['structural','thermo_structural'].includes(study?.kind)||!isHeldEdgeMaxima(r.held_edge_maxima,v?.bodies,r.document))return null;
 const {held_edge_maxima,...rest}=r;
 return rest;
}
/**
 * Whether `c` is a record's `contacts_without_area` (version 17 section 13) beside the electric values' bodies `bodies`:
 * {bodies, at_mm, share}, one conductor or two in the values' order, a place, and a share above the 1 % that is told.
 */
export function isContactsWithoutArea(c,bodies){
 return exactly(c,['bodies','at_mm','share'])&&isObject(bodies)&&Array.isArray(c.bodies)&&[1,2].includes(c.bodies.length)
  &&JSON.stringify(c.bodies)===JSON.stringify(Object.keys(bodies).filter(b=>c.bodies.includes(b)))
  &&triple(c.at_mm)&&Number.isFinite(c.share)&&c.share>0.01;
}
/** A run record without its optional `contacts_without_area` (version 17 section 13), which says that its currents depend on the
 * mesh: as `withoutFlatMaxima`, the last of the notes, and only where a current was solved. */
function withoutContactsWithoutArea(r){
 if(!isObject(r)||!Object.hasOwn(r,'contacts_without_area'))return r;
 const keys=Object.keys(r),study=r.document?.studies?.find(x=>x.id===r.study);
 const electric=study?.kind==='electric'?r.values:r.values?.electric;
 const before=['held_edge_maxima','flat_maxima','stiff_cells','versions'].find(k=>Object.hasOwn(r,k));
 if(keys[keys.indexOf('contacts_without_area')-1]!==before
    ||!['electric','joule','thermo_structural'].includes(study?.kind)||!isContactsWithoutArea(r.contacts_without_area,electric?.bodies))return null;
 const {contacts_without_area,...rest}=r;
 return rest;
}
/**
 * Whether `s` is a record's `stiff_cells` (version 16 section 20): the stiffest connected part of a first-order
 * structure, {bodies, ratio, of, poisson_ratio}, its ratio below 0.9, or below 0.95 from a Poisson's ratio of 0.45 on.
 */
export function isStiffCells(s){
 return exactly(s,['bodies','ratio','of','poisson_ratio'])&&Array.isArray(s.bodies)&&s.bodies.length>0
  &&s.bodies.every(b=>typeof b==='string'&&b!=='')&&new Set(s.bodies).size===s.bodies.length
  &&Number.isFinite(s.poisson_ratio)&&s.poisson_ratio>-1&&s.poisson_ratio<0.5
  &&Number.isFinite(s.ratio)&&s.ratio>=0&&s.ratio<(s.poisson_ratio<0.45?0.9:0.95)&&['deflection','energy'].includes(s.of);
}
/**
 * A run record without its optional `stiff_cells` (version 16 section 20), which says how far to trust the values, not
 * what they are: the record itself when it has none, null when it has a malformed one, holds it anywhere but right
 * after `versions` (or `unconfirmed_contacts`), names a body the structure has not, or is not of a first-order structure.
 */
function withoutStiffCells(r){
 r=withoutFlatMaxima(withoutHeldEdgeMaxima(withoutContactsWithoutArea(r)));
 if(!isObject(r)||!Object.hasOwn(r,'stiff_cells'))return r;
 const keys=Object.keys(r),v=r.values?.structure??r.values,study=r.document?.studies?.find(x=>x.id===r.study);
 if(!isStiffCells(r.stiff_cells)||keys[keys.indexOf('stiff_cells')-1]!=='versions'
    ||!['structural','thermo_structural'].includes(study?.kind)||study.element_order===2
    ||!r.stiff_cells.bodies.every(b=>isObject(v?.bodies)&&Object.hasOwn(v.bodies,b)))return null;
 const {stiff_cells,...rest}=r;
 return rest;
}
/**
 * A run record without its optional `accepted_bodies` (version 16 section 4.9, draft): the bodies of the run's
 * document imported with `"accept": "kernel_check"` although the kernel's strict check fails them, each with the
 * tests it fails. Like `measured` it says how the run came about, not what its values are: the record itself when it
 * has none, null when it has a malformed one, holds it anywhere but as its last key, or names a body its document
 * does not import with the key.
 */
export function withoutAccepted(r){
 if(!isObject(r)||!Object.hasOwn(r,'accepted_bodies'))return r;
 if(Object.keys(r).at(-1)!=='accepted_bodies'||!isAcceptedBodies(r.accepted_bodies,r.document))return null;
 const {accepted_bodies,...rest}=r;
 return rest;
}
/**
 * The result names that version 13 section 10 replaced, each with its new name: the rates of held faces
 * come from the assembled residual since stage 7a (version 6 and version 10 section 9 as amended). A
 * record of an earlier name keeps its shape and is read as written; cadResultName gives the name it is
 * summarized and compared as.
 */
export const CAD_RESULT_UPDATES=Object.freeze({'cad-steady-heat-v3':'cad-steady-heat-v4','cad-transient-heat-v1':'cad-transient-heat-v2',
 'cad-electric-v1':'cad-electric-v2','cad-joule-v1':'cad-joule-v2','cad-structural-v1':'cad-structural-v2','cad-sweep-v1':'cad-sweep-v2'});
/** The current result name of a record's `result`: an earlier name of version 13 section 10 gives its new one. */
export const cadResultName=name=>CAD_RESULT_UPDATES[name]??name;
const LATEST_HEAT='cad-steady-heat-v4';
export const isCadHeatType=type=>type==='cad-steady-heat-v1'||type==='cad-steady-heat-v2'||type==='cad-steady-heat-v3'||type===LATEST_HEAT;
const positive=x=>Number.isFinite(x)&&x>0;
const count=x=>Number.isSafeInteger(x)&&x>0;
const triple=a=>Array.isArray(a)&&a.length===3&&a.every(Number.isFinite);
// a face reference: its body, its feature, then at least one part more; an enclosure's faces (version 16 section 6.1)
// have exactly one, <body>/<enclosure>/<side>, the others two or more (<body>/<feature>/<sketch>/<role>, …)
const FACE_REFERENCE=/^[A-Za-z0-9_.-]{1,64}(\/[A-Za-z0-9_.-]{1,64}){2,}$/;
// a contact tag ~<a>|<b>: two body IDs, qualified by their instances in an assembly (version 13 section 10)
const CONTACT_TAG=/^~((?:[A-Za-z0-9_.-]{1,64}:)?[A-Za-z0-9_.-]{1,64})\|((?:[A-Za-z0-9_.-]{1,64}:)?[A-Za-z0-9_.-]{1,64})$/;
/**
 * Whether a name is a face reference of the run's document: in a part document <body>/<feature>/…, the feature one of
 * its commands; in an assembly (version 13 section 10) the same qualified by an instance, <instance>:<body>/<feature>/…,
 * the feature one of that instance's part definition's commands. Never a tag.
 */
function faceReference(d){
 const named=commands=>new Set((Array.isArray(commands)?commands:[]).map(c=>c?.id).filter(id=>typeof id==='string'));
 if(d?.kind!=='assembly'){const features=named(d.commands);return name=>typeof name==='string'&&FACE_REFERENCE.test(name)&&features.has(name.split('/')[1]);}
 const parts=new Map((d.parts??[]).map(p=>[p?.id,named(p?.commands)])),instances=new Map((d.instances??[]).map(x=>[x?.id,parts.get(x?.part)]));
 return name=>{
  if(typeof name!=='string')return false;
  const k=name.indexOf(':'),features=k>0?instances.get(name.slice(0,k)):undefined,rest=name.slice(k+1);
  return !!features&&FACE_REFERENCE.test(rest)&&features.has(rest.split('/')[1]);
 };
}
/**
 * The body entries as each body of the run has them (version 13 section 7, cad_assembly.effective_bodies): a part
 * document's as written; in an assembly, for every instance body named by a part-level entry <part definition>:<body>
 * or an instance entry <instance>:<body>, one entry {body: <instance>:<body>, …} whose fields start from the part's
 * entry and take the instance's field by field.
 */
export function effectiveBodyEntries(d){
 if(d?.kind!=='assembly')return d?.bodies??[];
 const instances=new Set((d.instances??[]).map(x=>x.id)),defaults=new Map(),overrides=new Map(),order={defaults:[],overrides:[]};
 for(const entry of d.bodies??[]){
  const at=String(entry.body).indexOf(':'),prefix=String(entry.body).slice(0,at),body=String(entry.body).slice(at+1),{body:_,...fields}=entry;
  const [map,list]=instances.has(prefix)?[overrides,order.overrides]:[defaults,order.defaults];
  map.set(`${prefix}:${body}`,fields);list.push([prefix,body]);
 }
 return (d.instances??[]).flatMap(x=>{
  const bodies=order.defaults.filter(([p])=>p===x.part).map(([,b])=>b);
  for(const [p,b] of order.overrides)if(p===x.id&&!bodies.includes(b))bodies.push(b);
  return bodies.map(b=>({body:`${x.id}:${b}`,...(defaults.get(`${x.part}:${b}`)??{}),...(overrides.get(`${x.id}:${b}`)??{})}));
 });
}
/** A record's `instances` (version 13 section 10): per instance in order {instance, part, placement?}, the placement as
 * stored and absent for the identity. */
export function recordInstances(d){
 return (d?.instances??[]).map(x=>({instance:x.id,part:x.part,...(Object.hasOwn(x,'placement')?{placement:x.placement}:{})}));
}
/**
 * A run record without its `instances` (version 13 section 10), which it has exactly when its document is an
 * assembly, right after `document`, equal to the document's: the record itself for a part document without the key,
 * null for a part document with it, an assembly's record without it, out of place or different.
 */
export function withoutInstances(r){
 if(!isObject(r))return r;
 const has=Object.hasOwn(r,'instances');
 if(r.document?.kind!=='assembly')return has?null:r;
 const keys=Object.keys(r);
 if(!has||keys[keys.indexOf('instances')-1]!=='document'||JSON.stringify(r.instances)!==JSON.stringify(recordInstances(r.document)))return null;
 const {instances,...rest}=r;
 return rest;
}
function packed(s,bytes){
 if(typeof s!=='string'||s.length!==4*Math.ceil(bytes/3)||!/^[A-Za-z0-9+/]*={0,2}$/.test(s))return false;
 const padding=s.endsWith('==')?2:s.endsWith('=')?1:0;
 return s.length/4*3-padding===bytes;
}
/**
 * The fixed faces of the document a run was made from, kept at its version: 2 or 3 (before
 * version 4), 4 or 5. Null for any other document, or one with an unresolved condition.
 */
function embeddedFaces(d){
 if(!isCadDocument(d)||!Array.isArray(d.commands))return null;
 if(d.version===4||d.version===5){
  try{validateCadDocument(d,d.version);}catch{return null;}
  if(d.conditions.some(c=>c.unresolved.length)||!d.commands.some(c=>c.op==='extrude'))return null;
  return d.conditions.flatMap(c=>c.faces.map(face=>({face,kelvin:c.kelvin})));
 }
 if(d.pending_temperatures?.length)return null;
 const version=d.commands.some(c=>c?.op==='split_side')?3:2;
 if(d.version!==version||!['mm','m'].includes(d.unit)
    ||!d.commands.every(c=>c&&typeof c.op==='string')||!d.commands.some(c=>c.op==='extrude'&&positive(c.depth))
    ||!Array.isArray(d.fixed_temperatures))return null;
 return d.fixed_temperatures;
}
export function isCadHeatRecord(r){
 if(!isCadHeatType(r?.result)||typeof r.run!=='string'||!r.run||!/^[a-f0-9]{64}$/.test(r.mesh_key))return false;
 if(cadResultName(r.result)===LATEST_HEAT){const bare=unmeasured(r);return bare!==null&&isV3(bare);}
 const d=r.document,s=r.settings,m=r.mesh,v=r.values;
 if(r.result==='cad-steady-heat-v2'){
  if(!positive(s?.heat_source_density)||!Number.isFinite(v?.generated_w)||v.generated_w<0)return false;
 }else if(s?.heat_source_density!==undefined&&s.heat_source_density!==0)return false;
 const fixed=embeddedFaces(d);
 if(!fixed||!fixed.length||!positive(s?.conductivity)||!positive(s?.h_mm))return false;
 if(!count(m?.nodes)||!count(m?.tetrahedra)||!triple(v?.centre_mm)||!(v.centre_k===null||Number.isFinite(v.centre_k))
    ||![v.minimum_k,v.maximum_k,v.balance_w].every(Number.isFinite)||v.minimum_k>v.maximum_k
    ||!v.outward_w||Object.keys(v.outward_w).length!==fixed.length
    ||!fixed.every(c=>c&&typeof c.face==='string'&&positive(c.kelvin)&&Number.isFinite(v.outward_w[c.face])))return false;
 if(r.maps==='not kept')return !r.field&&!r.surface;
 const f=r.field,surf=r.surface;
 if(r.maps!=='kept'||!packed(f?.temperature_k,m.nodes*8)||!packed(f.nodes_m,m.nodes*24)
    ||!packed(f.tetrahedra,m.tetrahedra*16)||!packed(f.regions,m.tetrahedra*4)||!f.boundary_faces
    ||!Array.isArray(f.region_names)||f.region_names.length!==1||typeof f.region_names[0]!=='string')return false;
 if(!triple(surf?.origin_m)||surf.unit!=='mm'||!Array.isArray(surf.faces)||!surf.faces.length
    ||!Array.isArray(surf.regions)||!surf.regions.length||surf.regions[0]?.name!==f.region_names[0]
    ||!Number.isFinite(surf.temperature_min?.value)||!Number.isFinite(surf.temperature_max?.value))return false;
 const n=surf.counts?.vertices,t=surf.counts?.triangles;
 // A face with a reference has one name and its boundary triangles; a face without one (a merged
 // face or a piece of a split face, cad_document_v5.md section 10) has no name and no entry: its
 // internal tag is never written. A name is a face reference of the run's document
 // (<body>/<feature>/<sketch>/..., whose feature is one of its commands), never a tag, and every
 // boundary entry belongs to a named face.
 const named=surf.faces.flatMap(face=>Array.isArray(face?.names)?face.names:[]);
 const reference=faceReference(d);
 if(!named.every(reference))return false;
 return count(n)&&count(t)&&n<=m.nodes&&packed(surf.positions,n*12)&&packed(surf.temperature,n*4)
    &&packed(surf.indices,t*12)&&packed(surf.triangle_faces,t*4)
    &&new Set(named).size===named.length&&Object.keys(f.boundary_faces).every(k=>named.includes(k))
    &&surf.faces.every((face,i)=>face?.id===i&&Array.isArray(face.names)&&face.names.length<=1
       &&Array.isArray(face.minus)&&Array.isArray(face.plus)&&count(face.triangle_count)
       &&(face.names.length===0||typeof face.names[0]==='string'&&packed(f.boundary_faces[face.names[0]],face.triangle_count*12)));
}

// ---- cad-steady-heat-v3 (cad_document_v6.md section 9) ----------------------------------------------
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
/** Whether an object has exactly these keys, in any order. */
const exactly=(o,keys)=>isObject(o)&&Object.keys(o).length===keys.length&&keys.every(k=>Object.hasOwn(o,k));
/** The warning code of a separated pair the mesh does not part (cad_document_v17.md section 16). */
export const SEPARATED_COARSE='W-SEPARATED-COARSE';
/**
 * A run's `values` without its trailing W-SEPARATED-COARSE warnings (cad_document_v17.md section 16), so that the
 * record reads as it did before them; null when they are malformed. Each is {code, message, params {pair, share}}: a
 * separated pair of the document (its tag "~a|b"), once, and its share of the pair's area, above 0.1 and at most 1.
 * They come after the run's other warnings; a list that holds only them is the last key of `values`.
 */
export function withoutSeparated(v,d){
 if(!isObject(v)||!Object.hasOwn(v,'warnings'))return v;
 const w=v.warnings;
 if(!Array.isArray(w))return null;
 let k=w.length;
 while(k>0&&w[k-1]?.code===SEPARATED_COARSE)k--;
 const tail=w.slice(k);
 // the warning comes after every other one, or not at all
 if(w.slice(0,k).some(x=>x?.code===SEPARATED_COARSE))return null;
 if(!tail.length)return v;
 const separated=(d?.interfaces??[]).filter(i=>i?.state==='separated').map(i=>[...i.bodies].sort().join('|'));
 const pairs=new Set();
 for(const x of tail){
  const p=x.params;
  if(!exactly(x,['code','message','params'])||typeof x.message!=='string'||!exactly(p,['pair','share']))return null;
  if(typeof p.pair!=='string'||!/^~[^|]+\|[^|]+$/.test(p.pair)||pairs.has(p.pair)
     ||!separated.includes(p.pair.slice(1).split('|').sort().join('|')))return null;
  if(!Number.isFinite(p.share)||!(p.share>0.1)||p.share>1)return null;
  pairs.add(p.pair);
 }
 const out={...v};
 if(k)out.warnings=w.slice(0,k);
 else{if(Object.keys(v).at(-1)!=='warnings')return null;delete out.warnings;}
 return out;
}
const finite=Number.isFinite;
/** The bytes of a base64 text, or -1 when it is not one. */
function bytesOf(s){
 if(typeof s!=='string'||s.length%4||!/^[A-Za-z0-9+/]*={0,2}$/.test(s))return -1;
 return s.length/4*3-(s.endsWith('==')?2:s.endsWith('=')?1:0);
}
/**
 * Whether a field's boundary faces match the heat rates of `outward_w` (cad_document_v16.md section 11, "A face
 * with no triangle"): every boundary face has a rate, and a rated face the field lacks (one the mesher left without
 * a triangle) has exactly 0 W, at every time of a record of several times. Any other difference is refused.
 */
export function meshedFaces(boundary,outward){
 if(!isObject(boundary)||!isObject(outward))return false;
 return Object.keys(boundary).every(k=>Object.hasOwn(outward,k))
  &&Object.entries(outward).every(([k,w])=>Object.hasOwn(boundary,k)||zeroRate(w));
}
/** A rate that is exactly 0: one value, or every value of a record of several times. An electric record's
 * current out of a face with no triangle (`outward_a`) is read by the same rule as its heat rate. */
const zeroRate=w=>Array.isArray(w)?w.every(x=>x===0):w===0;
/** Two sums that should be equal up to rounding: within 1e-9 of the magnitude of their terms, or within `floor`, the rounding of
 * the fields that the terms are differences of. */
const agrees=(a,b,scale,floor=Number.MIN_VALUE)=>Math.abs(a-b)<=Math.max(1e-9*scale,floor);
const sum=list=>list.reduce((a,b)=>a+b,0);
/** The versions of a -v3 record: those of the mesh key, the solver and the heat adapter (section 9). */
export const CAD_HEAT_V3_VERSIONS=Object.freeze(['cad_kernel','cad_protocol','plc','adapter','meshloom','meshloom_kernel','galerkin','heat_adapter']);
const TOP_V3=['result','run','document','settings','mesh_key','mesh','versions','values','maps'];
const SURFACE_V3=['origin_m','unit','faces','regions','counts','positions','indices','triangle_faces','temperature','temperature_min','temperature_max'];

/**
 * A cad-steady-heat-v3 record (section 9): the fields the section lists and no other at the top
 * level, in `settings`, in `values` and in each entry of `values`, with exactly the versions of the
 * mesh key, `galerkin` and `heat_adapter` 3. Its document, of version 6 to 12 and checked by that
 * version's rules (cad_document_v7.md section 11), is valid, has no unresolved item
 * and gives every body a material; the values name the document's faces, thermal conditions, contact
 * pairs and bodies, and the sums the section defines agree with their terms.
 */
function isV3(r){
 // version 16 section 28.4: a run at element_order 2 gives the mesh's order and edge-node count, the field's
 // quadratic_edges, every node's temperature (the vertices first) and `solver` after `mesh`; an order 1 record has
 // none of them
 const order2=isObject(r?.mesh)&&Object.hasOwn(r.mesh,'element_order');
 const top=[...TOP_V3,...(order2?['solver']:[])];
 if(!exactly(r,r.maps==='not kept'?top:[...top,'field','surface']))return false;
 if(order2&&!solverPath(r.solver))return false;
 const d=r.document;
 if(!isCadDocument(d)||![6,7,8,9,10,11,12,13,14,15,16,17].includes(d.version))return false;
 try{validateCadDocument(d,d.version);}catch{return false;}
 const bodies=liveBodies(d),material=new Map(effectiveBodyEntries(d).map(b=>[b.body,b]));
 if(!bodies.length||d.conditions.some(c=>c.unresolved.length)||!bodies.every(b=>material.get(b)?.material!==undefined))return false;
 const s=r.settings;
 if(!exactly(s,Object.hasOwn(s??{},'curve_tolerance_mm')?['h_mm','curve_tolerance_mm']:['h_mm'])||!positive(s.h_mm)
    ||(Object.hasOwn(s,'curve_tolerance_mm')&&!(positive(s.curve_tolerance_mm)&&s.curve_tolerance_mm<=s.h_mm)))return false;
 const ver=r.versions;
 if(!exactly(ver,CAD_HEAT_V3_VERSIONS)||ver.heat_adapter!==3||!Number.isSafeInteger(ver.plc)||ver.plc<1
    ||!Object.values(ver).every(x=>typeof x==='string'||Number.isSafeInteger(x)))return false;
 const m=r.mesh;
 if(!count(m?.nodes)||!count(m?.tetrahedra))return false;
 if(order2?m.element_order!==2||!Number.isSafeInteger(m.quadratic_nodes)||m.quadratic_nodes<0
    :Object.hasOwn(m,'quadratic_nodes'))return false;
 const edges=order2?m.quadratic_nodes:0;
 // values: exactly the five fields, each entry exactly its fields
 const v=withoutSeparated(r.values,d);
 if(v===null)return false;
 if(!exactly(v,['outward_w','conditions_w','interfaces','bodies','balance_w'])||!finite(v.balance_w))return false;
 const reference=faceReference(d);
 const out=v.outward_w;
 if(!isObject(out)||!Object.entries(out).every(([k,w])=>reference(k)&&finite(w)))return false;
 const thermal=d.conditions.filter(c=>CAD_THERMAL_KINDS.includes(c.kind));
 if(!thermal.every(c=>c.faces.every(f=>Object.hasOwn(out,f))))return false;
 if(!exactly(v.conditions_w,thermal.map(c=>c.id))||!thermal.every(c=>{
  const w=v.conditions_w[c.id],terms=c.faces.map(f=>out[f]);
  return finite(w)&&agrees(w,sum(terms),sum(terms.map(Math.abs)));}))return false;
 // a contact tag ~<a>|<b> joins two bodies in the order of their new features; separated as written, and a pair in
 // contact solved as bonded (version 17 section 11.4), so the record names the state it solved
 const live=new Set(bodies),separated=x=>d.interfaces.some(i=>i.state==='separated'&&i.bodies.includes(x[0])&&i.bodies.includes(x[1]));
 if(!isObject(v.interfaces)||!Object.entries(v.interfaces).every(([tag,x])=>{
  const pair=CONTACT_TAG.exec(tag)?.slice(1);
  return pair&&pair[0]!==pair[1]&&pair.every(b=>live.has(b))&&bodies.indexOf(pair[0])<bodies.indexOf(pair[1])
   &&exactly(x,['w','area_mm2','state'])&&finite(x.w)&&positive(x.area_mm2)
   &&x.state===(separated(pair)?'separated':'bonded')&&(x.state==='bonded'||x.w===0);}))return false;
 if(!exactly(v.bodies,bodies)||!bodies.every(b=>{
  const x=v.bodies[b],q=material.get(b).heat_source_density??0;
  return exactly(x,['generated_w','volume_mm3','minimum_k','maximum_k'])&&finite(x.generated_w)&&x.generated_w>=0
   &&(q!==0||x.generated_w===0)&&positive(x.volume_mm3)&&finite(x.minimum_k)&&finite(x.maximum_k)&&x.minimum_k<=x.maximum_k;}))return false;
 const outs=Object.values(out),made=bodies.map(b=>v.bodies[b].generated_w);
 if(!agrees(v.balance_w,sum(outs)-sum(made),sum(outs.map(Math.abs))+sum(made)))return false;
 if(r.maps==='not kept')return true;
 if(r.maps!=='kept')return false;
 // field: nodes after the node split, one region per body in the order of their new features, and
 // a boundary entry for each face of outward_w that has a triangle (meshedFaces)
 const f=r.field,nodes=bytesOf(f?.nodes_m)/24;
 if(!exactly(f,['nodes_m','tetrahedra','regions','region_names','boundary_faces','temperature_k',...(order2?['quadratic_edges']:[])])||!count(nodes)
    ||bytesOf(f.temperature_k)!==(nodes+edges)*8||bytesOf(f.tetrahedra)!==m.tetrahedra*16
    ||(order2&&(bytesOf(f.quadratic_edges)!==edges*8||!unpack(f.quadratic_edges,'u4').every(i=>i<nodes)))||bytesOf(f.regions)!==m.tetrahedra*4
    ||JSON.stringify(f.region_names)!==JSON.stringify(bodies)||!meshedFaces(f.boundary_faces,out))return false;
 const surf=r.surface,n=surf?.counts?.vertices,t=surf?.counts?.triangles;
 if(!exactly(surf,SURFACE_V3)||!triple(surf.origin_m)||surf.unit!=='mm'||!count(n)||!count(t)||n>nodes
    ||bytesOf(surf.positions)!==n*12||bytesOf(surf.temperature)!==n*4||bytesOf(surf.indices)!==t*12||bytesOf(surf.triangle_faces)!==t*4
    ||!Array.isArray(surf.regions)||JSON.stringify(surf.regions.map(x=>x?.name))!==JSON.stringify(bodies)
    ||!finite(surf.temperature_min?.value)||!finite(surf.temperature_max?.value)
    ||!Array.isArray(surf.faces)||!surf.faces.length)return false;
 const named=surf.faces.flatMap(x=>Array.isArray(x?.names)?x.names:[]);
 return new Set(named).size===named.length&&named.every(name=>Object.hasOwn(out,name))
  &&surf.faces.every((x,i)=>x?.id===i&&Array.isArray(x.names)&&x.names.length<=1&&count(x.triangle_count)
   &&Array.isArray(x.minus)&&x.minus.length===1&&live.has(x.minus[0])&&Array.isArray(x.plus)&&!x.plus.length
   &&(x.names.length===0||bytesOf(f.boundary_faces[x.names[0]])===x.triangle_count*12))
  &&Object.keys(f.boundary_faces).every(k=>named.includes(k));
}

// ---- the records of version 10 studies (cad_document_v10.md section 10) ------------------------------

/** The record kind of each study kind. */
export const CAD_STUDY_RESULTS=Object.freeze({transient_heat:'cad-transient-heat-v2',electric:'cad-electric-v2',joule:'cad-joule-v2'});
/** The result of a coupled Joule run, whose conducting bodies take σ from a table (version 14 section 10). */
export const CAD_COUPLED_JOULE_RESULT='cad-joule-v3';
/** A study record's type, of the current names or the earlier ones (version 13 section 10), or the coupled
 * Joule record of version 14. */
export const isCadStudyType=type=>Object.values(CAD_STUDY_RESULTS).includes(cadResultName(type))||type===CAD_COUPLED_JOULE_RESULT;
/** Whether one of `conducting` takes its σ from a temperature table (version 14 section 4). */
function conductivityTabled(d,conducting){
 const mats=new Map(d.materials.map(m=>[m.id,m])),entry=new Map(effectiveBodyEntries(d).map(b=>[b.body,b]));
 return conducting.some(b=>isObject(mats.get(entry.get(b)?.material)?.electrical_conductivity));
}
/** Whether one of `bodies` takes E or α from a temperature table (version 14 section 4). */
function elasticTabled(d,bodies){
 const mats=new Map(d.materials.map(m=>[m.id,m])),entry=new Map(effectiveBodyEntries(d).map(b=>[b.body,b]));
 return bodies.some(b=>{const m=mats.get(entry.get(b)?.material)??{};return isObject(m.young_modulus)||isObject(m.thermal_expansion);});
}
/**
 * The iteration history of a coupled run (version 14 section 10): `iterations`, `temperature_change_k`
 * and the changes `keys` name. A steady run lists each iteration's changes (the last within the
 * tolerances); a transient one lists, per interval, its iteration count and its last changes, each within
 * the tolerances. The tolerances are the study's `coupling` (10⁻⁶ K and 10⁻⁸ for σ by default); a
 * displacement change is only checked to be finite and not negative.
 */
function couplingValues(c,coupling,time,keys){
 if(!exactly(c,['iterations','temperature_change_k',...keys]))return false;
 const limit=coupling?.iterations??50,tol={temperature_change_k:coupling?.tolerance_k??1e-6,conductivity_change_rel:1e-8};
 const changes=['temperature_change_k',...keys],count=n=>Number.isSafeInteger(n)&&n>=1&&n<=limit;
 const ok=(k,x)=>finite(x)&&x>=0;
 if(!time){
  if(!count(c.iterations))return false;
  return changes.every(k=>list(c[k],c.iterations)&&c[k].every(x=>ok(k,x))&&(tol[k]===undefined||c[k].at(-1)<=tol[k]));
 }
 const n=time.steps;
 return list(c.iterations,n)&&c.iterations.every(count)
  &&changes.every(k=>list(c[k],n)&&c[k].every(x=>ok(k,x)&&(tol[k]===undefined||x<=tol[k])));
}
/** The versions of a study record: those of the mesh key, the solver and the analysis adapter. */
export const CAD_STUDY_VERSIONS=Object.freeze(['cad_kernel','cad_protocol','plc','adapter','meshloom','meshloom_kernel','galerkin','analysis_adapter']);
const TOP_STUDY=['result','run','document','study','settings','mesh_key','mesh','versions','values','maps'];
/** The keys a run on several meshes adds (version 15 section 10): `meshes` after `mesh`, `transfers` after `versions`. */
const V15_TOP=['meshes','transfers'];
const SURFACE_BASE=['origin_m','unit','faces','regions','counts','positions','indices','triangle_faces'];
const list=(a,n)=>Array.isArray(a)&&a.length===n&&a.every(finite);
/** The indices of a grid's saved times: 0, every `every`-th step and the last (section 5). */
function savedSteps(steps,every){
 const out=[];
 for(let k=0;k<=steps;k+=every)out.push(k);
 if(out.at(-1)!==steps)out.push(steps);
 return out;
}
/** The little-endian numbers of a packed array (`cad_replay._packed`): 'f8', 'f4' or 'u4'. */
function unpack(text,type){
 const bin=atob(text),bytes=new Uint8Array(bin.length);
 for(let i=0;i<bin.length;i++)bytes[i]=bin.charCodeAt(i);
 const view=new DataView(bytes.buffer),size=type==='f8'?8:4,out=new Array(bytes.length/size);
 for(let i=0;i<out.length;i++)out[i]=type==='f8'?view.getFloat64(i*8,true):type==='f4'?view.getFloat32(i*4,true):view.getUint32(i*4,true);
 return out;
}
/**
 * Whether the electric arrays of a field follow section 10: the potential is finite at every node of a
 * conducting body's tetrahedra and NaN at every other node; the current density is finite in the
 * conducting tetrahedra and exactly 0 in the others.
 */
function electricField(f,conducting){
 const regions=unpack(f.regions,'u4'),cells=unpack(f.tetrahedra,'u4'),potential=unpack(f.potential_v,'f8');
 const density=unpack(f.current_density_a_m2,'f8'),inside=new Set(conducting.map(b=>f.region_names.indexOf(b)));
 const live=new Array(potential.length).fill(false);
 for(let t=0;t<regions.length;t++){
  const own=inside.has(regions[t]),j=density.slice(3*t,3*t+3);
  if(own?!j.every(Number.isFinite):!j.every(x=>x===0))return false;
  if(own)for(let k=0;k<4;k++)live[cells[4*t+k]]=true;
 }
 return potential.every((x,i)=>live[i]?Number.isFinite(x):Number.isNaN(x));
}
// ---- runs on several meshes (cad_document_v15.md section 10) ------------------------------------------
/** The keys of a `transfers` entry by method, and those a transient or coupled run adds (version 15
 * section 10). */
const TRANSFER_HEAD=['from','to','field','method','source_mesh_key','target_mesh_key'];
const TRANSFER_TOTALS=['total_source','total_raw','total_target','relative_error_raw','relative_error','bodies'];
const TRANSFER_OUTSIDE=['nodes_outside','max_outside_mm'];
/** The fields that move between two parts, in the order of section 9.1: [from, to, field, method]. */
const MOVES=[['heat','structure','temperature','interpolation'],['structure','heat','thermoelastic_w_m3','conservative'],
 ['electric','heat','joule_w_m3','conservative'],['heat','electric','temperature','interpolation']];
const near=(a,b,scale)=>Math.abs(a-b)<=1e-9*Math.abs(scale)+Number.MIN_VALUE;
/**
 * The meshes of a record (version 15 section 10): null for a run on one mesh (neither `meshes` nor
 * `transfers`), false for a malformed one, else {of: part → entry, own: the own part's entry}. `parts` are
 * the run's parts in the order electric, heat, structure, `own` the study's own part, `flows` the moves of
 * section 9.1 the run makes when the parts are apart (subset of MOVES by [from, to]), `repeated` whether
 * the run transfers more than once (transient or coupled), `bodies` the live bodies.
 */
function recordMeshes(r,parts,own,flows,repeated,bodies){
 if(!Object.hasOwn(r,'meshes')&&!Object.hasOwn(r,'transfers'))return null;
 const ms=r.meshes,kept=r.maps==='kept';
 if(!Array.isArray(ms)||ms.length<2||ms.length>parts.length||!Array.isArray(r.transfers))return false;
 const of=new Map(),keys=new Set();
 let last=-1;
 for(const m of ms){
  if(!isObject(m)||!Array.isArray(m.parts)||!m.parts.length)return false;
  const at=m.parts.map(p=>parts.indexOf(p));
  if(at.some(i=>i<0)||at.some((i,k)=>k&&i<=at[k-1])||at[0]<=last)return false;
  last=at[0];
  for(const p of m.parts){if(of.has(p))return false;of.set(p,m);}
  const mine=m.parts.includes(own);
  if(!exactly(m,['parts','mesh_key','settings','nodes','tetrahedra',...(!mine&&kept?['field','surface']:[])]))return false;
  if(typeof m.mesh_key!=='string'||!/^[0-9a-f]{64}$/.test(m.mesh_key)||keys.has(m.mesh_key)||!count(m.nodes)||!count(m.tetrahedra))return false;
  keys.add(m.mesh_key);
  const s=m.settings;
  if(!exactly(s,Object.hasOwn(s??{},'curve_tolerance_mm')?['h_mm','curve_tolerance_mm']:['h_mm'])||!positive(s.h_mm)
     ||(Object.hasOwn(s,'curve_tolerance_mm')&&!(positive(s.curve_tolerance_mm)&&s.curve_tolerance_mm<=s.h_mm)))return false;
  if(mine&&(m.mesh_key!==r.mesh_key||JSON.stringify(s)!==JSON.stringify(r.settings)||m.nodes!==r.mesh.nodes
     ||m.tetrahedra!==r.mesh.tetrahedra))return false;
 }
 if(of.size!==parts.length)return false;
 // the transfers the run makes: each flow whose parts lie on different meshes, in the order of section 9.1
 const made=MOVES.filter(([a,b])=>flows.some(([x,y])=>x===a&&y===b)&&of.get(a)!==of.get(b));
 if(r.transfers.length!==made.length)return false;
 const live=new Set(bodies);
 for(let i=0;i<made.length;i++){
  const t=r.transfers[i],[from,to,field,method]=made[i],conservative=method==='conservative';
  const keys=[...TRANSFER_HEAD,...(conservative?TRANSFER_TOTALS:[]),...TRANSFER_OUTSIDE,
   ...(repeated?['transfers_made','largest_outside_mm',...(conservative?['largest_relative_error_raw','largest_relative_error']:[])]:[])];
  if(!exactly(t,keys)||t.from!==from||t.to!==to||t.field!==field||t.method!==method
     ||t.source_mesh_key!==of.get(from).mesh_key||t.target_mesh_key!==of.get(to).mesh_key)return false;
  if(!Number.isSafeInteger(t.nodes_outside)||t.nodes_outside<0||!finite(t.max_outside_mm)||t.max_outside_mm<0
     ||(t.nodes_outside===0)!==(t.max_outside_mm===0))return false;
  if(repeated&&(!count(t.transfers_made)||!finite(t.largest_outside_mm)||t.largest_outside_mm<t.max_outside_mm))return false;
  if(conservative){
   const b=t.bodies,names=isObject(b)?Object.keys(b):[];
   if(!names.length||!names.every(x=>live.has(x)&&exactly(b[x],['total_source','total_raw','total_target'])
      &&['total_source','total_raw','total_target'].every(k=>finite(b[x][k]))))return false;
   const sum=k=>names.reduce((a,x)=>a+b[x][k],0);
   if(!['total_source','total_raw','total_target'].every(k=>finite(t[k])&&near(t[k],sum(k),t.total_source))
      ||!finite(t.relative_error_raw)||!finite(t.relative_error)
      ||!near(t.relative_error_raw,(t.total_raw-t.total_source)/t.total_source,1)
      ||!near(t.relative_error,(t.total_target-t.total_source)/t.total_source,1))return false;
   if(repeated&&(!finite(t.largest_relative_error_raw)||!finite(t.largest_relative_error)
      ||t.largest_relative_error_raw<Math.abs(t.relative_error_raw)||t.largest_relative_error<Math.abs(t.relative_error)))return false;
  }
 }
 return {of,own:of.get(own),made};
}
/** The fields a mesh of a run on several meshes receives (version 15 section 10): the target's arrays of
 * the transfers whose target is that mesh. */
const received=(meshes,m)=>meshes.made.filter(([,to])=>meshes.of.get(to)===m).map(([,,field])=>field==='temperature'?'temperature_k':field);
/**
 * Another mesh's `field` and `surface` (version 15 section 10): laid out as a record's own, with that
 * mesh's geometry, the arrays of the parts on it and those it receives. `heat` and `electric` say which
 * parts are on it, `saved` the saved steps of a heat part kept per saved time (or null), `faces` the own
 * field's boundary faces.
 */
function otherMesh(m,{heat,electric,saved,either,receives,bodies,conducting,faces}){
 const f=m.field,nodes=bytesOf(f?.nodes_m)/24,tets=m.tetrahedra;
 const perTime=saved&&(!either||Object.hasOwn(f??{},'saved_s'));
 const keys=['nodes_m','tetrahedra','regions','region_names','boundary_faces',...(heat?['temperature_k']:[]),
  ...(heat&&perTime?['saved_s']:[]),...(electric?['potential_v','current_density_a_m2','conducting_regions']:[]),
  ...receives.filter(k=>!(heat&&k==='temperature_k'))];
 // nodes_m is after the node split at the mesh's separated pairs, as the own field's; m.nodes counts the
 // mesh as built, before the split doubles the nodes of a separated pair's face, so the field has at least as many
 if(!exactly(f,keys)||!Number.isSafeInteger(nodes)||nodes<m.nodes||bytesOf(f.tetrahedra)!==tets*16||bytesOf(f.regions)!==tets*4
    ||JSON.stringify(f.region_names)!==JSON.stringify(bodies)||!exactly(f.boundary_faces,faces))return false;
 const temps=perTime?(Array.isArray(f.temperature_k)&&f.temperature_k.length===saved.length?f.temperature_k:null):[f.temperature_k];
 if((heat||receives.includes('temperature_k'))&&!(temps&&temps.every(x=>bytesOf(x)===nodes*8)))return false;
 if(heat&&perTime&&!list(f.saved_s,saved.length))return false;
 if(electric&&(bytesOf(f.potential_v)!==nodes*8||bytesOf(f.current_density_a_m2)!==tets*24
    ||JSON.stringify(f.conducting_regions)!==JSON.stringify(conducting)||!electricField(f,conducting)))return false;
 for(const k of ['joule_w_m3','thermoelastic_w_m3'])if(receives.includes(k)&&bytesOf(f[k])!==tets*8)return false;
 const surf=m.surface,n=surf?.counts?.vertices,t=surf?.counts?.triangles;
 const surfaceKeys=[...SURFACE_BASE,...(heat?['temperature']:[]),...(electric?['potential']:[]),...(heat?['temperature_min','temperature_max']:[])];
 if(!exactly(surf,surfaceKeys)||!triple(surf.origin_m)||surf.unit!=='mm'||!count(n)||!count(t)||n>nodes
    ||bytesOf(surf.positions)!==n*12||bytesOf(surf.indices)!==t*12||bytesOf(surf.triangle_faces)!==t*4
    ||!Array.isArray(surf.regions)||JSON.stringify(surf.regions.map(x=>x?.name))!==JSON.stringify(bodies)
    ||!Array.isArray(surf.faces)||!surf.faces.length)return false;
 if(heat){
  if(perTime?!(Array.isArray(surf.temperature)&&surf.temperature.length===saved.length&&surf.temperature.every(x=>bytesOf(x)===n*4))
   :bytesOf(surf.temperature)!==n*4)return false;
  if(!finite(surf.temperature_min?.value)||!finite(surf.temperature_max?.value)||surf.temperature_min.value>surf.temperature_max.value)return false;
 }
 return !electric||bytesOf(surf.potential)===n*4;
}
/** The live bodies whose material conducts (section 4), in the order of their new features. */
function conductingBodies(d,bodies){
 const mats=new Map(d.materials.map(m=>[m.id,m])),entry=new Map(effectiveBodyEntries(d).map(b=>[b.body,b]));
 return bodies.filter(b=>Object.hasOwn(mats.get(entry.get(b)?.material)??{},'electrical_conductivity'));
}
/** The checks of a contact entry {<rate>, area_mm2, state} between two of `among` (version 6 section 9). */
function contacts(v,d,among,check){
 // a pair in contact is solved as bonded in the heat, electric and Joule studies (version 17 section 11.4)
 const live=new Set(among),separated=x=>d.interfaces.some(i=>i.state==='separated'&&i.bodies.includes(x[0])&&i.bodies.includes(x[1]));
 return isObject(v)&&Object.entries(v).every(([tag,x])=>{
  const pair=CONTACT_TAG.exec(tag)?.slice(1);
  return pair&&pair[0]!==pair[1]&&pair.every(b=>live.has(b))&&among.indexOf(pair[0])<among.indexOf(pair[1])
   &&positive(x?.area_mm2)&&x.state===(separated(pair)?'separated':'bonded')&&check(x,x.state==='separated');});
}
/**
 * The heat values of a study run (section 10): transient (`time` given) or steady, the latter exactly a
 * -v3 record's values. `joule` maps a body to its Joule heat in W (empty for transient heat).
 */
function heatValues(v,d,bodies,time,joule,reference,thermoelastic=false,joulePerInterval=false){
 const entry=new Map(effectiveBodyEntries(d).map(b=>[b.body,b])),thermal=d.conditions.filter(c=>CAD_THERMAL_KINDS.includes(c.kind));
 const made=b=>(entry.get(b).heat_source_density??0)*v.bodies[b].volume_mm3*1e-9+(joule[b]??0);
 const generated=b=>{const x=v.bodies[b].generated_w,want=made(b);return finite(x)&&x>=0&&agrees(x,want,Math.abs(want)+Math.abs(x));};
 const steps=time?.steps,n=time?steps:null,rates=a=>time?list(a,n):finite(a);
 if(!exactly(v,time?['times_s','outward_w','conditions_w','interfaces','bodies','balance_w','level_error_k']
  :['outward_w','conditions_w','interfaces','bodies','balance_w']))return false;
 const out=v.outward_w;
 if(!isObject(out)||!Object.entries(out).every(([k,w])=>reference(k)&&rates(w)))return false;
 if(!thermal.every(c=>c.faces.every(f=>Object.hasOwn(out,f))))return false;
 const at=(w,k)=>time?w[k]:w,intervals=time?[...Array(n).keys()]:[0];
 if(!exactly(v.conditions_w,thermal.map(c=>c.id))||!thermal.every(c=>rates(v.conditions_w[c.id])&&intervals.every(k=>{
  const terms=c.faces.map(f=>at(out[f],k));return agrees(at(v.conditions_w[c.id],k),sum(terms),sum(terms.map(Math.abs)));})))return false;
 if(!contacts(v.interfaces,d,bodies,(x,apart)=>exactly(x,['w','area_mm2','state'])&&rates(x.w)
  &&(!apart||(time?x.w.every(w=>w===0):x.w===0))))return false;
 if(!exactly(v.bodies,bodies)||!bodies.every(b=>{
  const x=v.bodies[b];
  if(!positive(x?.volume_mm3)||!generated(b))return false;
  if(!time)return exactly(x,['generated_w','volume_mm3','minimum_k','maximum_k'])&&finite(x.minimum_k)&&finite(x.maximum_k)&&x.minimum_k<=x.maximum_k;
  // a transient coupled Joule run adds each conducting body's Joule heat per interval, the last that of the
  // electric part; a coupled thermo-elastic run adds each interval's thermoelastic heat (version 14 section 10)
  const heated=joulePerInterval&&Object.hasOwn(joule,b);
  return exactly(x,['generated_w','volume_mm3','stored_j','minimum_k','maximum_k',...(heated?['joule_w']:[]),...(thermoelastic?['thermoelastic_w']:[])])
   &&list(x.stored_j,n+1)&&list(x.minimum_k,n+1)&&list(x.maximum_k,n+1)&&x.minimum_k.every((lo,k)=>lo<=x.maximum_k[k])
   &&(!heated||(list(x.joule_w,n)&&x.joule_w.every(w=>w>=0)&&agrees(x.joule_w.at(-1),joule[b],Math.abs(joule[b])+Math.abs(x.joule_w.at(-1)))))
   &&(!thermoelastic||(list(x.thermoelastic_w,n)&&x.thermoelastic_w.every(finite)));}))return false;
 const made_w=sum(bodies.map(b=>v.bodies[b].generated_w));
 if(!time){
  const outs=Object.values(out);
  return agrees(v.balance_w,sum(outs)-made_w,sum(outs.map(Math.abs))+made_w);
 }
 const t=v.times_s;
 if(!list(t,n+1)||!t.every((x,k)=>agrees(x,k*time.end_s/steps,time.end_s)))return false;
 if(!list(v.balance_w,n)||!finite(v.level_error_k)||v.level_error_k<0)return false;
 return intervals.every(k=>{
  const dt=t[k+1]-t[k],stored=sum(bodies.map(b=>(v.bodies[b].stored_j[k+1]-v.bodies[b].stored_j[k])/dt));
  const outs=Object.values(out).map(w=>w[k]);
  const te=thermoelastic?bodies.map(b=>v.bodies[b].thermoelastic_w[k]):[];
  // with Joule heat per interval, the generated heat of interval k takes that interval's Joule heat
  const made=joulePerInterval?made_w+sum(bodies.filter(b=>Object.hasOwn(joule,b)).map(b=>v.bodies[b].joule_w[k]-joule[b])):made_w;
  return dt>0&&agrees(v.balance_w[k],stored+sum(outs)-made-sum(te),Math.abs(stored)+sum(outs.map(Math.abs))+made_w+Math.abs(made)+sum(te.map(Math.abs)));
 });
}
/**
 * The current, in A, below which the currents of an electric run are rounding (version 17 section 14): 1e-13 of the largest
 * conductivity times the largest |voltage| times the cube root of the conductors' volume. A run leaves up to 3e-15 of that product.
 */
function currentRounding(v,d,conducting,electric){
 const mats=new Map(d.materials.map(m=>[m.id,m])),entry=new Map(effectiveBodyEntries(d).map(b=>[b.body,b]));
 const sigma=conducting.flatMap(b=>{const s=mats.get(entry.get(b)?.material)?.electrical_conductivity;return isObject(s)?s.values:[s];});
 return 1e-13*Math.max(...sigma)*Math.max(0,...electric.map(c=>Math.abs(c.volts)))*Math.cbrt(sum(conducting.map(b=>v.bodies[b].volume_mm3))*1e-9);
}
/** The electric values of a study run (section 10), on the conducting bodies. */
function electricValues(v,d,conducting,reference,over=false){
 const electric=d.conditions.filter(c=>conditionCategory(c.kind)==='electric'),mine=new Set(conducting);
 if(!exactly(v,['outward_a','conditions','interfaces','bodies','balance_a','power_w']))return false;
 const out=v.outward_a;
 if(!isObject(out)||!Object.entries(out).every(([k,a])=>reference(k)&&mine.has(k.split('/')[0])&&finite(a)))return false;
 if(!electric.every(c=>c.faces.every(f=>Object.hasOwn(out,f))))return false;
 if(!exactly(v.conditions,electric.map(c=>c.id))||!electric.every(c=>{
  const x=v.conditions[c.id],terms=c.faces.map(f=>-out[f]);
  return exactly(x,['a','v'])&&finite(x.a)&&x.v===c.volts&&agrees(x.a,sum(terms),sum(terms.map(Math.abs)));}))return false;
 if(!contacts(v.interfaces,d,conducting,(x,apart)=>exactly(x,['a','area_mm2','state'])&&finite(x.a)&&(!apart||x.a===0)))return false;
 if(!exactly(v.bodies,conducting)||!conducting.every(b=>{
  const x=v.bodies[b];
  return exactly(x,['joule_w','volume_mm3','minimum_v','maximum_v'])&&finite(x.joule_w)&&x.joule_w>=0&&positive(x.volume_mm3)
   &&finite(x.minimum_v)&&finite(x.maximum_v)&&x.minimum_v<=x.maximum_v;}))return false;
 const rounding=currentRounding(v,d,conducting,electric),volts=Math.max(0,...electric.map(c=>Math.abs(c.volts)));
 // each conducting body balances: its outward currents plus its contact currents (a contact's `a` runs
 // from the tag's first body to its second) sum to zero
 // with `over` (version 17 section 13: the record notes a contact without an area) a current also goes from body to body
 // where no interface gives it, and only all the bodies together balance
 const balanced=over?agrees(sum(Object.values(out)),0,sum(Object.values(out).map(Math.abs)),rounding):conducting.every(b=>{
  const terms=Object.entries(out).filter(([k])=>k.split('/')[0]===b).map(([,a])=>a);
  for(const [tag,x] of Object.entries(v.interfaces)){const [p,q]=tag.slice(1).split('|');if(p===b)terms.push(x.a);if(q===b)terms.push(-x.a);}
  return agrees(sum(terms),0,sum(terms.map(Math.abs)),rounding);
 });
 if(!balanced)return false;
 const outs=Object.values(out),power=electric.map(c=>v.conditions[c.id].a*c.volts),heat=sum(conducting.map(b=>v.bodies[b].joule_w));
 return finite(v.balance_a)&&agrees(v.balance_a,sum(outs),sum(outs.map(Math.abs)),rounding)&&finite(v.power_w)
  &&agrees(v.power_w,sum(power),sum(power.map(Math.abs)),rounding*volts)&&agrees(v.power_w,heat,Math.abs(v.power_w)+heat,rounding*volts);
}
/**
 * A record of a version 10 study (cad_document_v10.md section 10): `cad-transient-heat-v1`,
 * `cad-electric-v1` or `cad-joule-v1`. The fields the section lists and no other at the top level, in
 * `settings`, `values` and its parts, and each entry; exactly the versions of the mesh key, `galerkin`
 * and `analysis_adapter` 1. Its document is a valid version 10 to 12 document without unresolved items that
 * holds the study, of the record's kind; the values name the document's faces, conditions, contact
 * pairs and bodies, their lists have one entry per interval or per grid time, and the sums and balances
 * the section defines agree with their terms. With maps kept, the field holds one temperature array per
 * saved time (or one for a steady solve), the potential (NaN at nodes of insulating bodies only) and the
 * current density (0 in insulating tetrahedra), and the surface the same at its vertices.
 */
export function isCadStudyRecord(r){
 const over=isObject(r)&&Object.hasOwn(r,'contacts_without_area');
 r=unmeasured(r);
 if(!isObject(r)||!isCadStudyType(r.result))return false;
 if(!exactly(r,[...TOP_STUDY,...V15_TOP.filter(k=>Object.hasOwn(r,k)),...(r.maps==='not kept'?[]:['field','surface'])])
    ||typeof r.run!=='string'||!r.run)return false;
 const d=r.document;
 if(!isCadDocument(d)||![10,11,12,13,14,15,16,17].includes(d.version))return false;
 try{validateCadDocument(d,d.version);}catch{return false;}
 const study=d.studies.find(x=>x.id===r.study);
 if(!study||d.conditions.some(c=>c.unresolved.length))return false;
 const bodies=liveBodies(d),material=new Map(effectiveBodyEntries(d).map(b=>[b.body,b])),conducting=conductingBodies(d,bodies);
 // a Joule run whose conducting bodies take σ from a table is the coupled record (version 14 section 10)
 const coupled=study.kind==='joule'&&conductivityTabled(d,conducting);
 if((coupled?CAD_COUPLED_JOULE_RESULT:CAD_STUDY_RESULTS[study.kind])!==cadResultName(r.result))return false;
 const heat=study.kind!=='electric',electric=study.kind!=='transient_heat',time=study.time??null;
 if(!bodies.length||(heat&&!bodies.every(b=>material.get(b)?.material!==undefined))||(electric&&!conducting.length))return false;
 const s=r.settings;
 if(!exactly(s,Object.hasOwn(s??{},'curve_tolerance_mm')?['h_mm','curve_tolerance_mm']:['h_mm'])||!positive(s.h_mm)
    ||(Object.hasOwn(s,'curve_tolerance_mm')&&!(positive(s.curve_tolerance_mm)&&s.curve_tolerance_mm<=s.h_mm)))return false;
 const ver=r.versions;
 if(!exactly(ver,CAD_STUDY_VERSIONS)||ver.analysis_adapter!==1||!Number.isSafeInteger(ver.plc)||ver.plc<1
    ||!Object.values(ver).every(x=>typeof x==='string'||Number.isSafeInteger(x)))return false;
 const m=r.mesh;
 if(!count(m?.nodes)||!count(m?.tetrahedra)||typeof r.mesh_key!=='string'||!/^[0-9a-f]{64}$/.test(r.mesh_key))return false;
 // a run on several meshes (version 15 section 10): its parts, the study's own, and the fields that move
 const parts=study.kind==='electric'?['electric']:study.kind==='transient_heat'?['heat']:['electric','heat'];
 const meshes=recordMeshes(r,parts,study.kind==='electric'?'electric':'heat',
  study.kind==='joule'?[['electric','heat'],...(coupled?[['heat','electric']]:[])]:[],!!time||coupled,bodies);
 if(meshes===false)return false;
 const reference=faceReference(d);
 const v=withoutSeparated(r.values,d);
 if(v===null)return false;
 let ev=null,hv=null;
 if(study.kind==='electric')ev=v;
 else if(study.kind==='transient_heat')hv=v;
 else{
  if(!exactly(v,coupled?['electric','heat','coupling']:['electric','heat']))return false;ev=v.electric;hv=v.heat;
  if(coupled&&!couplingValues(v.coupling,study.coupling,time,['conductivity_change_rel']))return false;
 }
 if(ev&&!electricValues(ev,d,conducting,reference,over))return false;
 const joule=ev?Object.fromEntries(conducting.map(b=>[b,ev.bodies[b].joule_w])):{};
 if(hv&&!heatValues(hv,d,bodies,time,joule,reference,false,coupled&&!!time))return false;
 if(r.maps==='not kept')return true;
 if(r.maps!=='kept')return false;
 const f=r.field,nodes=bytesOf(f?.nodes_m)/24,saved=time?savedSteps(time.steps,time.save_every??1):null;
 // with several meshes the own field holds the parts on the own mesh and what that mesh receives
 const here=p=>!meshes||meshes.own.parts.includes(p),takes=meshes?received(meshes,meshes.own):[];
 const heatHere=heat&&here('heat'),electricHere=electric&&here('electric');
 const fieldKeys=['nodes_m','tetrahedra','regions','region_names','boundary_faces',
  ...(heatHere?(time?['temperature_k','saved_s']:['temperature_k']):[]),...(electricHere?['potential_v','current_density_a_m2','conducting_regions']:[]),
  ...takes.filter(k=>!(heatHere&&k==='temperature_k'))];
 if(!exactly(f,fieldKeys)||!count(nodes)||bytesOf(f.tetrahedra)!==m.tetrahedra*16||bytesOf(f.regions)!==m.tetrahedra*4
    ||JSON.stringify(f.region_names)!==JSON.stringify(bodies)||!isObject(f.boundary_faces))return false;
 const faces=Object.keys(f.boundary_faces);
 if(hv&&!meshedFaces(f.boundary_faces,hv.outward_w))return false;
 if(!faces.every(reference)||(ev&&!Object.entries(ev.outward_a).every(([k,a])=>faces.includes(k)||zeroRate(a))))return false;
 for(const k of ['joule_w_m3','thermoelastic_w_m3'])if(takes.includes(k)&&bytesOf(f[k])!==m.tetrahedra*8)return false;
 if(takes.includes('temperature_k')&&!heatHere&&bytesOf(f.temperature_k)!==nodes*8)return false;
 if(heatHere){
  if(time){
   if(!Array.isArray(f.temperature_k)||f.temperature_k.length!==saved.length||!f.temperature_k.every(x=>bytesOf(x)===nodes*8))return false;
   if(!list(f.saved_s,saved.length)||!saved.every((k,i)=>f.saved_s[i]===hv.times_s[k]))return false;
  }else if(bytesOf(f.temperature_k)!==nodes*8)return false;
 }
 if(electricHere&&(bytesOf(f.potential_v)!==nodes*8||bytesOf(f.current_density_a_m2)!==m.tetrahedra*24
    ||JSON.stringify(f.conducting_regions)!==JSON.stringify(conducting)||!electricField(f,conducting)))return false;
 const surf=r.surface,n=surf?.counts?.vertices,t=surf?.counts?.triangles;
 const surfaceKeys=[...SURFACE_BASE,...(heatHere?['temperature']:[]),...(electricHere?['potential']:[]),...(heatHere?['temperature_min','temperature_max']:[])];
 if(!exactly(surf,surfaceKeys)||!triple(surf.origin_m)||surf.unit!=='mm'||!count(n)||!count(t)||n>nodes
    ||bytesOf(surf.positions)!==n*12||bytesOf(surf.indices)!==t*12||bytesOf(surf.triangle_faces)!==t*4
    ||!Array.isArray(surf.regions)||JSON.stringify(surf.regions.map(x=>x?.name))!==JSON.stringify(bodies)
    ||!Array.isArray(surf.faces)||!surf.faces.length)return false;
 if(heatHere){
  if(time?!(Array.isArray(surf.temperature)&&surf.temperature.length===saved.length&&surf.temperature.every(x=>bytesOf(x)===n*4))
   :bytesOf(surf.temperature)!==n*4)return false;
  if(!finite(surf.temperature_min?.value)||!finite(surf.temperature_max?.value)||surf.temperature_min.value>surf.temperature_max.value)return false;
 }
 if(electricHere&&bytesOf(surf.potential)!==n*4)return false;
 if(meshes&&!r.meshes.every(x=>x===meshes.own||otherMesh(x,{heat:heat&&x.parts.includes('heat'),electric:electric&&x.parts.includes('electric'),
  saved,either:false,receives:received(meshes,x),bodies,conducting,faces})))return false;
 const live=new Set(bodies),named=surf.faces.flatMap(x=>Array.isArray(x?.names)?x.names:[]);
 return new Set(named).size===named.length&&named.every(name=>faces.includes(name))
  &&surf.faces.every((x,i)=>x?.id===i&&Array.isArray(x.names)&&x.names.length<=1&&count(x.triangle_count)
   &&Array.isArray(x.minus)&&x.minus.length===1&&live.has(x.minus[0])&&Array.isArray(x.plus)&&!x.plus.length
   &&(x.names.length===0||bytesOf(f.boundary_faces[x.names[0]])===x.triangle_count*12))
  &&faces.every(k=>named.includes(k));
}

// ---- the record of version 11 structural studies (cad_document_v11.md section 10) -------------------
/** The result type of a structural or thermo-structural study's record (version 11 section 10). */
export const CAD_STRUCTURE_RESULT='cad-structural-v2';
/** The result of a thermo-structural run that uses a table, a coupled Joule heat study or the coupled
 * thermo-elasticity (version 14 section 10). */
export const CAD_COUPLED_STRUCTURE_RESULT='cad-structural-v3';
/** A structural record's type, of the current name or the earlier `cad-structural-v1` (version 13 section 10),
 * or the coupled record of version 14. */
export const isCadStructureType=type=>cadResultName(type)===CAD_STRUCTURE_RESULT||type===CAD_COUPLED_STRUCTURE_RESULT;
/** The work and force check of section 10: 10⁻⁹ of the scale. */
const within=(gap,scale)=>Math.abs(gap)<=1e-9*scale+Number.MIN_VALUE;
const norm=a=>Math.hypot(...a);
/** The packed 32-bit floats of a surface array, with their extremes. */
function extremes(text){
 const x=unpack(text,'f4');
 return {values:x,min:Math.min(...x),max:Math.max(...x)};
}
/** A surface range {value, unit: "Pa"} that is the extreme of the packed vertex values (32-bit). */
const rangeOf=(entry,value,size)=>exactly(entry,['value','unit'])&&entry.unit==='Pa'&&finite(entry.value)
 &&Math.abs(entry.value-value)<=1e-6*size+Number.MIN_VALUE;
/**
 * The structure values of a structural run (section 10). `thermo` gives {load_time_s} for a
 * thermo_structural study. The reactions and loads name exactly the document's supports and loads, a
 * force condition's load is its force, the force balance is their sum and is zero within 10⁻⁹ of the
 * force scale, the stress work equals the load work within 10⁻⁹ of the work scale (both scales with the
 * thermal terms for thermo_structural), and for a structural study the stress work is twice the strain
 * energy.
 */
/** Version 16 section 18.4: the structural conditions whose faces all lie on bodies outside `solved`, by id in the
 * document's order (a face's body is what comes before its first "/"). */
export function studyUnusedConditions(d,solved){
 const on=new Set(solved);
 return d.conditions.filter(c=>conditionCategory(c.kind)==='structural'&&Array.isArray(c.faces)&&c.faces.length
  &&c.faces.every(f=>!on.has(String(f).split('/')[0]))).map(c=>c.id);
}
/**
 * Version 16 section 19.5: what a study's nonzero acceleration `a` weighs, for the reader: {a, density(body)}, the
 * body's material density in kg/m³ (null when it is a table against temperature, whose weight is not checked here).
 */
function weighing(d,study){
 const a=study?.acceleration_m_s2;
 if(!Array.isArray(a)||!a.some(x=>x!==0))return null;
 const mats=new Map(d.materials.map(m=>[m.id,m])),entry=new Map(d.bodies.map(b=>[b.body,b.material]));
 return {a,density:b=>{const x=mats.get(entry.get(b))?.density;return typeof x==='number'?x:null;}};
}
/** Version 17 section 11.8: the warnings a contact solve may give. */
export const CONTACT_WARNINGS=Object.freeze(['W-CONTACT-COARSE','W-CONTACT-PRESSURE','W-CONTACT-P1-CURVED','W-CONTACT-FACETS']);
/**
 * Version 17 section 11 (contact): the tags "~a|b" (a before b in the model's order) of the entries in contact a
 * structural study may solve: both bodies among those it solves. Only those whose bodies touch are solved, and the
 * record's `values.contacts` names them. A thermo-structural study is refused before it solves one.
 */
export function solvedContactTags(d,study,bodies){
 if(study?.kind!=='structural')return [];
 const live=new Set(bodies);
 return (d.interfaces??[]).filter(i=>i.state==='contact'&&i.bodies.every(b=>live.has(b)))
  .map(i=>[...i.bodies].sort((a,b)=>bodies.indexOf(a)-bodies.indexOf(b))).map(([a,b])=>`~${a}|${b}`);
}
/**
 * Section 11.8's `contacts` (per tag of a pair in contact that touches, at least one), `contact_work_j` and the
 * optional `warnings`: the slave is the entry's first body, the normal force and the areas not negative, the pressing
 * vertices at most all of them. The balance of each body with its contact forces is the server's check.
 */
function contactValues(v,tags,d){
 const entries=Object.entries(v.contacts??{});
 if(!isObject(v.contacts)||!entries.length||!entries.every(([tag,x])=>{
  if(!tags.includes(tag))return false;
  const pair=tag.replace(/^~/,'').split('|'),entry=d.interfaces.find(i=>i.state==='contact'&&pair.every(b=>i.bodies.includes(b)));
  return entry&&exactly(x,['slave','force_n','normal_force_n','area_mm2','paired_area_mm2','max_pressure_pa','max_gap_mm','max_overlap_mm','pressing_vertices','vertices','iterations'])
   &&x.slave===entry.bodies[0]&&triple(x.force_n)&&[x.normal_force_n,x.area_mm2,x.max_pressure_pa,x.max_gap_mm,x.max_overlap_mm].every(y=>finite(y)&&y>=0)
   &&positive(x.paired_area_mm2)&&Number.isSafeInteger(x.vertices)&&x.vertices>0&&Number.isSafeInteger(x.pressing_vertices)&&x.pressing_vertices>=0
   &&x.pressing_vertices<=x.vertices&&Number.isSafeInteger(x.iterations)&&x.iterations>=0;}))return false;
 if(!finite(v.contact_work_j))return false;
 // W-CONTACT-FACETS carries params {pair, faces}: a pair of values.contacts, once, and the CAD faces of its first body
 // solved along their triangles' directions; every other warning is {code, message}
 const facets=new Set();
 const facetsOk=w=>{const x=w.params;if(!exactly(x,['pair','faces'])||facets.has(x.pair)||!Object.hasOwn(v.contacts,x.pair))return false;
  facets.add(x.pair);const slave=v.contacts[x.pair].slave;
  return Array.isArray(x.faces)&&x.faces.length>0&&new Set(x.faces).size===x.faces.length&&x.faces.every(f=>typeof f==='string'&&f.startsWith(`${slave}/`));};
 if(Object.hasOwn(v,'warnings')&&!(Array.isArray(v.warnings)&&v.warnings.length&&v.warnings.every(w=>CONTACT_WARNINGS.includes(w?.code)
  &&(w.code==='W-CONTACT-FACETS'?exactly(w,['code','message','params'])&&facetsOk(w):exactly(w,['code','message']))&&typeof w.message==='string')))return false;
 return true;
}
/** Section 11.8's `field.contacts`: per tag of `values.contacts`, the slave vertices (below the node count) with the
 * pressure (not negative) and the gap at each. */
function contactField(x,tags,nodes){
 return exactly(x,tags)&&tags.every(tag=>{
  const e=x[tag];if(!exactly(e,['nodes','pressure_pa','gap_m']))return false;
  const n=bytesOf(e.nodes)/4;
  return Number.isSafeInteger(n)&&n>0&&bytesOf(e.pressure_pa)===n*8&&bytesOf(e.gap_m)===n*8&&unpack(e.nodes,'u4').every(i=>i<nodes)
   &&unpack(e.pressure_pa,'f8').every(p=>finite(p)&&p>=0)&&unpack(e.gap_m,'f8').every(finite);});
}
/** Whether the field holds a node of body a and another node of body b at the same place (to 1e-12 m, as the server
 * pairs them): the pair meshed apart, so its bodies touch. */
function meshedApart(f,[a,b],solved,nodes){
 const p=unpack(f.nodes_m,'f8'),t=unpack(f.tetrahedra,'u4'),g=unpack(f.regions,'u4'),ia=solved.indexOf(a),ib=solved.indexOf(b);
 const of=k=>{const out=new Set();for(let e=0;e<g.length;e++)if(g[e]===k)for(let c=0;c<4;c++)out.add(t[4*e+c]);return out;};
 const key=i=>`${Math.round(p[3*i]*1e12)},${Math.round(p[3*i+1]*1e12)},${Math.round(p[3*i+2]*1e12)}`;
 const na=of(ia),at=new Map();for(const i of na)if(i<nodes)at.set(key(i),i);
 for(const j of of(ib))if(!na.has(j)&&at.has(key(j)))return true;
 return false;
}
function structureValues(v,d,bodies,thermo,strains=false,nodal=false,unused=null,weight=null,contact=[]){
 // version 16 section 18.4: the structural conditions on unlisted bodies take no part and are listed last instead
 const out=new Set(unused??[]),taking=d.conditions.filter(c=>!out.has(c.id));
 const supports=taking.filter(c=>CAD_SUPPORT_KINDS.includes(c.kind));
 const loads=taking.filter(c=>conditionCategory(c.kind)==='structural'&&!CAD_SUPPORT_KINDS.includes(c.kind));
 const keys=['reactions_n','loads_n',...(weight?['weight_n']:[]),'force_balance_n',...(thermo?['load_time_s','thermal_force_n','thermal_work_j']:[]),
  'overlaps',...(contact.length?['contacts']:[]),'bodies','load_work_j','stress_work_j',...(contact.length?['contact_work_j']:[]),
  ...(strains?['thermal_strain_min','thermal_strain_max']:[]),...(unused?.length?['unused_conditions']:[]),...(contact.length&&Object.hasOwn(v??{},'warnings')?['warnings']:[])];
 if(!exactly(v,keys)||(unused?.length&&(Object.keys(v).at(-1)!=='unused_conditions'||JSON.stringify(v.unused_conditions)!==JSON.stringify(unused))))return false;
 if(strains&&!(finite(v.thermal_strain_min)&&finite(v.thermal_strain_max)&&v.thermal_strain_min<=v.thermal_strain_max))return false;
 if(!exactly(v.reactions_n,supports.map(c=>c.id))||!supports.every(c=>triple(v.reactions_n[c.id])))return false;
 if(!exactly(v.loads_n,loads.map(c=>c.id))||!loads.every(c=>triple(v.loads_n[c.id])))return false;
 if(!loads.every(c=>c.kind!=='force'||[c.fx,c.fy,c.fz].every((f,k)=>agrees(v.loads_n[c.id][k],f,Math.abs(f)))))return false;
 // section 19.5: the weight is one force more in the balance, and each body's weight is in its scale
 if(weight&&!triple(v.weight_n))return false;
 const forces=[...Object.values(v.reactions_n),...Object.values(v.loads_n),...(weight?[v.weight_n]:[])];
 if(!triple(v.force_balance_n)||![0,1,2].every(k=>agrees(v.force_balance_n[k],sum(forces.map(f=>f[k])),sum(forces.map(f=>Math.abs(f[k]))))))return false;
 if(thermo&&!(v.load_time_s===thermo.load_time_s&&finite(v.thermal_force_n)&&v.thermal_force_n>=0
  &&finite(v.thermal_work_j)&&v.thermal_work_j>=0))return false;
 const forceScale=sum(forces.map(norm))+(thermo?v.thermal_force_n:0)+(weight?sum(bodies.map(b=>norm(v.bodies?.[b]?.weight_n??[0,0,0]))):0);
 if(!v.force_balance_n.every(x=>within(x,forceScale)))return false;
 // every key a separated pair of live bodies, named in their feature order
 const live=new Set(bodies),separated=d.interfaces.filter(i=>i.state==='separated');
 if(!isObject(v.overlaps)||!Object.entries(v.overlaps).every(([tag,x])=>{
  const pair=CONTACT_TAG.exec(tag)?.slice(1);
  return pair&&pair.every(b=>live.has(b))&&bodies.indexOf(pair[0])<bodies.indexOf(pair[1])
   &&separated.some(i=>i.bodies.includes(pair[0])&&i.bodies.includes(pair[1]))
   &&exactly(x,['max_overlap_mm'])&&finite(x.max_overlap_mm)&&x.max_overlap_mm>=0;}))return false;
 // version 17 section 11.8: the pairs in contact the study solves, each that touches, with its forces and areas
 if(contact.length&&!contactValues(v,contact,d))return false;
 // version 16 section 15.5: at order 2, each body's largest von Mises read at the nodes and where, after the mean's, and its
 // principal stresses read there, after theirs (`nodal` 'all'); an older record has the first pair on curved edges only, or none
 const bodyKeys=['volume_mm3',...(weight?['weight_n']:[]),'max_displacement_mm','max_von_mises_pa',...(nodal?['max_von_mises_nodal_pa','max_von_mises_nodal_at_mm']:[]),
  'min_principal_pa','max_principal_pa',...(nodal==='all'?['min_principal_nodal_pa','max_principal_nodal_pa']:[]),...(thermo?[]:['strain_energy_j'])];
 if(!exactly(v.bodies,bodies)||!bodies.every(b=>{
  const x=v.bodies[b];
  return exactly(x,bodyKeys)&&positive(x.volume_mm3)&&finite(x.max_displacement_mm)&&x.max_displacement_mm>=0
   &&finite(x.max_von_mises_pa)&&x.max_von_mises_pa>=0&&finite(x.min_principal_pa)&&finite(x.max_principal_pa)
   &&x.min_principal_pa<=x.max_principal_pa&&(thermo||(finite(x.strain_energy_j)&&x.strain_energy_j>=0))
   &&(!nodal||(finite(x.max_von_mises_nodal_pa)&&x.max_von_mises_nodal_pa>=0&&triple(x.max_von_mises_nodal_at_mm)))
   &&(nodal!=='all'||(finite(x.min_principal_nodal_pa)&&finite(x.max_principal_nodal_pa)&&x.min_principal_nodal_pa<=x.max_principal_nodal_pa));}))return false;
 // section 19.5: each body's weight is its density times the vector times its volume, the total their sum, within 1e-12
 // of the largest
 if(weight){
  const each=bodies.map(b=>v.bodies[b].weight_n);
  if(!each.every(triple))return false;
  const big=Math.max(...each.flatMap(w=>w.map(Math.abs)),...v.weight_n.map(Math.abs));
  const close=(x,y)=>Math.abs(x-y)<=1e-12*big+Number.MIN_VALUE;
  if(![0,1,2].every(k=>close(v.weight_n[k],sum(each.map(w=>w[k])))))return false;
  if(!bodies.every(b=>{const rho=weight.density(b);return rho===null||[0,1,2].every(k=>close(v.bodies[b].weight_n[k],rho*weight.a[k]*v.bodies[b].volume_mm3*1e-9));}))return false;
 }
 const lw=v.load_work_j,sw=v.stress_work_j;
 if(!finite(lw)||!finite(sw))return false;
 const workScale=Math.max(Math.abs(lw),Math.abs(sw),thermo?v.thermal_work_j:0);
 if(!within(sw-lw,workScale))return false;
 if(!thermo){const energy=2*sum(bodies.map(b=>v.bodies[b].strain_energy_j));if(!agrees(sw,energy,Math.abs(sw)+energy))return false;}
 return true;
}
/**
 * A cad-structural-v1 record (cad_document_v11.md section 10): the fields the section lists and no
 * other at the top level, in `settings`, `values` and its parts, and each entry; exactly the versions of
 * the mesh key, `galerkin` and `analysis_adapter` 2, or 3 where the surface kept has one vertex per body at
 * a node that several bodies' exposed faces share. Its document is a valid version 11 document without
 * unresolved items that holds the study, `structural` or `thermo_structural`, and gives every body a
 * material with the elastic properties the study needs. For thermo_structural, `values` holds the heat
 * solve's values as version 10 records them (with the electric part for a Joule heat study) beside the
 * structure part, and `load_time_s` is the heat solve's end time, or null for a steady one. With maps
 * kept, the field holds the displacement, the von Mises and principal stresses (in decreasing order) and,
 * for thermo_structural, the load temperature; the surface the same at its vertices, with ranges that are
 * those of the vertex values. Version 14 (section 10): a run with a table, over a coupled Joule heat study
 * or with coupling.thermoelastic is cad-structural-v3, which adds the thermal strain extremes, the
 * coupling history after the heat part when a loop ran, and, for thermo-elasticity, each interval's
 * thermoelastic heat and the fields and surface per saved time with `saved_s`.
 */
/** The record's `solver` at order 2 (section 15.5): {preconditioner, iterations, factorized}, or null when the
 * server's solve reported no path. Nothing was iterated when the preconditioner is null. `refinement`,
 * "skipped" only, follows when the iteration's second solve was not made (`factorized` is then false). `memory_stop`
 * {limit_mb, peak_mb, mechanism} follows when the first solve was stopped at the memory limit and the structure was
 * solved again without factoring (section 15.4); `factorized` is then false. */
const MEMORY_STOP_MECHANISMS=[null,'rss_watchdog','footprint_watchdog','working_set_watchdog','rlimit_as','job_object'];
function memoryStop(x){
 return exactly(x,['limit_mb','peak_mb','mechanism'])&&finite(x.limit_mb)&&x.limit_mb>0
  &&(x.peak_mb===null||(finite(x.peak_mb)&&x.peak_mb>=0))&&MEMORY_STOP_MECHANISMS.includes(x.mechanism);
}
/** Version 16 section 17.4: the record's `mesh.moved` {rings (0 to 3), vertices, edge_nodes, least_jacobian (above 0)}. */
function isMoved(x){
 return exactly(x,['rings','vertices','edge_nodes','least_jacobian'])&&Number.isSafeInteger(x.rings)&&x.rings>=0&&x.rings<=3
  &&Number.isSafeInteger(x.vertices)&&x.vertices>=0&&Number.isSafeInteger(x.edge_nodes)&&x.edge_nodes>=0&&finite(x.least_jacobian)&&x.least_jacobian>0;
}
export const STRAIGHT_REASONS=Object.freeze(['fold','no_point','eased','rim']);
/** Version 16 section 17.3: `mesh.straight_faces`, the faces with an edge whose middle node is not at its exact point,
 * [{face (the PLC tag), kept ("straight" | "partly"), reason, triangles}], in tag order, no face twice; "rim" and
 * "eased" only with "partly". Empty when every middle node is at its exact point. */
export function isStraightFaces(x){
 if(!Array.isArray(x))return false;
 if(!x.every(e=>exactly(e,['face','kept','reason','triangles'])&&typeof e.face==='string'&&e.face.length>0&&['straight','partly'].includes(e.kept)
  &&STRAIGHT_REASONS.includes(e.reason)&&!((e.reason==='rim'||e.reason==='eased')&&e.kept!=='partly')&&Number.isSafeInteger(e.triangles)&&e.triangles>0))return false;
 return new Set(x.map(e=>e.face)).size===x.length;
}
// version 16 section 15.5: the stress read at the nodes, one row for each vertex of each body's tetrahedra, by body and then
// by vertex; the principal stresses largest first; none beyond its body's largest and smallest in `values` (the bodies' values, in
// order), which are over the edge nodes too
function nodalStress(x,tets,regions,nodes,values){
 const bodies=values.length;
 if(!exactly(x,['nodes','bodies','von_mises_pa','principal_pa']))return false;
 const at=unpack(x.nodes,'u4'),own=unpack(x.bodies,'u4'),n=at.length,seen=new Uint8Array(nodes*bodies);
 if(own.length!==n||bytesOf(x.von_mises_pa)!==n*8||bytesOf(x.principal_pa)!==n*24)return false;
 let rows=0;
 for(let t=0;t<regions.length;t++)for(let k=0;k<4;k++){const i=regions[t]*nodes+tets[4*t+k];if(!seen[i]){seen[i]=1;rows++;}}
 if(rows!==n)return false;
 for(let i=0,last=-1;i<n;i++){const row=own[i]*nodes+at[i];if(at[i]>=nodes||own[i]>=bodies||row<=last||!seen[row])return false;last=row;}
 const vm=unpack(x.von_mises_pa,'f8'),p=unpack(x.principal_pa,'f8');
 for(let i=0;i<n;i++)if(!(finite(vm[i])&&vm[i]>=0&&finite(p[3*i])&&finite(p[3*i+2])&&p[3*i]>=p[3*i+1]&&p[3*i+1]>=p[3*i+2]
  &&vm[i]<=values[own[i]].max_von_mises_nodal_pa&&p[3*i]<=values[own[i]].max_principal_nodal_pa&&p[3*i+2]>=values[own[i]].min_principal_nodal_pa))return false;
 return true;
}
function solverPath(x){
 if(x===null)return true;
 const stop=isObject(x)&&Object.hasOwn(x,'memory_stop'),skipped=isObject(x)&&Object.hasOwn(x,'refinement');
 return exactly(x,['preconditioner','iterations','factorized',...(skipped?['refinement']:[]),...(stop?['memory_stop']:[])])
  &&[null,'diagonal','amg'].includes(x.preconditioner)
  &&Number.isSafeInteger(x.iterations)&&x.iterations>=0&&typeof x.factorized==='boolean'&&(x.preconditioner!==null||x.iterations===0)
  &&(!skipped||(x.refinement==='skipped'&&x.factorized===false&&x.iterations>0))
  &&(!stop||(memoryStop(x.memory_stop)&&x.factorized===false));
}

export function isCadStructuralRecord(r){
 const over=isObject(r)&&Object.hasOwn(r,'contacts_without_area');
 r=unmeasured(r);
 if(!isObject(r)||!isCadStructureType(r.result))return false;
 const d=r.document;
 if(!isCadDocument(d)||![11,12,13,14,15,16,17].includes(d.version))return false;
 try{validateCadDocument(d,d.version);}catch{return false;}
 const study=d.studies.find(x=>x.id===r.study);
 if(!study||!['structural','thermo_structural'].includes(study.kind)||d.conditions.some(c=>c.unresolved.length))return false;
 // version 16 section 15.5: a study at element_order 2 adds `solver` after `mesh`, the mesh's order and edge
 // nodes, and the field's `quadratic_edges`; an order 1 record is unchanged to the bit
 const order2=study.element_order===2;
 // version 16 section 17: a study at 2 with "element_shape": "curved" puts its edge nodes on the round faces; its record
 // adds the mesh's `moved` and `straight_faces` and the field's `edge_nodes_m`
 const curved=order2&&study.element_shape==='curved';
 if(!exactly(r,[...TOP_STUDY,...(order2?['solver']:[]),...V15_TOP.filter(k=>Object.hasOwn(r,k)),...(r.maps==='not kept'?[]:['field','surface'])])
    ||typeof r.run!=='string'||!r.run)return false;
 if(order2&&!solverPath(r.solver))return false;
 const thermal=study.kind==='thermo_structural';
 const source=thermal&&Object.hasOwn(study,'heat')?d.studies.find(x=>x.id===study.heat):null;
 const time=source?.time??null,joule=source?.kind==='joule';
 const bodies=liveBodies(d),entry=new Map(effectiveBodyEntries(d).map(b=>[b.body,b])),mats=new Map(d.materials.map(m=>[m.id,m]));
 // version 16 section 18: a study's `bodies` are the ones its elastic solve takes, in the model's order (every body
 // without the key); the heat stays the whole model's
 const listed=Object.hasOwn(study,'bodies'),solved=listed?bodies.filter(b=>study.bodies.includes(b)):bodies;
 if(listed&&JSON.stringify(solved)!==JSON.stringify(study.bodies))return false;
 const unused=listed?studyUnusedConditions(d,solved):null;
 const needs=['young_modulus','poisson_ratio',...(thermal?['thermal_expansion']:[])];
 if(!solved.length||!solved.every(b=>{const m=mats.get(entry.get(b)?.material);return m&&needs.every(k=>Object.hasOwn(m,k));}))return false;
 const conducting=joule?conductingBodies(d,bodies):[];
 if(joule&&!conducting.length)return false;
 // version 14 section 10: a table, a coupled Joule heat study or the coupled thermo-elasticity of a
 // transient heat study make the run the coupled record
 const coupledJoule=joule&&conductivityTabled(d,conducting);
 const thermoelastic=thermal&&study.coupling?.thermoelastic===true&&!!time;
 const v3=thermal&&(coupledJoule||thermoelastic||elasticTabled(d,bodies));
 if((v3?CAD_COUPLED_STRUCTURE_RESULT:CAD_STRUCTURE_RESULT)!==cadResultName(r.result))return false;
 const s=r.settings;
 if(!exactly(s,Object.hasOwn(s??{},'curve_tolerance_mm')?['h_mm','curve_tolerance_mm']:['h_mm'])||!positive(s.h_mm)
    ||(Object.hasOwn(s,'curve_tolerance_mm')&&!(positive(s.curve_tolerance_mm)&&s.curve_tolerance_mm<=s.h_mm)))return false;
 const ver=r.versions;
 // version 11 section 10: analysis_adapter 3 is a record whose surface splits a node at a bonded contact's rim into
 // one vertex per body (each with its own body's stress), so it keeps its maps and holds at least two bodies; every
 // other record, one without its surface included, is 2
 const split=ver?.analysis_adapter===3;
 if(!exactly(ver,CAD_STUDY_VERSIONS)||![2,3].includes(ver.analysis_adapter)||!Number.isSafeInteger(ver.plc)||ver.plc<1
    ||!Object.values(ver).every(x=>typeof x==='string'||Number.isSafeInteger(x)))return false;
 const m=r.mesh;
 if(!count(m?.nodes)||!count(m?.tetrahedra)||typeof r.mesh_key!=='string'||!/^[0-9a-f]{64}$/.test(r.mesh_key))return false;
 // the edge nodes of the ten-node mesh (section 15.5): their count at order 2, neither key at order 1
 if(order2?m.element_order!==2||!Number.isSafeInteger(m.quadratic_nodes)||m.quadratic_nodes<0
    :Object.hasOwn(m,'element_order')||Object.hasOwn(m,'quadratic_nodes'))return false;
 const edges=order2?m.quadratic_nodes:0;
 // section 18.5: the listed bodies' tetrahedra right after the mesh's, exactly with the key
 if(listed?!count(m.solved_tetrahedra)||m.solved_tetrahedra>m.tetrahedra||Object.keys(m).indexOf('solved_tetrahedra')!==Object.keys(m).indexOf('tetrahedra')+1
    :Object.hasOwn(m,'solved_tetrahedra'))return false;
 if(curved?!isMoved(m.moved)||!isStraightFaces(m.straight_faces):Object.hasOwn(m,'moved')||Object.hasOwn(m,'straight_faces'))return false;
 // a run on several meshes (version 15 section 10): its parts, the structure its own, and the fields that move
 const parts=[...(joule?['electric']:[]),...(thermal?['heat']:[]),'structure'];
 const meshes=recordMeshes(r,parts,'structure',[...(thermal?[['heat','structure']]:[]),...(thermoelastic?[['structure','heat']]:[]),
  ...(joule?[['electric','heat']]:[]),...(coupledJoule?[['heat','electric']]:[])],!!time||coupledJoule||thermoelastic,bodies);
 if(meshes===false)return false;
 const reference=faceReference(d);
 const v=withoutSeparated(r.values,d);
 if(v===null)return false;
 let sv=v,hv=null;
 const looped=coupledJoule||thermoelastic;
 if(thermal){
  if(!exactly(v,[...(joule?['electric']:[]),'heat',...(looped?['coupling']:[]),'structure']))return false;
  if(joule&&!electricValues(v.electric,d,conducting,reference,over))return false;
  const watts=joule?Object.fromEntries(conducting.map(b=>[b,v.electric.bodies[b].joule_w])):{};
  hv=v.heat;sv=v.structure;
  if(!heatValues(hv,d,bodies,time,watts,reference,thermoelastic,coupledJoule&&!!time))return false;
  if(looped&&!couplingValues(v.coupling,thermoelastic?study.coupling:source.coupling,time,
   [...(thermoelastic?['displacement_change_rel']:[]),...(coupledJoule?['conductivity_change_rel']:[])]))return false;
 }
 // section 15.5: the stress read at the nodes, in the values, the field and the surface together; an older record has none
 const read=order2&&!!sv?.bodies&&Object.hasOwn(sv.bodies[solved[0]]??{},'min_principal_nodal_pa');
 // version 17 section 11.8: a structural study that solves a pair in contact adds its contact keys; the tags of
 // the pairs that touch are those of `values.contacts`. An entry for two bodies that do not touch has no effect
 // (section 11.2) and the server solves no contact for it, so with no pair in contact touching the record has none of
 // those keys, as a record without contact entries; the record does not name the pairs that touch, so a `contacts`
 // present is what says the study solved one
 const contactTags=Object.hasOwn(sv??{},'contacts')?solvedContactTags(d,study,solved):[];
 if(!structureValues(sv,d,solved,thermal?{load_time_s:time?time.end_s:null}:null,v3,read?'all':curved,unused,weighing(d,study),contactTags))return false;
 const touching=contactTags.length?Object.keys(sv.contacts):[];
 if(thermal&&time&&sv.load_time_s!==hv.times_s.at(-1)&&!agrees(sv.load_time_s,hv.times_s.at(-1),time.end_s))return false;
 // a split surface is a surface's: a record without its maps is analysis_adapter 2
 if(split&&(r.maps!=='kept'||solved.length<2))return false;
 if(r.maps==='not kept')return true;
 if(r.maps!=='kept')return false;
 const f=r.field,nodes=bytesOf(f?.nodes_m)/24,tets=listed?m.solved_tetrahedra:m.tetrahedra;
 // a coupled thermo-elastic run keeps one temperature, displacement and stress per saved time (version 14
 // section 10), with the saved times
 const saved=thermoelastic?savedSteps(time.steps,time.save_every??1):null;
 // with several meshes the own field is version 14's, plus a heat source the own mesh receives
 const takes=meshes?received(meshes,meshes.own).filter(k=>k!=='temperature_k'):[];
 const fieldKeys=['nodes_m','tetrahedra','regions','region_names','boundary_faces',...(thermal?['temperature_k']:[]),
  'displacement_m','von_mises_pa','principal_stress_pa',...(read?['nodal_stress']:[]),...(thermoelastic?['saved_s']:[]),...(order2?['quadratic_edges']:[]),...(curved?['edge_nodes_m']:[]),...takes,...(touching.length?['contacts']:[])];
 if(!exactly(f,fieldKeys)||!count(nodes)||bytesOf(f.tetrahedra)!==tets*16||bytesOf(f.regions)!==tets*4
    ||JSON.stringify(f.region_names)!==JSON.stringify(solved)||!isObject(f.boundary_faces))return false;
 const faces=Object.keys(f.boundary_faces);
 // with `bodies` the field's faces are those exposed for the elastic solve, not the heat's (section 18.2)
 if(!faces.every(reference)||(hv&&!listed&&!meshedFaces(f.boundary_faces,hv.outward_w)))return false;
 for(const k of takes)if(bytesOf(f[k])!==tets*8)return false;
 // edge node N + k sits between the two vertices of row k (galerkin's QuadraticMesh3D order)
 if(order2&&(bytesOf(f.quadratic_edges)!==edges*8||!unpack(f.quadratic_edges,'u4').every(i=>i<nodes)))return false;
 // section 17.4: the middle node of every edge, in the order of quadratic_edges
 if(curved&&(bytesOf(f.edge_nodes_m)!==edges*24||!unpack(f.edge_nodes_m,'f8').every(Number.isFinite)))return false;
 if(touching.length&&!contactField(f.contacts,touching,nodes))return false;
 // an entry in contact missing from `values.contacts` is one whose bodies do not touch: a pair that touches is meshed
 // apart (section 11.2), with nodes of its two bodies at the same place, which one that does not touch never has
 const missed=solvedContactTags(d,study,solved).filter(t=>!touching.includes(t));
 if(missed.length&&missed.some(t=>meshedApart(f,t.slice(1).split('|'),solved,nodes)))return false;
 if(read&&!nodalStress(f.nodal_stress,unpack(f.tetrahedra,'u4'),unpack(f.regions,'u4'),nodes,solved.map(b=>sv.bodies[b])))return false;
 // the heat (and electric) meshes: a transient heat part keeps its fields per saved time when coupled
 // thermo-elastically, and may keep them so otherwise
 const heatSaved=time?savedSteps(time.steps,time.save_every??1):null;
 if(meshes&&!r.meshes.every(x=>x===meshes.own||otherMesh(x,{heat:x.parts.includes('heat'),electric:x.parts.includes('electric'),
  saved:heatSaved,either:!thermoelastic,receives:received(meshes,x),bodies,conducting,faces})))return false;
 const fields=key=>saved?(Array.isArray(f[key])&&f[key].length===saved.length?f[key]:null):[f[key]];
 if(saved&&(!list(f.saved_s,saved.length)||!saved.every((k,i)=>f.saved_s[i]===hv.times_s[k])))return false;
 const [temps,disp,vms,prins]=['temperature_k','displacement_m','von_mises_pa','principal_stress_pa'].map(fields);
 if(!disp||!vms||!prins||(thermal&&!temps))return false;
 // the displacement and the load temperature hold every node of the ten-node mesh at order 2: N, then E
 const all=nodes+edges;
 if(thermal&&!temps.every(x=>bytesOf(x)===all*8))return false;
 if(!disp.every(x=>bytesOf(x)===all*24)||!vms.every(x=>bytesOf(x)===tets*8)||!prins.every(x=>bytesOf(x)===tets*24))return false;
 for(let s=0;s<disp.length;s++){
  const vm=unpack(vms[s],'f8'),principal=unpack(prins[s],'f8');
  if(!vm.every(x=>finite(x)&&x>=0)||!principal.every(finite))return false;
  for(let t=0;t<tets;t++)if(!(principal[3*t]>=principal[3*t+1]&&principal[3*t+1]>=principal[3*t+2]))return false;
  if(!unpack(disp[s],'f8').every(finite))return false;
 }
 const surf=r.surface,n=surf?.counts?.vertices,t=surf?.counts?.triangles;
 const surfaceKeys=[...SURFACE_BASE,...(thermal?['temperature','temperature_min','temperature_max']:[]),
  'displacement',...(read?['stress_reading']:[]),'von_mises','principal_max','principal_min','von_mises_min','von_mises_max','principal_min_min','principal_max_max',
  ...(touching.length?['contact_pressure','contact_pressure_max']:[]),
  // section 11.8: the touching faces of each pair, first body's side; a record from before the key has none
  ...(touching.length&&Object.hasOwn(surf??{},'contact_faces')?['contact_faces']:[])];
 if(!exactly(surf,surfaceKeys)||!triple(surf.origin_m)||surf.unit!=='mm'||!count(n)||!count(t)||n>(split?nodes*solved.length:nodes)
    ||bytesOf(surf.positions)!==n*12||bytesOf(surf.indices)!==t*12||bytesOf(surf.triangle_faces)!==t*4
    ||!Array.isArray(surf.regions)||JSON.stringify(surf.regions.map(x=>x?.name))!==JSON.stringify(solved)
    ||!Array.isArray(surf.faces)||!surf.faces.length)return false;
 if(read&&surf.stress_reading!=='nodal_average')return false;
 // section 11.8: the contact pressure at each surface vertex (0 away from the contact areas), its largest in Pa
 if(touching.length){
  if(bytesOf(surf.contact_pressure)!==n*4||!exactly(surf.contact_pressure_max,['value','unit'])||surf.contact_pressure_max.unit!=='Pa')return false;
  const cp=extremes(surf.contact_pressure);
  // the largest is that of the pairs (values.contacts max_pressure_pa): a pair's largest can sit on a touching face inside
  // the model, which the outer surface leaves out, so the surface's own largest is at most it
  const top=Math.max(0,...Object.values(sv.contacts).map(c=>c.max_pressure_pa));
  if(!cp.values.every(x=>finite(x)&&x>=0&&x<=top*(1+1e-6)+1e-9)||!rangeOf(surf.contact_pressure_max,top,Math.max(top,1)))return false;
  if(Object.hasOwn(surf,'contact_faces')&&!contactFacesOk(surf.contact_faces,touching,surf.contact_pressure_max.value))return false;
 }
 // coupled thermo-elasticity keeps the surface fields per saved time too, their ranges over all times
 const at=key=>saved?(Array.isArray(surf[key])&&surf[key].length===saved.length?surf[key]:null):[surf[key]];
 const [stemp,sdisp,svm,spmax,spmin]=['temperature','displacement','von_mises','principal_max','principal_min'].map(at);
 if(!sdisp||!svm||!spmax||!spmin||(thermal&&!stemp))return false;
 if(thermal&&(!stemp.every(x=>bytesOf(x)===n*4)||!finite(surf.temperature_min?.value)||!finite(surf.temperature_max?.value)
    ||surf.temperature_min.value>surf.temperature_max.value))return false;
 if(!sdisp.every(x=>bytesOf(x)===n*12)||![svm,spmax,spmin].every(l=>l.every(x=>bytesOf(x)===n*4)))return false;
 const span=l=>{const e=l.map(extremes);return {min:Math.min(...e.map(x=>x.min)),max:Math.max(...e.map(x=>x.max))};};
 const sv_=span(svm),pmax=span(spmax),pmin=span(spmin);
 const size=Math.max(Math.abs(sv_.max),Math.abs(pmax.max),Math.abs(pmin.min),Math.abs(pmax.min),Math.abs(pmin.max));
 if(!rangeOf(surf.von_mises_min,sv_.min,size)||!rangeOf(surf.von_mises_max,sv_.max,size)
    ||!rangeOf(surf.principal_min_min,pmin.min,size)||!rangeOf(surf.principal_max_max,pmax.max,size))return false;
 const live=new Set(bodies),named=surf.faces.flatMap(x=>Array.isArray(x?.names)?x.names:[]);
 return new Set(named).size===named.length&&named.every(name=>faces.includes(name))
  &&surf.faces.every((x,i)=>x?.id===i&&Array.isArray(x.names)&&x.names.length<=1&&count(x.triangle_count)
   &&Array.isArray(x.minus)&&x.minus.length===1&&live.has(x.minus[0])&&Array.isArray(x.plus)&&!x.plus.length
   &&(x.names.length===0||bytesOf(f.boundary_faces[x.names[0]])===x.triangle_count*12))
  &&faces.every(k=>named.includes(k));
}
