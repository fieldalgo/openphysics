// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The studies of a version 10 CAD document (cad_document_v10.md sections 5, 7 and 10): their kinds and
// one-line words, the uniform time grid and the times a run saves, the size of a transient run's
// history and record against the limits before asking, and the panel that lists, adds, renames,
// changes and deletes studies. A kind change keeps the study's ID and name and drops the fields the new
// kind does not take; the panel keeps the dropped values for the session (section 7), not the document.
import {bornOrder,kindChangeOrder} from './workspace-cad-default-order.mjs';
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {cadBodyName} from './workspace-cad-boundaries.mjs';
import {CAD_STRUCTURAL_KINDS,CAD_STUDY_LIMIT,CAD_STEP_LIMIT,CAD_SAVED_LIMIT,cadSavedTimes,CAD_STUDY_MESH_KEYS,CAD_ELEMENT_ORDER_KINDS,CAD_ELEMENT_SHAPE_SINCE,CAD_ACCELERATION_SINCE,CAD_GRAVITY_M_S2,cadStudyAccelerated} from './workspace-cad-schema.mjs';
import {ORDER_WORDS,SHAPE_WORDS,orderNotes} from './workspace-cad-element-order.mjs';
import {cadResolvedMeshSettings,liveBodies} from './workspace-cad-physics.mjs';
import {mountSweepEditor,newSweepFields,sweepText} from './workspace-cad-parameter-sweeps.mjs';
import {MODES_KIND,MODES_SINCE,NEW_MODES,modesCountProblem,modesNotes,modesText} from './workspace-cad-modes.mjs';
import {contactNotes} from './workspace-cad-contact.mjs';
import {BUCKLING_KIND,BUCKLING_SINCE,NEW_BUCKLING,bucklingCountProblem,bucklingNotes,bucklingText} from './workspace-cad-buckling.mjs';

export const STUDY_KINDS=Object.freeze({transient_heat:['Transient heat','과도 열'],electric:['Electric conduction','전기 전도'],joule:['Joule heating','줄 발열'],
 // version 11 (cad_document_v11.md section 5)
 structural:['Structural','구조'],thermo_structural:['Thermo-structural','열-구조'],
 // version 12 (cad_document_v12.md section 5)
 sweep:['Parameter sweep','매개변수 훑기'],
 // version 17 (cad_document_v17.md section 2)
 modes:['Natural frequencies','고유 진동수'],
 // version 17 (cad_document_v17.md section 17)
 buckling:['Buckling','좌굴']});
/** The study kinds a document of `version` takes: structural and thermo-structural from version 11, sweep from 12, natural
 * frequencies from 17. */
export const studyKinds=version=>Object.entries(STUDY_KINDS).filter(([k])=>(version>=11||!['structural','thermo_structural'].includes(k))&&(version>=12||k!=='sweep')
 &&(version>=MODES_SINCE||k!==MODES_KIND)&&(version>=BUCKLING_SINCE||k!==BUCKLING_KIND));
// version 17 section 2: a modes study takes the element order and the bodies of a structural one (version 16 sections
// 15.1 and 18.1), not its curved edges or acceleration
// and a buckling study (version 17 section 17.2) takes them and the acceleration, whose weight is part of its prestress
const takesOrder=k=>CAD_ELEMENT_ORDER_KINDS.includes(k)||k===MODES_KIND||k===BUCKLING_KIND;
const takesShape=k=>CAD_ELEMENT_ORDER_KINDS.includes(k);
const takesWeight=k=>CAD_ELEMENT_ORDER_KINDS.includes(k)||k===BUCKLING_KIND;
// the kinds that find a count of their lowest values, and the count a new one starts with
const counted=k=>k===MODES_KIND||k===BUCKLING_KIND;
const newCount=k=>k===BUCKLING_KIND?NEW_BUCKLING.count:NEW_MODES.count;
// the key a kind's count is kept under while the study is of another kind
const keptCount=k=>k===BUCKLING_KIND?'buckling_count':'count';
/**
 * The note for an air enclosure in a structural study, {en, ko, bodies}, or null: an enclosure (version 16 section 6.1)
 * whose body has no Young's modulus (air, as a heat region) and leaves out the bodies it encloses. A structural study
 * that solves that body is refused for the missing Young's modulus whatever the margins, so the note points to the
 * study's body list (section 18): left out there, the parts are solved alone, their faces next to the air exposed for
 * the elastic solve, while the mesh and the heat stay the whole model's. `bodies` are the air bodies.
 */
export function airCoversStructure(doc){
 const mats=new Map((doc?.materials??[]).map(m=>[m.id,m])),entry=new Map((doc?.bodies??[]).map(b=>[b.body,b]));
 const elastic=b=>{const m=mats.get(entry.get(b)?.material);return !!m&&m.young_modulus!==undefined&&m.young_modulus!==null;};
 const air=(doc?.commands??[]).filter(c=>c.op==='enclosure'&&c.subtract!==false&&!elastic(c.body)).map(c=>c.body);
 if(!air.length)return null;
 const list=air.join(', ');
 return {en:`${list} has no Young's modulus, so a structural study that solves it cannot run. Untick ${list} under Bodies solved to solve the parts alone; the mesh and the heat stay the whole model's.`,
  ko:`${list}에는 영률이 없어 이 바디를 푸는 구조 스터디는 실행할 수 없습니다. 푸는 바디에서 ${list}의 체크를 풀면 부품만 풉니다. 메시와 열은 모델 전체의 것으로 남습니다.`,bodies:air};
}
/** Whether a study still solves one of the air bodies `air` (every body when it lists none). */
export const solvesAir=(study,air)=>!Array.isArray(study?.bodies)||air.some(b=>study.bodies.includes(b));

/** The body a face reference lies on: what comes before its first "/" (`body3`, in an assembly `inst4:body3`). */
const faceBody=f=>typeof f==='string'?f.split('/')[0]:null;
/**
 * A structural study's bodies (version 16 section 18) as the panel shows them: `bodies` the model's bodies in its
 * order, each {body, material} (the material's name, or null) and `listed` (every body when the study has no
 * `bodies`); `unused` the structural conditions whose faces all lie on unlisted bodies, which take no part in the
 * study (section 18.4), by id in document order; `mixed` the first structural condition with faces on listed and
 * unlisted bodies, {condition, face, body}, which the run refuses with CAD_STUDY_BODIES before meshing, or null.
 */
export function studyBodiesView(doc,study){
 let live=[];try{live=liveBodies(doc);}catch{live=[];}
 const names=new Map((doc?.materials??[]).map(m=>[m.id,m.name])),entry=new Map((doc?.bodies??[]).map(b=>[b.body,b.material]));
 const listed=new Set(Array.isArray(study?.bodies)?study.bodies:live);
 const bodies=live.map(b=>({body:b,material:names.get(entry.get(b))??null,listed:listed.has(b)}));
 const unused=[];let mixed=null;
 if(listed.size<live.length)for(const c of doc?.conditions??[]){
  if(!CAD_STRUCTURAL_KINDS.includes(c.kind)||!Array.isArray(c.faces)||!c.faces.length)continue;
  const off=c.faces.filter(f=>!listed.has(faceBody(f)));
  if(off.length===c.faces.length)unused.push(c.id);
  else if(off.length&&!mixed)mixed={condition:c.id,face:off[0],body:faceBody(off[0])};
 }
 return {bodies,unused,mixed};
}
/** What the model view shows of a study (version 16 section 18), {dimmed}: the bodies it leaves out, to be washed out.
 * A study of another kind, an older document and every body solved give {dimmed: []}, which draws the model as before. */
export function studyLook(doc,study){
 if(!(doc?.version>=16)||!takesOrder(study?.kind))return {dimmed:[]};
 return {dimmed:studyBodiesView(doc,study).bodies.filter(b=>!b.listed).map(b=>b.body)};
}
/** The acceleration the model view draws as an arrow for a study (section 19), [x, y, z] in m/s², or null: none for a
 * study of another kind, an older document, no vector or a zero one. */
export function studyArrow(doc,study){
 const a=study?.acceleration_m_s2;
 return doc?.version>=CAD_ACCELERATION_SINCE&&takesWeight(study?.kind)&&Array.isArray(a)&&a.length===3
  &&a.every(Number.isFinite)&&a.some(x=>x!==0)?[...a]:null;
}
/** The words under a study's body list, [{en, ko}]: the conditions it passes over and a condition it would refuse. */
export function studyBodiesNotes(view){
 const out=[];
 if(view.unused.length){const list=view.unused.join(', ');
  out.push({key:'unused',en:`Structural conditions on bodies this study leaves out take no part in it: ${list}. They stay in the model for other studies.`,
   ko:`이 스터디가 빼는 바디에 있는 구조 조건은 이 스터디에 쓰이지 않습니다: ${list}. 다른 스터디를 위해 모델에 남습니다.`});}
 if(view.mixed){const {condition,face,body}=view.mixed;
  out.push({key:'mixed',en:`Condition ${condition} has face ${face} on ${body}, which this study leaves out, beside faces on bodies it solves: the run is refused. Take ${body} into the study, or split the condition by body.`,
   ko:`조건 ${condition}은(는) 이 스터디가 빼는 ${body}에 있는 면 ${face}와(과) 푸는 바디의 면을 함께 가집니다. 실행이 거부됩니다. ${body}을(를) 스터디에 넣거나 조건을 바디별로 나누세요.`});}
 return out;
}
/**
 * The note beside a thermo-structural study's heat mesh while it lists its bodies (version 16 section 18.3), {key,
 * en, ko} or null: the heat is solved on the whole model, the bodies left out included; and a heat mesh that differs
 * from the study's mesh puts the study on several meshes, which a list of bodies does not take yet (CAD_STUDY_BODIES
 * not_built). run: the run's mesh settings, what an empty field takes.
 */
export function heatMeshNote(doc,study,run){
 if(study?.kind!=='thermo_structural'||!Array.isArray(study.bodies)||study.heat!==undefined||!doc||doc.version<15)return null;
 let parts;
 try{parts=cadResolvedMeshSettings({...doc,studies:(doc.studies??[]).map(x=>x.id===study.id?study:x)},study.id,run??{});}catch{return null;}
 const several=parts.some(p=>p.h_mm!==parts[0].h_mm||p.curve_tolerance_mm!==parts[0].curve_tolerance_mm);
 if(several)return {key:'heat_mesh_several',en:'This heat mesh differs from the study\'s mesh, so the study is on several meshes: with bodies listed that is not built yet, and the run is refused. Give the heat mesh the same values as the mesh, or tick every body under Bodies solved.',
  ko:'이 열 메시는 스터디의 메시와 달라 스터디가 여러 메시에 놓입니다. 바디를 나열하면 이것은 아직 만들어지지 않아 실행이 거부됩니다. 열 메시에 메시와 같은 값을 주거나, 푸는 바디에서 모든 바디를 체크하세요.'};
 return {key:'heat_mesh_whole',en:'The heat is solved on the whole model, the bodies this study leaves out included, on the study\'s mesh. While bodies are listed, keep the heat mesh the same as the mesh: a different heat mesh is not built yet with a list.',
  ko:'열은 이 스터디가 빼는 바디까지 포함한 모델 전체에서 스터디의 메시로 풉니다. 바디를 나열한 동안에는 열 메시를 메시와 같게 두세요. 목록이 있을 때 다른 열 메시는 아직 만들어지지 않았습니다.'};
}
// version 16 section 19: a structural study's acceleration, as the panel's "Gravity / acceleration" group edits it
/** The directions the group offers, in its order, each {key, axis, sign, en, ko}; `vector` takes three components. */
export const ACCELERATION_DIRECTIONS=Object.freeze([['-z',2,-1],['+z',2,1],['-y',1,-1],['+y',1,1],['-x',0,-1],['+x',0,1]]
 .map(([key,axis,sign])=>({key,axis,sign,en:`${sign<0?'−':'+'}${'XYZ'[axis]}`,ko:`${sign<0?'−':'+'}${'XYZ'[axis]}`})));
/** The group's fields from a study's vector: {on, direction, magnitude, vector}; off with the gravity's defaults when the
 * study has none (or a zero one), a direction and size when one component alone is nonzero, else the vector. */
export function accelerationFields(vector){
 const a=Array.isArray(vector)&&vector.length===3&&vector.some(v=>v!==0)?vector:null;
 if(!a)return {on:false,direction:'-z',magnitude:CAD_GRAVITY_M_S2,vector:[0,0,-CAD_GRAVITY_M_S2]};
 const nonzero=a.map((v,i)=>[v,i]).filter(([v])=>v!==0);
 if(nonzero.length===1){const [v,i]=nonzero[0];return {on:true,direction:`${v<0?'-':'+'}${'xyz'[i]}`,magnitude:Math.abs(v),vector:[...a]};}
 return {on:true,direction:'vector',magnitude:CAD_GRAVITY_M_S2,vector:[...a]};
}
/** The vector the group's fields write, or null (no key): off, or a zero vector (section 19.1: writers leave it out). */
export function accelerationOf({on,direction,magnitude,vector}={}){
 if(!on)return null;
 let a;
 if(direction==='vector')a=Array.isArray(vector)?vector.map(Number):[NaN,NaN,NaN];
 else{const d=ACCELERATION_DIRECTIONS.find(x=>x.key===direction);if(!d)return null;a=[0,0,0];a[d.axis]=d.sign*Number(magnitude);}
 return a.every(v=>v===0)?null:a;
}
/** The sign rule in words (section 19.1), {en, ko}. */
export const ACCELERATION_SIGN={en:'The vector is the acceleration a field gives a free body, gravity downward. For a part that is itself accelerated by a (braking, a run-up taken as steady, a shaker), enter −a, plus gravity where it acts: a part on a lift accelerating upward at 2 m/s² takes (0, 0, −11.80665).',
 ko:'벡터는 장(場)이 자유로운 물체에 주는 가속도이며 중력은 아래 방향입니다. 부품 자체가 a로 가속되면(제동, 정상으로 본 가동, 가진기) −a를 넣고, 중력이 작용하는 곳이면 중력을 더하세요. 위로 2 m/s²로 가속하는 승강기 위의 부품은 (0, 0, −11.80665)입니다.'};
/**
 * The notes of a study's acceleration before a run (sections 19.2 to 19.4), [{key, en, ko, bodies?}], empty without a
 * nonzero vector: `density`, the solved bodies (the listed ones) whose material has no density, which the run refuses,
 * each {body, material, name}; `left_out`, with `bodies`, that the weight of the bodies left out is not applied;
 * `coupled`, a thermo-structural study whose heat has a time (a named heat study or a coupling), that the weight acts
 * from t = 0.
 */
export function accelerationNotes(doc,study){
 if(!cadStudyAccelerated(study))return [];
 const view=studyBodiesView(doc,study),entry=new Map((doc?.bodies??[]).map(b=>[b.body,b.material]));
 const mats=new Map((doc?.materials??[]).map(m=>[m.id,m]));
 const out=[];
 const missing=view.bodies.filter(b=>b.listed).map(b=>({body:b.body,material:entry.get(b.body)??null,name:mats.get(entry.get(b.body))?.name??null}))
  .filter(b=>{const m=mats.get(b.material);return !m||m.density===undefined||m.density===null;});
 if(missing.length){const list=missing.map(b=>b.name?`${b.body} (${b.name})`:b.body).join(', ');
  out.push({key:'density',bodies:missing,en:`No density for ${list}: with an acceleration every body the study solves is weighed, and the run is refused without it. Give the material a density.`,
   ko:`${list}에 밀도가 없습니다. 가속도가 있으면 스터디가 푸는 모든 바디의 무게를 재므로, 밀도가 없으면 실행이 거부됩니다. 재료에 밀도를 주세요.`});}
 if(view.bodies.some(b=>!b.listed))out.push({key:'left_out',en:'The weight of the bodies this study leaves out is not applied: a part resting on them, or hung from them, does not carry it.',
  ko:'이 스터디가 빼는 바디의 무게는 가하지 않습니다. 그 바디 위에 놓이거나 매달린 부품도 그 무게를 받지 않습니다.'});
 if(study.kind==='thermo_structural'&&(study.heat!==undefined||study.coupling))out.push({key:'coupled',en:'The weight acts from t = 0: the first saved state already holds the sag, and a thermal movement is the change from it.',
  ko:'무게는 t = 0부터 작용합니다. 첫 저장 상태에 이미 처짐이 들어 있고, 열에 의한 움직임은 그로부터의 변화입니다.'});
 return out;
}
/** The kinds a thermo-structural study's heat may name (version 11 section 5). */
export const HEAT_SOURCES=Object.freeze(['transient_heat','joule']);
// the reader's limits: studies per document, steps of a grid, saved times
export const STUDY_LIMIT=CAD_STUDY_LIMIT;
export const TIME_LIMITS=Object.freeze({end_s:[1e-6,1e9],steps:[1,CAD_STEP_LIMIT],initial_kelvin:[1,2000],reference_kelvin:[1,2000]});
// section 10: the temperature history the solver holds, and the record's saved temperature fields
export const RESULT_LIMITS=Object.freeze({solve:2e7,record:5e6});

/** An English ordinal: 1st, 2nd, 3rd, 4th, 11th, 12th, 13th, 21st. */
export const ordinal=n=>{const t=n%100,u=n%10;return n+(t>=11&&t<=13?'th':u===1?'st':u===2?'nd':u===3?'rd':'th');};

// the fields a new transient heat study starts with
export const NEW_TRANSIENT=Object.freeze({initial_kelvin:293.15,time:Object.freeze({end_s:60,steps:60})});
// the field a new thermo-structural study starts with: stress-free at 293.15 K, loaded by the steady heat
export const NEW_THERMO=Object.freeze({reference_kelvin:293.15});
/** The fields a new study of `kind` starts with. */
export const newStudyFields=kind=>kind==='transient_heat'?NEW_TRANSIENT:kind==='thermo_structural'?NEW_THERMO:kind===MODES_KIND?NEW_MODES:kind===BUCKLING_KIND?NEW_BUCKLING:{};

/** Whether a study is transient: a transient heat study, or a Joule study with a time grid. */
export const isTransientStudy=s=>s?.kind==='transient_heat'||(s?.kind==='joule'&&!!s.time);

/** The uniform time grid t_k = k · end_s / steps, k = 0 … steps (section 5). */
export function timeGrid(time){
 const n=time.steps;return Array.from({length:n+1},(_,k)=>k===n?time.end_s:k*time.end_s/n);
}

/** The indices of the grid whose fields a run saves: t_0, every save_every-th step and t_end. */
export function savedIndices(time){
 const n=time.steps,every=time.save_every??1,out=[];
 for(let k=0;k<=n;k+=every)out.push(k);
 if(out.at(-1)!==n)out.push(n);
 return out;
}

/** A time in seconds in the unit that reads best: "600 s", "10 min", "2.5 ms". */
export function timeText(t){
 const a=Math.abs(t),g=x=>String(Number(x.toPrecision(6)));
 if(a>=3600&&a%60===0)return a%3600===0?`${g(t/3600)} h`:`${g(t/60)} min`;
 if(a>=60&&a%60===0)return `${g(t/60)} min`;
 if(a!==0&&a<1e-3)return `${g(t*1e6)} µs`;
 if(a!==0&&a<1)return `${g(t*1e3)} ms`;
 return `${g(t)} s`;
}

/** A study's one line, {en, ko}: "Warm-up · Joule heating · 293.15 K → 600 s in 120 steps, saving every 10th". */
export function studyText(s,studies=[],doc=null){
 const [en,ko]=STUDY_KINDS[s.kind]??[s.kind,s.kind];
 // version 12: a sweep's study, parameter and values
 if(s.kind==='sweep')return sweepText(s,doc??{studies});
 // version 17: how many of the lowest frequencies a modes study finds
 if(s.kind===MODES_KIND)return modesText(s);
 // version 17 section 17: how many of the lowest load factors a buckling study finds
 if(s.kind===BUCKLING_KIND)return bucklingText(s);
 // version 11: a thermo-structural study's stress-free temperature and the heat that loads it
 if(s.kind==='thermo_structural'){
  const h=s.heat?studies.find(x=>x.id===s.heat):null,hn=s.heat?(h?.name??s.heat):null;
  return {en:`${s.name} · ${en} · stress-free at ${s.reference_kelvin} K, loaded by ${hn?`${hn} at its end`:'the steady heat'}`,
   ko:`${s.name} · ${ko} · 무응력 ${s.reference_kelvin} K, 하중: ${hn?`${hn}의 끝 시각 온도`:'정상 열'}`};
 }
 if(!isTransientStudy(s))return {en:`${s.name} · ${en}${s.kind==='joule'?' · steady':''}`,ko:`${s.name} · ${ko}${s.kind==='joule'?' · 정상':''}`};
 const t=s.time,every=t.save_every??1,saved=savedIndices(t).length;
 return {en:`${s.name} · ${en} · from ${s.initial_kelvin} K for ${timeText(t.end_s)} in ${t.steps} ${t.steps===1?'step':'steps'}, ${saved} saved ${saved===1?'time':'times'}${every>1?` (every ${ordinal(every)} step)`:''}`,
  ko:`${s.name} · ${ko} · ${s.initial_kelvin} K부터 ${timeText(t.end_s)} 동안 ${t.steps}단계, 저장 시각 ${saved}개${every>1?`(${every}단계마다)`:''}`};
}

/**
 * The size of a transient run on a mesh of `nodes` nodes against the limits of section 10: {solve,
 * record, saved, over: 'solve' | 'record' | null, saveEvery} with saveEvery the smallest save_every
 * that keeps the record under its limit (null when none does). Null for a steady study or no mesh yet.
 */
export function runSize(study,nodes){
 if(!isTransientStudy(study)||!Number.isFinite(nodes)||nodes<=0)return null;
 const t=study.time,saved=cadSavedTimes(t.steps,t.save_every??1),solve=(t.steps+1)*nodes,record=saved*nodes;
 let saveEvery=null;
 for(let e=1;e<=t.steps;e++){const n=cadSavedTimes(t.steps,e);if(n<=CAD_SAVED_LIMIT&&n*nodes<=RESULT_LIMITS.record){saveEvery=e;break;}}
 return {solve,record,saved,saveEvery,over:solve>RESULT_LIMITS.solve?'solve':record>RESULT_LIMITS.record?'record':null};
}

/** The words of a run size over a limit, as the server words CAD_RESULT_LIMIT, with the save_every that fits. */
export function runSizeText(size,doc=null){
 if(!size?.over)return null;
 const t=cadRefusal({code:'CAD_RESULT_LIMIT',params:{reason:size.over,values:size[size.over],limit:RESULT_LIMITS[size.over]}},doc);
 if(size.over!=='record'||!size.saveEvery)return t;
 return {en:`${t.en} Saving every ${ordinal(size.saveEvery)} step fits.`,ko:`${t.ko} ${size.saveEvery}단계마다 저장하면 들어갑니다.`};
}

/** The fields a study of `kind` takes after id, name and kind (section 5). */
export const kindFields=(kind,transient=true)=>kind==='transient_heat'||(kind==='joule'&&transient)?['initial_kelvin','time']
 :kind==='thermo_structural'?['reference_kelvin','heat']:counted(kind)?['count']:[];
const DEFAULTS={initial_kelvin:293.15,time:{end_s:60,steps:60},reference_kelvin:293.15,count:NEW_MODES.count};

/**
 * What becomes of a study form's entries not yet applied when the panel is drawn again (a mesh made, a material
 * edited, an undo, a run finished): 'restore' when the study is as it was when they were entered, 'applied' when
 * it is the study the form's own Apply made (saved.applied, its JSON; the entries are now the study's), 'dropped'
 * when anything else changed it (they would no longer read against it), 'none' without entries.
 */
export function draftFate(saved,study){
 if(!saved||!study)return 'none';
 const now=JSON.stringify(study);
 if(saved.base===now)return 'restore';
 return saved.applied===now?'applied':'dropped';
}
/** The controls of a form as [[key, value, checked]], keyed by id, else name and data-body, with their position. */
export function formEntries(form){
 return [...form.elements].filter(c=>c.matches('input,select,textarea')).map((c,i)=>[c.id||`${c.name}|${c.dataset.body??''}|${i}`,c.value,!!c.checked]);
}
/** Puts entries from formEntries back on the controls with the same keys; a select keeps a value only if it offers it. */
export function restoreEntries(form,entries){
 const by=new Map(entries.map(([k,v,c])=>[k,[v,c]]));
 [...form.elements].filter(c=>c.matches('input,select,textarea')).forEach((c,i)=>{
  const e=by.get(c.id||`${c.name}|${c.dataset.body??''}|${i}`);if(!e)return;
  if(c.type==='checkbox'||c.type==='radio')c.checked=e[1];else if(c.tagName!=='SELECT'||[...c.options].some(o=>o.value===e[0]))c.value=e[0];
 });
}
/**
 * The edit of a study's kind (section 7): {set, kept}. `set` changes `kind` and gives the new kind's
 * fields from the study, else from `kept` (the values the panel holds from earlier kind changes), else
 * defaults; the fields the new kind does not take go into `kept`. A Joule study becomes transient when
 * it takes a time grid (`transient`).
 */
export function changeKind(study,kind,kept={},{transient=true}={}){
 const want=kindFields(kind,transient),next={...kept},set={kind};
 for(const key of ['initial_kelvin','time','reference_kelvin','heat','count']){
  // heat is optional: without a kept one the study is loaded by the steady heat
  // a count is a count of frequencies or of load factors: the panel keeps each under its own key, and a kind without
  // one kept starts at its own
  if(key==='count'){
   if(study.count!==undefined&&study.kind!==kind)next[keptCount(study.kind)]=study.count;
   if(want.includes(key)){set.count=study.kind===kind&&study.count!==undefined?study.count:kept[keptCount(kind)]??newCount(kind);delete next[keptCount(kind)];}
   else if(study.count!==undefined)set.count=undefined;
   continue;
  }
  if(want.includes(key)){const v=study[key]??kept[key]??DEFAULTS[key];if(v!==undefined)set[key]=v;}
  // the version 10 fields are always cleared; the version 11 ones only when the study holds them
  else{if(study[key]!==undefined)next[key]=study[key];if(study[key]!==undefined||key==='initial_kelvin'||key==='time')set[key]=undefined;}
 }
 for(const key of want)if(key!=='count')delete next[key];
 return {set,kept:next};
}

/**
 * Studio's check of a study's fields before an edit, as the reader words it: a refusal {code, path,
 * params} or null. index is the study's position in `studies`.
 */
export function studyProblem(study,index){
 const at=key=>`/studies/${index}/${key}`,range=(v,[lo,hi])=>Number.isFinite(v)&&v>=lo&&v<=hi;
 if(typeof study.name!=='string'||!study.name.trim()||[...study.name].length>80)return {code:'CAD_SCHEMA',path:at('name'),params:{}};
 if(study.kind==='thermo_structural'&&!range(study.reference_kelvin,TIME_LIMITS.reference_kelvin))return {code:'CAD_RANGE',path:at('reference_kelvin'),params:{}};
 if(study.kind===MODES_KIND)return modesCountProblem(study,index);
 if(study.kind===BUCKLING_KIND)return bucklingCountProblem(study,index);
 if(!isTransientStudy(study))return null;
 if(!range(study.initial_kelvin,TIME_LIMITS.initial_kelvin))return {code:'CAD_RANGE',path:at('initial_kelvin'),params:{}};
 const t=study.time;
 if(!range(t.end_s,TIME_LIMITS.end_s))return {code:'CAD_RANGE',path:at('time/end_s'),params:{}};
 if(!Number.isInteger(t.steps))return {code:'CAD_SCHEMA',path:at('time/steps'),params:{}};
 if(!range(t.steps,TIME_LIMITS.steps))return {code:'CAD_RANGE',path:at('time/steps'),params:{}};
 const every=t.save_every??1;
 if(!Number.isInteger(every))return {code:'CAD_SCHEMA',path:at('time/save_every'),params:{}};
 if(every<1||every>t.steps||cadSavedTimes(t.steps,every)>CAD_SAVED_LIMIT)return {code:'CAD_RANGE',path:at('time/save_every'),params:{}};
 return null;
}

// version 14 (cad_document_v14.md sections 3 and 5): the coupling of a Joule or thermo-structural study,
// its fields in the written order with their defaults and ranges
export const COUPLING_KINDS=Object.freeze({joule:['tolerance_k','iterations','relaxation'],thermo_structural:['thermoelastic','tolerance_k','iterations','relaxation']});
export const COUPLING_DEFAULTS=Object.freeze({thermoelastic:false,tolerance_k:1e-6,iterations:50,relaxation:1});
const COUPLING_RANGES={tolerance_k:v=>v>=1e-12&&v<=1,iterations:v=>v>=1&&v<=200,relaxation:v=>v>0&&v<=1};

/**
 * The coupling a study of `kind` writes from the panel's fields {thermoelastic, tolerance_k, iterations,
 * relaxation} (a number field left empty is undefined): the keys the kind takes, in the written order,
 * a field at its default left out; null when nothing is left (section 5: an empty coupling is not written).
 */
export function couplingOf(kind,fields={}){
 const keys=COUPLING_KINDS[kind];if(!keys)return null;
 const out={};
 for(const k of keys){const v=fields[k];if(v===undefined||v===null||(typeof v==='number'&&Number.isNaN(v)))continue;if(v===COUPLING_DEFAULTS[k])continue;out[k]=v;}
 return Object.keys(out).length?out:null;
}

/** Studio's check of a coupling before the edit, as the reader words it (section 5): a refusal or null. */
export function couplingProblem(coupling,index){
 if(!coupling)return null;
 const at=key=>`/studies/${index}/coupling/${key}`;
 for(const [k,v] of Object.entries(coupling)){
  if(k==='thermoelastic'){if(typeof v!=='boolean')return {code:'CAD_SCHEMA',path:at(k),params:{}};continue;}
  if(!Number.isFinite(v)||(k==='iterations'&&!Number.isInteger(v)))return {code:'CAD_SCHEMA',path:at(k),params:{}};
  if(!COUPLING_RANGES[k](v))return {code:'CAD_RANGE',path:at(k),params:{}};
 }
 return null;
}

const tableOf=v=>!!v&&typeof v==='object'&&Array.isArray(v.kelvin);
/**
 * The notices of a study's coupling (section 5): where it has no effect, {en, ko} each. A Joule study whose
 * materials in use have no conductivity table solves as in version 13, its coupling kept for a table added
 * later; a thermoelastic coupling over a steady heat solve is inert (the strain does not change in time).
 */
export function couplingNotices(doc,study){
 const out=[];
 if(!study||doc?.version<14)return out;
 const used=new Set((doc.bodies??[]).map(b=>b.material).filter(Boolean));
 const conductivityTable=(doc.materials??[]).some(m=>(used.size===0||used.has(m.id))&&tableOf(m.electrical_conductivity));
 const heat=(doc.studies??[]).find(x=>x.id===study.heat);
 if(study.kind==='joule'&&study.coupling&&!conductivityTable)
  out.push({en:'No material in use has a conductivity table, so this coupling has no effect: the run solves as without it. It is kept for a table added later.',
   ko:'쓰이는 재료에 전도율 표가 없어 이 연성은 효과가 없습니다. 실행은 연성 없이 풉니다. 나중에 표를 더하면 쓰이도록 남겨 둡니다.'});
 if(study.kind==='thermo_structural'&&study.coupling?.thermoelastic&&!isTransientStudy(heat))
  out.push({en:'The thermoelastic heat needs a transient heat study: over the steady heat the strain does not change in time, so the term is zero and the run is the uncoupled one.',
   ko:'열탄성 발열에는 과도 열 스터디가 필요합니다. 정상 열에서는 변형률이 시간에 따라 바뀌지 않아 이 항은 0이고, 실행은 연성하지 않은 것과 같습니다.'});
 return out;
}

/** A study's `time` as written: save_every only when it differs from its default of 1 (section 1). */
// version 15 (cad_document_v15.md section 5): a study's own mesh settings
/** The mesh settings a study of `kind` takes from version 15 on, in the writers' order; a thermo-structural
 * study with a heat study takes no heat mesh (its heat study is meshed with its own settings). */
export function meshKeysOf(kind,{version=15,heat=null}={}){
 if(version<15)return [];
 // version 17 section 2: a modes study takes `mesh`, as a structural one
 return (CAD_STUDY_MESH_KEYS[kind]??(kind===MODES_KIND?['mesh']:[])).filter(k=>!(k==='heat_mesh'&&heat));
}
export const MESH_LEGENDS=Object.freeze({mesh:['Mesh','메시'],electric_mesh:['Electric mesh','전기 메시'],heat_mesh:['Heat mesh','열 메시']});
/** The mesh settings the panel writes from its two fields (numbers, or undefined when empty): null when both
 * are empty (section 5: an empty object is not written). */
export function meshOf({h_mm,curve_tolerance_mm}={}){
 const m={};
 if(h_mm!==undefined)m.h_mm=h_mm;
 if(curve_tolerance_mm!==undefined)m.curve_tolerance_mm=curve_tolerance_mm;
 return Object.keys(m).length?m:null;
}
/** Studio's check of a study's mesh settings before the edit, as the reader words it (section 5): a refusal or null. */
export function meshProblem(study,index){
 for(const key of ['mesh','electric_mesh','heat_mesh']){
  const m=study?.[key];if(!m)continue;
  const at=f=>`/studies/${index}/${key}/${f}`;
  for(const f of ['h_mm','curve_tolerance_mm'])if(Object.hasOwn(m,f)&&!Number.isFinite(m[f]))return {code:'CAD_SCHEMA',path:at(f),params:{}};
  if(Object.hasOwn(m,'h_mm')&&!(m.h_mm>0))return {code:'CAD_RANGE',path:at('h_mm'),params:{}};
  const t=m.curve_tolerance_mm;
  if(Object.hasOwn(m,'curve_tolerance_mm')&&!(t>0&&(!Object.hasOwn(m,'h_mm')||t<=m.h_mm)))return {code:'CAD_RANGE',path:at('curve_tolerance_mm'),params:{}};
 }
 return null;
}
const MESH_PART_WORDS={electric:['Electric','전기'],heat:['Heat','열'],structure:['Structure','구조']};
const mm=(x,locale)=>`${Number(x).toLocaleString(locale,{maximumSignificantDigits:6})} mm`;
/**
 * The resolved mesh settings of each part of a run of `study` (cadResolvedMeshSettings, version 15
 * section 5) in words, {en, ko}, or null for a document before version 15: "Meshes: Electric h 0.5 mm
 * (study) · Heat h 1 mm (run) · Structure h 2 mm, curve tolerance 0.05 mm (study study3)". A field from
 * another study (a thermo-structural study's heat study) names it.
 */
export function resolvedMeshText(doc,study,run){
 if(!doc||doc.version<15||!study)return null;
 const others=(doc.studies??[]).map(x=>x.id===study.id?study:x),parts=cadResolvedMeshSettings({...doc,studies:others},study.id,run??{});
 const src=(p,f,ko)=>p.from[f]==='run'?(ko?'실행':'run'):p.study&&p.study!==study.id?(ko?`스터디 ${p.study}`:`study ${p.study}`):(ko?'스터디':'study');
 const one=(p,ko)=>{
  const loc=ko?'ko-KR':'en-US',[pe,pk]=MESH_PART_WORDS[p.part]??[p.part,p.part];
  const h=Number.isFinite(p.h_mm)?`h ${mm(p.h_mm,loc)} (${src(p,'h_mm',ko)})`:(ko?'h 실행 설정':'h the run\'s');
  const t=Number.isFinite(p.curve_tolerance_mm)?(ko?`, 곡선 허용 오차 ${mm(p.curve_tolerance_mm,loc)} (${src(p,'curve_tolerance_mm',ko)})`:`, curve tolerance ${mm(p.curve_tolerance_mm,loc)} (${src(p,'curve_tolerance_mm',ko)})`):'';
  return `${ko?pk:pe} ${h}${t}`;
 };
 return {en:`Meshes: ${parts.map(p=>one(p,false)).join(' · ')}`,ko:`메시: ${parts.map(p=>one(p,true)).join(' · ')}`};
}

export const writtenTime=({end_s,steps,save_every})=>save_every!==undefined&&save_every!==1?{end_s,steps,save_every}:{end_s,steps};

/**
 * Mount the studies panel in `host`. state keeps the selected study and, per study ID, the values a
 * kind change dropped. options: word, ops (the study operations: addStudy(doc, {name, kind}),
 * editStudy(doc, id, set), deleteStudy(doc, id); null: read-only), apply(next, label), nodes (the
 * node count of the model's mesh when one is shown, for the size preview), run (the run's mesh settings
 * {h_mm, curve_tolerance_mm?}, version 15: what an empty mesh field takes), onSelect(id); version 16 section 15:
 * meshStats ({nodes, tetrahedra} of the mesh shown, or null) and reply (the model reply, its faces' surfaces),
 * for what a study at second order costs and its curved faces that carry conditions. onLook({dimmed, arrow}) is called as the
 * open study's form changes: the bodies it leaves out and its acceleration vector (or null), for the model view.
 */
 export function mountStudiesPanel(host,doc,state,{word,ops,apply,nodes=null,separated=[],bonded=[],contact=[],run:runMesh=null,onSelect=()=>{},meshStats=null,reply=null,onLook=()=>{}}){
  state.kept??={};state.entries??={};
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const studies=doc.studies??[];
 if(!studies.some(s=>s.id===state.selected))state.selected=studies[0]?.id??null;
 const box=el('section',{id:'cad-studies',className:'cad-studies'},el('h3',{},word('Studies','스터디')));
 const note=el('p',{role:'status',id:'cad-studies-note'});
 const say=t=>cadText(note,t);
 // A's operations return their input when nothing changes: no history entry then
 const run=(make,label)=>{let next;try{next=make();}catch(e){say(cadRefusal({code:e.code,params:e.params,path:e.path},doc)??{en:e.message,ko:e.message});return;}if(next!==doc)apply(next,label);};
 const label=(en,ko)=>({en,ko});
 const list=el('ul',{id:'cad-study-list'});
 for(const [i,s] of studies.entries()){
  const pick=el('button',{type:'button','aria-pressed':String(s.id===state.selected)});
  // the line in English, its Korean in data-cad-ko (cadText); the study's name is shown as written in both
  cadText(pick,studyText(s,studies,doc));pick.dataset.study=s.id;
  pick.onclick=()=>{state.selected=s.id;onSelect(s.id);host.dispatchEvent(new CustomEvent('cad-study-select',{bubbles:true,detail:s.id}));};
  list.append(el('li',{dataset:{study:s.id,index:String(i)}},pick));
 }
 if(!studies.length)list.append(el('li',{},word('No study yet. Steady heat runs without one.','스터디가 아직 없습니다. 정상 열해석은 스터디 없이 실행합니다.')));
 // add a study
 const kind=el('select',{id:'cad-study-new-kind','aria-label':word('Kind','종류')});
 for(const [k,[en,ko]] of studyKinds(doc.version))kind.add(new Option(word(en,ko),k));
 const add=el('button',{type:'button',id:'cad-study-add'},word('Add study','스터디 추가'));
 add.disabled=studies.length>=STUDY_LIMIT;
 // addStudy answers {doc, id}; a transient heat study is made with the panel's default grid (60 s in 60 steps from 293.15 K)
 add.onclick=()=>{const [en,ko]=STUDY_KINDS[kind.value],k=kind.value;
  // version 12: a sweep starts on the first length of the model (half, once and twice its value)
  const fields=k==='sweep'?newSweepFields(doc):newStudyFields(k);
  if(!fields){say({en:'This model has no dimension, feature value or property above 0 to sweep yet.',ko:'이 모델에는 아직 훑을 0보다 큰 치수, 형상 값, 속성이 없습니다.'});return;}
  // version 16 section 29: a structural study on a part of version 16 is born at second order, not chosen yet (in the
  // page only): its first estimate, or its first run, chooses once
  const born=bornOrder(doc,k);let made;
  try{made=ops.addStudy(doc,{name:word(en,ko),kind:k,...fields,...born});}catch(e){say(cadRefusal({code:e.code,params:e.params,path:e.path},doc)??{en:e.message,ko:e.message});return;}
  if(born.element_order===2){(state.pendingOrder??=new Set()).add(made.id);}
  apply(made.doc,label(`Add study ${en.toLowerCase()}`,`${ko} 스터디 추가`));};
 box.append(list,el('p',{},kind,' ',add));
 // version 16 section 6.1: an air enclosure keeps a structural study from running; said before one is made or run
 const air=airCoversStructure(doc),airNote=air?el('p',{id:'cad-study-air-note',className:'validation-warning',role:'note'}):null;
 if(airNote){cadText(airNote,air);const shown=()=>{airNote.hidden=!(['structural','thermo_structural'].includes(kind.value)||studies.some(x=>['structural','thermo_structural'].includes(x.kind)&&solvesAir(x,air.bodies)));};
  kind.addEventListener('change',shown);shown();box.append(airNote);}
 // the selected study's editor
 const index=studies.findIndex(s=>s.id===state.selected),s=studies[index];
 if(state.sweepNotice){say(state.sweepNotice);state.sweepNotice=null;}
 // version 12: a sweep has its own editor (its kind stays: a sweep is made with Add study)
 if(s?.kind==='sweep'){
  const sweepBox=el('div',{});
  mountSweepEditor(sweepBox,doc,s,{word,say,edit:(set,l,sorted)=>{
   if(sorted)state.sweepNotice={en:'The values were put in increasing order, the order the points run in.',ko:'값을 점이 실행되는 순서인 커지는 순서로 정렬했습니다.'};
   run(()=>ops.editStudy(doc,s.id,set),l);
  }});
  const del=el('button',{type:'button',id:'cad-study-delete'},word('Delete study','스터디 삭제'));
  del.onclick=()=>run(()=>ops.deleteStudy(doc,s.id),label(`Delete study ${s.name}`,`스터디 ${s.name} 삭제`));
  // version 17 section 11.4: a sweep treats the pairs in contact as the study it names does
  const swept=studies.find(x=>x.id===s.study);
  if(swept){const notes=el('div',{id:'cad-study-contact-notes'});
   for(const t of contactNotes(swept,contact,b=>cadBodyName(doc,b),bonded)){const p=el('p',{className:t.warn?'validation-warning':'',dataset:{note:t.key}});cadText(p,t);notes.append(p);}
   sweepBox.append(notes);}
  sweepBox.append(el('p',{},del));box.append(sweepBox);
 }
 else if(s){
  const form=el('form',{id:'cad-study-form',dataset:{study:s.id}});
  const name=el('input',{type:'text',id:'cad-study-name',value:s.name});
  const kindSel=el('select',{id:'cad-study-kind'});
  for(const [k,[en,ko]] of studyKinds(doc.version))if(k!=='sweep')kindSel.add(new Option(word(en,ko),k));kindSel.value=s.kind;
  const timed=el('input',{type:'checkbox',id:'cad-study-transient'});timed.checked=isTransientStudy(s);
  const kept=state.kept[s.id]??{},t=s.time??kept.time??{end_s:60,steps:60};
  const initial=el('input',{type:'number',step:'any',id:'cad-study-initial',value:String(s.initial_kelvin??kept.initial_kelvin??293.15)});
  const end=el('input',{type:'number',step:'any',id:'cad-study-end',value:String(t.end_s)});
  const steps=el('input',{type:'number',step:'1',min:'1',max:String(CAD_STEP_LIMIT),id:'cad-study-steps',value:String(t.steps)});
  const every=el('input',{type:'number',step:'1',min:'1',id:'cad-study-every',value:String(t.save_every??1)});
  const L=(text,input)=>el('label',{},text+' ',input);
  const timeBox=el('div',{className:'cad-study-time'},L(word('Initial temperature (K)','초기 온도 (K)'),initial),' ',L(word('End time (s)','끝 시각 (s)'),end),' ',
   L(word('Time steps','시간 단계'),steps),' ',L(word('Save every (steps)','저장 간격(단계)'),every));
  const timedLabel=L(word('Time dependent','시간에 따라'),timed);
  // version 11: a thermo-structural study's stress-free temperature and its heat solve
  const reference=el('input',{type:'number',step:'any',id:'cad-study-reference',value:String(s.reference_kelvin??kept.reference_kelvin??293.15)});
  const heat=el('select',{id:'cad-study-heat'});
  heat.add(new Option(word('Steady heat of the thermal conditions','열 조건의 정상 열'),''));
  for(const h of studies)if(HEAT_SOURCES.includes(h.kind)&&h.id!==s.id){const o=new Option(`${h.name} (${h.id})`,h.id);o.translate=false;heat.add(o);}
  heat.value=s.heat??kept.heat??'';if(heat.value!==(s.heat??kept.heat??''))heat.value='';
  const heatBox=el('div',{className:'cad-study-heat'},L(word('Stress-free temperature (K)','무응력 온도 (K)'),reference),' ',
   L(word('Temperature from','온도 출처'),heat),' ',el('span',{},word('(a transient study at its end time)','(과도 스터디는 끝 시각의 온도)')));
  // version 17 section 2: how many of the lowest frequencies a modes study finds
  // and how many of the lowest load factors a buckling study finds (section 17.2)
  const count=el('input',{type:'number',step:'1',min:'1',max:'40',id:'cad-study-count',value:String(s.count??kept[keptCount(s.kind)]??newCount(s.kind))});
  const countWords=el('span',{});
  // until someone types a count, a study changed to a counted kind shows that kind's own starting count
  let countTyped=false;count.addEventListener('input',()=>{countTyped=true;});
  const countBox=el('div',{className:'cad-study-count'},el('label',{},countWords,' ',count));
  // version 17 section 3: what the modes study leaves out or needs, before a run
  const modesNote=el('div',{id:'cad-study-modes-notes'});
  // version 17 section 17: what buckling is, what its factor multiplies, and what the study needs, before a run
  const bucklingNote=el('div',{id:'cad-study-buckling-notes'});
  // version 17 section 11.4: how this study kind treats each pair in contact it solves, before a run
  const contactNote=el('div',{id:'cad-study-contact-notes'});
  // version 11 section 9: separated bodies that touch may overlap under load (no contact in this version)
  const overlap=el('p',{id:'cad-study-overlap',hidden:true});
  if(separated.length){
   const pairs=separated.map(p=>p.join(' · ')).join(', ');
   cadText(overlap,{en:`Touching bodies set as separated (${pairs}) pass no force: under load they may move into each other, and the result reports how far.`,
    ko:`분리로 둔 맞닿은 바디(${pairs})는 힘을 전하지 않습니다. 하중을 받으면 서로 파고들 수 있고, 결과가 그 깊이를 알려 줍니다.`});
  }
  // version 14: the coupling of a Joule or thermo-structural study (an empty field is its default)
  const c=s.coupling??kept.coupling??{};
  const cnum=(key,step,label)=>el('input',{type:'number',step,id:`cad-coupling-${key.replace('_k','')}`,value:c[key]===undefined?'':String(c[key]),
   placeholder:key==='tolerance_k'?'1e-6':String(COUPLING_DEFAULTS[key]),'aria-label':label});
  const tolerance=cnum('tolerance_k','any',word('Temperature tolerance (K)','온도 허용 오차 (K)')),iterations=cnum('iterations','1',word('Iteration limit','반복 한도'));
  const relaxation=cnum('relaxation','any',word('Relaxation','완화 계수'));
  const thermoelastic=el('input',{type:'checkbox',id:'cad-coupling-thermoelastic',checked:!!c.thermoelastic});
  const thermoLabel=L(word('Thermoelastic heat (structure back to heat)','열탄성 발열(구조에서 열로)'),thermoelastic);
  const couplingNote=el('div',{id:'cad-coupling-notes'});
  const couplingBox=el('fieldset',{className:'cad-study-coupling',id:'cad-study-coupling'},el('legend',{},word('Coupling','연성')),thermoLabel,' ',
   L(word('Temperature tolerance (K)','온도 허용 오차 (K)'),tolerance),' ',L(word('Iteration limit','반복 한도'),iterations),' ',L(word('Relaxation','완화 계수'),relaxation),
   el('p',{className:'cad-coupling-help'},word('Empty fields take their defaults: 1e-6 K, 50 iterations, relaxation 1.','빈 칸은 기본값을 씁니다: 1e-6 K, 반복 50회, 완화 계수 1.')),couplingNote);
  const couplingFields=()=>({thermoelastic:thermoelastic.checked,tolerance_k:tolerance.value===''?undefined:tolerance.valueAsNumber,
   iterations:iterations.value===''?undefined:iterations.valueAsNumber,relaxation:relaxation.value===''?undefined:relaxation.valueAsNumber});
  // version 15: the study's own mesh settings; an empty field takes the run's setting (section 5)
  const meshBoxes={},meshInputs={};
  for(const key of ['mesh','electric_mesh','heat_mesh']){
   const m=s[key]??kept[key]??{},id=key.replace('_mesh','');
   const runH=Number.isFinite(runMesh?.h_mm)?String(runMesh.h_mm):'',runT=Number.isFinite(runMesh?.curve_tolerance_mm)?String(runMesh.curve_tolerance_mm):'';
   const h=el('input',{type:'number',step:'any',id:`cad-mesh-${id}-h`,value:m.h_mm===undefined?'':String(m.h_mm),placeholder:runH?word(`run: ${runH}`,`실행: ${runH}`):''});
   const t=el('input',{type:'number',step:'any',id:`cad-mesh-${id}-tolerance`,value:m.curve_tolerance_mm===undefined?'':String(m.curve_tolerance_mm),placeholder:runT?word(`run: ${runT}`,`실행: ${runT}`):''});
   const [le,lk]=MESH_LEGENDS[key];
   meshInputs[key]={h,t};
   meshBoxes[key]=el('fieldset',{className:'cad-study-mesh',id:`cad-study-${key.replace('_','-')}`},el('legend',{},word(le,lk)),
    L(word('Element size (mm)','요소 크기 (mm)'),h),' ',L(word('Curve tolerance (mm)','곡선 허용 오차 (mm)'),t));
  }
  // version 16 section 18.3: what a list of bodies means for the heat mesh, beside it
  const heatMeshNoteBox=el('div',{id:'cad-study-heat-mesh-notes'});meshBoxes.heat_mesh.append(heatMeshNoteBox);
  const meshHelp=el('p',{className:'cad-mesh-help'},word('Empty fields take the run\'s mesh settings.','빈 칸은 실행의 메시 설정을 씁니다.'));
  // version 16 section 15: a structural study's element order (1, the default, is not written)
  const order=el('select',{id:'cad-study-order'});
  for(const [v,[en,ko]] of Object.entries(ORDER_WORDS))order.add(new Option(word(en,ko),v));
  order.value=String(s.element_order??kept.element_order??1);
  // version 16 section 17.1: curved edges, only beside an element_order of 2 (absent, the edges are straight)
  const shapes=doc.version>=CAD_ELEMENT_SHAPE_SINCE;
  const curvedBox=el('input',{type:'checkbox',id:'cad-study-shape',checked:(s.element_shape??kept.element_shape)==='curved'});
  const curvedLabel=L(word(...SHAPE_WORDS),curvedBox);curvedLabel.id='cad-study-shape-label';
  const orderNote=el('div',{id:'cad-study-order-notes'});
  const orderBox=el('fieldset',{className:'cad-study-order',id:'cad-study-element-order'},el('legend',{},word('Elements','요소')),L(word('Element order','요소 차수'),order),' ',curvedLabel,orderNote);
  // version 16 section 18: the bodies a structural study solves; every box ticked leaves the key out, and the
  // last ticked box cannot be unticked (a study solves one body at least)
  const bodyChecks=[],bodyNote=el('div',{id:'cad-study-bodies-notes'});
  const bodiesBox=el('fieldset',{className:'cad-study-bodies',id:'cad-study-bodies'},el('legend',{},word('Bodies solved','푸는 바디')));
  for(const b of studyBodiesView(doc,s).bodies){
   const box=el('input',{type:'checkbox',checked:b.listed,dataset:{body:b.body}});bodyChecks.push(box);
   const label=el('label',{className:'cad-study-body'},box,' ',cadBodyName(doc,b.body)+(b.material?` · ${b.material}`:''));label.translate=false;
   bodiesBox.append(label,' ');
  }
  bodiesBox.append(bodyNote);
  // version 16 section 19: the study's gravity or acceleration, off by default; the common case is one click (gravity)
  const accel=accelerationFields(s.acceleration_m_s2??kept.acceleration_m_s2);
  const accelOn=el('input',{type:'checkbox',id:'cad-study-acceleration-on',checked:accel.on});
  const accelDir=el('select',{id:'cad-study-acceleration-direction'});
  for(const d of ACCELERATION_DIRECTIONS)accelDir.add(new Option(word(d.en,d.ko),d.key));
  accelDir.add(new Option(word('Vector components','벡터 성분'),'vector'));accelDir.value=accel.direction;
  const accelSize=el('input',{type:'number',step:'any',id:'cad-study-acceleration-size',value:String(accel.magnitude)});
  const accelXyz=[0,1,2].map(i=>el('input',{type:'number',step:'any',id:`cad-study-acceleration-${'xyz'[i]}`,value:String(accel.vector[i]),'aria-label':word(`${'XYZ'[i]} component (m/s²)`,`${'XYZ'[i]} 성분 (m/s²)`)}));
  const gravity=el('button',{type:'button',id:'cad-study-gravity'},word('Gravity (−Z, 9.80665 m/s²)','중력 (−Z, 9.80665 m/s²)'));
  const accelAlong=el('span',{id:'cad-study-acceleration-along'},L(word('Direction','방향'),accelDir),' ',L(word('Size (m/s²)','크기 (m/s²)'),accelSize));
  const accelVector=el('span',{id:'cad-study-acceleration-vector'},...accelXyz.flatMap((x,i)=>[i?' ':'',L(`${'XYZ'[i]} (m/s²)`,x)]));
  const accelNote=el('div',{id:'cad-study-acceleration-notes'});
  const accelBox=el('fieldset',{className:'cad-study-acceleration',id:'cad-study-acceleration'},el('legend',{},word('Gravity / acceleration','중력 / 가속도')),
   el('label',{},accelOn,' ',word('Load the solved bodies by their own weight or an acceleration','푸는 바디에 자체 무게나 가속도를 가하기')),' ',gravity,el('br'),accelAlong,accelVector,
   el('p',{className:'cad-mesh-help'},word(ACCELERATION_SIGN.en,ACCELERATION_SIGN.ko)),accelNote);
  const accelFields=()=>({on:accelOn.checked,direction:accelDir.value,magnitude:accelSize.value===''?NaN:accelSize.valueAsNumber,
   vector:accelXyz.map(x=>x.value===''?NaN:x.valueAsNumber)});
  // set in code, so a change event says so: its listener syncs the form, and the form keeps the entries not yet applied
  // across a redraw (an event-less change would leave the kept entries without the gravity)
  gravity.onclick=()=>{accelOn.checked=true;accelDir.value='-z';accelSize.value=String(CAD_GRAVITY_M_S2);accelOn.dispatchEvent(new Event('change',{bubbles:true}));};
  const meshLine=el('p',{id:'cad-study-meshes'});
  const meshFields=key=>{const {h,t}=meshInputs[key];return meshOf({h_mm:h.value===''?undefined:h.valueAsNumber,curve_tolerance_mm:t.value===''?undefined:t.valueAsNumber});};
  const size=el('p',{id:'cad-study-size'});
  const draft=()=>{
   const k=kindSel.value,transient=k==='transient_heat'||(k==='joule'&&timed.checked);
   const d={id:s.id,name:name.value,kind:k};
   if(transient)Object.assign(d,{initial_kelvin:initial.valueAsNumber,time:{end_s:end.valueAsNumber,steps:steps.valueAsNumber,save_every:every.valueAsNumber}});
   if(k==='thermo_structural'){d.reference_kelvin=reference.valueAsNumber;if(heat.value)d.heat=heat.value;}
   if(counted(k))d.count=count.value===''?NaN:count.valueAsNumber;
   for(const key of meshKeysOf(k,{version:doc.version,heat:d.heat})){const m=meshFields(key);if(m)d[key]=m;}
   if(doc.version>=14){const cp=couplingOf(k,couplingFields());if(cp)d.coupling=cp;}
   if(doc.version>=16&&takesOrder(k)&&order.value==='2'){d.element_order=2;if(shapes&&takesShape(k)&&curvedBox.checked)d.element_shape='curved';}
   if(doc.version>=16&&takesOrder(k)&&bodyChecks.some(x=>!x.checked))d.bodies=bodyChecks.filter(x=>x.checked).map(x=>x.dataset.body);
   if(doc.version>=CAD_ACCELERATION_SINCE&&takesWeight(k)){const a=accelerationOf(accelFields());if(a)d.acceleration_m_s2=a;}
   return d;
  };
  const sync=()=>{
   const k=kindSel.value;timedLabel.hidden=k!=='joule';
   if(!countTyped&&!counted(s.kind)&&counted(k))count.value=String(kept[keptCount(k)]??newCount(k));
   const d=draft();timeBox.hidden=!isTransientStudy(d);heatBox.hidden=k!=='thermo_structural';
   overlap.hidden=!separated.length||!['structural','thermo_structural'].includes(k);
   countBox.hidden=!counted(k);
   cadText(countWords,k===BUCKLING_KIND?{en:'Number of load factors (1 to 40)',ko:'하중 배수 개수 (1~40)'}:{en:'Number of modes (1 to 40)',ko:'모드 개수 (1~40)'});
   modesNote.replaceChildren();bucklingNote.replaceChildren();
   contactNote.replaceChildren();
   for(const t of contactNotes(d,contact,b=>cadBodyName(doc,b),bonded)){
    const p=el('p',{className:t.warn?'validation-warning':'',dataset:{note:t.key}});cadText(p,t);contactNote.append(p);}
   const counts=k===MODES_KIND?modesNotes(doc,d,{separated,bonded}):k===BUCKLING_KIND?bucklingNotes(doc,d,{separated,bonded}):[];
   for(const t of counts){
    const p=el('p',{className:t.warn?'validation-warning':'',dataset:{note:t.key}}),words=el('span',{});cadText(words,t);p.append(words);
    // the material of each body without a property the solve needs: that field in Materials, focused
    for(const b of t.bodies??[])if(b.material){const go=el('button',{type:'button',dataset:{material:b.material}},word(`Open ${b.name??b.material}`,`${b.name??b.material} 열기`));
     go.onclick=()=>{const f=document.querySelector(`#cad-materials li[data-material="${CSS.escape(b.material)}"] input[data-property="${b.property}"]`);if(f){f.scrollIntoView({block:'center'});f.focus();}};
     p.append(' ',go);}
    (k===BUCKLING_KIND?bucklingNote:modesNote).append(p);
   }
   couplingBox.hidden=doc.version<14||!COUPLING_KINDS[k];thermoLabel.hidden=k!=='thermo_structural';
   couplingNote.replaceChildren();for(const t of couplingNotices(doc,d)){const p=el('p',{});cadText(p,t);couplingNote.append(p);}
   orderBox.hidden=doc.version<16||!takesOrder(k);
   curvedLabel.hidden=!shapes||d.element_order!==2||!takesShape(k);
   orderNote.replaceChildren();
   bodiesBox.hidden=doc.version<16||!takesOrder(k)||!bodyChecks.length;
   const ticked=bodyChecks.filter(x=>x.checked);for(const x of bodyChecks)x.disabled=ticked.length===1&&x.checked;
   bodyNote.replaceChildren();
   if(!bodiesBox.hidden)for(const t of studyBodiesNotes(studyBodiesView(doc,d))){const p=el('p',{className:t.key==='mixed'?'validation-warning':'',dataset:{note:t.key}});cadText(p,t);bodyNote.append(p);}
   accelBox.hidden=doc.version<CAD_ACCELERATION_SINCE||!takesWeight(k);
   // sections 18 and 19: while this study's form is open the model view washes out the bodies it leaves out, ticked off or
   // not yet applied, and draws its acceleration as an arrow; every body ticked and no vector change nothing
   onLook({...studyLook(doc,d),arrow:studyArrow(doc,d),study:d.name?`${d.id} (${d.name})`:d.id});
   accelAlong.hidden=!accelOn.checked||accelDir.value==='vector';accelVector.hidden=!accelOn.checked||accelDir.value!=='vector';
   accelNote.replaceChildren();
   if(!accelBox.hidden)for(const t of accelerationNotes(doc,d)){
    // the words in their own span: a text node directly in an element with data-cad-ko takes its Korean, so the space
    // before the buttons would read as the whole sentence again
    const p=el('p',{className:t.key==='density'?'validation-warning':'',dataset:{note:t.key}}),words=el('span',{});cadText(words,t);p.append(words);
    // the material of each body without a density: its density field in Materials, focused
    for(const b of t.bodies??[])if(b.material){const go=el('button',{type:'button',dataset:{material:b.material}},word(`Open ${b.name??b.material}`,`${b.name??b.material} 열기`));
     go.onclick=()=>{const f=document.querySelector(`#cad-materials li[data-material="${CSS.escape(b.material)}"] input[data-property="density"]`);if(f){f.scrollIntoView({block:'center'});f.focus();}};
     p.append(' ',go);}
    accelNote.append(p);
   }
   if(!orderBox.hidden)for(const t of orderNotes(doc,d,reply,meshStats,shapes)){const p=el('p',{className:t.warn?'validation-warning':'',dataset:{note:t.key}});cadText(p,t);orderNote.append(p);}
   const takes=meshKeysOf(k,{version:doc.version,heat:d.heat});
   for(const [key,b] of Object.entries(meshBoxes))b.hidden=!takes.includes(key);
   meshHelp.hidden=!takes.length;
   heatMeshNoteBox.replaceChildren();
   {const t=takes.includes('heat_mesh')?heatMeshNote(doc,d,runMesh):null;if(t){const p=el('p',{className:t.key==='heat_mesh_several'?'validation-warning':'',dataset:{note:t.key}});cadText(p,t);heatMeshNoteBox.append(p);}}
   const resolved=meshProblem(d,index)?null:(()=>{try{return resolvedMeshText(doc,d,runMesh);}catch{return null;}})();
   if(resolved)cadText(meshLine,resolved);else meshLine.textContent='';
   const sz=runSize(d,nodes),words=runSizeText(sz,doc);
   if(words)cadText(size,words);
   else if(sz)cadText(size,{en:`About ${sz.record.toLocaleString('en-US')} saved values on the current mesh.`,ko:`지금 메시에서 저장할 값은 약 ${sz.record.toLocaleString('ko-KR')}개입니다.`});
   else size.textContent='';
  };
  for(const input of [name,kindSel,timed,initial,end,steps,every,reference,heat,count,tolerance,iterations,relaxation,...Object.values(meshInputs).flatMap(x=>[x.h,x.t])])input.addEventListener('input',sync);
  for(const x of [accelOn,accelDir])x.addEventListener('change',sync);for(const x of [accelSize,...accelXyz])x.addEventListener('input',sync);
  thermoelastic.addEventListener('change',sync);heat.addEventListener('change',sync);for(const x of bodyChecks)x.addEventListener('change',sync);order.addEventListener('change',sync);curvedBox.addEventListener('change',sync);
  kindSel.addEventListener('change',sync);timed.addEventListener('change',sync);
  const go=el('button',{type:'submit'},word('Apply','적용'));
  form.onsubmit=e=>{e.preventDefault();
   const d=draft(),problem=studyProblem(d,index)??meshProblem(d,index)??couplingProblem(d.coupling,index);
   if(problem){say(cadRefusal(problem,doc));return;}
   const keys=[];
   let set={};
   if(d.kind!==s.kind||isTransientStudy(d)!==isTransientStudy(s)){
    const changed=changeKind(s,d.kind,state.kept[s.id],{transient:isTransientStudy(d)});
    state.kept[s.id]=changed.kept;set=changed.set;keys.push('kind');
   }
   if(d.name!==s.name){set.name=d.name;keys.push('name');}
   if(isTransientStudy(d)){
    if(d.initial_kelvin!==s.initial_kelvin){set.initial_kelvin=d.initial_kelvin;keys.push('initial temperature');}
    const time=writtenTime(d.time);
    if(JSON.stringify(time)!==JSON.stringify(s.time)){set.time=time;keys.push('time');}
   }
   if(d.kind==='thermo_structural'){
    if(d.reference_kelvin!==(set.reference_kelvin??s.reference_kelvin)){set.reference_kelvin=d.reference_kelvin;keys.push('stress-free temperature');}
    // null clears heat: the steady heat then loads the study
    if((d.heat??null)!==((Object.hasOwn(set,'heat')?set.heat:s.heat)??null)){set.heat=d.heat??null;keys.push('heat');}
   }
   if(counted(d.kind)&&d.count!==(Object.hasOwn(set,'count')?set.count:s.count)){set.count=d.count;keys.push('count');}
   // version 15: each mesh setting as written; null clears it (a kind change or `heat` drops the ones the
   // study no longer takes in editStudy)
   if(doc.version>=15)for(const key of meshKeysOf(d.kind,{version:doc.version,heat:d.heat})){
    if(JSON.stringify(d[key]??null)!==JSON.stringify(s[key]??null)){set[key]=d[key]??null;keys.push(MESH_LEGENDS[key][0].toLowerCase());}
   }
   // version 14: the coupling as written; null clears it (a kind that takes none, or every field at its default)
   if(doc.version>=14&&JSON.stringify(d.coupling??null)!==JSON.stringify(s.coupling??null)){set.coupling=d.coupling??null;keys.push('coupling');}
   // version 16 section 15.1: 1 removes the key (editStudy); a kind change keeps it only on the structural kinds
   if(doc.version>=16&&takesOrder(d.kind)&&(d.element_order??1)!==((Object.hasOwn(set,'element_order')?set.element_order:s.element_order)??1)){
    set.element_order=d.element_order??1;keys.push('element order');}
   // version 16 section 29.2 item 3: a study not chosen yet starts anew on a kind change (thermo_structural drops the
   // order, structural writes 2, still to be chosen); a user's own change of the order chooses it
   const pending=!!state.pendingOrder?.has(s.id);
   if(pending&&keys.includes('kind')){
    const again=kindChangeOrder(doc,d.kind,true);
    if(again){set.element_order=again.element_order;if(!keys.includes('element order'))keys.push('element order');}
    else state.pendingOrder.delete(s.id);
   }else if(pending&&keys.includes('element order'))state.pendingOrder.delete(s.id);
   // version 16 section 17.1: "curved" or null to clear it, which an element_order of 1 needs too (the reader takes
   // the key only beside an element_order of 2)
   if(shapes&&takesShape(d.kind)&&(d.element_shape??null)!==(s.element_shape??null)){
    set.element_shape=d.element_shape??null;keys.push('element shape');}
   // version 16 section 18.1: the bodies as ticked; null leaves the key out (every body), as a kind change
   // to a non-structural kind does in editStudy
   if(doc.version>=16&&takesOrder(d.kind)&&JSON.stringify(d.bodies??null)!==JSON.stringify(s.bodies??null)){
    set.bodies=d.bodies??null;keys.push('bodies');}
   // version 16 section 19.1: the vector as the group gives it; null leaves the key out (off, or a zero vector)
   if(doc.version>=CAD_ACCELERATION_SINCE&&takesWeight(d.kind)&&JSON.stringify(d.acceleration_m_s2??null)!==JSON.stringify(s.acceleration_m_s2??null)){
    set.acceleration_m_s2=d.acceleration_m_s2??null;keys.push('acceleration');}
   if(!keys.length)return;
   // the entries are marked with the study this Apply makes before the edit goes to apply, which draws the panel
   // again at once and again when the edit is recorded (with no wait when the replay is answered from the cache):
   // each drawing then tells this Apply's study from one that an undo or another edit made
   run(()=>{const next=ops.editStudy(doc,s.id,set);
    if(state.entries[s.id])state.entries[s.id].applied=JSON.stringify((next?.studies??[]).find(x=>x.id===s.id)??null);
    return next;},label(`Edit study ${s.name}`,`스터디 ${s.name} 변경`));
  };
  const del=el('button',{type:'button',id:'cad-study-delete'},word('Delete study','스터디 삭제'));
  del.onclick=()=>run(()=>ops.deleteStudy(doc,s.id),label(`Delete study ${s.name}`,`스터디 ${s.name} 삭제`));
  form.append(L(word('Name','이름'),name),' ',L(word('Kind','종류'),kindSel),' ',timedLabel,timeBox,heatBox,countBox,bucklingNote,meshBoxes.mesh,meshBoxes.electric_mesh,meshBoxes.heat_mesh,meshHelp,meshLine,orderBox,bodiesBox,modesNote,contactNote,accelBox,couplingBox,overlap,size,el('p',{},go,' ',del));
  // the entries not yet applied outlive a redraw of the panel: put back while the study is as it was, else said to be
  // dropped (an undo or another edit changed it); a note says the form holds entries Apply has not used yet
  const unapplied=el('p',{id:'cad-study-unapplied',className:'validation-warning',hidden:true});
  cadText(unapplied,{en:'Not applied yet: these entries change the study only when you press Apply.',ko:'아직 적용하지 않았습니다. 이 입력은 적용을 눌러야 스터디를 바꿉니다.'});
  form.append(unapplied);
  const asApplied=JSON.stringify(draft());
  const fate=draftFate(state.entries[s.id],s);
  if(fate==='restore')restoreEntries(form,state.entries[s.id].controls);
  else{
   if(fate==='dropped')say({en:`Entries not applied to ${s.name} were dropped, because the study changed (an undo or another edit). Enter them again if they are still wanted.`,
    ko:`스터디가 바뀌어(되돌리기나 다른 편집) ${s.name}에 적용하지 않은 입력을 버렸습니다. 아직 필요하면 다시 입력하세요.`});
   delete state.entries[s.id];
  }
  const keep=()=>{
   const changed=JSON.stringify(draft())!==asApplied;unapplied.hidden=!changed;
   // a drawing before the edit is recorded puts the entries back and saves them again: the mark of the Apply that
   // sent them stays with them
   const sent=state.entries[s.id]?.applied;
   if(changed)state.entries[s.id]={base:JSON.stringify(s),controls:formEntries(form),...sent?{applied:sent}:{}};else delete state.entries[s.id];
  };
  form.addEventListener('input',keep);form.addEventListener('change',keep);
  box.append(form);sync();keep();
 }
 box.append(note);
 if(!ops)for(const c of box.querySelectorAll('form button,form input,form select,#cad-study-add,#cad-study-new-kind,#cad-study-delete'))c.disabled=true;
 host.append(box);
 return box;
}
