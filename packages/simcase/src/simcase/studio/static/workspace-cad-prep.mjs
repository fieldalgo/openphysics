// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 16 sections 5 and 6 (stages 8c and 8d): the forms of the clean-up features `defeature` and
// `repair` and the region features `enclosure` and `cavity`, and what their preview shows. A feature is added only
// through its preview (the replay of the document with the feature), whose bar shows the body's measures before and
// after, the groups a defeature found (each can be kept), what a repair did, and asks for a confirmation before a
// large change is applied. The commands are built here; adding them is addFeature's.
//
// A feature's own reply is on its body's entry (contract version 16 sections 5.1, 5.2 and 6.2): `bodies[i].repairs`
// [{id, nothing, method, repaired}], `bodies[i].defeatures` [{id, groups}], and each body's number of voids
// `bodies[i].voids`.
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {repairLines} from './workspace-cad-import.mjs';
import {CAD_UNITS} from './workspace-cad-schema.mjs';

/** Studio's proposal of the defeature sizes from the mesh size h: 0.05 h each (section 5.2, the server's measure). */
export const DEFEATURE_SIZE_FACTOR=0.05;
/** A preview whose body volume or area changes by more than this fraction needs the user's confirmation before
 * Apply (section 5: a threshold of Studio, not of the document). */
export const CONFIRM_CHANGE=0.01;
/** The repair's sewing gap is at most this (section 5.1, section 7). */
export const REPAIR_GAP_LIMIT_MM=1;
export const PREP_KINDS=Object.freeze({defeature:['Remove small features','작은 형상 지우기'],repair:['Repair','수리'],
 enclosure:['Enclosure','둘러싼 영역'],cavity:['Cavity','빈 공간']});
export const ENCLOSURE_SHAPES=Object.freeze({box:['Box','상자'],cylinder:['Cylinder','원기둥'],sphere:['Sphere','구']});
const GROUP_KINDS={hole:['hole','구멍'],fillet:['fillet','필렛'],chamfer:['chamfer','모따기']};
const SIZE_WORDS={hole:['diameter','지름'],fillet:['radius','반지름'],chamfer:['width','너비']};
const fmt=x=>String(Number(Number(x).toPrecision(4)));
const positive=x=>Number.isFinite(x)&&x>0;

/** A Studio refusal (before any command is built), {studio, en, ko}. */
function refuse(studio,en,ko){const e=new Error(en);e.studio=studio;e.words={en,ko};return e;}

/** The three defeature sizes Studio proposes for a mesh size h (mm), rounded to 3 significant digits; null each without h. */
export function proposedDefeatureSizes(h){
 const s=positive(h)?Number((DEFEATURE_SIZE_FACTOR*h).toPrecision(3)):null;
 return {holes_mm:s,fillets_mm:s,chamfers_mm:s};
}

/** The defeature command of section 5.2 from the form: at least one size > 0; empty sizes are left out. */
export function defeatureSpec({body,holes_mm,fillets_mm,chamfers_mm,keep=[]}){
 const sizes=Object.entries({holes_mm,fillets_mm,chamfers_mm}).filter(([,v])=>v!==null&&v!==undefined&&!Number.isNaN(v));
 if(sizes.some(([,v])=>!positive(v)))throw refuse('size','Each size must be a number above 0, or empty.','크기는 0보다 큰 수이거나 비어 있어야 합니다.');
 if(!sizes.length)throw refuse('no_size','Give at least one size: holes, fillets or chamfers.','구멍, 필렛, 모따기 중 크기를 하나 이상 주세요.');
 const refs=[...new Set(keep.filter(r=>typeof r==='string'&&!r.startsWith('?')))];
 return {op:'defeature',body,...Object.fromEntries(sizes),...(refs.length?{keep:refs}:{})};
}

/** The repair command of section 5.1 from the form. */
export function repairSpec({body,gap_mm,patch_holes=false,short_edge_mm=null,sliver_mm=null}){
 if(!positive(gap_mm)||gap_mm>REPAIR_GAP_LIMIT_MM)
  throw refuse('gap','The sewing gap must be more than 0 and at most 1 mm.','꿰매기 틈은 0보다 크고 1 mm 이하여야 합니다.');
 for(const v of [short_edge_mm,sliver_mm])if(v!==null&&v!==undefined&&!Number.isNaN(v)&&!(Number.isFinite(v)&&v>=0))
  throw refuse('heal','A short-edge length or sliver width must be 0 or more, or empty.','짧은 모서리 길이나 얇은 면 너비는 0 이상이거나 비어 있어야 합니다.');
 const opt=(k,v)=>v===null||v===undefined||Number.isNaN(v)?{}:{[k]:v};
 return {op:'repair',body,gap_mm,...opt('short_edge_mm',short_edge_mm),...opt('sliver_mm',sliver_mm),...(patch_holes?{patch_holes:true}:{})};
}

/** The enclosure command of section 6.1 from the form. margin: a number, or for a box {x:[lo,hi],y,z}, for a
 * cylinder {radial, axial:[lo,hi]}; around: 'all' or a list of bodies. */
export function enclosureSpec({shape='box',around='all',margin,axis='z',subtract=true}){
 if(!ENCLOSURE_SHAPES[shape])throw refuse('shape','Choose a box, a cylinder or a sphere.','상자, 원기둥, 구 중에서 고르세요.');
 if(around!=='all'&&!(Array.isArray(around)&&around.length))throw refuse('around','Choose the bodies to enclose, or all.','둘러쌀 바디를 고르거나 전부를 고르세요.');
 const ok=v=>Number.isFinite(v)&&v>=0,pair=p=>Array.isArray(p)&&p.length===2&&p.every(ok);
 const bad=()=>refuse('margin','Each margin must be a number of 0 or more.','여백은 모두 0 이상의 수여야 합니다.');
 let m;
 if(shape==='box'){
  if(ok(margin))m=margin;
  else if(margin&&['x','y','z'].every(k=>pair(margin[k])))m={x:[...margin.x],y:[...margin.y],z:[...margin.z]};
  else throw bad();
 }else if(shape==='cylinder'){
  if(!(margin&&ok(margin.radial)&&pair(margin.axial)))throw bad();
  m={radial:margin.radial,axial:[...margin.axial]};
 }else{if(!ok(margin))throw bad();m=margin;}
 return {op:'enclosure',shape,around:around==='all'?'all':[...around],margin:m,...(shape==='cylinder'&&axis!=='z'?{axis}:{}),...(subtract===false?{subtract:false}:{})};
}

/** The cavity command of section 6.2; voidNumber counts from 1 on the form and is stored 0-based. */
export function cavitySpec({from,voidNumber=1}){
 if(!Number.isInteger(voidNumber)||voidNumber<1)throw refuse('void','The void number counts from 1.','빈 공간 번호는 1부터 셉니다.');
 return {op:'cavity',from,...(voidNumber>1?{void:voidNumber-1}:{})};
}

/** A clean-up feature's own reply in a model reply, {op, body, ...the entry}, or null: a repair's from its body's
 * `repairs`, a defeature's from its body's `defeatures` (sections 5.1 and 5.2). */
export function featureReply(reply,id){
 for(const b of Array.isArray(reply?.bodies)?reply.bodies:[])
  for(const [key,op] of [['repairs','repair'],['defeatures','defeature']]){
   const e=Array.isArray(b?.[key])?b[key].find(x=>x?.id===id):null;
   if(e)return {...e,op,body:b.id};
  }
 return null;
}
/** A body's number of voids in a model reply (section 6.2), or null when the reply does not say. */
export const voidCount=(reply,body)=>{const v=reply?.bodies?.find(b=>b.id===body)?.voids;return Number.isInteger(v)&&v>=0?v:null;};

/** The clean-up or region command a candidate adds or changes against its base document, or null. */
export function changedPrep(base,candidate){
 const before=new Map((base?.commands??[]).map(c=>[c.id,JSON.stringify(c)]));
 return (candidate?.commands??[]).find(c=>PREP_KINDS[c.op]&&before.get(c.id)!==JSON.stringify(c))??null;
}

/** A body's measures before and after: {volume: [b, a], area: [b, a], faces: [b, a]} (null where unknown), and the
 * largest relative change of volume and area. A new body (enclosure, cavity) has no before. */
export function bodyChange(before,after,body){
 const m=r=>r?.bodies?.find(b=>b.id===body)?.measure??null,b=m(before),a=m(after);
 const v=k=>[Number.isFinite(b?.[k])?b[k]:null,Number.isFinite(a?.[k])?a[k]:null];
 const out={volume:v('volume'),area:v('area'),faces:v('faces')};
 const rel=([x,y])=>x!==null&&y!==null&&x!==0?Math.abs(y-x)/Math.abs(x):null;
 out.change=Math.max(rel(out.volume)??0,rel(out.area)??0);
 return out;
}

/** Whether a preview needs the user's confirmation before Apply: a change of the body's volume or area above
 * CONFIRM_CHANGE, or any group a defeature removes. */
export function needsConfirmation(change,feature){
 if((change?.change??0)>CONFIRM_CHANGE)return true;
 return feature?.op==='defeature'&&Array.isArray(feature.groups)&&feature.groups.some(g=>!g.kept);
}

/** A defeature refused because the kernel cannot remove some groups (section 5.2, `kernel` with `failed`): the groups'
 * rows, the face references that keep them, how many have none, and whether the search was complete. */
export function failedGroups(params){
 const failed=Array.isArray(params?.failed)?params.failed:[];
 const rows=groupRows({groups:failed.map(g=>({...g,kept:false}))});
 const refs=[...new Set(rows.flatMap(r=>r.faces.filter(f=>typeof f==='string'&&!f.startsWith('?'))))];
 return {rows,refs,unkeepable:rows.filter(r=>!r.keepable).length,complete:params?.complete!==false};
}

/**
 * Survey rows with the groups a preview found the CAD kernel cannot remove (`cannot`, a set of face references) marked:
 * such a row that the sizes would remove gets {removed: false, cannot: true}; the others are as they were.
 */
export function cannotRemove(rows,cannot){
 if(!cannot||!cannot.size)return rows;
 return rows.map(r=>r.removed&&r.faces.some(f=>cannot.has(f))?{...r,removed:false,cannot:true}:r);
}

/**
 * The walk of batch 13: a starting margin for an enclosure, offered as a hint in its empty field and never filled in:
 * a quarter of the largest side of the chosen bodies' box (the model reply's measures, in mm), to two significant
 * digits, in the model's unit; null without a measured body. `chosen` is 'all' or a list of body ids.
 */
export function marginHint(reply,chosen,unit='mm'){
 const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];let any=false;
 for(const b of Array.isArray(reply?.bodies)?reply.bodies:[]){
  if(chosen!=='all'&&!(Array.isArray(chosen)&&chosen.includes(b?.body)))continue;
  const box=b?.measure?.bbox;
  if(!Array.isArray(box?.min)||!Array.isArray(box?.max)||![...box.min,...box.max].every(Number.isFinite))continue;
  any=true;for(let i=0;i<3;i++){lo[i]=Math.min(lo[i],box.min[i]);hi[i]=Math.max(hi[i],box.max[i]);}
 }
 if(!any)return null;
 const side=Math.max(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2])/(CAD_UNITS[unit]??1)/4;
 return side>0?Number(side.toPrecision(2)):null;
}

/** The rows of the groups a defeature found: {group, kind, size_mm, faces, kept, keepable (it has a face
 * reference to keep it by), words {en, ko}}, in group order. */
export function groupRows(feature){
 return (Array.isArray(feature?.groups)?feature.groups:[]).map(g=>{
  const [ke,kk]=GROUP_KINDS[g.kind]??[String(g.kind),String(g.kind)],[se,sk]=SIZE_WORDS[g.kind]??['size','크기'];
  const faces=Array.isArray(g.faces)?g.faces:[],refs=faces.filter(f=>typeof f==='string'&&!f.startsWith('?'));
  const size=Number.isFinite(g.size_mm)?fmt(g.size_mm)+' mm':'—';
  return {group:g.group,kind:g.kind,size_mm:g.size_mm,faces,kept:!!g.kept,keepable:refs.length>0,
   words:{en:`${ke} ${g.group+1} · ${se} ${size} · ${faces.length} face${faces.length===1?'':'s'}`,ko:`${kk} ${g.group+1} · ${sk} ${size} · 면 ${faces.length}개`}};
 });
}

/** The keep list after toggling one group: the face references of every kept group, the toggled one in or out. */
export function keepAfterToggle(feature,group,kept){
 const out=new Set();
 for(const g of Array.isArray(feature?.groups)?feature.groups:[]){
  if(g.group===group?!kept:!g.kept)continue;
  for(const f of g.faces??[])if(typeof f==='string'&&!f.startsWith('?'))out.add(f);
 }
 return [...out];
}

/** What a repair did, [{en, ko}]: version 7's repaired keys and section 5.1's patched, collapsed_edges and
 * removed_slivers; one line when it changed nothing. */
export function repairReport(feature){
 if(!feature)return [];
 if(feature.nothing===true)return [{en:'Nothing to repair: the body was closed and valid. The repair is kept and changes nothing, so the model replays the same when the file is fixed.',
  ko:'고칠 것이 없습니다. 바디가 닫혀 있고 유효했습니다. 수리는 남아 있지만 아무것도 바꾸지 않으므로, 파일을 고친 뒤에도 모델이 똑같이 다시 만들어집니다.'}];
 const r=feature.repaired??{},out=repairLines(r);
 // method "apex": the cones' apex rows set onto their apex, nothing else moved (section 5.1, "The apex step")
 if(feature.method==='apex'){const rows=Number.isInteger(r.apex_rows)?r.apex_rows:null,mv=Number.isFinite(r.largest_apex_move_mm)?fmt(r.largest_apex_move_mm):null;
  return [{en:`Cone tips closed${rows!==null?` (${rows} place${rows===1?'':'s'})`:''}: the points at each tip moved exactly onto it${mv!==null?`, by at most ${mv} mm`:''}. Faces, edges and tolerances stay as they were.`,
   ko:`원뿔 끝을 닫았습니다${rows!==null?`(${rows}곳)`:''}: 끝의 점들을 끝에 정확히 옮겼습니다${mv!==null?`(최대 ${mv} mm)`:''}. 면, 모서리, 공차는 그대로입니다.`}];}
 // method "worker": the worker's planar patch and stitch, not the kernel's repair (section 5.1)
 if(feature.method==='worker')out.unshift({en:'Covered by the worker\'s planar patch and stitch',ko:'작업기의 평면 덮기와 꿰매기로 고침'});
 // method "extend": the exact path, the faces beside each gap extended on their own surfaces until they met, nothing
 // excused (section 5.1)
 if(feature.method==='extend')out.unshift({en:'Closed exactly: the faces beside each gap were extended on their own surfaces until they met, and the tolerance did not grow.',
  ko:'정확히 닫았습니다. 틈 옆의 면을 제 곡면 위로 늘려 서로 만나게 했고, 공차는 커지지 않았습니다.'});
 const n=(k,en,ko)=>{if(Number.isFinite(r[k])&&r[k]>0)out.push({en:`${en}: ${r[k]}`,ko:`${ko}: ${r[k]}`});};
 // planar_patches: of the patched holes, how many got a flat face rather than one meeting its neighbours tangent
 if(Number.isFinite(r.patched)&&r.patched>0){const flat=Number.isFinite(r.planar_patches)?r.planar_patches:null;
  out.push({en:`Holes covered with new faces: ${r.patched}${flat!==null?` (${flat} flat)`:''}`,ko:`새 면으로 덮은 구멍: ${r.patched}${flat!==null?`(평면 ${flat})`:''}`});}
 n('collapsed_edges','Short edges collapsed','줄인 짧은 모서리');n('removed_slivers','Sliver faces removed','지운 얇은 면');
 // section 5.1 (Q14, the user's decision): a sewn gap whose tolerance check passed only by the excuse; say how large
 // the tolerance became
 if(feature.tolerance_excused===true)out.push(Number.isFinite(feature.largest_tolerance_mm)
  ?{en:`The tolerance where it was sewn grew to ${fmt(feature.largest_tolerance_mm)} mm.`,ko:`꿰맨 자리의 공차가 ${fmt(feature.largest_tolerance_mm)} mm로 커졌습니다.`}
  :{en:'The tolerance where it was sewn grew beyond the body\'s own.',ko:'꿰맨 자리의 공차가 바디 자체의 공차보다 커졌습니다.'});
 return out.length?out:[{en:'The repair ran; the worker reported no change.',ko:'수리를 했습니다. 작업기는 바뀐 것을 알리지 않았습니다.'}];
}

/**
 * A body's survey (version 16 section 5.2, "The sizes a body has"): the replay reply's `defeature_survey`, read
 * strictly. {body, complete, groups [{group, kind, size_mm, faces}], kinds {kind: {count, smallest_mm, largest_mm}}},
 * or null when the reply holds none or a malformed one.
 */
export function readSurvey(reply){
 const s=reply?.defeature_survey;
 if(!s||typeof s!=='object'||typeof s.body!=='string'||typeof s.complete!=='boolean'||!Array.isArray(s.groups)||!s.kinds||typeof s.kinds!=='object')return null;
 const groups=s.groups.filter(g=>g&&GROUP_KINDS[g.kind]&&Number.isInteger(g.group)&&Number.isFinite(g.size_mm)&&Array.isArray(g.faces));
 if(groups.length!==s.groups.length)return null;
 const kinds={};
 for(const [k,v] of Object.entries(s.kinds)){
  if(!GROUP_KINDS[k]||!Number.isInteger(v?.count)||!Number.isFinite(v.smallest_mm)||!Number.isFinite(v.largest_mm))return null;
  kinds[k]={count:v.count,smallest_mm:v.smallest_mm,largest_mm:v.largest_mm};
 }
 return {body:s.body,complete:s.complete,groups:groups.map(g=>({group:g.group,kind:g.kind,size_mm:g.size_mm,faces:[...g.faces]})),kinds};
}

const SURVEY_SIZE={hole:'holes_mm',fillet:'fillets_mm',chamfer:'chamfers_mm'};
const SIZE_MARK={hole:['⌀ ','⌀ '],fillet:['R ','R '],chamfer:['','']};
/** The size field of the defeature form a survey group's kind is compared with. */
export const surveySizeKey=kind=>SURVEY_SIZE[kind]??null;

/** What a survey found, one line {en, ko}: each kind with its count and the range of its sizes; a body with
 * nothing found says so. */
export function surveySummary(survey){
 const kinds=['hole','fillet','chamfer'].filter(k=>survey.kinds[k]);
 if(!kinds.length)return {en:`No hole, fillet or chamfer was found on ${survey.body}: there is nothing to remove.`,
  ko:`${survey.body}에서 구멍, 필렛, 모따기를 찾지 못했습니다. 지울 것이 없습니다.`};
 const range=k=>{const v=survey.kinds[k],[a,b]=[fmt(v.smallest_mm),fmt(v.largest_mm)];return a===b?`${a} mm`:`${a}–${b} mm`;};
 const en=kinds.map(k=>{const n=survey.kinds[k].count;return `${n} ${n===1?GROUP_KINDS[k][0]:k==='chamfer'?'chamfers':GROUP_KINDS[k][0]+'s'} ${SIZE_MARK[k][0]}${range(k)}${k==='chamfer'?' wide':''}`;});
 const ko=kinds.map(k=>`${GROUP_KINDS[k][1]} ${survey.kinds[k].count}개 ${SIZE_MARK[k][1]}${range(k)}${k==='chamfer'?' 너비':''}`);
 return {en:`${survey.body}: ${en.join(' · ')}.`,ko:`${survey.body}: ${ko.join(' · ')}.`};
}

/**
 * The survey's groups against the form's sizes: each row of groupRows with `removed` (its size is at most the
 * size given for its kind, and the user did not keep it) and `kept` (every face reference of the group is in
 * `keep`). A kind whose size is empty removes nothing.
 */
export function surveyRows(survey,sizes,keep=[]){
 const kept=new Set(keep);
 return groupRows({groups:survey.groups}).map(r=>{
  const limit=sizes?.[SURVEY_SIZE[r.kind]],refs=r.faces.filter(f=>typeof f==='string'&&!f.startsWith('?'));
  const isKept=refs.length>0&&refs.every(f=>kept.has(f));
  return {...r,kept:isKept,removed:positive(limit)&&r.size_mm<=limit&&!isKept};
 });
}

/** A size at least `x` that a user can read: `x` to three significant digits, rounded up. */
function threeDigitsUp(x){
 const unit=10**(Math.floor(Math.log10(x))-2),v=Math.ceil(x/unit-1e-9)*unit;
 return Number(v.toPrecision(3));
}

/**
 * Where the form's sizes remove no group of a survey: the smallest group not kept, with the size that removes it
 * ({row, field, mm}: the field of its kind and its size rounded up to three digits), offered as a click that fills
 * that field; null where a group is removed, or none is left to offer.
 */
export function smallestToOffer(rows){
 if(!rows.length||rows.some(r=>r.removed))return null;
 const open=rows.filter(r=>!r.kept&&Number.isFinite(r.size_mm)&&r.size_mm>0&&SURVEY_SIZE[r.kind]);
 if(!open.length)return null;
 const row=open.reduce((a,b)=>b.size_mm<a.size_mm?b:a);
 return {row,field:SURVEY_SIZE[row.kind],mm:threeDigitsUp(row.size_mm)};
}

/** Whether a preview leaves its body as it was: the same faces, volume and area (within 1e-9). */
export function bodyUnchanged(change){
 const same=([b,a],tol)=>b!==null&&a!==null&&(b===a||Math.abs(a-b)<=tol*Math.max(Math.abs(a),Math.abs(b)));
 return !!change&&same(change.faces,0)&&same(change.volume,1e-9)&&same(change.area,1e-9);
}

/** The display faces (indices of the model reply's display faces) of the rows to remove, for the view to light. */
export function surveyFaces(display,rows){
 const at=new Map();
 (display?.faces??[]).forEach((f,i)=>{for(const n of f?.names??[])if(!at.has(n))at.set(n,i);});
 return [...new Set(rows.filter(r=>r.removed).flatMap(r=>r.faces.map(f=>at.get(f)).filter(i=>i!==undefined)))];
}

/** The keep list after keeping a survey group or letting it go: the group's face references in or out. */
export function surveyKeep(keep,row,kept){
 const out=new Set(keep??[]),refs=row.faces.filter(f=>typeof f==='string'&&!f.startsWith('?'));
 for(const f of refs)kept?out.add(f):out.delete(f);
 return [...out];
}

/** A survey the server or worker refused, in words {en, ko}, or null for a refusal the general words cover. */
export function surveyRefusal(r,doc){
 if(doc?.kind==='assembly')
  return {en:'Removing small features, and finding the holes, fillets and chamfers a body has, work on a part model\'s body, not in an assembly: open the part as its own model, clean it up there, and place that part in the assembly.',
   ko:'작은 형상 지우기와 바디의 구멍, 필렛, 모따기 찾기는 조립체가 아니라 부품 모델의 바디에서 합니다. 부품을 따로 모델로 열어 그곳에서 정리한 뒤, 그 부품을 조립체에 놓으세요.'};
 if(r?.code==='CAD_ID_UNKNOWN'&&r.path==='/defeature_survey')
  return {en:`The model makes no body ${r.params?.body??''} at this point of its history.`,ko:`모델 이력의 이 지점에는 바디 ${r.params?.body??''}가 없습니다.`};
 if(r?.code==='CAD_DEFEATURE'&&r.params?.reason==='kernel')
  return {en:`The CAD kernel cannot read this body's faces for the search: ${r.params?.message??''}`.trim(),ko:`CAD 커널이 찾기를 위해 이 바디의 면을 읽지 못합니다: ${r.params?.message??''}`.trim()};
 return null;
}

const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};

/**
 * The form of the four features. state: kept across renders ({kind, fields}); meshSize(): the mesh size h shown
 * (mm), for the proposed defeature sizes; preview(candidate, label): replays the candidate and shows the preview
 * bar, the only way to add the feature (Apply there). estimate: an open solid's repairable_at_mm, proposed as the gap.
 */
export function mountPrepEditor(host,doc,state,{word,ops,label,preview,meshSize=()=>null,estimate=null,reply=null,survey=null,mark=null}){
 state.kind??='defeature';state.fields??={};
 const F=state.fields,bodies=[...new Set((doc.commands??[]).filter(c=>typeof c.body==='string').map(c=>c.body))];
 const select=(id,options,value,aria)=>{const s=el('select',{id,'aria-label':aria});for(const [v,t] of options)s.add(new Option(t,v));if(options.some(([v])=>v===value))s.value=value;return s;};
 const number=(id,value,aria)=>{const i=el('input',{type:'number',step:'any',min:'0',id,'aria-label':aria});if(Number.isFinite(value))i.value=String(value);return i;};
 const check=(id,value)=>{const i=el('input',{type:'checkbox',id});i.checked=!!value;return i;};
 const labelled=(text,input)=>el('label',{},text+' ',input);
 const box=el('section',{id:'cad-prep-editor'},el('h3',{},word('Clean-up and regions','정리와 영역')));
 const note=el('p',{role:'status',id:'cad-prep-note'});
 const kind=select('cad-prep-kind',Object.entries(PREP_KINDS).map(([k,[en,ko]])=>[k,word(en,ko)]),state.kind,word('Feature','형상'));
 F.body=bodies.includes(F.body)?F.body:bodies[0];
 const body=select('cad-prep-body',bodies.map(b=>[b,b]),F.body,word('Body','바디'));body.translate=false;
 // defeature: sizes proposed from the mesh size until the user edits one
 const proposed=proposedDefeatureSizes(meshSize());
 if(!F.sizesEdited)Object.assign(F,proposed);
 const holes=number('cad-defeature-holes',F.holes_mm,word('Largest hole diameter (mm)','가장 큰 구멍 지름 (mm)'));
 const fillets=number('cad-defeature-fillets',F.fillets_mm,word('Largest fillet radius (mm)','가장 큰 필렛 반지름 (mm)'));
 const chamfers=number('cad-defeature-chamfers',F.chamfers_mm,word('Largest chamfer width (mm)','가장 큰 모따기 너비 (mm)'));
 const hintText=h=>positive(h)?word(`Proposed: ${DEFEATURE_SIZE_FACTOR} × the mesh size ${fmt(h)} mm. The model keeps the sizes you apply, in mm; a later mesh size does not change them. Leave a size empty to skip that kind.`,
  `제안값: 메시 크기 ${fmt(h)} mm의 ${DEFEATURE_SIZE_FACTOR}배. 모델은 적용한 크기를 mm로 지니며, 나중에 메시 크기를 바꿔도 바뀌지 않습니다. 크기를 비우면 그 종류는 건너뜁니다.`)
  :word('Give the sizes in mm; leave one empty to skip that kind.','크기를 mm로 주세요. 비우면 그 종류는 건너뜁니다.');
 const hint=hintText(meshSize());
 const defeature=el('div',{dataset:{kind:'defeature'}},labelled(word('Largest hole diameter (mm)','가장 큰 구멍 지름 (mm)'),holes),' ',
  labelled(word('Largest fillet radius (mm)','가장 큰 필렛 반지름 (mm)'),fillets),' ',labelled(word('Largest chamfer width (mm)','가장 큰 모따기 너비 (mm)'),chamfers),
  el('p',{className:'cad-shape-hint',id:'cad-defeature-hint'},hint));
 // version 16 section 5.2 ("The sizes a body has"): the body's holes, fillets and chamfers, found by a replay that
 // removes nothing; the groups the sizes above would remove are ticked off in the list and lit in the view, and each
 // can be kept. The survey is of the document as it stands (a new defeature goes at its end), so it is dropped when
 // the model or the body changes.
 const surveyKey=()=>JSON.stringify([F.body,doc.commands]);
 if(state.survey&&state.survey.key!==surveyKey())state.survey=null;
 const surveyBox=el('div',{id:'cad-defeature-survey'});
 const surveyButton=el('button',{type:'button',id:'cad-defeature-find'},word('Find holes, fillets and chamfers','구멍, 필렛, 모따기 찾기'));
 // the view's marked faces belong to the face list too: the survey lights its groups and clears only its own light
 const lit=faces=>{if(faces.length){mark?.(faces);state.surveyLit=true;}else if(state.surveyLit){mark?.([]);state.surveyLit=false;}};
 // the list is drawn into a new box and swapped in only when it reads differently: a size field left by a click on Keep
 // fires its change first, and a list drawn again under the pointer would lose that click
 const showSurvey=()=>{
  const out=el('div'),faces=drawSurvey(out);
  // what the list says (each node's own text, data and state); not its markup, which the page's styling adds to, nor
  // the text of a line the Korean page has put in Korean (its data-cad-ko says it)
  const own=x=>x.dataset.cadKo!==undefined?'':[...x.childNodes].filter(c=>c.nodeType===3).map(c=>c.textContent).join('');
  const said=n=>JSON.stringify([...n.querySelectorAll('*')].map(x=>[x.tagName,x.id,{...x.dataset},x.disabled??null,x.checked??null,own(x)]));
  if(said(out)!==said(surveyBox))surveyBox.replaceChildren(...out.childNodes);
  lit(faces);
 };
 const drawSurvey=surveyBox=>{
  const st=state.survey;
  if(state.kind!=='defeature'){return [];}
  if(doc.kind==='assembly'){const p=el('p',{className:'cad-shape-hint',id:'cad-defeature-survey-note'});cadText(p,surveyRefusal(null,doc));surveyBox.append(p);surveyButton.disabled=true;return [];}
  surveyButton.disabled=!survey||!F.body||st?.pending===true;
  if(!st){return [];}
  if(st.pending){surveyBox.append(el('p',{role:'status',id:'cad-defeature-survey-note'},word(`Looking for holes, fillets and chamfers on ${st.body}…`,`${st.body}에서 구멍, 필렛, 모따기를 찾는 중…`)));return [];}
  if(st.refusal){const p=el('p',{role:'status',id:'cad-defeature-survey-note',className:'cad-refusal'});cadText(p,st.refusal);surveyBox.append(p);return [];}
  const found=st.result,summary=el('p',{id:'cad-defeature-survey-summary'});cadText(summary,surveySummary(found));surveyBox.append(summary);
  // section 5.2: a search stopped at a budget lists only what it found so far and is not kept
  if(!found.complete)surveyBox.append(el('p',{className:'muted',id:'cad-defeature-survey-partial'},word('The search stopped at its time limit: the groups below are only those found so far, and this answer is not kept.',
   '검색이 시간 한도에서 멈췄습니다. 아래 묶음은 그때까지 찾은 것뿐이며, 이 답은 보관하지 않습니다.')));
  if(!found.groups.length){return [];}
  // the walk of batch 13: a group a preview found the kernel cannot remove is not counted as removed, and says so
  const rows=cannotRemove(surveyRows(found,{holes_mm:F.holes_mm,fillets_mm:F.fillets_mm,chamfers_mm:F.chamfers_mm},F.keep??[]),state.cannot);
  const removed=rows.filter(r=>r.removed).length;
  surveyBox.append(el('p',{id:'cad-defeature-survey-count'},word(`At these sizes ${removed} of ${rows.length} group${rows.length===1?'':'s'} would be removed (lit in the view). The preview shows what the removal does.`,
   `이 크기로는 묶음 ${rows.length}개 중 ${removed}개를 지웁니다(보기에서 강조). 지운 결과는 미리보기가 보여 줍니다.`)));
  // nothing removed: say so, and offer the smallest group's size as a click that fills its field (never filled itself)
  const offer=smallestToOffer(rows);
  if(!removed){
   const line=el('p',{id:'cad-defeature-nothing'},word('Nothing is removed at these sizes.','이 크기로는 아무것도 지우지 않습니다.'));
   if(offer&&ops){
    const what={hole:['hole diameter','구멍 지름'],fillet:['fillet radius','필렛 반지름'],chamfer:['chamfer width','모따기 너비']}[offer.row.kind];
    const use=el('button',{type:'button',id:'cad-defeature-smallest',dataset:{field:offer.field,mm:String(offer.mm)}},
     word(`Use ${offer.mm} mm, the smallest ${what[0]}`,`가장 작은 ${what[1]} ${offer.mm} mm 쓰기`));
    use.onclick=()=>{const input={holes_mm:holes,fillets_mm:fillets,chamfers_mm:chamfers}[offer.field];input.value=String(offer.mm);
     input.dispatchEvent(new Event('input',{bubbles:true}));input.dispatchEvent(new Event('change',{bubbles:true}));};
    line.append(' ',use);
   }
   surveyBox.append(line);
  }
  const list=el('ul',{id:'cad-defeature-survey-groups','aria-label':word('Holes, fillets and chamfers found','찾은 구멍, 필렛, 모따기')});
  for(const r of rows){
   const keep=el('input',{type:'checkbox',checked:r.kept,disabled:!r.keepable||!ops});keep.dataset.group=String(r.group);
   keep.onchange=()=>{F.keep=surveyKeep(F.keep,r,keep.checked);showSurvey();};
   list.append(el('li',{dataset:{group:String(r.group),kind:r.kind,removed:String(r.removed),kept:String(r.kept)}},
    el('label',{},keep,' ',word('Keep','남기기')),' ',word(r.words.en,r.words.ko),' · ',
    r.removed?el('strong',{},word('removed','지움')):r.cannot?el('span',{className:'cad-refusal',dataset:{cannot:'true'}},word('cannot be removed (the CAD kernel refused it in the preview)','지울 수 없음(미리보기에서 CAD 커널이 거부함)'))
     :el('span',{className:'muted'},r.kept?word('kept','남김'):word('stays (larger than the size)','남음(크기보다 큼)')),
    ...(r.keepable?[]:[' ',el('span',{className:'muted'},word('(no face reference to keep it by)','(남길 면 참조가 없음)'))])));
  }
  surveyBox.append(list);
  return surveyFaces(reply?.display,rows);
 };
 surveyButton.onclick=async()=>{
  read();const body=F.body,key=surveyKey();
  state.survey={key,body,pending:true};showSurvey();
  let answer;
  try{answer=await survey(doc,body);}catch(e){answer={ok:false,code:e.code,path:e.path,params:e.params,refused:e.message};}
  if(state.survey?.key!==key)return;      // the model or the body changed while it ran
  const found=answer?.ok===false?null:readSurvey(answer);
  state.survey=found?{key,body,result:found}:{key,body,refusal:surveyRefusal(answer,doc)??cadRefusal({code:answer?.code,params:answer?.params,path:answer?.path},doc)
   ??{en:answer?.refused??'The survey failed.',ko:answer?.refused??'찾기가 실패했습니다.'}};
  showSurvey();
 };
 defeature.append(el('p',{},surveyButton),surveyBox);
 // repair: the gap proposed from the listing's estimate when there is one
 if(F.gap_mm===undefined&&positive(estimate)&&estimate<=REPAIR_GAP_LIMIT_MM)F.gap_mm=Number(estimate.toPrecision(3));
 const gap=number('cad-repair-gap',F.gap_mm,word('Sewing gap (mm)','꿰매기 틈 (mm)'));
 const patch=check('cad-repair-patch',F.patch_holes),shortEdge=number('cad-repair-short-edge',F.short_edge_mm),sliver=number('cad-repair-sliver',F.sliver_mm);
 const repair=el('div',{dataset:{kind:'repair'}},labelled(word('Sewing gap (mm, at most 1)','꿰매기 틈 (mm, 1 이하)'),gap),' ',labelled(word('Cover missing faces','빠진 면 덮기'),patch),
  el('p',{className:'cad-shape-hint'},positive(estimate)?word(`The file's listing estimates that sewing at about ${fmt(estimate)} mm closes this body; it is an estimate, and the preview shows whether it does.`,
   `파일 목록은 약 ${fmt(estimate)} mm로 꿰매면 이 바디가 닫힐 것으로 추정합니다. 추정값이며, 닫히는지는 미리보기가 보여 줍니다.`)
   :word('Free edges that pair within the gap are sewn; "Cover missing faces" closes a hole no pair explains with a new face.','틈 안에서 짝을 이루는 자유 모서리를 꿰맵니다. "빠진 면 덮기"는 짝이 없는 구멍을 새 면으로 닫습니다.')),
  el('details',{},el('summary',{},word('Short edges and slivers','짧은 모서리와 얇은 면')),labelled(word('Short-edge length (mm)','짧은 모서리 길이 (mm)'),shortEdge),' ',labelled(word('Sliver width (mm)','얇은 면 너비 (mm)'),sliver),
   el('p',{className:'cad-shape-hint'},word('In this version these heal only at the body\'s own tolerance; a larger value is refused.','이 버전에서는 바디 자체의 허용오차 안에서만 고칩니다. 더 큰 값은 거부됩니다.'))));
 // enclosure
 F.shape??='box';F.marginMode??='one';F.axis??='z';F.subtract??=true;F.around??='all';
 const shape=select('cad-enclosure-shape',Object.entries(ENCLOSURE_SHAPES).map(([k,[en,ko]])=>[k,word(en,ko)]),F.shape,word('Shape','모양'));
 const all=check('cad-enclosure-all',F.around==='all');
 const around=el('fieldset',{id:'cad-enclosure-around'},el('legend',{},word('Around','둘러쌀 바디')),labelled(word('All bodies','모든 바디'),all));
 const picks=bodies.map(b=>{const c=check(`cad-enclosure-body-${b}`,F.around!=='all'&&F.around.includes(b));c.dataset.body=b;around.append(el('label',{translate:false},c,' '+b));return c;});
 const u=doc.unit??'mm';
 const one=number('cad-enclosure-margin',F.margin,word(`Margin (${u})`,`여백 (${u})`));
 const mode=select('cad-enclosure-margin-mode',[['one',word('Same on every side','모든 면 같게')],['axes',word('Per side','면마다')]],F.marginMode,word('Margin','여백'));
 const sides=['x','y','z'].flatMap(a=>[0,1].map(i=>{const n=number(`cad-enclosure-margin-${a}-${i}`,F.sides?.[a]?.[i],word(`${a} ${i?'high':'low'} (${u})`,`${a} ${i?'높은 쪽':'낮은 쪽'} (${u})`));n.dataset.axis=a;n.dataset.end=String(i);return n;}));
 const radial=number('cad-enclosure-radial',F.radial,word(`Radial margin (${u})`,`반지름 방향 여백 (${u})`));
 const axialLow=number('cad-enclosure-axial-low',F.axial?.[0]),axialHigh=number('cad-enclosure-axial-high',F.axial?.[1]);
 const axis=select('cad-enclosure-axis',[['x','x'],['y','y'],['z','z']],F.axis,word('Axis','축'));
 const subtract=check('cad-enclosure-subtract',F.subtract);
 const sideRow=el('p',{id:'cad-enclosure-sides'},...sides.flatMap(n=>[labelled(n.getAttribute('aria-label'),n),' ']));
 const cylRow=el('p',{id:'cad-enclosure-cylinder'},labelled(word(`Radial (${u})`,`반지름 방향 (${u})`),radial),' ',labelled(word(`Axial low (${u})`,`축 방향 낮은 쪽 (${u})`),axialLow),' ',
  labelled(word(`Axial high (${u})`,`축 방향 높은 쪽 (${u})`),axialHigh),' ',labelled(word('Axis','축'),axis));
 // the walk of batch 13: the margin started empty with no word of a usual value; a hint from the parts' size, not filled in
 const marginAt=marginHint(reply,F.around,u);
 if(marginAt!==null){one.placeholder=word(`e.g. ${marginAt}`,`예: ${marginAt}`);}
 const marginHintLine=marginAt===null?null:el('p',{className:'cad-shape-hint',id:'cad-enclosure-margin-hint'},
  word(`A quarter of the parts' largest side, about ${marginAt} ${u}, is a common start; type the margin you want.`,`부품의 가장 긴 변의 4분의 1인 약 ${marginAt} ${u}가 흔한 출발점입니다. 원하는 여백을 입력하세요.`));
 const oneRow=el('p',{id:'cad-enclosure-one'},labelled(word(`Margin (${u})`,`여백 (${u})`),one),' ',mode);
 const enclosure=el('div',{dataset:{kind:'enclosure'}},labelled(word('Shape','모양'),shape),around,oneRow,...(marginHintLine?[marginHintLine]:[]),sideRow,cylRow,labelled(word('Leave out the enclosed bodies','둘러싼 바디는 빼기'),subtract),
  el('p',{className:'cad-shape-hint'},word('A new body around the chosen bodies\' bounding box, for the air or fluid beside the parts; the margin is added beyond the box on each side.',
   '고른 바디의 외곽 상자를 둘러싸는 새 바디로, 부품 옆의 공기나 유체를 위한 것입니다. 여백은 상자 바깥 각 면에 더합니다.')));
 // cavity
 F.from=bodies.includes(F.from)?F.from:bodies[0];
 const from=select('cad-cavity-from',bodies.map(b=>[b,b]),F.from,word('Hollow body','속이 빈 바디'));from.translate=false;
 const voidN=number('cad-cavity-void',F.voidNumber??1,word('Void number','빈 공간 번호'));voidN.step='1';voidN.min='1';
 // section 6.2: the hollow body's number of voids, from the model reply
 const voids=el('span',{id:'cad-cavity-voids',className:'muted'});
 const showVoids=()=>{const n=voidCount(reply,from.value);if(n!==null&&n>0)voidN.max=String(n);else voidN.removeAttribute('max');
  voids.textContent=n===null?'':n===0?word(`${from.value} has no void.`,`${from.value}에는 빈 공간이 없습니다.`):word(`of ${n}`,`(${n}개 중)`);};
 showVoids();from.addEventListener('change',showVoids);
 const cavity=el('div',{dataset:{kind:'cavity'}},labelled(word('Hollow body','속이 빈 바디'),from),' ',labelled(word('Void number (from 1)','빈 공간 번호 (1부터)'),voidN),' ',voids,
  el('p',{className:'cad-shape-hint'},word('A new body filling a void inside the hollow body; that body is unchanged.','속이 빈 바디 안의 빈 공간을 채우는 새 바디입니다. 원래 바디는 바뀌지 않습니다.')));
 const bodyRow=el('p',{},labelled(word('Body','바디'),body));
 const read=()=>{
  state.kind=kind.value;F.body=body.value;
  const v=i=>i.value===''?null:i.valueAsNumber;
  const sizes={holes_mm:v(holes),fillets_mm:v(fillets),chamfers_mm:v(chamfers)};
  if(['holes_mm','fillets_mm','chamfers_mm'].some(k=>sizes[k]!==F[k]))F.sizesEdited=true;
  Object.assign(F,sizes,{gap_mm:v(gap),patch_holes:patch.checked,short_edge_mm:v(shortEdge),sliver_mm:v(sliver),shape:shape.value,marginMode:mode.value,margin:v(one),
   sides:Object.fromEntries(['x','y','z'].map(a=>[a,[0,1].map(i=>v(sides.find(n=>n.dataset.axis===a&&n.dataset.end===String(i))))])),
   radial:v(radial),axial:[v(axialLow),v(axialHigh)],axis:axis.value,subtract:subtract.checked,
   around:all.checked?'all':picks.filter(c=>c.checked).map(c=>c.dataset.body),from:from.value,voidNumber:v(voidN)});
 };
 const sync=()=>{
  for(const part of [defeature,repair,enclosure,cavity])part.hidden=part.dataset.kind!==kind.value;
  bodyRow.hidden=kind.value==='enclosure'||kind.value==='cavity';
  const s=shape.value;oneRow.hidden=s==='cylinder';mode.hidden=s!=='box';
  sideRow.hidden=!(s==='box'&&mode.value==='axes');one.closest('label').hidden=s==='box'&&mode.value==='axes';cylRow.hidden=s!=='cylinder';
  for(const c of picks)c.disabled=all.checked;
 };
 const changed=()=>{const was=F.body;read();if(F.body!==was)F.keep=[];sync();note.textContent='';note.removeAttribute('data-cad-ko');
  if(state.survey&&state.survey.key!==surveyKey())state.survey=null;showSurvey();};
 const inputs=[kind,body,holes,fillets,chamfers,gap,patch,shortEdge,sliver,shape,all,...picks,one,mode,...sides,radial,axialLow,axialHigh,axis,subtract,from,voidN];
 for(const i of inputs)i.addEventListener('change',changed);
 // the groups a size removes follow the size as it is typed
 for(const i of [holes,fillets,chamfers])i.addEventListener('input',()=>{read();showSurvey();});
 const build=()=>{
  read();
  const k=state.kind;
  if(k==='defeature')return defeatureSpec({body:F.body,holes_mm:F.holes_mm,fillets_mm:F.fillets_mm,chamfers_mm:F.chamfers_mm,keep:F.keep??[]});
  if(k==='repair')return repairSpec({body:F.body,gap_mm:F.gap_mm,patch_holes:F.patch_holes,short_edge_mm:F.short_edge_mm,sliver_mm:F.sliver_mm});
  if(k==='cavity')return cavitySpec({from:F.from,voidNumber:F.voidNumber});
  const margin=F.shape==='cylinder'?{radial:F.radial,axial:F.axial}:F.shape==='box'&&F.marginMode==='axes'?F.sides:F.margin;
  return enclosureSpec({shape:F.shape,around:F.around,margin,axis:F.axis,subtract:F.subtract});
 };
 const go=el('button',{type:'button',id:'cad-prep-preview'},word('Preview','미리보기'));
 go.onclick=()=>{
  let spec,candidate;
  try{spec=build();candidate=ops.addFeature(doc,spec);}
  catch(e){cadText(note,e.words??{en:e.message,ko:e.message});return;}
  preview(candidate,label(spec.op));
 };
 box.append(el('p',{},labelled(word('Feature','형상'),kind)),bodyRow,defeature,repair,enclosure,cavity,
  el('p',{},go),el('p',{className:'cad-shape-hint'},word('The feature is added only from its preview, with Apply.','형상은 미리보기에서 적용을 눌러야만 더해집니다.')),note);
 sync();showSurvey();
 if(!ops)for(const c of box.querySelectorAll('button,input,select'))c.disabled=true;
 host.append(box);
 // stage 8 (the structural walk): a mesh size set later changes the proposed sizes (until the user gives one) and
 // the hint in place, so the panel is not drawn again under a click (Estimate size, Run study)
 const followMeshSize=h=>{
  if(!F.sizesEdited){Object.assign(F,proposedDefeatureSizes(h));
   for(const [input,k] of [[holes,'holes_mm'],[fillets,'fillets_mm'],[chamfers,'chamfers_mm']])input.value=Number.isFinite(F[k])?String(F[k]):'';}
  const shown=box.querySelector('#cad-defeature-hint');if(shown)shown.textContent=hintText(h);
 };
 return {box,followMeshSize};
}

/**
 * The keep list that lets a refused defeature preview through in one step (version 16 section 5.2), {keep, rows} or
 * null: when the kernel refused it for groups it cannot remove (`kernel` with `failed`), its search was complete and
 * every such group has a face reference to keep it by, the defeature's keep list with those groups added. Otherwise
 * null, and the refusal is shown with its button as before.
 */
export function oneStepKeep(preview){
 const r=preview?.refusal,cmd=changedPrep(preview?.base,preview?.doc);
 if(!r||r.code!=='CAD_DEFEATURE'||r.params?.reason!=='kernel'||cmd?.op!=='defeature')return null;
 const f=failedGroups(r.params);
 if(!f.rows.length||f.unkeepable||!f.complete)return null;
 return {keep:[...new Set([...(cmd.keep??[]),...f.refs])],rows:f.rows};
}
/** Under a defeature preview made in one step: the groups the kernel could not remove, kept, as a node, or null. */
export function keptGroupsNote(preview,word,{unchanged=false}={}){
 const rows=preview?.kept;
 if(!Array.isArray(rows)||!rows.length||!preview.reply)return null;
 const n=rows.length,node=el('div',{id:'cad-prep-kept-failed'});
 // the walk of batch 13: with nothing removed there is nothing to apply, so the words say only what the kernel could not do
 node.append(el('p',{},unchanged
  ?word(`The CAD kernel cannot remove ${n===1?'the group':`the ${n} groups`} of these sizes, so nothing changes:`,`CAD 커널이 이 크기의 묶음 ${n}개를 지울 수 없어 아무것도 바뀌지 않습니다:`)
  :word(`The CAD kernel cannot remove ${n} group${n===1?'':'s'}, so this preview keeps ${n===1?'it':'them'}; Apply records the clean-up with ${n===1?'it':'them'} kept.`,
  `CAD 커널이 지울 수 없는 묶음 ${n}개를 이 미리보기는 남깁니다. 적용하면 그 묶음을 남긴 채 정리를 기록합니다.`)));
 const list=el('ul',{'aria-label':word('Groups kept because they cannot be removed','지울 수 없어 남긴 묶음')});
 for(const g of rows)list.append(el('li',{dataset:{group:String(g.group)}},word(g.words.en,g.words.ko)));
 node.append(list);
 return node;
}
/**
 * Beside a defeature preview the kernel refused (`kernel` with `failed`): the groups it cannot remove, and a button that
 * keeps them (their face references added to `keep`) and previews again (onKeep). Returns a node or null.
 */
export function failedGroupsDetails(preview,word,{onKeep=null}={}){
 const r=preview?.refusal,cmd=changedPrep(preview?.base,preview?.doc);
 if(!r||r.code!=='CAD_DEFEATURE'||r.params?.reason!=='kernel'||cmd?.op!=='defeature')return null;
 const f=failedGroups(r.params);
 if(!f.rows.length)return null;
 const node=el('div',{id:'cad-prep-failed'});
 const list=el('ul',{'aria-label':word('Groups that cannot be removed','지울 수 없는 묶음')});
 for(const g of f.rows)list.append(el('li',{dataset:{group:String(g.group)}},word(g.words.en,g.words.ko),
  ...(g.keepable?[]:[' ',el('span',{className:'muted'},word('(no face reference: it cannot be kept; use a smaller size)','(면 참조가 없어 남길 수 없음. 크기를 줄이세요)'))])));
 node.append(list);
 if(!f.complete)node.append(el('p',{className:'muted'},word('The search stopped at its time limit, so more groups may fail; this answer is not kept.','검색이 시간 한도에서 멈춰 더 많은 묶음이 실패할 수 있습니다. 이 답은 보관하지 않습니다.')));
 const n=f.rows.length-f.unkeepable;
 if(n&&onKeep){
  const keep=el('button',{type:'button',id:'cad-prep-keep-failed'},word(`Keep the ${n} group${n===1?'':'s'} that cannot be removed, and preview again`,`지울 수 없는 묶음 ${n}개를 남기고 다시 미리보기`));
  keep.onclick=()=>onKeep([...new Set([...(cmd.keep??[]),...f.refs])]);
  node.append(keep);
 }
 return node;
}

/**
 * One measure before and after, as the preview bar writes it: "b → a unit" with 4 significant digits; when the two
 * read the same at 4 digits but differ, as many digits as tell them apart (at most 12) and the relative change, so a
 * small removal does not read as no change ("14638600 → 14638500 mm³ (−0.00075 %)"). A missing side is "?".
 */
export function measurePair([b,a],unit){
 if(b===null&&a===null)return null;
 if(b===null)return `${fmt(a)}${unit}`;
 if(a===null)return `${fmt(b)}${unit} → ?`;
 if(fmt(b)!==fmt(a)||b===a)return `${fmt(b)} → ${fmt(a)}${unit}`;
 let d=5;while(d<12&&Number(b.toPrecision(d))===Number(a.toPrecision(d)))d++;
 const at=x=>String(Number(x.toPrecision(d))),rel=b!==0?(a-b)/Math.abs(b)*100:null;
 return `${at(b)} → ${at(a)}${unit}${rel!==null?` (${rel<0?'−':'+'}${String(Number(Math.abs(rel).toPrecision(2)))} %)`:''}`;
}

/**
 * What the preview bar shows for a clean-up or region feature: the body's measures before and after, a defeature's
 * groups with a Keep box each (onKeep(keep) previews again with the new keep list), a repair's report, and a
 * confirmation box when the change is large (onConfirm(checked)). Returns {node, needsConfirm}.
 */
export function prepPreviewDetails(preview,reply,word,{onKeep=null,onConfirm=null}={}){
 const cmd=changedPrep(preview.base,preview.doc);
 if(!cmd||!preview.reply)return {node:null,needsConfirm:false};
 // a region feature makes a new body, which has no measures before
 const target=cmd.body,made=cmd.op==='cavity'||cmd.op==='enclosure';
 const change=bodyChange(made?null:reply,preview.reply,target);
 const feature=featureReply(preview.reply,cmd.id);
 const node=el('div',{id:'cad-prep-preview',dataset:{op:cmd.op}});
 const pair=measurePair;
 const rows=[[word('Volume','부피'),pair(change.volume,' mm³')],[word('Area','넓이'),pair(change.area,' mm²')],[word('Faces','면'),pair(change.faces,'')]].filter(([,t])=>t);
 if(rows.length)node.append(el('p',{id:'cad-prep-measures'},el('span',{translate:false},target??''),' · ',rows.map(([k,t])=>`${k} ${t}`).join(' · ')));
 if(cmd.op==='defeature'){
  const groups=groupRows(feature);
  const list=el('ul',{id:'cad-prep-groups','aria-label':word('Groups found','찾은 묶음')});
  for(const g of groups){
   const keep=el('input',{type:'checkbox',checked:g.kept,disabled:!g.keepable||!onKeep});keep.dataset.group=String(g.group);
   keep.onchange=()=>onKeep?.(keepAfterToggle(feature,g.group,keep.checked));
   list.append(el('li',{dataset:{group:String(g.group),kept:String(g.kept)}},el('label',{},keep,' ',word('Keep','남기기')),' ',word(g.words.en,g.words.ko),
    ...(g.keepable?[]:[' ',el('span',{className:'muted'},word('(no face reference to keep it by)','(남길 면 참조가 없음)'))])));
  }
  const removed=groups.filter(g=>!g.kept).length;
  // a removal that leaves the body as it was records nothing worth applying: Apply is off and the bar says why
  if(bodyUnchanged(change))node.append(el('p',{id:'cad-prep-unchanged'},word('Nothing is removed at these sizes: the body is unchanged, so there is nothing to apply.',
   '이 크기로는 아무것도 지우지 않습니다. 바디가 그대로이므로 적용할 것이 없습니다.')));
  node.append(el('p',{id:'cad-prep-groups-summary'},groups.length?word(`${groups.length} group${groups.length===1?'':'s'} found · ${removed} removed · ${groups.length-removed} kept`,`찾은 묶음 ${groups.length}개 · 지움 ${removed}개 · 남김 ${groups.length-removed}개`)
   :word('No hole, fillet or chamfer of these sizes was found; the feature changes nothing.','이 크기의 구멍, 필렛, 모따기를 찾지 못했습니다. 형상은 아무것도 바꾸지 않습니다.')));
  if(groups.length)node.append(list);
 }
 if(cmd.op==='repair'){const ul=el('ul',{id:'cad-prep-repair'});for(const l of repairReport(feature)){const li=el('li');cadText(li,l);ul.append(li);}if(ul.children.length)node.append(ul);}
 const needsConfirm=needsConfirmation(change,feature);
 if(needsConfirm){
  const box=el('input',{type:'checkbox',id:'cad-prep-confirm',checked:!!preview.confirmed});box.onchange=()=>onConfirm?.(box.checked);
  const pct=change.change>0?` (${fmt(change.change*100)} %)`:'';
  node.append(el('p',{className:'cad-prep-confirm'},el('label',{},box,' ',word(`I have checked this change${pct}; apply it.`,`이 변화${pct}를 확인했습니다. 적용합니다.`))));
 }
 return {node,needsConfirm,unchanged:cmd.op==='defeature'&&bodyUnchanged(change)};
}
