// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A mesh size on the faces at a largest stress in a nearly flat element (cad_document_v16.md section 22.4): the record
// names the faces near that element (flat_maxima.bodies.<b>.faces, the first `touched` of them its own) and the
// element's shortest and longest edges. The button counts the tetrahedra with the shortest edge's size on the faces it
// touches, and with half the longest edge where that
// count passes the run's limit or is stopped; it offers a size only where a count stays within the limit, and setting it
// is one mesh_size condition in one Undo step. Nothing is meshed or run by itself, and no word says that the new largest
// value will be right or that the note will go: on one part tried it was still there after the second size.

import {CAD_UNITS} from './workspace-cad-schema.mjs';
import {applyCondition,removeConditionFaces,cadResolvedMeshSettings} from './workspace-cad-physics.mjs';
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {cadLabel} from './workspace-cad-history.mjs';

/** The faces a size goes on: the one place this is chosen. Those the element touches itself, the first `touched` of
 * the faces the record names: on three parts tried they gave the same outcome as all the named faces with fewer
 * elements, and on one the run then finished within the mesher's time where with all of them it did not. Where
 * `touched` is missing or 0, all the named faces. */
export const flatSizeFaces=entry=>Number.isSafeInteger(entry.touched)&&entry.touched>0?entry.faces.slice(0,entry.touched):entry.faces;

/** x rounded down to two significant digits (0.3254 → 0.32, 1.347 → 1.3), or null. */
export function floorTwo(x){
 if(!(Number.isFinite(x)&&x>0))return null;
 const p=10**(Math.floor(Math.log10(x))-1);
 // a value already of two digits stays (1e-9 against the binary error of x/p)
 return Number((Math.floor(x/p+1e-9)*p).toPrecision(2));
}

const mmOf=(size,unit)=>size*(CAD_UNITS[unit]??1);
const sizeIn=(mm,unit)=>Number((mm/(CAD_UNITS[unit]??1)).toPrecision(12));
const mm=x=>String(Number(Number(x).toPrecision(6)));
const n=x=>Number(x).toLocaleString('en-US',{maximumFractionDigits:0}),nk=x=>Number(x).toLocaleString('ko-KR',{maximumFractionDigits:0});

/** The face mesh sizes the document gives the faces, in mm: Map face → size. */
function faceSizes(doc,faces){
 const out=new Map();
 for(const c of doc.conditions??[])if(c.kind==='mesh_size')for(const f of c.faces??[])if(faces.includes(f))out.set(f,mmOf(c.size,doc.unit));
 return out;
}

/**
 * What the button offers for each body of a structural record's flat_maxima on the document: [{body, faces, sizes,
 * kept, larger}], sizes the sizes to count in mm in order (the shortest edge, then half the longest where that is
 * larger), each to two significant digits rounded down. A body whose entry names no face, or a record from before
 * `faces`, is left out; so is an assembly's, whose faces belong to its part definitions. `kept` is the largest size
 * the faces already have when every one of them has one no larger than the first size (then there is no button), and
 * `larger` how many of them have a larger size, which the size replaces.
 */
export function flatSizeOffers(record,doc){
 const bodies=record?.flat_maxima?.bodies;
 if(!bodies||typeof bodies!=='object'||doc?.kind==='assembly')return [];
 const out=[];
 for(const [body,entry] of Object.entries(bodies)){
  if(!Array.isArray(entry?.faces)||!entry.faces.length)continue;
  const faces=flatSizeFaces(entry),first=floorTwo(entry.shortest_edge_mm),second=floorTwo(entry.longest_edge_mm/2);
  if(first===null)continue;
  const sizes=second!==null&&second>first?[first,second]:[first];
  const have=faceSizes(doc,faces);
  const all=faces.every(f=>have.has(f)&&have.get(f)<=first+1e-12);
  out.push({body,faces,sizes,kept:all?Math.max(...faces.map(f=>have.get(f))):null,larger:faces.filter(f=>have.has(f)&&have.get(f)>first+1e-12).length});
 }
 return out;
}

/** The document with `sizeMm` on the faces that have no mesh size or a larger one; faces with a smaller size keep it.
 * One document, so one Undo step. */
export const flatSizeTaken=(doc,faces,sizeMm)=>{const have=faceSizes(doc,faces);return faces.filter(f=>!have.has(f)||have.get(f)>sizeMm+1e-12);};
export function withFlatSize(doc,faces,sizeMm){
 const take=flatSizeTaken(doc,faces,sizeMm);
 if(!take.length)return doc;
 return applyCondition(removeConditionFaces(doc,take,'mesh_size'),take,'mesh_size',{size:sizeIn(sizeMm,doc.unit)});
}

/** The limit a count is held to for this record's study: a run with a structure takes structure_limit (version 16
 * section 24), else the count's own limit. */
export const countLimit=reply=>Number.isFinite(reply?.structure_limit)&&reply.structure_limit>0?reply.structure_limit:reply?.limit;
/** Whether a count reply stays within the limit: a whole count at most the limit. */
export const countFits=reply=>!!reply?.ok&&reply.whole!==false&&Number.isFinite(reply.estimate)&&reply.estimate<=countLimit(reply);

/** The words of the button and its lines, {en, ko}. */
export const flatSizeText={
 count:(size,k)=>({en:`Count the tetrahedra with ${mm(size)} mm on the ${k===1?'face':`${k} faces`} at this place`,
  ko:`이 자리의 ${k===1?'면':`면 ${k}개`}에 ${mm(size)} mm를 주고 사면체 세기`}),
 offer:(size,k,estimate,limit,larger)=>({en:`With ${mm(size)} mm on ${k===1?'this face':`these ${k} faces`} the mesh counts about ${n(estimate)} tetrahedra (limit ${n(limit)}).${larger?` The size replaces a larger one on ${larger===1?'1 face':`${larger} faces`}.`:''}`,
  ko:`${k===1?'이 면':`이 면 ${k}개`}에 ${mm(size)} mm를 주면 사면체를 약 ${nk(estimate)}개로 셉니다(한도 ${nk(limit)}개).${larger?` 면 ${larger}개의 더 큰 크기를 바꿉니다.`:''}`}),
 set:(size,k)=>({en:`Set ${mm(size)} mm on ${k===1?'this face':`these ${k} faces`}`,ko:`${k===1?'이 면':`이 면 ${k}개`}에 ${mm(size)} mm 설정`}),
 // one face cannot be narrowed to fewer faces: there the run's own size is what lowers the count
 over:(sizes,limit,k=2)=>({en:`${sizes.length>1?`At ${mm(sizes[0])} mm and at ${mm(sizes[1])} mm`:`At ${mm(sizes[0])} mm`} on ${k===1?'this face':'these faces'} the count passes the limit of ${n(limit)}: no size is set. ${k===1?'A larger mesh size for the run lowers the count.':'A finer size on fewer faces, set in Conditions, may fit.'}`,
  ko:`${k===1?'이 면에':'이 면들에'} ${sizes.length>1?`${mm(sizes[0])} mm와 ${mm(sizes[1])} mm 모두`:`${mm(sizes[0])} mm`}에서 셈이 한도 ${nk(limit)}개를 넘습니다: 크기를 설정하지 않았습니다. ${k===1?'실행의 메시 크기를 키우면 셈이 줄어듭니다.':'더 적은 면에 더 작은 크기를 조건에서 주면 맞을 수 있습니다.'}`}),
 stopped:s=>({en:`The count was stopped after ${Math.round(s)} s: no size is set.`,ko:`셈을 ${Math.round(s)}초 뒤에 멈췄습니다: 크기를 설정하지 않았습니다.`}),
 kept:(size,k)=>({en:`${k===1?'This face already has':`These ${k} faces already have`} a mesh size of ${mm(size)} mm, no larger than the one offered, and the nearly flat element is there anyway.`,
  ko:`${k===1?'이 면에는':`이 면 ${k}개에는`} 이미 ${mm(size)} mm 이하의 메시 크기가 있는데도 거의 납작한 요소가 그 자리에 있습니다.`}),
 done:(size,k)=>({en:`Set ${mm(size)} mm on ${k===1?'1 face':`${k} faces`}. Mesh and run again to see whether the largest stress still sits in a nearly flat element. The new largest value may be higher or lower than this one, and need not be the right value either.`,
  ko:`면 ${k}개에 ${mm(size)} mm를 설정했습니다. 최대 응력이 아직 거의 납작한 요소에 있는지 메시를 만들고 다시 실행해 보세요. 새 최댓값은 이 값보다 클 수도 작을 수도 있으며, 그 값도 옳은 값이라는 보장은 없습니다.`}),
 label:(size,k)=>cadLabel(`Mesh size ${mm(size)} mm on ${k===1?'1 face':`${k} faces`} at a nearly flat element`,`거의 납작한 요소 자리의 면 ${k}개에 메시 크기 ${mm(size)} mm`),
};

/** The structure's mesh settings of the run, as its study resolves them: {h_mm, curve_tolerance_mm?}. */
function runSettings(doc,record){
 let parts=[];try{parts=cadResolvedMeshSettings(doc,record.study??null,record.settings??{});}catch{parts=[];}
 const p=parts.find(x=>x.part==='structure')??parts[0]??record.settings??{};
 return {h_mm:p.h_mm,...(Number.isFinite(p.curve_tolerance_mm)&&p.curve_tolerance_mm>0?{curve_tolerance_mm:p.curve_tolerance_mm}:{})};
}

/**
 * The button under the note of a largest stress in a nearly flat element. `count(body)` posts a count (the page's
 * request, whose status bar has Stop); `apply(doc, label)` makes the change one Undo step; `current` whether the record
 * is a run of the model as it is (otherwise only a size already set here is said). `state` keeps each body's step
 * across renders: {phase: 'idle'|'counting'|'offer'|'over'|'stopped'|'error'|'done', ...}.
 */
export function mountFlatSize(host,record,doc,{word,count,apply,state,render=()=>{},current=true}){
 const el=(tag,props={},...children)=>{const x=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(x.dataset,v);else x[k]=v;}x.append(...children);return x;};
 const say=(t,cls)=>{const q=el('p',{className:`cad-flat-size-line ${cls}`});cadText(q,t);return q;};
 for(const o of flatSizeOffers(record,doc)){
  const key=`${record.run??'run'}/${o.body}`;
  // a size set here and undone: once the changed model was drawn (seen), a run of the model as it is again gets its
  // button back; a draw before the change lands, still of the old model, keeps the step
  if(state[key]?.phase==='done'&&current&&state[key].seen)state[key]={phase:'idle'};
  const s=state[key]??={phase:'idle'};
  const box=el('div',{className:'cad-flat-size',dataset:{body:o.body,phase:s.phase}});
  if(s.phase==='done'){if(!current)s.seen=true;box.append(say(flatSizeText.done(s.size,s.faces),'done'));host.append(box);continue;}
  if(!current){if(s.phase!=='idle')state[key]={phase:'idle'};continue;}
  const k=o.faces.length;
  if(o.kept!==null){box.append(say(flatSizeText.kept(o.kept,k),'kept'));host.append(box);continue;}
  if(s.phase==='offer'){
   box.append(say(flatSizeText.offer(s.size,k,s.estimate,s.limit,o.larger),'offer'));
   const b=el('button',{type:'button',className:'cad-flat-size-set'},word(flatSizeText.set(s.size,k).en,flatSizeText.set(s.size,k).ko));
   b.onclick=()=>{let next;try{next=withFlatSize(doc,o.faces,s.size);}catch(e){state[key]={phase:'error',text:cadRefusal({code:e.code,params:e.params,path:e.path},doc)??{en:e.message,ko:e.message}};render();return;}
    state[key]={phase:'done',size:s.size,faces:flatSizeTaken(doc,o.faces,s.size).length};
    // apply draws the panel again on the changed model; a render here would draw the old one, still current
    apply(next,flatSizeText.label(s.size,k));};
   box.append(b);host.append(box);continue;
  }
  if(s.phase==='over')box.append(say(flatSizeText.over(s.sizes,s.limit,k),'over'));
  if(s.phase==='stopped')box.append(say(flatSizeText.stopped(s.seconds),'stopped'));
  if(s.phase==='error')box.append(say(s.text,'error'));
  const b=el('button',{type:'button',className:'cad-flat-size-count',disabled:s.phase==='counting'},
   s.phase==='counting'?word('Counting…','세는 중…'):word(flatSizeText.count(o.sizes[0],k).en,flatSizeText.count(o.sizes[0],k).ko));
  b.onclick=async()=>{
   state[key]={phase:'counting'};render();
   const settings=runSettings(doc,record);let limit=null;const counted=[];
   for(const [i,size] of o.sizes.entries()){
    const t0=Date.now();
    let reply;
    try{reply=await count({doc:withFlatSize(doc,o.faces,size),...settings});}
    catch(e){
     if(e?.code==='CAD_CANCELLED'){if(i<o.sizes.length-1)continue;state[key]={phase:'stopped',seconds:(Date.now()-t0)/1000};render();return;}
     state[key]={phase:'error',text:e?.code?cadRefusal({code:e.code,params:e.params},doc)??{en:e.message,ko:e.message}:{en:String(e?.message??e),ko:String(e?.message??e)}};render();return;
    }
    if(countFits(reply)){state[key]={phase:'offer',size,estimate:reply.estimate,limit:countLimit(reply)};render();return;}
    if(!reply?.ok){state[key]={phase:'error',text:reply?.code?cadRefusal({code:reply.code,params:reply.params},doc)??{en:'Counting failed.',ko:'세지 못했습니다.'}:{en:'Counting failed.',ko:'세지 못했습니다.'}};render();return;}
    limit=countLimit(reply);counted.push(size);
   }
   state[key]=counted.length?{phase:'over',sizes:counted,limit}:{phase:'stopped',seconds:0};render();
  };
  box.append(b);host.append(box);
 }
}
