// Stage 14 (cad_document_v16.md section 9): a change refused CAD_REF_UNRESOLVED because it removes faces that
// conditions use. The refusal names each condition and its faces that are gone; Studio offers to select them on the
// model as it is, or to take them out of their conditions and apply the change, as one history entry.
import {unresolvedConditions} from './workspace-cad-ko.mjs';
import {cadLabel} from './workspace-cad-history.mjs';
import {validateCadDocument} from './workspace-cad-schema.mjs';

// conditions whose value is a total over their faces: taking faces out puts the whole total on the rest
const TOTAL_KINDS=new Set(['force']);

/** The conditions of a refusal ({code, params, path}) whose faces a change removes, or null when it is not one. */
export function unresolvedOf(refusal,doc){
 if(refusal?.code!=='CAD_REF_UNRESOLVED'||refusal.path)return null;
 return unresolvedConditions(refusal.params,doc);
}

/** Every face of the list, once, in order. */
export const unresolvedFaces=list=>[...new Set(list.flatMap(c=>c.faces))];

/**
 * `doc` (the refused change's document) with the listed faces taken out of their conditions. Returns {doc} or
 * {empty: [ids]}, the conditions that would be left without a face (nothing is taken out then).
 */
export function takeOutUnresolved(doc,list){
 const drop=new Map(list.map(c=>[c.id,new Set(c.faces)]));
 const empty=[];
 const conditions=(doc.conditions??[]).map(c=>{
  const gone=drop.get(c.id);if(!gone)return c;
  const rest=c.faces.filter(f=>!gone.has(f));
  if(!rest.length)empty.push(c.id);
  return {...c,faces:rest};
 });
 if(empty.length)return {empty};
 return {doc:validateCadDocument({...doc,conditions})};
}

/** The history label of a change applied with the faces taken out. */
export function takeOutLabel(label,n){
 const en=label?.en??'Change',ko=label?.ko??'변경';
 return cadLabel(`${en}, taking ${n} ${n===1?'face':'faces'} out of conditions`,`${ko}, 조건에서 면 ${n}개 빼기`);
}

/** The notes under the refusal: conditions that would be left empty, forces whose total moves to fewer faces. */
export function unresolvedNotes(list,doc){
 const byId=new Map((doc.conditions??[]).map(c=>[c.id,c]));
 const empty=list.filter(c=>byId.get(c.id)&&byId.get(c.id).faces.every(f=>c.faces.includes(f))).map(c=>c.id);
 const notes=[];
 if(empty.length)notes.push({key:'empty',en:`They cannot be taken out: ${empty.join(', ')} would have no face left. Delete ${empty.length===1?'it':'them'} or give ${empty.length===1?'it':'them'} other faces first, or change the edit so that the faces stay.`,
  ko:`면을 뺄 수 없습니다: ${empty.join(', ')}에 남는 면이 없게 됩니다. 먼저 지우거나 다른 면을 주거나, 면이 남도록 편집을 바꾸세요.`});
 for(const c of list){
  const cond=byId.get(c.id);if(!cond||!TOTAL_KINDS.has(cond.kind)||empty.includes(c.id))continue;
  const left=cond.faces.length-c.faces.length;
  notes.push({key:'total',id:c.id,en:`${c.id} is a force, a total over its faces: taken out, its whole total falls on its remaining ${left} ${left===1?'face':'faces'}.`,
   ko:`${c.id}은(는) 면 전체에 걸리는 합력이므로, 면을 빼면 그 합력 전부가 남은 면 ${left}개에 걸립니다.`});
 }
 return {notes,empty};
}

/**
 * The buttons and notes under a refusal that removes conditions' faces: "Select these faces" (on the model as it is)
 * and "Take them out of the conditions and apply" (one history entry), the second disabled when a condition would be
 * left empty. options: word, select(faces), apply(next, label), label (the refused change's label).
 */
export function unresolvedActions(list,candidate,{word,select,apply,label}){
 const box=document.createElement('div');box.id='cad-unresolved-conditions';box.setAttribute('role','group');
 const faces=unresolvedFaces(list),{notes,empty}=unresolvedNotes(list,candidate);
 for(const n of notes){const p=document.createElement('p');p.className=`cad-unresolved-${n.key}`;p.textContent=n.en;p.setAttribute('data-cad-ko',n.ko);box.append(p);}
 const pick=document.createElement('button');pick.type='button';pick.id='cad-unresolved-select';
 pick.textContent=word('Select these faces','이 면들 고르기');pick.onclick=()=>select(faces);
 const out=document.createElement('button');out.type='button';out.id='cad-unresolved-apply';
 out.textContent=word('Take them out of the conditions and apply','조건에서 빼고 적용');out.disabled=empty.length>0;
 out.onclick=()=>{const r=takeOutUnresolved(candidate,list);if(r.doc)apply(r.doc,takeOutLabel(label,faces.length));};
 box.append(pick,' ',out);
 return box;
}
