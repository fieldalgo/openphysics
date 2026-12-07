// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Version 3 condition semantics on version 4 documents, through the per-face items of
// workspace-cad-schema.mjs, until the version 4 transfer rule replaces them.
import {allocateIds,conditionItems,withConditionItems} from './workspace-cad-schema.mjs';
export function withTemperatures(doc,assigned,pending=conditionItems(doc).pending){
 return withConditionItems(doc,assigned,pending);
}

/** Operation history supplies the complete parent and child sets, including unassigned parents. */
export function transferTemperatures(before,after,changes){
 const successors=new Map(),parents=new Map();
 for(const {from,to} of changes)for(const old of from){
  if(!successors.has(old))successors.set(old,new Set());
  for(const name of to){
   successors.get(old).add(name);
   if(!parents.has(name))parents.set(name,new Set());
   parents.get(name).add(old);
  }
 }
 const items=conditionItems(before);
 const assigned=[],pending=items.pending.map(p=>({...p,
  candidates:[...new Set(p.candidates.flatMap(name=>[...(successors.get(name)??[name])]))]}));
 for(const bc of items.fixed){
  if(!successors.has(bc.face)){assigned.push(bc);continue;}
  const candidates=[...successors.get(bc.face)];
  if(candidates.length===1&&parents.get(candidates[0]).size===1){
   assigned.push({...bc,face:candidates[0]});continue;
  }
  const reason=candidates.length===0?'deleted':candidates.length>1?'split':'merge';
  pending.push({...bc,reason,candidates});
 }
 return withTemperatures(after,assigned,pending);
}

export function partitionSide(doc,ref){
 const extrude=doc.commands.find(c=>c.op==='extrude'),sketch=doc.commands.find(c=>c.op==='sketch');
 const prefix=extrude&&sketch&&[extrude.body,extrude.id,sketch.id,'side',''].join('/');
 if(!prefix||!ref?.startsWith(prefix))throw new Error('Select an extrusion side.');
 const line=ref.slice(prefix.length);
 const splits=doc.commands.filter(c=>c.op==='split_side');
 const old=splits.find(c=>c.children.includes(line));
 if(old){
  const after={...doc,commands:doc.commands.filter(c=>c!==old)};
  return transferTemperatures(doc,after,[{from:old.children.map(id=>prefix+id),to:[prefix+old.line]}]);
 }
 if(!sketch.lines.some(l=>l.id===line)||splits.some(c=>c.line===line))throw new Error('Select an original sketch side.');
 const {doc:named,ids:[id,...children]}=allocateIds(doc,['split','part','part']);
 const after={...named,commands:[...doc.commands,{op:'split_side',id,line,children}]};
 return transferTemperatures(doc,after,[{from:[ref],to:children.map(id=>prefix+id)}]);
}

export function reselectTemperature(doc,index,target){
 const {fixed:assigned,pending}=conditionItems(doc),condition=pending[index];
 const existing=assigned.find(c=>c.face===target);
 if(existing&&existing.kelvin!==condition.kelvin)return null;
 return withTemperatures(doc,existing?assigned:[...assigned,{id:condition.id,face:target,kelvin:condition.kelvin}],pending.filter((_,i)=>i!==index));
}
