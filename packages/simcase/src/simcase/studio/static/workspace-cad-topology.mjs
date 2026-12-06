// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
export function withTemperatures(doc,assigned,pending=doc.pending_temperatures||[]){
 const next={...doc,version:pending.length||doc.commands.some(c=>c.op==='split_side')?3:assigned.length?2:1};
 if(assigned.length)next.fixed_temperatures=assigned;else delete next.fixed_temperatures;
 if(pending.length)next.pending_temperatures=pending;else delete next.pending_temperatures;
 return next;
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
 const assigned=[],pending=(before.pending_temperatures||[]).map(p=>({...p,
  candidates:[...new Set(p.candidates.flatMap(name=>[...(successors.get(name)??[name])]))]}));
 for(const bc of before.fixed_temperatures||[]){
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
 const ids=new Set([extrude.id,extrude.body,sketch.id,...[...sketch.lines,...sketch.points,...sketch.constraints].map(x=>x.id),
  ...splits.flatMap(c=>c.children)]);
 const children=[];
 for(let i=1;children.length<2;i++)if(!ids.has('part'+i))children.push('part'+i);
 const after={...doc,commands:[...doc.commands,{op:'split_side',line,children}]};
 return transferTemperatures(doc,after,[{from:[ref],to:children.map(id=>prefix+id)}]);
}

export function reselectTemperature(doc,index,target){
 const pending=doc.pending_temperatures,condition=pending[index],assigned=doc.fixed_temperatures||[];
 const existing=assigned.find(c=>c.face===target);
 if(existing&&existing.kelvin!==condition.kelvin)return null;
 return withTemperatures(doc,existing?assigned:[...assigned,{face:target,kelvin:condition.kelvin}],pending.filter((_,i)=>i!==index));
}
