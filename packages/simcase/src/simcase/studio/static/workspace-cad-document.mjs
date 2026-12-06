// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
export const CAD_CARD=Object.freeze({id:'cad-sketch',title:'Dimensioned sketch'});
export const isCadDocument=doc=>doc?.format==='openphysics-cad';
export const CAD_REPLAY='/api/model3d/cad/replay';

export function rectangleDocument(){
 const corners=['a','b','c','d'];
 const seeds=[[0.4,-0.2],[17.2,0.9],[18.1,8.3],[-0.6,9.1]];
 const sides=['bottom','right','top','left'];
 return {format:'openphysics-cad',version:1,name:CAD_CARD.title,unit:'mm',commands:[
  {op:'sketch',id:'sketch1',plane:'XY',
   points:corners.map((id,i)=>({id,xy:seeds[i]})),
   lines:sides.map((id,i)=>({id,start:corners[i],end:corners[(i+1)%4]})),
   constraints:[{id:'origin',kind:'origin',point:'a'},
    ...sides.map((line,i)=>({id:'align-'+line,kind:i%2?'vertical':'horizontal',line})),
    {id:'width',kind:'length',line:'bottom',value:20},{id:'height',kind:'length',line:'right',value:10}]},
  {op:'extrude',id:'extrude1',sketch:'sketch1',body:'body1',depth:5}]};
}

export function cadDimensions(doc){
 const values=new Map();
 for(const command of doc.commands){
  if(command.op==='sketch'){
   for(const rule of command.constraints)if(rule.kind==='length')values.set(rule.id,rule.value);
  }else if(command.op==='set_dimension')values.set(command.target,command.value);
 }
 return values;
}

/** Commands refer to stable IDs. The extrusion keeps its own ID and its sketch/body references. */
export function editCad(doc,dimensions,depth){
 const next=structuredClone(doc),previous=cadDimensions(doc);
 for(const [target,value] of dimensions){
  if(value===previous.get(target))continue;
  const last=next.commands.findLast(c=>c.op==='set_dimension'&&c.target===target);
  if(last)last.value=value;else next.commands.push({op:'set_dimension',target,value});
 }
 next.commands.find(c=>c.op==='extrude').depth=depth;
 return next;
}

export async function replayCad(doc,request){
 const result=await request(CAD_REPLAY,{doc});
 if(!result.ok)throw new Error(result.refused||'CAD replay failed.');
 return result;
}
