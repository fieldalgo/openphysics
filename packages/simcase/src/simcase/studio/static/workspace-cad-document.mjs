// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {allocateIds,conditionItems,withConditionItems,CAD_DOCUMENT_VERSION,CAD_UNITS,CadDocumentError} from './workspace-cad-schema.mjs';
export const CAD_CARD=Object.freeze({id:'cad-sketch',title:'Dimensioned sketch'});
export const isCadDocument=doc=>doc?.format==='openphysics-cad';
export const CAD_REPLAY='/api/model3d/cad/replay';

export const CAD_BLANK=Object.freeze({id:'cad-blank',title:'Blank CAD sketch'});
export function blankCadDocument(){
 return {format:'openphysics-cad',version:CAD_DOCUMENT_VERSION,name:'CAD model',unit:'mm',next_id:1,workplanes:[],commands:[],conditions:[]};
}

/** The rectangle template keeps its descriptive point, line and constraint names in a fresh document. */
function rectangleSketch(id,seeds,width,height,anchor){
 const corners=['a','b','c','d'],sides=['bottom','right','top','left'];
 return {op:'sketch',id,plane:'XY',
  points:corners.map((id,i)=>({id,xy:seeds[i]})),
  lines:sides.map((id,i)=>({id,start:corners[i],end:corners[(i+1)%4]})),
  constraints:[{id:anchor,kind:anchor,point:'a'},
   ...sides.map((line,i)=>({id:'align-'+line,kind:i%2?'vertical':'horizontal',line})),
   {id:'width',kind:'length',line:'bottom',value:width},{id:'height',kind:'length',line:'right',value:height}]};
}

/** Keep the first corner fixed, including rectangles drawn to its left or below it. */
export function drawCadRectangle(doc,first,opposite){
 const [x,y]=first,[u,v]=opposite;
 if(doc.commands.length||x===u||y===v)throw new Error('Choose two distinct corners with positive width and height.');
 const {doc:next,ids:[id]}=allocateIds(doc,['sketch']);
 const sketch=rectangleSketch(id,[[x,y],[u,y],[u,v],[x,v]],Math.abs(u-x),Math.abs(v-y),x===0&&y===0?'origin':'fixed');
 return {...next,commands:[sketch]};
}

/** New extrusion and body IDs come from next_id, so a deleted entity's ID is never reused. */
export function extrudeCad(doc,depth){
 const sketch=doc.commands.find(c=>c.op==='sketch');
 const {doc:next,ids:[id,body]}=allocateIds(doc,['extrude','body']);
 return {...next,commands:[...doc.commands,{op:'extrude',id,sketch:sketch.id,body,depth}]};
}

/** The card model, written as a file would be: body1/extrude1/sketch1. */
export function rectangleDocument(){
 const sketch=rectangleSketch('sketch1',[[0.4,-0.2],[17.2,0.9],[18.1,8.3],[-0.6,9.1]],20,10,'origin');
 return {...blankCadDocument(),name:CAD_CARD.title,next_id:2,
  commands:[sketch,{op:'extrude',id:'extrude1',sketch:'sketch1',body:'body1',depth:5}]};
}

export function cadDimensions(doc){
 const values=new Map();
 for(const command of doc.commands)
  if(command.op==='sketch')for(const rule of command.constraints)if(rule.kind==='length')values.set(rule.id,rule.value);
 return values;
}

/** Dimensions are edited in place on their length constraints (version 4 has no set_dimension). */
export function editCad(doc,dimensions,depth){
 const next=structuredClone(doc),rules=new Map();
 for(const c of next.commands)if(c.op==='sketch')for(const r of c.constraints)if(r.kind==='length')rules.set(r.id,r);
 for(const [target,value] of dimensions){
  if(!rules.has(target))throw new Error('Unknown driving dimension.');
  rules.get(target).value=value;
 }
 const extrusion=next.commands.find(c=>c.op==='extrude');
 if(extrusion&&depth!==undefined)extrusion.depth=depth;
 return next;
}

/**
 * The same geometry in another length unit (contract section 3): every stored length (sketch
 * coordinates, length constraints, extrusion depths, workplane origins) is multiplied by the exact
 * ratio of the unit factors. Directions, temperatures, IDs and references do not change.
 */
export function changeCadUnit(doc,unit){
 if(!Object.hasOwn(CAD_UNITS,unit))throw new CadDocumentError('CAD_UNIT','/unit');
 if(unit===doc.unit)return doc;
 const from=CAD_UNITS[doc.unit],to=CAD_UNITS[unit];
 // one rounding when the ratio is a power of ten or 25.4 itself, two otherwise; JSON keeps at most 17 digits
 const convert=v=>from>to?v*(from/to):v/(to/from);
 const next=structuredClone(doc);next.unit=unit;
 for(const w of next.workplanes)w.origin=w.origin.map(convert);
 for(const c of next.commands){
  if(c.op==='sketch'){
   for(const p of c.points)p.xy=p.xy.map(convert);
   for(const r of c.constraints)if(r.kind==='length')r.value=convert(r.value);
  }else if(c.op==='extrude')c.depth=convert(c.depth);
 }
 return next;
}

export async function replayCad(doc,request){
 const result=await request(CAD_REPLAY,{doc});
 if(!result.ok)throw new Error(result.refused||'CAD replay failed.');
 return result;
}

/** The face name comes from native extrusion history and is also its analysis boundary tag. */
export function setCadTemperature(doc,face,kelvin){
 const {fixed,pending}=conditionItems(doc),index=fixed.findIndex(c=>c.face===face);
 if((fixed[index]?.kelvin??null)===kelvin)return doc;
 if(kelvin===null)fixed.splice(index,1);
 else if(index===-1)fixed.push({face,kelvin});
 else{
  // a face that shares its condition with other faces or unresolved items leaves it for a new one
  const {id}=fixed[index],shared=[...fixed,...pending].filter(c=>c.id===id).length>1;
  fixed[index]=shared?{face,kelvin}:{id,face,kelvin};
 }
 return withConditionItems(doc,fixed,pending);
}
