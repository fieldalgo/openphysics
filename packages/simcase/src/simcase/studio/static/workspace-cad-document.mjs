// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
export const CAD_CARD=Object.freeze({id:'cad-sketch',title:'Dimensioned sketch'});
export const isCadDocument=doc=>doc?.format==='openphysics-cad';
export const CAD_REPLAY='/api/model3d/cad/replay';

export const CAD_BLANK=Object.freeze({id:'cad-blank',title:'Blank CAD sketch'});
export function blankCadDocument(){
 return {format:'openphysics-cad',version:1,name:'CAD model',unit:'mm',commands:[]};
}

function rectangleSketch(seeds,width,height,anchor){
 const corners=['a','b','c','d'],sides=['bottom','right','top','left'];
 return {op:'sketch',id:'sketch1',plane:'XY',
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
 const sketch=rectangleSketch([[x,y],[u,y],[u,v],[x,v]],Math.abs(u-x),Math.abs(v-y),x===0&&y===0?'origin':'fixed');
 return {...doc,commands:[sketch]};
}

export function extrudeCad(doc,depth){
 const sketch=doc.commands.find(c=>c.op==='sketch');
 // Imported sketch IDs may differ from Studio's defaults.
 const ids=new Set([sketch.id,...sketch.points.map(p=>p.id),...sketch.lines.map(l=>l.id),...sketch.constraints.map(r=>r.id)]);
 function unused(prefix){let n=1;while(ids.has(prefix+n))n++;return prefix+n;}
 return {...doc,commands:[...doc.commands,{op:'extrude',id:unused('extrude'),sketch:sketch.id,body:unused('body'),depth}]};
}

export function rectangleDocument(){
 const sketch=rectangleSketch([[0.4,-0.2],[17.2,0.9],[18.1,8.3],[-0.6,9.1]],20,10,'origin');
 return extrudeCad({...blankCadDocument(),name:CAD_CARD.title,commands:[sketch]},5);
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
 const extrusion=next.commands.find(c=>c.op==='extrude');
 if(extrusion)extrusion.depth=depth;
 return next;
}

export async function replayCad(doc,request){
 const result=await request(CAD_REPLAY,{doc});
 if(!result.ok)throw new Error(result.refused||'CAD replay failed.');
 return result;
}

/** The face name comes from native extrusion history and is also its analysis boundary tag. */
export function setCadTemperature(doc,face,kelvin){
 const current=doc.fixed_temperatures||[],index=current.findIndex(c=>c.face===face);
 if((current[index]?.kelvin??null)===kelvin)return doc;
 const conditions=current.slice();
 if(kelvin===null)conditions.splice(index,1);
 else if(index===-1)conditions.push({face,kelvin});
 else conditions[index]={face,kelvin};
 const next={...doc,version:conditions.length?2:1};
 if(conditions.length)next.fixed_temperatures=conditions;else delete next.fixed_temperatures;
 return next;
}
