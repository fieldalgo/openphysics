// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The picture of one quantity at one point of a sweep. The drawing is that of the other pages: the outer surface of a 3D
// body as the workspace's 3D chain draws it, a plane mesh as the 2D page paints it. Both are loaded when first needed.
// This module only hands them the values of the server (sweep_maps.py) with the ends of the colors, which are the same at
// every point unless the reader asks for a point's own.
const SOLID='/workspace-assets/workspace-multiphysics-view3d.mjs',PLANE='/workspace-assets/workspace-physics2d.mjs';
const MESHES_HELD=4;
const meshes=new Map();

/** The mesh of an answer's key: asked for once, as the points of a sweep share it. */
export async function meshFor(key,load){
 if(!meshes.has(key)){const got=await load();meshes.set(got.key,{mesh:got.mesh,physics:{}});
  while(meshes.size>MESHES_HELD)meshes.delete(meshes.keys().next().value);}
 return meshes.get(key)??null;
}
/** The ends of the colors: over all solved points, or this point's own. */
export const endsOf=(answer,same)=>same?{min:answer.every.min,max:answer.every.max}:{...answer.field.surface};

const gradient=colors=>`linear-gradient(to right,${colors.join(',')})`;
/** Draws `answer` (the server's reply for one field) on `held` (meshFor) in `stage`; returns the colors of the scale as a CSS
 * background. Throws when the browser has no 3D drawing. */
export async function drawField(stage,held,physics,answer,{same,key,label}){
 const ends=endsOf(answer,same);
 if(held.mesh.dimension===3){
  const view=await import(SOLID);held.physics[physics]??={fields:[]};
  view.draw(stage,{result:held,physics,field:{...answer.field,surface:ends},key:`${key}/${ends.min}/${ends.max}`,label});
  return view.ramp(ends.min,ends.max);
 }
 const P=await import(PLANE);let canvas=stage.querySelector('canvas[data-plane]');
 if(!canvas){canvas=document.createElement('canvas');canvas.dataset.plane='';canvas.setAttribute('role','img');stage.replaceChildren(canvas);}
 canvas.setAttribute('aria-label',label);canvas.dataset.field=answer.field.id;canvas.dataset.low=String(ends.min);canvas.dataset.high=String(ends.max);
 const box=canvas.getBoundingClientRect(),dpr=Math.min(globalThis.devicePixelRatio||1,2);
 canvas.width=Math.max(1,Math.round(box.width*dpr));canvas.height=Math.max(1,Math.round(box.height*dpr));
 const g=canvas.getContext('2d'),record={mesh:held.mesh,fields:[{name:answer.field.id,title:label,unit:answer.field.unit,where:answer.field.location==='node'?'nodes':'triangles',values:answer.field.values}]};
 const mesh=P.meshOf(record),at=P.makeTransform(mesh.domain,canvas.width,canvas.height,{margin:12*dpr}),image=g.createImageData(canvas.width,canvas.height);
 P.paintField(image,record,answer.field.id,at,ends);g.putImageData(image,0,0);
 held.outline??=new Uint32Array(Uint8Array.from(atob(held.mesh.outline),c=>c.charCodeAt(0)).buffer);
 g.strokeStyle='rgba(31,41,55,0.8)';g.lineWidth=dpr;g.beginPath();
 for(let i=0;i<held.outline.length;i+=2){const [a,b]=[held.outline[i],held.outline[i+1]].map(n=>at.toScreen([mesh.xy[2*n],mesh.xy[2*n+1]]));g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1]);}
 g.stroke();
 return gradient([0,.125,.25,.375,.5,.625,.75,.875,1].map(u=>`rgb(${P.colourOf(u,0,1).join(',')})`));
}
