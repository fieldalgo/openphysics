// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// The picture of a 3D chain result on the multiphysics page: the outer surface of the mesh, coloured by one field.
// It is the 3D page's own surface view (workspace-model3d-results.mjs) fed with the values of the run's reply as
// workspace-multiphysics-chain3d.mjs lays them out; nothing is computed here. This module needs a browser (three.js),
// so the page loads it when a chain result is first shown; the page's other modules stay importable without one.
import {TemperatureView3D} from './workspace-model3d-results.mjs';
import {temperatureColor} from './workspace-model3d.mjs';
import {surfaceOf,viewAnswer,deformedShift,fieldId,scaleWords} from './workspace-multiphysics-chain3d.mjs';

// One canvas and one view for the page: the page draws its results again on every change, and a WebGL context
// made for each drawing would be lost after a few. The canvas moves into the stage of the page drawn last.
let canvas=null,view=null,shownKey=null,shownResult=null;
const surfaces=new WeakMap();
function surfaceFor(result){let s=surfaces.get(result);if(!s){s=surfaceOf(result.mesh);surfaces.set(result,s);}return s;}

/** The colours of the legend's bar from low to high, as the surface is coloured. */
export function ramp(low,high){
 return 'linear-gradient(to right,'+[0,.125,.25,.375,.5,.625,.75,.875,1].map(u=>'rgb('+temperatureColor(low+(high-low)*u,low,high).map(x=>Math.round(x*255)).join(',')+')').join(',')+')';
}
/** Draws one field of one physics of `result` in `stage`. key: what is shown (the run, the physics, the field); the
 * same key draws nothing again. Returns {scale}: the factor of the deformed shape, or null when it is not drawn. */
export function draw(stage,{result,physics,field,deformed=false,key,length={unit:'m',metres:1},label=''}){
 if(!view){   // kept only once it exists: where WebGL is not available every picture says so, not only the first
  const made=document.createElement('canvas');made.id='mp-chain-canvas';made.tabIndex=0;made.setAttribute('role','img');
  const viewer=new TemperatureView3D(made,{onCamera:what=>{made.dataset.camera=what;}});canvas=made;view=viewer;}
 canvas.setAttribute('aria-label',label);
 if(canvas.parentElement!==stage)stage.replaceChildren(canvas);
 const surface=surfaceFor(result),moved=deformed?deformedShift(surface,result.physics[physics].fields):null;
 const full=`${key}/${fieldId(field)}/${moved?'deformed':'rest'}`;
 if(full!==shownKey||result!==shownResult){
  view.load(viewAnswer(surface,field,{unit:length.unit,metres:length.metres,shift:moved?.shift||null}),{keep:result===shownResult});
  shownKey=full;shownResult=result;
 }else view.render();
 canvas.dataset.field=fieldId(field);canvas.dataset.low=String(view.tmin);canvas.dataset.high=String(view.tmax);
 return {scale:moved?scaleWords(moved.scale):null};
}
export function setView(name){if(view&&view.view)view.setView(name);}
/** For the checks of the drawing: the view and its canvas. */
export const drawn=()=>({view,canvas});
