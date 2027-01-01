// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's result view (slice D, UI): the temperature of a run on the mesh's exterior and
// interface triangles (the run's /surface answer, or the surface map a kept record holds), coloured
// from blue (minimum) to red (maximum), with a cut plane drawn from the run's exact P1 slice
// (/cut). It is the 3D view (model3d-view.mjs) with the run's triangles: the same camera, controls,
// hidden regions and face picking; a pick also keeps the point hit, for a probe.
import * as THREE from '/vendor/three-0.186.1/three.module.js';
import {View3D} from '/model3d-assets/model3d-view.mjs';
import {SHADE,decode,pick,rayAt,viewCamera,radiusOf} from '/model3d-assets/model3d-model.mjs';
import {temperatureColor,cutColor,srgbToLinear,UNITS} from './workspace-model3d.mjs';

/** 3D flow: the cut's arrows as line segments (a shaft and two head strokes each, in the plane x_axis = const):
 * bases from the cut's origin_m shifted by ``shift``, the in-plane velocity scaled so the longest arrow is 0.9 of
 * the grid spacing. */
const SHELL_GREY=[0.62,0.65,0.7];

export function cutArrows(arrows,axis,shift=[0,0,0]){
 const b=decode(arrows.bases,Float32Array),v=decode(arrows.vectors,Float32Array),n=arrows.count,big=arrows.largest_in_plane?.value||0;
 const scale=big>0?0.9*arrows.spacing_m/big:0,c='xyz'.indexOf(axis),i1=(c+1)%3,i2=(c+2)%3,seg=[];
 for(let i=0;i<n;i++){
  const p=[0,1,2].map(a=>b[3*i+a]+shift[a]),d=[0,1,2].map(a=>a===c?0:v[3*i+a]*scale),len=Math.hypot(...d);
  if(!(len>0))continue;
  const q=p.map((x,a)=>x+d[a]),u=d.map(x=>x/len),perp=[0,0,0];
  perp[i1]=-u[i2];perp[i2]=u[i1];
  seg.push(...p,...q);
  for(const sgn of [1,-1])seg.push(...q,...q.map((x,a)=>x-0.3*len*u[a]+sgn*0.15*len*perp[a]));
 }
 const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(new Float32Array(seg),3));return g;
}

export class TemperatureView3D extends View3D{
 constructor(canvas,options){super(canvas,options);this.colorOf=options?.color||temperatureColor;   /* Y4: Compare's ΔT passes its own map */this.cut=null;this.lastHit=null;
  this.outlineMaterial3=new THREE.LineBasicMaterial({color:0x111827});
  // section 11.8: the see-through shell and the opaque touching faces of a contact pressure map
  this.overlay=null;this.overlayMesh=null;
  this.shellMaterial=new THREE.MeshBasicMaterial({vertexColors:true,side:THREE.DoubleSide,transparent:true,opacity:0.22,depthWrite:false});
  this.overlayMaterial=new THREE.MeshBasicMaterial({vertexColors:true,side:THREE.DoubleSide,polygonOffset:true,polygonOffsetFactor:-1,polygonOffsetUnits:-1});}   // X2: near-black, on neither colour map

 /** X2: the selected face's boundary edges (edges of one of its triangles only), as line segments. */
 selectionOutline(){
  const g=new THREE.BufferGeometry();if((this.selected===null||this.selected===undefined)&&!this.marked?.size)return g;
  const count=new Map(),key=(a,b)=>a<b?a*4294967296+b:b*4294967296+a,n=this.indices.length/3;
  for(let t=0;t<n;t++){if(!this.isLit(this.owner[t]))continue;      // Y6b-1: the open node's faces too
   for(let j=0;j<3;j++){const a=this.indices[3*t+j],b=this.indices[3*t+(j+1)%3],k=key(a,b);count.set(k,(count.get(k)||0)+1);}}
  const segs=[];
  for(const [k,c] of count)if(c===1){const a=Math.floor(k/4294967296),b=k%4294967296;
   segs.push(...this.positions.subarray(3*a,3*a+3),...this.positions.subarray(3*b,3*b+3));}
  g.setAttribute('position',new THREE.BufferAttribute(new Float32Array(segs),3));return g;
 }

 /** Show a surface answer (positions in metres from origin_m, one temperature per position). */
 load(surface,{keep=false}={}){
  this.positions=decode(surface.positions,Float32Array);
  this.rest=surface.rest_positions?decode(surface.rest_positions,Float32Array):null;   // S1: a deformed surface's undeformed positions
  // the camera's radius: the half extents of the triangles about origin_m (the run's answer has no display box)
  const half=[0,0,0];for(let i=0;i<this.positions.length;i++){const a=i%3;half[a]=Math.max(half[a],Math.abs(this.positions[i]));}
  // a deformed surface (S1, with rest positions) can reach past the undeformed box its answer gives: the camera takes the
  // larger of the two on each axis, so that the deformed shape stays in view (batch 13: a structure's deformed shape ran
  // off the bottom of the view)
  const given=surface.half_extent_m,extent=Array.isArray(given)?(this.rest?given.map((g,a)=>Math.max(g,half[a])):given):half;
  this.view={...surface,metres_per_unit:surface.metres_per_unit??UNITS[surface.unit],half_extent_m:extent};
  this.indices=decode(surface.indices,Uint32Array);
  this.owner=decode(surface.triangle_faces,Uint32Array);
  this.temperature=decode(surface.temperature,Float32Array);
  this.edgePositions=new Float32Array(0);this.edgeFaces=new Uint32Array(0);
  this.tmin=surface.temperature_min.value;this.tmax=surface.temperature_max.value;
  this.regionsByName=Object.fromEntries(surface.regions.map(r=>[r.name,r]));
  this.hidden=new Set([...this.hidden].filter(n=>n in this.regionsByName));
  if(this.selected!==null&&!surface.faces[this.selected])this.selected=null;
  if(!keep||!this.cam)this.cam=viewCamera(this.view,'iso');
  // a kept camera (the deformation scale changed) keeps its direction, target and zoom, and widens to a larger shape
  else{const r=radiusOf(this.view);if(r>this.cam.r)this.cam={...this.cam,r};}
  this.rebuild();
 }

 rebuild(){
  for(const o of [this.mesh,this.edges])if(o){this.scene.remove(o);o.geometry.dispose();}
  const v=this.view,shown=this.shownFaces(),n=this.indices.length/3;
  let m=0;for(let t=0;t<n;t++)if(shown.has(this.owner[t]))m++;
  const pos=new Float32Array(9*m),col=new Float32Array(9*m);let k=0;
  // the colour map once per position, not per triangle corner (each position is shared by several triangles); kept
  // in doubles, so every corner's colour is what colorOf gave it before
  const T=this.temperature,base=new Float64Array(3*T.length),o=this.overlay;
  // CAD version 17 section 11.8: under the touching faces of a contact (the overlay), the surface is a grey see-through shell
  for(let i=0;i<T.length;i++){const c=o?SHELL_GREY:this.colorOf(T[i],this.tmin,this.tmax);base[3*i]=c[0];base[3*i+1]=c[1];base[3*i+2]=c[2];}
  for(let t=0;t<n;t++){
   const f=this.owner[t];if(!shown.has(f))continue;
   // X2: a selected face keeps its temperature colours (red is the scale's hot end); its outline marks it
   const s=SHADE[v.faces[f].axis];
   for(let j=0;j<3;j++){
    const i=this.indices[3*t+j];
    pos.set(this.positions.subarray(3*i,3*i+3),k);col[k]=srgbToLinear(base[3*i]*s);col[k+1]=srgbToLinear(base[3*i+1]*s);col[k+2]=srgbToLinear(base[3*i+2]*s);k+=3;   // V8: sRGB colours as linear
   }
  }
  const g=new THREE.BufferGeometry();
  g.setAttribute('position',new THREE.BufferAttribute(pos,3));g.setAttribute('color',new THREE.BufferAttribute(col,3));
  this.mesh=new THREE.Mesh(g,o?this.shellMaterial:this.material);
  this.edges=new THREE.LineSegments(this.selectionOutline(),this.outlineMaterial3);
  this.scene.add(this.mesh,this.edges);
  if(this.overlayMesh){this.scene.remove(this.overlayMesh);this.overlayMesh.geometry.dispose();this.overlayMesh=null;}
  if(o){
   const ix=o.indices,opos=new Float32Array(3*ix.length),ocol=new Float32Array(3*ix.length);
   for(let q=0;q<ix.length;q++){const i=ix[q],c=this.colorOf(o.pressure[i],o.lo,o.hi);
    for(let a=0;a<3;a++){opos[3*q+a]=o.positions[3*i+a];ocol[3*q+a]=srgbToLinear(c[a]);}}
   const og=new THREE.BufferGeometry();
   og.setAttribute('position',new THREE.BufferAttribute(opos,3));og.setAttribute('color',new THREE.BufferAttribute(ocol,3));
   this.overlayMesh=new THREE.Mesh(og,this.overlayMaterial);this.scene.add(this.overlayMesh);
  }
  this.applySection();this.render();
 }

 /** CAD version 17 section 11.8: draw the touching faces of a contact over the surface (set before load): {positions (about
  * origin_m, as drawn), indices, pressure, lo, hi, centre, half}, the surface then a grey see-through shell; null draws the
  * surface in its colours again. */
 setOverlay(o){this.overlay=o??null;if(this.view)this.rebuild();}

 /** Fit the camera to the overlay's faces (a pair chosen on its own), keeping the direction. */
 frameOverlay(){
  const o=this.overlay;if(!o||!this.cam)return;
  const r=Math.hypot(...o.half),whole=radiusOf(this.view);
  this.cam={...this.cam,target:[...o.centre],r:Math.max(1.5*r,0.05*whole),zoom:1};this.render();
 }

 applySection(){
  super.applySection();
  for(const m of [this.shellMaterial,this.overlayMaterial])if(m){m.clippingPlanes=this.material.clippingPlanes;m.needsUpdate=true;}
 }

 /** Move the drawn surface to new positions (the same vertices, a moving mode shape: cad_document_v17.md section 7),
  * keeping its colours, triangles and camera; cheaper than load for each frame of a motion. */
 setPositions(positions){
  this.positions=positions;
  if(!this.mesh)return;
  const shown=this.shownFaces(),n=this.indices.length/3,pos=this.mesh.geometry.attributes.position;let k=0;
  for(let t=0;t<n;t++){if(!shown.has(this.owner[t]))continue;for(let j=0;j<3;j++){const i=this.indices[3*t+j];pos.array.set(positions.subarray(3*i,3*i+3),k);k+=3;}}
  pos.needsUpdate=true;this.mesh.geometry.computeBoundingSphere();this.render();
 }

 /** Show a cut answer (positions from its origin_m) coloured over the cut's own range, the part beyond it clipped; null removes it. */
 setCut(cut){
  if(this.cutMesh){this.scene.remove(this.cutMesh);this.cutMesh.geometry.dispose();this.cutMesh=null;}
  this.cut=cut;
  if(!cut){this.setSection(null);return;}
  const p=decode(cut.positions,Float32Array),ix=decode(cut.indices,Uint32Array),T=decode(cut.temperature,Float32Array);
  const shift=cut.origin_m.map((o,a)=>o-this.view.origin_m[a]);
  const pos=new Float32Array(3*ix.length),col=new Float32Array(3*ix.length);
  // the cut's own colour range (its own legend under the view), not the surface's
  const lo=cut.temperature_min.value,hi=cut.temperature_max.value;
  for(let q=0;q<ix.length;q++){const i=ix[q],c=cutColor(T[i],lo,hi);       // Y4: the surface's map over the cut's own range, sRGB as linear
   for(let a=0;a<3;a++){pos[3*q+a]=p[3*i+a]+shift[a];col[3*q+a]=srgbToLinear(c[a]);}}
  const g=new THREE.BufferGeometry();
  g.setAttribute('position',new THREE.BufferAttribute(pos,3));g.setAttribute('color',new THREE.BufferAttribute(col,3));
  this.cutMesh=new THREE.Mesh(g,new THREE.MeshBasicMaterial({vertexColors:true,side:THREE.DoubleSide}));
  this.scene.add(this.cutMesh);
  if(cut.arrows?.count){const a=cutArrows(cut.arrows,cut.axis,shift);this.cutArrows=new THREE.LineSegments(a,this.outlineMaterial3);this.cutMesh.add(this.cutArrows);}   // 3D flow
  this.setSection({axis:cut.axis,at:cut.at});
 }

 /** The face at a canvas point; the hit point is kept (document units) for a probe. */
 pickAt(px,py){
  if(!this.view)return null;
  const hit=pick(rayAt(this.frame(),px,py),this.positions,this.indices,this.owner,this.shownFaces(),this.section);
  // S1: on a deformed surface the probe point is the hit's place on the undeformed triangle (same u, v)
  let point=hit?.point;
  if(hit&&this.rest){const ix=this.indices,t=hit.triangle,a=3*ix[3*t],b=3*ix[3*t+1],c=3*ix[3*t+2],r=this.rest;
   point=[0,1,2].map(k=>r[a+k]+hit.u*(r[b+k]-r[a+k])+hit.v*(r[c+k]-r[a+k]));}
  this.lastHit=hit?{face:hit.face,point:point.map((x,a)=>(x+this.view.origin_m[a])/this.view.metres_per_unit)}:null;
  return hit?hit.face:null;
 }
}
