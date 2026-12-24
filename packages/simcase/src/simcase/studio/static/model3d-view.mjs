// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The experimental 3D view: three.js WebGLRenderer, Studio's own controls (rotate, pan, zoom,
// fit, six axis views and the isometric one, all from the keyboard too), CPU picking against
// the server's display triangles, a section plane and hidden regions. three.js 0.186.1 is
// vendored unmodified and served by Studio (docs/third-party.md, browser-served files).
import * as THREE from '/vendor/three-0.186.1/three.module.js';
import {SHADE,VIEWS,cross,curvedShade,decode,drawn,faceRegion,faceShown,fit,frameOf,norm,orbit,pan,pick,rayAt,
 clickAction,regionColor,segmentFaces,toFrame,triadAxes,triadPlacement,viewCamera,wheelZooms,zoomBy} from '/model3d-assets/model3d-model.mjs';
/** How a body a study leaves out is drawn: its colour this far toward the background (CAD version 16 section 18). */
const DIM_TOWARD=new THREE.Color(0xfbfcfd),DIM_SHARE=0.72;
/** The colour of a study's acceleration arrow (section 19). */
const ARROW_COLOUR=0xb91c1c;

const STEP=Math.PI/12;                       // 15 degrees per arrow key
const SELECTED=new THREE.Color('#d1242f');
// P2: the axis triad in the view's bottom-left corner (SVG over the canvas, no pointer events, not in the tab order)
const TRIAD={size:56,centre:28,length:18,colour:{x:'#d1242f',y:'#1a7f37',z:'#0969da'}};
const SVG='http://www.w3.org/2000/svg';

export {DIM_TOWARD,DIM_SHARE};
export class View3D{
 /** canvas: the drawing surface; onPick(faceId|null) is called on a pick or a keyboard select. */
 constructor(canvas,{onPick=()=>{},onCamera=()=>{}}={}){
  this.canvas=canvas;this.onPick=onPick;this.onCamera=onCamera;
  this.renderer=new THREE.WebGLRenderer({canvas,antialias:true,preserveDrawingBuffer:true});
  this.renderer.setPixelRatio(globalThis.devicePixelRatio||1);
  this.renderer.localClippingEnabled=true;
  this.renderer.setClearColor(0xfbfcfd,1);
  this.scene=new THREE.Scene();
  this.camera=new THREE.OrthographicCamera(-1,1,1,-1,0,10);
  this.clip=new THREE.Plane(new THREE.Vector3(0,0,-1),0);
  this.material=new THREE.MeshBasicMaterial({vertexColors:true,side:THREE.DoubleSide,polygonOffset:true,
   polygonOffsetFactor:1,polygonOffsetUnits:1});
  this.edgeMaterial=new THREE.LineBasicMaterial({color:0x374151});
  this.outlineMaterial=new THREE.LineBasicMaterial({color:0xd1242f});
  this.view=null;this.hidden=new Set();this.section=null;this.selected=null;this.marked=new Set();this.cam=null;
  // CAD version 16 sections 18 and 19: bodies a study leaves out, drawn washed out, and the study's acceleration as an arrow
  this.dimmed=new Set();this.arrowVector=null;this.arrow=null;
  this.mesh=null;this.edges=null;this.outline=null;
  // CAD stage 5a: edge picking (edgePick(px, py) while edge mode is on) and the highlighted edges
  this.edgePick=null;this.picked=null;this.pickedMaterial=new THREE.LineBasicMaterial({color:0xd1242f,depthTest:false});
  this._controls();
  new ResizeObserver(()=>this.render()).observe(canvas);
 }

 /** Show a display answer (from /api/model3d/display); keeps the camera if `keep`. */
 load(view,{keep=false}={}){
  this.view=view;
  this.positions=decode(view.positions,Float32Array);
  this.indices=decode(view.indices,Uint32Array);
  this.owner=decode(view.triangle_faces,Uint32Array);
  this.edgePositions=decode(view.edges,Float32Array);
  this.edgeFaces=decode(view.edge_faces,Uint32Array);
  // a CAD display of protocol 6 gives both faces per edge (edge_first); a segment is drawn when
  // either of its faces is shown
  this.edgeFirst=view.edge_first?decode(view.edge_first,Uint32Array):null;
  this.segmentFaces=segmentFaces(this.edgeFaces,this.edgeFirst,this.edgePositions.length/6);
  this.regionsByName=Object.fromEntries(view.regions.map(r=>[r.name,r]));
  this.hidden=new Set([...this.hidden].filter(n=>n in this.regionsByName));
  if(this.selected!==null&&!view.faces[this.selected])this.selected=null;
  if(!keep||!this.cam)this.cam=viewCamera(view,'iso');
  else this.cam={...this.cam,r:viewCamera(view).r};
  this.rebuild();
 }

 shownFaces(){
  return new Set(this.view.faces.filter(f=>faceShown(f,this.regionsByName,this.hidden)).map(f=>f.id));
 }

 rebuild(){
  for(const o of [this.mesh,this.edges])if(o){this.scene.remove(o);o.geometry.dispose();}
  const v=this.view,shown=this.shownFaces();
  const colors=new Float32Array(this.positions.length);
  const c=new THREE.Color();
  for(const f of v.faces){
   const region=faceRegion(f,this.regionsByName,this.hidden);
   const on=this.isLit(f.id);
   c.set(on?SELECTED:regionColor(v,region));
   if(!on&&this.dimmed.has(region))c.lerp(DIM_TOWARD,DIM_SHARE);
   const normals=f.axis==null&&!on?this.vertexNormals(f):null;     // a curved face
   if(!on&&!normals)c.multiplyScalar(SHADE[f.axis]);
   for(let t=f.first_triangle;t<f.first_triangle+f.triangle_count;t++)
    for(let k=0;k<3;k++){
     const i=this.indices[3*t+k],s=normals?curvedShade(normals.get(i)):1;
     colors[3*i]=c.r*s;colors[3*i+1]=c.g*s;colors[3*i+2]=c.b*s;
    }
  }
  const g=new THREE.BufferGeometry();
  g.setAttribute('position',new THREE.BufferAttribute(this.positions,3));
  g.setAttribute('color',new THREE.BufferAttribute(colors,3));
  g.setIndex(new THREE.BufferAttribute(drawn(v,this.indices,shown).indices,1));
  this.mesh=new THREE.Mesh(g,this.material);
  const seg=[];
  for(let e=0;e<this.edgePositions.length/6;e++)if(shown.has(this.segmentFaces[2*e])||shown.has(this.segmentFaces[2*e+1]))
   for(let k=0;k<6;k++)seg.push(this.edgePositions[6*e+k]);
  const eg=new THREE.BufferGeometry();eg.setAttribute('position',new THREE.BufferAttribute(Float32Array.from(seg),3));
  this.edges=new THREE.LineSegments(eg,this.edgeMaterial);
  this.scene.add(this.mesh,this.edges);
  this.drawArrow();
  this.drawPicked();
  this.applySection();
  this.render();
 }

 /** The canvas point (CSS pixels) of a display point, or null when the section hides it. */
 projectPoint(x,y,z){
  if(this.section&&[x,y,z][this.section.axis]>this.section.at)return null;
  const [w,h]=this.size(),v=new THREE.Vector3(x,y,z).project(this.camera);
  return [(v.x+1)/2*w,(1-v.y)/2*h];
 }
 /** Highlight the segments [first, end) of each given edge ({first, end}); [] or null clears. */
 highlightEdges(edges){this.pickedEdges=edges&&edges.length?edges:null;if(this.view){this.drawPicked();this.render();}}
 drawPicked(){
  if(this.picked){this.scene.remove(this.picked);this.picked.geometry.dispose();this.picked=null;}
  if(!this.pickedEdges)return;
  const seg=[];for(const e of this.pickedEdges)for(let s=e.first;s<e.end;s++)for(let k=0;k<6;k++)seg.push(this.edgePositions[6*s+k]);
  const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(Float32Array.from(seg),3));
  this.picked=new THREE.LineSegments(g,this.pickedMaterial);this.picked.renderOrder=6;this.scene.add(this.picked);
 }

 /** Unit vertex normals of a face's triangles (the area-weighted sum of its triangles' normals). */
 vertexNormals(f){
  const sum=new Map(),p=this.positions,at=i=>[p[3*i],p[3*i+1],p[3*i+2]];
  for(let t=f.first_triangle;t<f.first_triangle+f.triangle_count;t++){
   const [a,b,c]=[0,1,2].map(k=>this.indices[3*t+k]),pa=at(a),pb=at(b),pc=at(c);
   const n=cross([pb[0]-pa[0],pb[1]-pa[1],pb[2]-pa[2]],[pc[0]-pa[0],pc[1]-pa[1],pc[2]-pa[2]]);
   for(const i of [a,b,c]){const s=sum.get(i)||[0,0,0];sum.set(i,[s[0]+n[0],s[1]+n[1],s[2]+n[2]]);}
  }
  for(const [i,s] of sum)sum.set(i,Math.hypot(...s)>0?norm(s):[0,0,1]);
  return sum;
 }

 /** Section: {axis:'x'|'y'|'z', at (document units)} keeps coordinate <= at; null removes it. */
 setSection(section,outline=null){
  this.section=section&&{axis:'xyz'.indexOf(section.axis),at:toFrame(this.view,section.axis,section.at)};
  if(this.outline){this.scene.remove(this.outline);this.outline.geometry.dispose();this.outline=null;}
  if(outline&&section){
   const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(decode(outline.segments,Float32Array),3));
   this.outline=new THREE.LineSegments(g,this.outlineMaterial);this.scene.add(this.outline);
  }
  this.applySection();this.render();
 }

 applySection(){
  const planes=[];
  if(this.section){
   const n=[0,0,0];n[this.section.axis]=-1;
   this.clip.set(new THREE.Vector3(...n),this.section.at);planes.push(this.clip);
  }
  this.material.clippingPlanes=planes;this.edgeMaterial.clippingPlanes=planes;
  this.material.needsUpdate=true;this.edgeMaterial.needsUpdate=true;
 }

 /** Bodies (regions) drawn washed out, as a study that leaves them out shows them; [] or null draws every body as before. */
 setDimmed(names){
  const next=new Set(names??[]);
  if(next.size===this.dimmed.size&&[...next].every(n=>this.dimmed.has(n)))return;
  this.dimmed=next;if(this.view)this.rebuild();
 }
 /** An arrow along a study's acceleration [x, y, z] (model axes), from the middle of the model, drawn over it; null removes it. */
 setArrow(vector){
  const a=Array.isArray(vector)&&vector.length===3&&vector.every(Number.isFinite)&&vector.some(x=>x!==0)?[...vector]:null;
  if(JSON.stringify(a)===JSON.stringify(this.arrowVector))return;
  this.arrowVector=a;if(this.view){this.drawArrow();this.render();}
 }
 drawArrow(){
  if(this.arrow){this.scene.remove(this.arrow);this.arrow.traverse(o=>{o.geometry?.dispose?.();o.material?.dispose?.();});this.arrow=null;}
  if(!this.arrowVector||!this.positions?.length)return;
  const p=this.positions,lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  for(let i=0;i<p.length;i+=3)for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],p[i+k]);hi[k]=Math.max(hi[k],p[i+k]);}
  const size=Math.hypot(...hi.map((h,k)=>h-lo[k]))||1,centre=lo.map((l,k)=>(l+hi[k])/2);
  // from the middle of the model's box, drawn over it, so it stays in view at any zoom that shows the model
  const dir=new THREE.Vector3(...this.arrowVector).normalize();
  // a solid rod and head, not a one-pixel line, which an edge of the model in line with it would hide
  const length=0.4*size,head=0.09*size,material=new THREE.MeshBasicMaterial({color:ARROW_COLOUR,depthTest:false});
  const rod=new THREE.Mesh(new THREE.CylinderGeometry(0.012*size,0.012*size,length-head,12),material);rod.position.y=(length-head)/2;
  const tip=new THREE.Mesh(new THREE.ConeGeometry(0.04*size,head,16),material);tip.position.y=length-head/2;
  this.arrow=new THREE.Group();this.arrow.add(rod,tip);this.arrow.position.set(...centre);
  this.arrow.quaternion.setFromUnitVectors(new THREE.Vector3(0,1,0),dir);
  this.arrow.name='acceleration';this.arrow.traverse(o=>{o.renderOrder=7;});
  this.scene.add(this.arrow);
 }
 setHidden(names){
  this.hidden=new Set(names);if(!this.view)return;
  if(this.selected!==null&&!this.shownFaces().has(this.selected))this.selected=null;
  this.rebuild();
 }
 select(face){this.selected=face;if(this.view)this.rebuild();}
 /** Y6b-1: the faces an open node names, drawn like the picked face. */
 mark(ids){const next=new Set(ids||[]);if(next.size===this.marked.size&&[...next].every(i=>this.marked.has(i)))return;this.marked=next;if(this.view)this.rebuild();}
 isLit(id){return id===this.selected||this.marked.has(id);}

 size(){const r=this.canvas.getBoundingClientRect();return [Math.max(1,r.width),Math.max(1,r.height)];}

 frame(){const [w,h]=this.size();return frameOf(this.cam,w,h);}

 render(){
  if(!this.view)return;
  const [w,h]=this.size();
  // only when it changed: setting the size allocates the whole drawing buffer again
  if(w!==this.drawnSize?.[0]||h!==this.drawnSize[1]){this.renderer.setSize(w,h,false);this.drawnSize=[w,h];}
  const f=frameOf(this.cam,w,h),cam=this.camera;
  cam.left=-f.halfWidth;cam.right=f.halfWidth;cam.top=f.halfHeight;cam.bottom=-f.halfHeight;
  cam.near=f.near;cam.far=f.far;
  cam.position.set(...f.position);cam.up.set(...this.cam.up);cam.lookAt(...this.cam.target);
  cam.updateProjectionMatrix();
  this.renderer.render(this.scene,cam);
  this.drawTriad(f);
 }

 /** P2: draw the x/y/z triad for the camera frame f, over the canvas's bottom-left corner in its container (P11). */
 drawTriad(f){
  const parent=this.canvas.parentElement;if(!parent||!globalThis.document)return;
  if(!this.triad){
   const svg=document.createElementNS(SVG,'svg');svg.setAttribute('class','m3-triad');svg.setAttribute('aria-hidden','true');
   svg.setAttribute('focusable','false');svg.setAttribute('viewBox',`0 0 ${TRIAD.size} ${TRIAD.size}`);
   svg.setAttribute('width',TRIAD.size);svg.setAttribute('height',TRIAD.size);
   this.triadParts={};
   for(const a of ['x','y','z']){
    const line=document.createElementNS(SVG,'line'),label=document.createElementNS(SVG,'text');
    line.setAttribute('data-axis',a);line.setAttribute('stroke',TRIAD.colour[a]);line.setAttribute('stroke-width','2');line.setAttribute('stroke-linecap','round');
    label.setAttribute('fill',TRIAD.colour[a]);label.setAttribute('font-size','11');label.setAttribute('text-anchor','middle');label.setAttribute('dominant-baseline','central');label.textContent=a;
    svg.append(line,label);this.triadParts[a]={line,label};
   }
   this.triad=svg;
  }
  if(this.triad.parentElement!==parent){
   if(getComputedStyle(parent).position==='static')parent.style.position='relative';
   parent.append(this.triad);
  }
  // P11: at the canvas's bottom-left corner, wherever the canvas sits in its container
  const at=triadPlacement(this.canvas.getBoundingClientRect(),parent.getBoundingClientRect(),{size:TRIAD.size,inset:8,
   borderLeft:parent.clientLeft,borderTop:parent.clientTop,scrollLeft:parent.scrollLeft,scrollTop:parent.scrollTop});
  this.triad.style.left=`${at.left}px`;this.triad.style.top=`${at.top}px`;this.triad.style.bottom='auto';
  const c=TRIAD.centre,L=TRIAD.length;
  for(const {axis,dx,dy} of triadAxes(f)){const {line,label}=this.triadParts[axis];
   line.setAttribute('x1',c);line.setAttribute('y1',c);line.setAttribute('x2',c+L*dx);line.setAttribute('y2',c+L*dy);
   label.setAttribute('x',c+(L+7)*dx);label.setAttribute('y',c+(L+7)*dy);}
 }

 /** Wire preview in the same centred, metre-based frame as the server display. */
 previewSolid(solid){
  if(this.preview){this.scene.remove(this.preview);this.preview.geometry.dispose();this.preview.material.dispose();this.preview=null;}
  if(solid){
   const {origin_m,metres_per_unit}=this.view,points=solid.profile.points,vertices=[];
   const vertex=(p,z)=>vertices.push(...[...p,z].map((v,k)=>v*metres_per_unit-origin_m[k]));
   points.forEach((p,i)=>{
    const q=points[(i+1)%points.length];
    for(const z of [solid.zmin,solid.zmax]){vertex(p,z);vertex(q,z);}
    vertex(p,solid.zmin);vertex(p,solid.zmax);
   });
   const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.Float32BufferAttribute(vertices,3));
   this.preview=new THREE.LineSegments(g,new THREE.LineBasicMaterial({color:0x007e86,depthTest:false}));
   this.preview.renderOrder=5;this.scene.add(this.preview);
  }
  this.render();
 }

 /** The face at a canvas point (CSS pixels), or null. */
 pickAt(px,py){
  if(!this.view)return null;
  const hit=pick(rayAt(this.frame(),px,py),this.positions,this.indices,this.owner,this.shownFaces(),this.section);
  return hit?hit.face:null;
 }

 setView(name){this.cam={...viewCamera(this.view,name),zoom:this.cam.zoom,target:this.cam.target};this.changed(name);}
 fit(){this.cam=fit(this.cam);this.changed('fit');}
 orbit(yaw,pitch){this.cam=orbit(this.cam,yaw,pitch);this.changed('rotate');}
 pan(fx,fy){this.cam=pan(this.cam,this.frame(),fx,fy);this.changed('pan');}
 zoom(factor){this.cam=zoomBy(this.cam,factor);this.changed('zoom');}
 changed(what){this.render();this.onCamera(what,this.cam);}

 _controls(){
  const c=this.canvas;let drag=null;
  // P3: a press on the view (a click or a drag) or its focus (Tab) engages it, so the wheel then zooms it; a press
  // elsewhere, or focus moving to another element, ends that. Engaged is kept apart from focus, since a pick that
  // re-renders the page moves the canvas and so drops its focus.
  this.engaged=false;
  c.addEventListener('pointerdown',e=>{drag={x:e.clientX,y:e.clientY,moved:false,pan:e.shiftKey||e.button===2,engagedBefore:this.engaged||document.activeElement===c};c.setPointerCapture(e.pointerId);
   this.engaged=true;if(c.tabIndex>=0&&document.activeElement!==c)c.focus({preventScroll:true});});
  c.addEventListener('focus',()=>{this.engaged=true;});
  c.addEventListener('blur',e=>{if(e.relatedTarget)this.engaged=false;});
  document.addEventListener('pointerdown',e=>{if(e.target!==c)this.engaged=false;},true);
  c.addEventListener('pointermove',e=>{
   if(!drag)return;const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
   if(Math.abs(dx)+Math.abs(dy)<3&&!drag.moved)return;
   drag.moved=true;drag.x=e.clientX;drag.y=e.clientY;
   const [w,h]=this.size();
   if(drag.pan)this.pan(-2*dx/w,2*dy/h);else this.orbit(-dx*0.01,-dy*0.01);
  });
  c.addEventListener('pointerup',e=>{
   // CAD stage 5a: in edge mode a click hands its canvas point to the edge picker instead of picking a face
   if(drag&&!drag.moved&&this.edgePick){const r=c.getBoundingClientRect();this.edgePick(e.clientX-r.left,e.clientY-r.top);drag=null;return;}
   // P13: the click that engages the view picks only a face it hits; on empty space it leaves the pick
   if(drag&&!drag.moved){const r=c.getBoundingClientRect();const face=this.pickAt(e.clientX-r.left,e.clientY-r.top);
    if(clickAction({engagedBefore:drag.engagedBefore,hit:face!==null})==='pick'){this.select(face);this.onPick(face);}}
   drag=null;
  });
  c.addEventListener('contextmenu',e=>e.preventDefault());
  // P3: the wheel zooms only an engaged view (focused), or with Ctrl or Cmd; otherwise it is left to scroll the page
  c.addEventListener('wheel',e=>{if(!wheelZooms({focused:this.engaged||document.activeElement===c,ctrlKey:e.ctrlKey,metaKey:e.metaKey}))return;
   e.preventDefault();this.zoom(e.deltaY<0?1.15:1/1.15);},{passive:false});
  c.addEventListener('keydown',e=>{
   const keys={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]};
   let done=true;
   if(e.key in keys){const [a,b]=keys[e.key];if(e.shiftKey)this.pan(-0.1*a,0.1*b);else this.orbit(a*STEP,b*STEP);}
   else if(e.key==='+'||e.key==='=')this.zoom(1.25);
   else if(e.key==='-'||e.key==='_')this.zoom(1/1.25);
   else if(e.key==='f'||e.key==='F')this.fit();
   else if(e.key==='0'||e.key==='i'||e.key==='I')this.setView('iso');
   else if(KEY_VIEWS[e.key])this.setView(KEY_VIEWS[e.key]);
   else done=false;
   if(done)e.preventDefault();
  });
 }
}

/** Keys 1-6 choose +X, -X, +Y, -Y, +Z, -Z; 0 or I the isometric view. */
export const KEY_VIEWS={'1':'+x','2':'-x','3':'+y','4':'-y','5':'+z','6':'-z'};
export {VIEWS};
