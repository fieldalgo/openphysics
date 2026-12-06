// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {extrudeOutline} from './workspace-sketch-solid.mjs';

export function newSketch(domain, material) {
  const base = Math.max(domain.zmin, Math.min(0, domain.zmax));
  const height = (domain.zmax-domain.zmin)/10 * (base === domain.zmax ? -1 : 1);
  return {points: [], closed: false, base: String(base), height: String(Number(height.toPrecision(6))), material};
}

const NS = 'http://www.w3.org/2000/svg';
export function svgNode(parent, name, attributes, text) {
  const node = document.createElementNS(NS,name);
  for (const [key,value] of Object.entries(attributes)) node.setAttribute(key,value);
  if (text !== undefined) node.textContent=text;
  parent.append(node);
  return node;
}

export function sketchGrid(svg,domain){
  const dx=domain.xmax-domain.xmin, dy=domain.ymax-domain.ymin;
  const span=Math.max(dx,dy), pad=span*.09;
  svg.setAttribute('viewBox',[domain.xmin-pad,-domain.ymax-pad,dx+2*pad,dy+2*pad].join(' '));
  const grid=svgNode(svg,'g',{'class':'sketch-grid'});
  const power=10**Math.floor(Math.log10(span/8));
  const step=[1,2,5,10].map(k=>k*power).find(v=>span/v<=12);
  function line(x1,y1,x2,y2,axis) {svgNode(grid,'line',{x1,y1:-y1,x2,y2:-y2,'class':axis?'sketch-axis':''});}
  function label(x,y,value){svgNode(grid,'text',{x,y,'font-size':span*.026},value);}
  for(let x=Math.ceil(domain.xmin/step)*step; x<=domain.xmax+step*.00001; x+=step){
    line(x,domain.ymin,x,domain.ymax,Math.abs(x)<step*.001);
    label(x,-domain.ymin+pad*.5,Number(x.toPrecision(5)));
  }
  for(let y=Math.ceil(domain.ymin/step)*step; y<=domain.ymax+step*.00001; y+=step){
    line(domain.xmin,y,domain.xmax,y,Math.abs(y)<step*.001);
    label(domain.xmin-pad*.82,-y,Number(y.toPrecision(5)));
  }
  label(domain.xmax+pad*.2,-domain.ymin,'X'); label(domain.xmin,-domain.ymax-pad*.25,'Y');
  return {span,grid};
}

export function sketchPoint(svg,domain,event) {
  const matrix=svg.getScreenCTM(); if(!matrix)return null;
  const pos=new DOMPoint(event.clientX,event.clientY).matrixTransform(matrix.inverse());
  if(pos.x<domain.xmin||pos.x>domain.xmax||-pos.y<domain.ymin||-pos.y>domain.ymax)return null;
  return [pos.x,-pos.y].map(v=>Number(v.toPrecision(6)));
}

export function mountSketch(host, draft, {domain, unit, materials, features, finish, cancel}) {
  host.innerHTML = '<div class="sketch-actions"><strong id="m3-sketch-heading">XY sketch</strong><button data-close-loop>Close outline</button><button data-back-point>Remove last point</button><button data-cancel-sketch>Cancel sketch</button></div>' +
    '<p class="sketch-help">Click to place corners. Click the first point to close the outline.</p>' +
    '<svg class="sketch-plane" aria-labelledby="m3-sketch-heading" tabindex="0"></svg>' +
    '<div class="sketch-actions"><label><span>Plane Z</span> <input type="number" step="any" data-base></label>' +
    '<label><span>Extrusion height</span> <input type="number" step="any" data-height></label><span data-unit></span>' +
    '<label><span>Material</span> <select data-sketch-material translate="no"></select></label><button data-extrude>Extrude solid</button></div>' +
    '<p role="status" class="sketch-status"></p>';
  const element = selector => host.querySelector(selector);
  const svg = element('svg'), status = element('[role=status]');
  const close = element('[data-close-loop]'), back = element('[data-back-point]'), extrude = element('[data-extrude]');
  const base = element('[data-base]'), height = element('[data-height]'), select = element('select');
  base.value=draft.base; height.value=draft.height; element('[data-unit]').textContent=unit;
  for (const material of materials) select.add(new Option(material,material));
  select.value=draft.material;
  base.oninput=()=>{draft.base=base.value;}; height.oninput=()=>{draft.height=height.value;};
  select.onchange=()=>{draft.material=select.value;};
  const {span,grid}=sketchGrid(svg,domain);
  const coords=points=>points.map(([x,y])=>[x,-y].join(',')).join(' ');
  for(const feature of features) if(feature.profile?.type==='polygon' && feature.profile.points.flat().every(Number.isFinite))
    svgNode(grid,'polygon',{'class':'sketch-reference',points:coords(feature.profile.points)});
  const ink=svgNode(svg,'g',{'class':'sketch-ink'});
  function draw(hover) {
    ink.replaceChildren();
    svgNode(ink,draft.closed?'polygon':'polyline',{points:coords(draft.points),'class':draft.closed?'closed':''});
    if (!draft.closed && hover && draft.points.length)
      svgNode(ink,'polyline',{points:coords([draft.points.at(-1),hover]),'class':'guide'});
    for(const [i,[x,y]] of draft.points.entries()) svgNode(ink,'circle',{cx:x,cy:-y,r:span*(i===0?.011:.006)});
    close.disabled=draft.closed||draft.points.length<3; back.disabled=!draft.points.length; extrude.disabled=!draft.closed;
  }
  function outlineClosed() {
    // Validate the footprint independently of the height inputs.
    try {extrudeOutline(features,draft.points,domain.zmin,domain.zmax-domain.zmin,draft.material,domain);}
    catch(e){status.textContent=e.message;return;}
    draft.closed=true; status.textContent='Set the height and extrude the solid.'; draw();
  }
  const point=event=>sketchPoint(svg,domain,event);
  svg.onpointermove=e=>draw(point(e)); svg.onpointerleave=()=>draw();
  svg.onclick=e=>{
    if(draft.closed)return;
    const p=point(e); if(!p)return;
    const first=draft.points[0];
    if(draft.points.length>=3 && Math.hypot(p[0]-first[0],p[1]-first[1])*svg.getScreenCTM().a<10){outlineClosed();return;}
    draft.points.push(p); status.textContent=''; draw();
  };
  close.onclick=outlineClosed;
  back.onclick=()=>{if(draft.closed)draft.closed=false;else draft.points.pop();status.textContent='';draw();};
  element('[data-cancel-sketch]').onclick=cancel;
  host.onkeydown=e=>{if(e.key==='Escape'){e.preventDefault();cancel();}};
  extrude.onclick=()=>{
    try{
      const solid=extrudeOutline(features,draft.points,base.valueAsNumber,height.valueAsNumber,select.value,domain);
      finish(solid);
    }catch(e){status.textContent=e.message;}
  };
  draw();
}
