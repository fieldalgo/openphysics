// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {sketchGrid,sketchPoint,svgNode} from './workspace-sketch-plane.mjs';
import {drawCadRectangle} from './workspace-cad-document.mjs';
import {CAD_UNITS} from './workspace-cad-schema.mjs';

const blankGrid={xmin:-10,xmax:40,ymin:-10,ymax:25};
function fitSketch(lines){
 const points=lines.flat(),xs=points.map(p=>p[0]),ys=points.map(p=>p[1]);
 const left=Math.min(...xs),right=Math.max(...xs),bottom=Math.min(...ys),top=Math.max(...ys);
 const margin=Math.max(right-left,top-bottom)*0.2;
 return {xmin:left-margin,xmax:right+margin,ymin:bottom-margin,ymax:top+margin};
}

export function mountCadPlane(host,doc,reply,{word,apply,drafts,onDraft,discard}){
 const outline=reply.lines_mm,domain=outline?fitSketch(outline):blankGrid;
 const hint=document.createElement('p');hint.className='sketch-help';hint.setAttribute('role','status');host.append(hint);
 const svg=svgNode(host,'svg',{class:'sketch-plane',id:'cad-plane',tabindex:0,'aria-label':word('XY sketch plane','XY 스케치 평면')});
 const {span}=sketchGrid(svg,domain),ink=svgNode(svg,'g',{class:'sketch-ink'});
 if(outline){
  hint.textContent=word('Closed profile','닫힌 윤곽')+' · '+reply.area_mm2.toLocaleString()+' mm² · '+word('Degrees of freedom','자유도')+' '+reply.degrees_of_freedom;
  for(const [a,b] of outline)svgNode(ink,'polyline',{points:a[0]+','+(-a[1])+' '+b[0]+','+(-b[1])});
  return;
 }
 let first=drafts.get('corner');
 const instruction=()=>first?word('Click the opposite corner. Esc cancels.','대각선 반대쪽 꼭짓점을 클릭하세요. Esc로 취소합니다.'):
  word('Rectangle on XY. Click the first corner. Points snap to 1 mm.','XY 직사각형의 첫 꼭짓점을 클릭하세요. 점은 1 mm 간격에 맞춰집니다.');
 function draw(p){
  ink.replaceChildren();
  if(!first)return;
  const [x,y]=first;
  if(p){
   const [u,v]=p;
   svgNode(ink,'polygon',{class:'closed',points:[[x,-y],[u,-y],[u,-v],[x,-v]].map(pt=>pt.join(',')).join(' ')});
   svgNode(ink,'text',{x:(x+u)/2,y:-Math.max(y,v)-span*.02,'text-anchor':'middle','font-size':span*.035},
    Math.abs(u-x)+' × '+Math.abs(v-y)+' mm');
  }
  svgNode(ink,'circle',{cx:x,cy:-y,r:span*.009});
 }
 const snap=e=>sketchPoint(svg,domain,e)?.map(Math.round);
 hint.textContent=instruction();draw();
 const cancel=document.createElement('button');cancel.type='button';cancel.textContent=word('Cancel rectangle','직사각형 취소');
 cancel.hidden=!first;cancel.onclick=discard;host.append(cancel);
 svg.onkeydown=e=>{if(e.key==='Escape'&&first){e.preventDefault();discard();}};
 svg.onpointermove=e=>draw(snap(e));svg.onpointerleave=()=>draw();
 svg.onclick=e=>{
  const p=snap(e);if(!p)return;
  if(!first){
   first=p;onDraft('corner',p,null);hint.textContent=instruction();cancel.hidden=false;svg.focus();draw();return;
  }
  if(first[0]===p[0]||first[1]===p[1]){
   hint.textContent=word('Choose a corner with a different X and Y.','X와 Y가 모두 다른 꼭짓점을 클릭하세요.');return;
  }
  const toUnits=xy=>xy.map(v=>v/CAD_UNITS[doc.unit]);
  apply(drawCadRectangle(doc,toUnits(first),toUnits(p)));
 };
}
