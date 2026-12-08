// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {cadDimensions,editCad} from './workspace-cad-document.mjs';
import {CAD_UNITS} from './workspace-cad-schema.mjs';

/** Restrict side dragging to a rectangle with one fixed corner and two driving lengths.
 * Measure the plane and outward direction on the solved body, including reversed sketches. */
function sideControl(doc,reply,face,word){
 const sketch=doc.commands.find(c=>c.op==='sketch'),rules=sketch.constraints,lines=sketch.lines;
 const anchors=rules.filter(r=>['origin','fixed'].includes(r.kind));
 const lengths=rules.filter(r=>r.kind==='length');
 const directions=new Map(rules.filter(r=>['horizontal','vertical'].includes(r.kind)).map(r=>[r.line,r.kind]));
 const unsupported=()=>new Error(word('This face has no independently driven rectangular dimension.',
  '이 면에는 독립적으로 변경할 수 있는 직사각형 치수가 없습니다.'));
 if(lines.length!==4||anchors.length!==1||lengths.length!==2||directions.size!==4||rules.length!==7)throw unsupported();
 const id=face.reference.split('/').at(-1),parent=doc.commands.find(c=>c.op==='split_side'&&c.children.includes(id));
 const line=lines.find(l=>l.id===(parent?.line??id));
 if(!line)throw unsupported();
 if([line.start,line.end].includes(anchors[0].point))throw new Error(word('The sketch anchor fixes this side. Drag the opposite side.',
  '스케치 기준점에 고정된 면입니다. 반대쪽 옆면을 끌어 주세요.'));
 const direction=directions.get(line.id),axis=direction==='vertical'?0:1;
 const driving=lengths.filter(r=>directions.get(r.line)!==direction);
 if(driving.length!==1)throw unsupported();
 const {min,max}=reply.bodies[0].measure.bbox,plane=face.centroid_mm[axis],span=max[axis]-min[axis];
 const sign=plane>(min[axis]+max[axis])/2?1:-1;
 if(Math.abs(plane-(sign>0?max[axis]:min[axis]))>1e-8*Math.max(1,span))throw unsupported();
 return {axis,sign,plane,id:driving[0].id,label:axis===0?word('Width','너비'):word('Height','높이')};
}

/** The faces of a protocol 4 reply in display order: body by body (contract v5 section 7). */
const facesOf=reply=>reply.bodies.flatMap(b=>b.face_table);

export function cadPull({document:doc,reply,word},picked){
 const face=facesOf(reply)[picked.id],role=face?.reference?.split('/')[3];
 if(role==='start')throw new Error(word('The sketch plane fixes the start face. Drag the end face.',
  '시작면은 스케치 평면에 고정되어 있습니다. 끝면을 끌어 주세요.'));
 if(role!=='end'&&role!=='side')throw new Error(word('Select a named extrusion face.','이름이 있는 돌출 면을 선택하세요.'));
 const cap=role==='end',side=cap?null:sideControl(doc,reply,face,word);
 const axis=cap?2:side.axis,sign=cap?1:side.sign,normal=[0,0,0];normal[axis]=sign;
 const label=cap?word('Extrusion depth','돌출 깊이'):side.label;
 const mmPerUnit=CAD_UNITS[doc.unit];
 // The extrusion's depth and outline come from the document and the solved sketch points.
 const feature=doc.commands.find(c=>c.op==='extrude'&&c.id===face.reference.split('/')[1]);
 const depth=feature.depth*mmPerUnit,sketch=doc.commands.find(c=>c.op==='sketch'&&c.id===feature.sketch);
 const outline=sketch.lines.filter(l=>!l.construction).map(l=>reply.points_mm[l.start]);
 const initial=cap?depth:cadDimensions(doc).get(side.id)*mmPerUnit;
 return {normal,label,update(delta){
  const step=Math.round(delta*10)/10,value=Number((initial+step).toPrecision(14));
  if(value<1e-5||value>1e6)throw new Error(word('The requested dimension is outside the CAD range.','요청 치수가 CAD 허용 범위를 벗어났습니다.'));
  const points=outline.map(p=>{
   const q=p.slice();
   if(!cap&&Math.abs(q[axis]-side.plane)<1e-9*Math.max(initial,1))q[axis]+=sign*step;
   return q;
  });
  return {label:label+' · '+value+' mm',preview:{profile:{points},zmin:0,zmax:cap?value:depth},
   value:step===0?null:editCad(doc,cap?[]:[[side.id,value/mmPerUnit]],cap?value/mmPerUnit:undefined)};
 }};
}
