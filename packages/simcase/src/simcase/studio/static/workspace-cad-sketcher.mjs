// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The version 5 sketcher (cad_document_v5.md sections 4, 5 and 9): line, circle and arc tools,
// snaps that write explicit constraints in the same edit, construction curves, constraint and
// dimension editing, and the sketch diagnostics in English and Korean.
//
// The editing functions are pure: each returns a new document (one history entry) or throws a
// CadRefusal, and never changes its input. New IDs come from next_id (allocateIds). Nothing implicit
// is stored: a snap writes its constraint in the same document, a grid snap only sets coordinates.
import {allocateIds,cadSweepsNaming} from './workspace-cad-schema.mjs';
import {CadRefusal} from './workspace-cad-selection.mjs';
import {cadLabel} from './workspace-cad-history.mjs';
import {cadDiagnostics,cadText} from './workspace-cad-ko.mjs';
import {planeAxes,sketchPoints,sketchReport} from './workspace-cad-plane.mjs';
import {sketchGrid,sketchPoint,svgNode} from './workspace-sketch-plane.mjs';

export const SKETCH_TOOLS=Object.freeze(['select','line','circle','arc']);
/** Constraint kinds whose value Studio edits in place (section 5). */
export const DIMENSION_KINDS=Object.freeze(['length','coordinate','distance','radius','diameter','angle']);
/** The fields of each constraint kind, in the order the add-constraint form asks for them. */
export const CONSTRAINT_FIELDS=Object.freeze({
 fixed:['point'],origin:['point'],coincident:['points'],point_on:['point','curve'],midpoint:['point','line'],
 horizontal:['line'],vertical:['line'],parallel:['lines'],perpendicular:['lines'],equal:['curves'],
 tangent:['curves'],concentric:['curves'],length:['line','value'],coordinate:['point','axis','value'],
 distance:['from','to','value'],radius:['curve','value'],diameter:['curve','value'],angle:['lines','value']});

const CURVE_LISTS=['lines','arcs','circles'];
const clone=x=>structuredClone(x);
const near=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1]);

export function findSketch(doc,id){
 const sketch=doc.commands.find(c=>c.op==='sketch'&&c.id===id);
 if(!sketch)throw new CadRefusal('CAD_ID_UNKNOWN',`No sketch ${id}.`,{sketch:id});
 return sketch;
}
/** Every curve of a sketch with its list name: [{list, curve}]. */
export function sketchCurves(sketch){
 return CURVE_LISTS.flatMap(list=>(sketch[list]??[]).map(curve=>({list,curve})));
}
const curveOf=(sketch,id)=>sketchCurves(sketch).find(c=>c.curve.id===id)??null;

/** The point and curve IDs a constraint refers to. */
export function constraintEntities(rule){
 const out=[];
 for(const key of ['point','line','curve','from','to'])if(typeof rule[key]==='string')out.push(rule[key]);
 for(const key of ['points','lines','curves'])if(Array.isArray(rule[key]))out.push(...rule[key]);
 return out;
}

/** A copy of doc with sketch `id` changed by edit(sketch, named) where named is the doc after allocating ids. */
function editSketch(doc,id,prefixes,edit){
 findSketch(doc,id);
 const {doc:named,ids}=allocateIds(doc,prefixes);
 const next=clone(named),sketch=next.commands.find(c=>c.op==='sketch'&&c.id===id);
 for(const list of ['arcs','circles'])sketch[list]??=[];
 edit(sketch,ids);
 // a dimension that a sweep names stays (version 12 section 7)
 const before=findSketch(doc,id);
 for(const r of before.constraints)if(!sketch.constraints.some(k=>k.id===r.id)){
  const dependents=cadSweepsNaming(doc,'dimension',`${id}/${r.id}`);
  if(dependents.length)throw new CadRefusal('CAD_FEATURE_IN_USE',`${id}/${r.id} is swept by ${dependents.join(', ')}. Change the sweep first.`,
   {dimension:`${id}/${r.id}`,dependents});
 }
 return next;
}

// ---- snapping -----------------------------------------------------------------------------------

/** The closest point of segment a-b to p and its parameter. */
function onSegment(p,a,b){
 const d=[b[0]-a[0],b[1]-a[1]],len2=d[0]*d[0]+d[1]*d[1];
 const t=len2?Math.max(0,Math.min(1,((p[0]-a[0])*d[0]+(p[1]-a[1])*d[1])/len2)):0;
 return {xy:[a[0]+d[0]*t,a[1]+d[1]*t],t};
}
const angleOf=(c,p)=>Math.atan2(p[1]-c[1],p[0]-c[0]);
/** Whether angle θ lies on the counterclockwise sweep from a0 to a1. */
function onSweep(theta,a0,a1){
 const tau=2*Math.PI,norm=x=>((x%tau)+tau)%tau;
 return norm(theta-a0)<=norm(a1-a0)+1e-12;
}

/**
 * What a cursor at p (sketch units) snaps to, within tolerance tol: an existing point, a line's
 * midpoint, a curve, else the grid (step units; 0 keeps p). Returns {kind, xy, point|line|curve}.
 * skip: point IDs not to snap to (the curve being drawn).
 */
export function snapPoint(sketch,solved,p,tol,step=0,skip=[]){
 const pos=id=>solved.get(id)??sketch.points.find(q=>q.id===id)?.xy;
 let best=null;
 const consider=(hit,d,rank)=>{if(d<=tol&&(!best||rank<best.rank||(rank===best.rank&&d<best.d)))best={...hit,d,rank};};
 for(const q of sketch.points)if(!skip.includes(q.id)){const xy=pos(q.id);consider({kind:'point',point:q.id,xy},near(p,xy),0);}
 for(const l of sketch.lines??[]){
  const a=pos(l.start),b=pos(l.end),m=[(a[0]+b[0])/2,(a[1]+b[1])/2];
  consider({kind:'midpoint',line:l.id,xy:m},near(p,m),1);
  const s=onSegment(p,a,b);consider({kind:'curve',curve:l.id,xy:s.xy},near(p,s.xy),2);
 }
 for(const c of sketch.circles??[]){
  const o=pos(c.center),r=c.r,theta=angleOf(o,p),xy=[o[0]+r*Math.cos(theta),o[1]+r*Math.sin(theta)];
  if(near(p,o)>0)consider({kind:'curve',curve:c.id,xy},Math.abs(near(p,o)-r),2);
 }
 for(const a of sketch.arcs??[]){
  const o=pos(a.center),s=pos(a.start),e=pos(a.end),r=near(s,o),theta=angleOf(o,p);
  if(near(p,o)>0&&onSweep(theta,angleOf(o,s),angleOf(o,e)))
   consider({kind:'curve',curve:a.id,xy:[o[0]+r*Math.cos(theta),o[1]+r*Math.sin(theta)]},Math.abs(near(p,o)-r),2);
 }
 if(best){const {d,rank,...hit}=best;return hit;}
 return {kind:'grid',xy:step>0?p.map(v=>Number((Math.round(v/step)*step).toPrecision(12))):[...p]};
}

/** A horizontal or vertical snap of a line from `from` to p: {kind, xy} or null. */
export function axisSnap(from,p,tol){
 if(Math.abs(p[1]-from[1])<=tol&&Math.abs(p[0]-from[0])>tol)return {kind:'horizontal',xy:[p[0],from[1]]};
 if(Math.abs(p[0]-from[0])<=tol&&Math.abs(p[1]-from[1])>tol)return {kind:'vertical',xy:[from[0],p[1]]};
 return null;
}

/** The constraint a point snap writes for new point `point`, without its ID; null for the grid. */
function snapRule(snap,point){
 if(!snap||snap.kind==='grid')return null;
 if(snap.kind==='point')return {kind:'coincident',points:[snap.point,point]};
 if(snap.kind==='midpoint')return {kind:'midpoint',point,line:snap.line};
 if(snap.kind==='curve')return {kind:'point_on',point,curve:snap.curve};
 throw new CadRefusal('CAD_SCHEMA',`Unknown snap ${snap.kind}.`);
}
const ruleCount=snaps=>snaps.filter(s=>s&&s.kind!=='grid').length;
function writeRules(sketch,rules,ids){
 let n=0;
 for(const rule of rules)if(rule)sketch.constraints.push({id:ids[n++],...rule});
}

// ---- drawing ------------------------------------------------------------------------------------

/**
 * Add a line from `start` to `end`, each {xy, snap}, and an optional axis snap ('horizontal' or
 * 'vertical'). New points p<n>, line l<n>, constraints k<n>. One edit.
 */
export function addLine(doc,id,start,end,{axis=null}={}){
 if(near(start.xy,end.xy)===0)throw new CadRefusal('CAD_SKETCH_PROFILE','A line needs two distinct ends.');
 const snaps=[start.snap,end.snap],k=ruleCount(snaps)+(axis?1:0);
 return editSketch(doc,id,['p','p','l',...Array(k).fill('k')],(sketch,[a,b,l,...ks])=>{
  sketch.points.push({id:a,xy:[...start.xy]},{id:b,xy:[...end.xy]});
  sketch.lines.push({id:l,start:a,end:b});
  writeRules(sketch,[snapRule(start.snap,a),snapRule(end.snap,b),axis?{kind:axis,line:l}:null],ks);
 });
}

/** Add a circle about `center` {xy, snap} with starting radius r. */
export function addCircle(doc,id,center,r){
 if(!(r>0))throw new CadRefusal('CAD_RANGE','A circle needs a positive radius.');
 const k=ruleCount([center.snap]);
 return editSketch(doc,id,['p','circle',...Array(k).fill('k')],(sketch,[c,circle,...ks])=>{
  sketch.points.push({id:c,xy:[...center.xy]});
  sketch.circles.push({id:circle,center:c,r});
  writeRules(sketch,[snapRule(center.snap,c)],ks);
 });
}

/**
 * Add an arc about `center` from `start` counterclockwise to `end` (each {xy, snap}). The end is put
 * on the start radius, as the solver will keep it.
 */
export function addArc(doc,id,center,start,end){
 const r=near(start.xy,center.xy);
 if(!(r>0))throw new CadRefusal('CAD_RANGE','An arc needs a positive radius.');
 const theta=angleOf(center.xy,end.xy),round=v=>Math.abs(v)<1e-12*r?0:Number(v.toPrecision(12));
 const onRadius=[center.xy[0]+r*Math.cos(theta),center.xy[1]+r*Math.sin(theta)].map(round);
 if(near(onRadius,start.xy)<1e-12*Math.max(1,r))throw new CadRefusal('CAD_SKETCH_PROFILE','An arc needs distinct start and end points.');
 const endXy=end.snap&&end.snap.kind!=='grid'?[...end.xy]:onRadius;
 const snaps=[center.snap,start.snap,end.snap],k=ruleCount(snaps);
 return editSketch(doc,id,['p','p','p','arc',...Array(k).fill('k')],(sketch,[c,s,e,arc,...ks])=>{
  sketch.points.push({id:c,xy:[...center.xy]},{id:s,xy:[...start.xy]},{id:e,xy:endXy});
  sketch.arcs.push({id:arc,center:c,start:s,end:e});
  writeRules(sketch,[snapRule(center.snap,c),snapRule(start.snap,s),snapRule(end.snap,e)],ks);
 });
}

/** Add a lone point (a hole centre), with its snap. */
export function addPoint(doc,id,at){
 const k=ruleCount([at.snap]);
 return editSketch(doc,id,['p',...Array(k).fill('k')],(sketch,[p,...ks])=>{
  sketch.points.push({id:p,xy:[...at.xy]});
  writeRules(sketch,[snapRule(at.snap,p)],ks);
 });
}

/**
 * Add a point at coordinates [x, y] of the plane frame, fixed by two `coordinate` dimensions in the
 * same edit (a hole centre typed in: the sketch stays fully constrained, so a feature that uses it
 * still replays).
 */
export function addDimensionedPoint(doc,id,[x,y]){
 for(const v of [x,y])if(typeof v!=='number'||!Number.isFinite(v))throw new CadRefusal('CAD_RANGE','A point needs finite coordinates.');
 return editSketch(doc,id,['p','k','k'],(sketch,[p,kx,ky])=>{
  sketch.points.push({id:p,xy:[x,y]});
  sketch.constraints.push({id:kx,kind:'coordinate',point:p,axis:'x',value:x},{id:ky,kind:'coordinate',point:p,axis:'y',value:y});
 });
}

/** Set or clear `construction` on a curve; false is written by leaving the key out. */
export function setConstruction(doc,id,curveId,on){
 const found=curveOf(findSketch(doc,id),curveId);
 if(!found)throw new CadRefusal('CAD_ID_UNKNOWN',`No curve ${curveId}.`,{curve:curveId});
 return editSketch(doc,id,[],sketch=>{
  const curve=sketch[found.list].find(c=>c.id===curveId);
  if(on)curve.construction=true;else delete curve.construction;
 });
}

/**
 * Delete entities (curves or points) of a sketch, with every constraint that refers to them and the
 * points no remaining curve uses. One edit.
 */
export function deleteEntities(doc,id,ids){
 const sketch=findSketch(doc,id),gone=new Set(ids);
 for(const x of ids)if(!curveOf(sketch,x)&&!sketch.points.some(p=>p.id===x))throw new CadRefusal('CAD_ID_UNKNOWN',`No sketch entity ${x}.`,{entity:x});
 return editSketch(doc,id,[],s=>{
  for(const list of CURVE_LISTS)s[list]=s[list].filter(c=>!gone.has(c.id));
  const used=new Set();
  for(const {curve} of sketchCurves(s))for(const key of ['start','end','center'])if(curve[key])used.add(curve[key]);
  // a point that only a deleted curve used goes with it; a lone point the user did not delete stays
  const before=new Set();
  for(const {curve} of sketchCurves(sketch))for(const key of ['start','end','center'])if(curve[key])before.add(curve[key]);
  s.points=s.points.filter(p=>!gone.has(p.id)&&(used.has(p.id)||!before.has(p.id)));
  const alive=new Set([...s.points.map(p=>p.id),...sketchCurves(s).map(c=>c.curve.id)]);
  s.constraints=s.constraints.filter(r=>constraintEntities(r).every(e=>alive.has(e)));
 });
}

// ---- constraints and dimensions -----------------------------------------------------------------

/** Check a new constraint's fields against its kind and the sketch's entities. */
function checkRule(sketch,rule){
 const fields=CONSTRAINT_FIELDS[rule.kind];
 if(!fields)throw new CadRefusal('CAD_SCHEMA',`Unknown constraint kind ${rule.kind}.`,{kind:rule.kind});
 const points=new Set(sketch.points.map(p=>p.id)),curves=new Map(sketchCurves(sketch).map(c=>[c.curve.id,c.list]));
 const want=(id,ok)=>{if(!ok)throw new CadRefusal('CAD_ID_UNKNOWN',`${id} is not a valid entity for ${rule.kind}.`,{entity:id,kind:rule.kind});};
 for(const key of fields){
  const v=rule[key];
  if(key==='value'){if(typeof v!=='number'||!Number.isFinite(v))throw new CadRefusal('CAD_RANGE','A dimension needs a finite value.');continue;}
  if(key==='axis'){if(v!=='x'&&v!=='y')throw new CadRefusal('CAD_SCHEMA','The axis is x or y.');continue;}
  const many=['points','lines','curves'].includes(key),ids=many?v:[v];
  if(!Array.isArray(ids)||ids.length!==(many?2:1)||ids.some(x=>typeof x!=='string'))throw new CadRefusal('CAD_SCHEMA',`Constraint ${rule.kind} needs ${key}.`);
  if(many&&ids[0]===ids[1])throw new CadRefusal('CAD_SCHEMA','A constraint needs two different entities.');
  for(const x of ids){
   if(key==='point'||key==='points'||key==='from')want(x,points.has(x));
   else if(key==='line'||key==='lines')want(x,curves.get(x)==='lines');
   else if(key==='to')want(x,points.has(x)||curves.get(x)==='lines');
   else want(x,curves.has(x));
  }
 }
 if(['radius','diameter','concentric'].includes(rule.kind))
  for(const x of [rule.curve,...(rule.curves??[])].filter(Boolean))want(x,curves.get(x)!=='lines');
 if(rule.kind==='equal'&&new Set(rule.curves.map(x=>curves.get(x)==='lines')).size!==1)
  throw new CadRefusal('CAD_SCHEMA','Equal takes two lines or two arcs and circles.');
}

/** Add one constraint {kind, ...fields} to a sketch; its ID is k<n>. */
export function addConstraint(doc,id,rule){
 checkRule(findSketch(doc,id),rule);
 return editSketch(doc,id,['k'],(sketch,[k])=>{sketch.constraints.push({id:k,...clone(rule)});});
}

/** Remove constraints by ID. */
export function removeConstraints(doc,id,ids){
 const sketch=findSketch(doc,id);
 for(const k of ids)if(!sketch.constraints.some(r=>r.id===k))throw new CadRefusal('CAD_ID_UNKNOWN',`No constraint ${k}.`,{constraint:k});
 return editSketch(doc,id,[],s=>{s.constraints=s.constraints.filter(r=>!ids.includes(r.id));});
}

/** The dimensions of every sketch, in document order: [{sketch, id, kind, value, rule}]. */
export function sketchDimensions(doc,only=null){
 return doc.commands.filter(c=>c.op==='sketch'&&(!only||c.id===only)).flatMap(s=>
  s.constraints.filter(r=>DIMENSION_KINDS.includes(r.kind)).map(r=>({sketch:s.id,id:r.id,kind:r.kind,value:r.value,rule:r})));
}

/** One Apply: write [[sketch, constraint, value], ...] in place (section 9 "edit dimensions"). */
export function setDimensions(doc,values){
 const next=clone(doc);
 for(const [sid,kid,value] of values){
  const rule=next.commands.find(c=>c.op==='sketch'&&c.id===sid)?.constraints.find(r=>r.id===kid);
  if(!rule||!DIMENSION_KINDS.includes(rule.kind))throw new CadRefusal('CAD_ID_UNKNOWN',`No dimension ${sid}/${kid}.`,{sketch:sid,constraint:kid});
  if(typeof value!=='number'||!Number.isFinite(value))throw new CadRefusal('CAD_RANGE','A dimension needs a finite value.',{sketch:sid,constraint:kid});
  rule.value=value;
 }
 return next;
}

/** A dimension's text: "width = 40 mm", "angle a = 30°". */
export function dimensionText(doc,d){
 const unit=d.kind==='angle'?'°':' '+doc.unit;
 return `${d.id} = ${d.value}${unit}`;
}

/** A constraint's one-line description: "k7 · coincident p3, p5". */
export function constraintText(rule){
 const parts=constraintEntities(rule);
 if(rule.kind==='coordinate')parts.push(rule.axis);
 return `${rule.id} · ${rule.kind.replace('_',' ')} ${parts.join(', ')}`;
}

// ---- history labels -----------------------------------------------------------------------------
export const SKETCH_LABELS=Object.freeze({
 line:cadLabel('Draw line','선 그리기'),circle:cadLabel('Draw circle','원 그리기'),arc:cadLabel('Draw arc','호 그리기'),
 point:cadLabel('Add point','점 추가'),construction:cadLabel('Toggle construction','보조선 전환'),
 remove:cadLabel('Delete sketch entities','스케치 요소 삭제'),constraint:cadLabel('Add constraint','구속 추가'),
 unconstrain:cadLabel('Remove constraint','구속 삭제'),dimensions:cadLabel('Apply dimensions','치수 적용')});

// ---- the sketch canvas ----------------------------------------------------------------------------

/** The sketch's diagnostics from a reply, or null when the reply has none for it. */
export function sketchDiagnostics(reply,id){
 const r=sketchReport(reply,id);
 if(!r||r.degrees_of_freedom===undefined)return null;
 return {sketch:id,degrees_of_freedom:r.degrees_of_freedom,free:r.free??[],conflicting:r.conflicting??[],redundant:r.redundant??[]};
}

/** Style an SVG node through the CSSOM (allowed under the page's style policy), in screen pixels. */
function paint(node,{stroke=null,width=null,fill='none',dash=null}){
 node.style.fill=fill;
 if(stroke)node.style.stroke=stroke;
 if(width)node.style.strokeWidth=String(width);
 if(dash)node.style.strokeDasharray=dash;
 node.style.vectorEffect='non-scaling-stroke';
 return node;
}

function fitDomain(points){
 if(!points.length)return {xmin:-10,xmax:40,ymin:-10,ymax:25};
 const xs=points.map(p=>p[0]),ys=points.map(p=>p[1]);
 const l=Math.min(0,...xs),r=Math.max(0,...xs),b=Math.min(0,...ys),t=Math.max(0,...ys),m=Math.max(r-l,t-b,1)*0.25;
 return {xmin:l-m,xmax:r+m,ymin:b-m,ymax:t+m};
}

/**
 * Mount the sketcher for sketch `id` on host. options: word(en, ko), apply(next, label),
 * state (kept across renders: {tool, pending, selected}), plane axes come from planeAxes.
 */
export function mountSketcher(host,doc,reply,id,{word,apply,state}){
 const sketch=findSketch(doc,id),solved=sketchPoints(doc,reply,id);
 const pos=pid=>solved.get(pid)??sketch.points.find(p=>p.id===pid)?.xy;
 state.tool??='select';state.pending??=[];state.selected??=null;
 const section=document.createElement('section');section.className='cad-sketcher';section.id='cad-sketcher';
 const heading=document.createElement('h3');heading.textContent=word('Sketch','스케치')+' '+id;section.append(heading);
 // the plane and its axes, in model directions: a mirrored frame is said in words, not left to the eye
 let axes=null;
 try{axes=planeAxes(doc,sketch.plane,reply);}catch{/* the replay names the plane problem */}
 const planeNote=document.createElement('p');planeNote.id='cad-plane-axes';planeNote.setAttribute('role','note');
 if(axes){
  const en=`Plane ${sketch.plane}: sketch x → ${axes.x}, sketch y → ${axes.y}, normal ${axes.normal}.`+
   (axes.mirroredFrom?` Sketch y runs opposite to the y of ${axes.mirroredFrom}: this face looks the other way.`:'');
  const ko=`평면 ${sketch.plane}: 스케치 x → ${axes.x}, 스케치 y → ${axes.y}, 법선 ${axes.normal}.`+
   (axes.mirroredFrom?` 스케치 y가 ${axes.mirroredFrom}의 y와 반대 방향입니다. 이 면은 반대쪽을 향합니다.`:'');
  cadText(planeNote,{en,ko});
  if(axes.mirroredFrom)planeNote.dataset.mirrored=axes.mirroredFrom;
 }
 section.append(planeNote);
 // tools
 const bar=document.createElement('div');bar.className='sketch-actions';bar.setAttribute('role','toolbar');
 bar.setAttribute('aria-label',word('Sketch tools','스케치 도구'));
 const names={select:word('Select','선택'),line:word('Line','선'),circle:word('Circle','원'),arc:word('Arc','호'),point:word('Point','점')};
 for(const tool of [...SKETCH_TOOLS,'point']){
  const b=document.createElement('button');b.type='button';b.textContent=names[tool];b.dataset.tool=tool;
  b.setAttribute('aria-pressed',String(state.tool===tool));
  b.onclick=()=>{state.tool=tool;state.pending=[];redraw();for(const x of bar.querySelectorAll('[data-tool]'))x.setAttribute('aria-pressed',String(x.dataset.tool===tool));hint();};
  bar.append(b);
 }
 const toggle=document.createElement('button');toggle.type='button';toggle.id='cad-construction';
 toggle.textContent=word('Construction on/off','보조선 켜기/끄기');
 const remove=document.createElement('button');remove.type='button';remove.id='cad-sketch-delete';
 remove.textContent=word('Delete selected','선택 항목 삭제');
 bar.append(toggle,remove);section.append(bar);
 const status=document.createElement('p');status.className='sketch-help';status.setAttribute('role','status');status.id='cad-sketch-status';
 section.append(status);
 const all=[...sketch.points.map(p=>pos(p.id))].filter(Boolean);
 const domain=fitDomain(all.concat(sketch.circles?.map(c=>{const o=pos(c.center);return [o[0]+c.r,o[1]+c.r];})??[]));
 const svg=svgNode(section,'svg',{class:'sketch-plane',id:'cad-sketch-canvas',tabindex:0,
  'aria-label':word(`Sketch ${id} on ${sketch.plane}`,`${sketch.plane} 평면의 스케치 ${id}`)});
 host.append(section);
 const {span}=sketchGrid(svg,domain),ink=svgNode(svg,'g',{class:'cad-sketch-ink'}),live=svgNode(svg,'g',{class:'cad-sketch-live'});
 // sketch x and y at the plane origin, labelled with their model directions
 const arrow=span*.12,axisGroup=svgNode(svg,'g',{class:'sketch-frame','data-frame':'axes'});
 paint(svgNode(axisGroup,'line',{x1:0,y1:0,x2:arrow,y2:0,class:'frame-x'}),{stroke:'#c0392b',width:2.5});
 paint(svgNode(axisGroup,'line',{x1:0,y1:0,x2:0,y2:-arrow,class:'frame-y'}),{stroke:'#1e8449',width:2.5});
 svgNode(axisGroup,'text',{x:arrow*1.05,y:span*.01,'font-size':span*.03},'x'+(axes?' '+axes.x:''));
 svgNode(axisGroup,'text',{x:span*.01,y:-arrow*1.08,'font-size':span*.03},'y'+(axes?' '+axes.y:''));
 const r0=span*.008,tol=span*.02,step=10**Math.floor(Math.log10(span/50));
 const diag=sketchDiagnostics(reply,id),freeSet=new Set(diag?.free??[]);
 function drawSketch(){
  ink.replaceChildren();
  const cls=(curve)=>[curve.construction?'construction':'',freeSet.has(curve.id)?'free':'',state.selected===curve.id?'selected':''].join(' ').trim();
  // selected: amber; free (under-constrained): blue; fixed: dark teal; construction: dashed
  const look=c=>({stroke:state.selected===c.id?'#d68910':freeSet.has(c.id)?'#2e86c1':'#0b5345',width:state.selected===c.id?3:2,dash:c.construction?'6 4':null});
  for(const l of sketch.lines){
   const a=pos(l.start),b=pos(l.end);
   paint(svgNode(ink,'line',{x1:a[0],y1:-a[1],x2:b[0],y2:-b[1],class:cls(l),'data-curve':l.id}),look(l));
  }
  for(const c of sketch.circles??[]){const o=pos(c.center);paint(svgNode(ink,'circle',{cx:o[0],cy:-o[1],r:c.r,class:cls(c),'data-curve':c.id}),look(c));}
  for(const a of sketch.arcs??[]){
   const o=pos(a.center),s=pos(a.start),e=pos(a.end),r=near(s,o);
   const sweep=((angleOf(o,e)-angleOf(o,s))%(2*Math.PI)+2*Math.PI)%(2*Math.PI);
   // y is drawn downward, so a counterclockwise sketch arc is a clockwise SVG arc (sweep flag 0)
   paint(svgNode(ink,'path',{d:`M${s[0]},${-s[1]} A${r},${r} 0 ${sweep>Math.PI?1:0} 0 ${e[0]},${-e[1]}`,class:cls(a),'data-curve':a.id}),look(a));
  }
  for(const p of sketch.points){
   const xy=pos(p.id);
   paint(svgNode(ink,'circle',{cx:xy[0],cy:-xy[1],r:r0,class:[freeSet.has(p.id)?'free':'',state.selected===p.id?'selected':''].join(' ').trim(),'data-point':p.id}),
    {fill:state.selected===p.id?'#d68910':freeSet.has(p.id)?'#2e86c1':'#0b5345',stroke:'white',width:1});
  }
 }
 function redraw(cursor=null){
  live.replaceChildren();
  const pts=state.pending.map(p=>p.xy);
  const guide={stroke:'#7d3c98',width:1.5,dash:'5 3'};
  if(cursor&&state.tool==='line'&&pts.length===1)paint(svgNode(live,'line',{x1:pts[0][0],y1:-pts[0][1],x2:cursor[0],y2:-cursor[1]}),guide);
  if(cursor&&state.tool==='circle'&&pts.length===1)paint(svgNode(live,'circle',{cx:pts[0][0],cy:-pts[0][1],r:near(pts[0],cursor)}),guide);
  if(cursor&&state.tool==='arc'&&pts.length>=1)paint(svgNode(live,'line',{x1:pts[0][0],y1:-pts[0][1],x2:cursor[0],y2:-cursor[1]}),guide);
  if(cursor)paint(svgNode(live,'circle',{cx:cursor[0],cy:-cursor[1],r:r0*1.2}),{fill:'none',stroke:'#7d3c98',width:1.5});
  for(const p of pts)paint(svgNode(live,'circle',{cx:p[0],cy:-p[1],r:r0*1.4}),{fill:'#7d3c98',stroke:'white',width:1});
 }
 function hint(text){
  const steps={select:['Click a curve or point to select it.','곡선이나 점을 클릭해 선택하세요.'],
   line:[['Click the start of the line.','선의 시작점을 클릭하세요.'],['Click the end. Esc cancels.','끝점을 클릭하세요. Esc로 취소합니다.']],
   circle:[['Click the centre.','중심을 클릭하세요.'],['Click a point on the circle. Esc cancels.','원 위의 점을 클릭하세요. Esc로 취소합니다.']],
   arc:[['Click the centre.','중심을 클릭하세요.'],['Click the start of the arc.','호의 시작점을 클릭하세요.'],['Click the end; the arc runs counterclockwise. Esc cancels.','끝점을 클릭하세요. 호는 반시계 방향으로 그려집니다. Esc로 취소합니다.']],
   point:['Click to place a point.','점을 놓을 곳을 클릭하세요.']};
  const s=steps[state.tool],pair=Array.isArray(s[0])?s[Math.min(state.pending.length,s.length-1)]:s;
  status.textContent=text??word(pair[0],pair[1]);
 }
 const snapAt=(p,skip=[])=>snapPoint(sketch,solved,p,tol,step,skip);
 const commit=(make,label)=>{
  try{const next=make();state.pending=[];apply(next,label);}
  catch(e){state.pending=[];redraw();status.textContent=e.message;status.dataset.code=e.code??'';}
 };
 svg.onpointermove=e=>{const p=sketchPoint(svg,domain,e);if(p)redraw(snapAt(p).xy);};
 svg.onpointerleave=()=>redraw();
 svg.onkeydown=e=>{if(e.key==='Escape'&&state.pending.length){e.preventDefault();state.pending=[];redraw();hint(word('Cancelled.','취소했습니다.'));}};
 svg.onclick=e=>{
  const p=sketchPoint(svg,domain,e);if(!p)return;
  if(state.tool==='select'){
   const hit=e.target.closest?.('[data-curve],[data-point]');
   state.selected=hit?(hit.dataset.curve??hit.dataset.point):null;drawSketch();
   status.textContent=state.selected?word('Selected','선택됨')+' '+state.selected:'';return;
  }
  let snap=snapAt(p);
  if(state.tool==='line'&&state.pending.length===1&&snap.kind==='grid'){
   const ax=axisSnap(state.pending[0].xy,snap.xy,tol);
   if(ax)snap={kind:'grid',xy:ax.xy,axis:ax.kind};
  }
  state.pending.push({xy:snap.xy,snap});
  const [a,b,c]=state.pending;
  if(state.tool==='point')return commit(()=>addPoint(doc,id,a),SKETCH_LABELS.point);
  if(state.tool==='line'&&b)return commit(()=>addLine(doc,id,a,b,{axis:b.snap.axis??null}),SKETCH_LABELS.line);
  if(state.tool==='circle'&&b)return commit(()=>addCircle(doc,id,a,near(a.xy,b.xy)),SKETCH_LABELS.circle);
  if(state.tool==='arc'&&c)return commit(()=>addArc(doc,id,a,b,c),SKETCH_LABELS.arc);
  svg.focus();redraw();hint();
 };
 toggle.onclick=()=>{
  const curve=state.selected&&curveOf(sketch,state.selected);
  if(!curve){status.textContent=word('Select a curve first.','먼저 곡선을 선택하세요.');return;}
  commit(()=>setConstruction(doc,id,curve.curve.id,!curve.curve.construction),SKETCH_LABELS.construction);
 };
 remove.onclick=()=>{
  if(!state.selected){status.textContent=word('Select a curve or point first.','먼저 곡선이나 점을 선택하세요.');return;}
  const gone=state.selected;state.selected=null;commit(()=>deleteEntities(doc,id,[gone]),SKETCH_LABELS.remove);
 };
 drawSketch();redraw();hint();
 // diagnostics: from the reply's fields only
 const diagnostics=document.createElement('p');diagnostics.id='cad-sketch-diagnostics';diagnostics.setAttribute('role','status');
 if(diag){
  cadText(diagnostics,cadDiagnostics(diag));
  diagnostics.dataset.dof=String(diag.degrees_of_freedom);
  if(diag.conflicting.length)diagnostics.dataset.conflicting=diag.conflicting.join(' ');
  if(diag.redundant.length)diagnostics.dataset.redundant=diag.redundant.join(' ');
 }
 section.append(diagnostics);
 section.append(constraintEditor(doc,id,sketch,diag,{word,apply}));
 return {svg,status};
}

/** The constraint list (remove), the dimension form (one Apply) and the add-constraint form. */
function constraintEditor(doc,id,sketch,diag,{word,apply}){
 const box=document.createElement('div');box.className='cad-constraints';
 const flagged=new Map([...(diag?.conflicting??[]).map(k=>[k,word('conflicting','충돌')]),...(diag?.redundant??[]).map(k=>[k,word('redundant','중복')])]);
 const note=document.createElement('p');note.setAttribute('role','status');note.id='cad-constraint-note';
 const run=(make,label)=>{try{apply(make(),label);}catch(e){note.textContent=e.message;note.dataset.code=e.code??'';}};
 // the list
 const listing=document.createElement('ul');listing.id='cad-constraint-list';
 listing.setAttribute('aria-label',word('Constraints','구속 조건'));
 for(const rule of sketch.constraints){
  const item=document.createElement('li');item.dataset.constraint=rule.id;
  const text=document.createElement('span');text.translate=false;text.textContent=constraintText(rule)+(DIMENSION_KINDS.includes(rule.kind)?' = '+rule.value:'');
  item.append(text);
  if(flagged.has(rule.id)){const mark=document.createElement('strong');mark.textContent=' · '+flagged.get(rule.id);item.append(mark);item.dataset.flag=diag.conflicting.includes(rule.id)?'conflicting':'redundant';}
  const del=document.createElement('button');del.type='button';del.textContent=word('Remove','삭제');
  del.setAttribute('aria-label',word('Remove constraint ','구속 삭제 ')+rule.id);
  del.onclick=()=>run(()=>removeConstraints(doc,id,[rule.id]),SKETCH_LABELS.unconstrain);
  item.append(' ',del);listing.append(item);
 }
 // dimensions: one Apply writes every changed value
 const form=document.createElement('form');form.className='cad-dimensions';form.id='cad-sketch-dimensions';
 const inputs=[];
 for(const d of sketchDimensions(doc,id)){
  const label=document.createElement('label'),input=document.createElement('input');
  const span=document.createElement('span');span.translate=false;span.textContent=d.id;
  label.append(span,` (${d.kind==='angle'?'°':doc.unit}) `);
  input.type='number';input.step='any';input.required=true;input.name=d.id;input.value=String(d.value);
  label.append(input);form.append(label);inputs.push([d,input]);
 }
 if(inputs.length){
  const submit=document.createElement('button');submit.textContent=word('Apply dimensions','치수 적용');form.append(submit);
  form.onsubmit=e=>{e.preventDefault();
   const changed=inputs.filter(([d,i])=>i.valueAsNumber!==d.value).map(([d,i])=>[id,d.id,i.valueAsNumber]);
   if(changed.length)run(()=>setDimensions(doc,changed),SKETCH_LABELS.dimensions);};
 }
 // add a constraint: kind, then its fields
 const add=document.createElement('form');add.id='cad-constraint-add';add.className='cad-dimensions';
 const kind=document.createElement('select');kind.id='cad-constraint-kind';kind.setAttribute('aria-label',word('Constraint kind','구속 종류'));
 for(const k of Object.keys(CONSTRAINT_FIELDS))kind.add(new Option(k.replace('_',' '),k));
 const fields=document.createElement('span');
 const pointIds=sketch.points.map(p=>p.id),curveIds=sketchCurves(sketch).map(c=>c.curve.id),lineIds=(sketch.lines??[]).map(l=>l.id);
 const choices={point:pointIds,points:pointIds,line:lineIds,lines:lineIds,curve:curveIds,curves:curveIds,from:pointIds,to:[...pointIds,...lineIds]};
 function build(){
  fields.replaceChildren();
  for(const key of CONSTRAINT_FIELDS[kind.value]){
   const n=['points','lines','curves'].includes(key)?2:1;
   for(let i=0;i<n;i++){
    let input;
    if(key==='value'){input=document.createElement('input');input.type='number';input.step='any';input.required=true;}
    else{input=document.createElement('select');for(const x of key==='axis'?['x','y']:choices[key])input.add(new Option(x,x));input.translate=false;}
    input.dataset.field=key;input.setAttribute('aria-label',key+(n>1?' '+(i+1):''));fields.append(input);
   }
  }
 }
 kind.onchange=build;build();
 const go=document.createElement('button');go.textContent=word('Add constraint','구속 추가');
 add.append(kind,fields,go);
 add.onsubmit=e=>{e.preventDefault();
  const rule={kind:kind.value};
  for(const input of fields.querySelectorAll('[data-field]')){
   const key=input.dataset.field,v=key==='value'?input.valueAsNumber:input.value;
   if(['points','lines','curves'].includes(key))(rule[key]??=[]).push(v);else rule[key]=v;
  }
  run(()=>addConstraint(doc,id,rule),SKETCH_LABELS.constraint);
 };
 // a point typed in with its two coordinate dimensions, in one edit
 const at=document.createElement('form');at.id='cad-point-at';at.className='cad-dimensions';
 const px=document.createElement('input'),py=document.createElement('input');
 for(const [input,axis] of [[px,'x'],[py,'y']]){input.type='number';input.step='any';input.required=true;input.setAttribute('aria-label',word(`Point ${axis} (${doc.unit})`,`점 ${axis} (${doc.unit})`));}
 const place=document.createElement('button');place.textContent=word('Add point at x, y','x, y에 점 추가');
 at.append(px,py,place);
 at.onsubmit=e=>{e.preventDefault();run(()=>addDimensionedPoint(doc,id,[px.valueAsNumber,py.valueAsNumber]),SKETCH_LABELS.point);};
 box.append(listing,form,add,at,note);
 return box;
}

