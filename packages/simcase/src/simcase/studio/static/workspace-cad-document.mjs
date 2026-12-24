// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {allocateIds,cadSweepIsLength,conditionItems,withConditionItems,validateCadDocument,CAD_DIMENSION_KINDS,CAD_DOCUMENT_VERSION,CAD_LENGTH_KINDS,CAD_UNITS,CadDocumentError} from './workspace-cad-schema.mjs';
import {changeRecord} from './workspace-cad-changes.mjs';
import {applyChangeRecord,CadRefusal} from './workspace-cad-selection.mjs';
export const CAD_CARD=Object.freeze({id:'cad-sketch',title:'Dimensioned sketch'});
/** The session file a CAD model saves to, named after the model with the local date-time as other session files
 * are (stage 8, the structural walk): lowercase letters and digits joined by hyphens, "NIST CTC-01 (rev. B)" →
 * nist-ctc-01-rev-b-session-2026-12-23-0105.json; cad-sketch-session-… when no such character is left (a Korean
 * name, or none). */
export function cadSessionFile(doc,date=new Date()){
 const s=String(doc?.name??'').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-+|-+$/g,'').slice(0,40).replace(/-+$/,'');
 const p=n=>String(n).padStart(2,'0');
 return `${s||'cad-sketch'}-session-${date.getFullYear()}-${p(date.getMonth()+1)}-${p(date.getDate())}-${p(date.getHours())}${p(date.getMinutes())}.json`;
}
export const isCadDocument=doc=>doc?.format==='openphysics-cad';
export const CAD_REPLAY='/api/model3d/cad/replay';

export const CAD_BLANK=Object.freeze({id:'cad-blank',title:'Blank CAD sketch'});
/** A new empty document; an import with no CAD model open names it after the file (version 7 section 4). */
export function blankCadDocument(name='CAD model',unit='mm'){
 return {format:'openphysics-cad',version:CAD_DOCUMENT_VERSION,name,unit,next_id:1,files:[],workplanes:[],commands:[],
  materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
}

/** The rectangle template keeps its descriptive point, line and constraint names in a fresh document. */
function rectangleSketch(id,seeds,width,height,anchor){
 const corners=['a','b','c','d'],sides=['bottom','right','top','left'];
 return {op:'sketch',id,plane:'XY',
  points:corners.map((id,i)=>({id,xy:seeds[i]})),
  lines:sides.map((id,i)=>({id,start:corners[i],end:corners[(i+1)%4]})),
  arcs:[],circles:[],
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
 return {...next,commands:[...doc.commands,{op:'extrude',id,sketch:sketch.id,body,operation:'new',depth,flip:false}]};
}

/** The card model, written as a file would be: body1/extrude1/sketch1. */
export function rectangleDocument(){
 const sketch=rectangleSketch('sketch1',[[0.4,-0.2],[17.2,0.9],[18.1,8.3],[-0.6,9.1]],20,10,'origin');
 return {...blankCadDocument(),name:CAD_CARD.title,next_id:2,
  commands:[sketch,{op:'extrude',id:'extrude1',sketch:'sketch1',body:'body1',operation:'new',depth:5,flip:false}]};
}

export function cadDimensions(doc){
 const values=new Map();
 for(const command of doc.commands)
  if(command.op==='sketch')for(const rule of command.constraints)if(rule.kind==='length')values.set(rule.id,rule.value);
 return values;
}

/** Dimensions are edited in place on their length constraints (versions 4 and 5 have no set_dimension). */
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
 * One Apply of dimension values (contract version 5 section 5 and version 4 section 7): `values`
 * maps "<sketch>/<constraint>" to the new value of a length, coordinate, distance, radius, diameter
 * or angle constraint, in the document unit or degrees. Every value is written in place and the
 * result is checked by the reader (bounds: CAD_RANGE at the value's path). A key that names no
 * dimension is CAD_ID_UNKNOWN; a constraint that is not a dimension is CAD_SCHEMA at its path.
 */
export function editDimensions(doc,values){
 const next=structuredClone(doc);
 for(const [key,value] of values instanceof Map?values:Object.entries(values)){
  const [sketchId,ruleId,...rest]=String(key).split('/');
  const index=next.commands.findIndex(c=>c.op==='sketch'&&c.id===sketchId);
  const j=index<0?-1:next.commands[index].constraints.findIndex(r=>r.id===ruleId);
  if(rest.length||j<0)throw new CadDocumentError('CAD_ID_UNKNOWN','',`No dimension ${JSON.stringify(key)}.`,{dimension:key});
  const rule=next.commands[index].constraints[j];
  if(!CAD_DIMENSION_KINDS.includes(rule.kind))
   throw new CadDocumentError('CAD_SCHEMA',`/commands/${index}/constraints/${j}`,`${ruleId} is a ${rule.kind} constraint, not a dimension.`);
  rule.value=value;
 }
 return validateCadDocument(next);
}

/** The stored lengths of a part document's or part definition's workplanes and commands, converted in place. */
function convertGeometry(holder,convert){
 for(const w of holder.workplanes){
  if(w.origin)w.origin=w.origin.map(convert);
  if(typeof w.offset==='number')w.offset=convert(w.offset);
 }
 for(const c of holder.commands){
  if(c.op==='sketch'){
   for(const p of c.points)p.xy=p.xy.map(convert);
   for(const o of c.circles??[])o.r=convert(o.r);
   for(const r of c.constraints)if(CAD_LENGTH_KINDS.includes(r.kind)||r.kind==='coordinate')r.value=convert(r.value);
  }else if(c.op==='extrude')c.depth=convert(c.depth);
  else if(c.op==='hole'){c.diameter=convert(c.diameter);if(typeof c.depth==='number')c.depth=convert(c.depth);}
  else if(c.op==='fillet')c.radius=convert(c.radius);
  else if(c.op==='chamfer'||c.op==='offset_faces')c.distance=convert(c.distance);
  else if(c.op==='shell')c.thickness=convert(c.thickness);
  else if(c.op==='pattern'&&typeof c.spacing==='number')c.spacing=convert(c.spacing);
  else if(c.op==='sweep'&&typeof c.path?.pitch==='number')c.path.pitch=convert(c.path.pitch);
  // version 16 section 6.1: an enclosure's margin is in the document unit; the *_mm sizes of a repair or
  // defeature are absolute and do not change
  else if(c.op==='enclosure'){
   const m=c.margin;
   if(typeof m==='number')c.margin=convert(m);
   else if(Object.hasOwn(m,'radial')){m.radial=convert(m.radial);m.axial=m.axial.map(convert);}
   else for(const k of ['x','y','z'])m[k]=m[k].map(convert);
  }
 }
}

/**
 * The same geometry in another length unit (contract section 3 of versions 4 and 5): every stored
 * length is multiplied by the exact ratio of the unit factors. These are sketch coordinates,
 * circle radii, the values of length, coordinate, distance, radius and diameter constraints,
 * extrusion depths, hole diameters and depths, workplane origins and offsets, body mesh sizes and
 * the size of mesh size conditions (version 6 section 3), fillet radii and chamfer and offset
 * distances (version 7 section 7; the sign of an offset is kept), shell thicknesses and pattern
 * spacings (version 8 section 4), helix pitches (version 9 section 4), enclosure margins (version 16
 * section 6.1; a repair's or defeature's sizes in mm do not change), the components of prescribed
 * displacements (version 11 section 3) and the values of a sweep whose parameter is a length (version 12
 * section 3). In an assembly (version 13 section 3) the same lengths of every part definition change,
 * and so do the instances' translations and the offsets of `mate` constraints. STEP files carry their own unit. Angles (angle constraints,
 * revolves, drafts, circular patterns), counts, directions, physical values in SI units,
 * temperatures, IDs and references do not change.
 */
export function changeCadUnit(doc,unit){
 if(!Object.hasOwn(CAD_UNITS,unit))throw new CadDocumentError('CAD_UNIT','/unit');
 if(unit===doc.unit)return doc;
 const from=CAD_UNITS[doc.unit],to=CAD_UNITS[unit];
 // one rounding when the ratio is a power of ten or 25.4 itself, two otherwise; JSON keeps at most 17 digits
 const convert=v=>from>to?v*(from/to):v/(to/from);
 const next=structuredClone(doc);next.unit=unit;
 for(const geometry of next.kind==='assembly'?next.parts:[next])convertGeometry(geometry,convert);
 for(const x of next.instances??[])if(x.placement?.translation)x.placement.translation=x.placement.translation.map(convert);
 for(const c of next.constraints??[])if(typeof c.offset==='number')c.offset=convert(c.offset);
 for(const b of next.bodies??[])if(typeof b.mesh_size==='number')b.mesh_size=convert(b.mesh_size);
 for(const c of next.conditions){
  if(c.kind==='mesh_size')c.size=convert(c.size);
  else if(c.kind==='displacement')for(const k of ['dx','dy','dz'])if(typeof c[k]==='number')c[k]=convert(c[k]);
 }
 // the values of a sweep whose parameter is a length (version 12 section 3), judged on the document
 // before the change
 (next.studies??[]).forEach((x,i)=>{if(x.kind==='sweep'&&cadSweepIsLength(doc,doc.studies[i]))x.values=x.values.map(convert);});
 return next;
}

/** Whether a document imports a body (a STEP or IGES import), whose faces are named only by number. */
export const cadImports=doc=>JSON.stringify(doc?.commands??[]).includes('"op":"import"')||(doc?.parts??[]).some(p=>JSON.stringify(p?.commands??[]).includes('"op":"import"'));
/** A replay request's body: the document, and for a model that imports a body `face_geometry` (version 16 section 10),
 * so each plane and cylinder of its face table carries its geometry for the face list's words; the option changes nothing
 * else in the reply and enters no mesh key. */
export const cadReplayBody=doc=>cadImports(doc)?{doc,face_geometry:true}:{doc};
export async function replayCad(doc,request){
 const result=await request(CAD_REPLAY,cadReplayBody(doc));
 // the reply and document go with the error, so that a caller can word the refusal (cadRefusal) in both languages
 if(!result.ok)throw Object.assign(new Error(result.refused||'CAD replay failed.'),{reply:result,doc});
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

// ---- outline vertices ----------------------------------------------------------------------------
// Inserting or removing a sketch vertex changes which sides exist. Each operation builds the new
// document, then transfers the conditions through the change record of the edit in the same step
// (cad_document_v4.md sections 6 and 7). Positions come from the last successful replay
// (`points_mm`), so the edit keeps the solved shape exactly where it can.

/** Solved sketch points of a replay reply, in document units: Map id -> [x, y]. */
export function solvedPoints(doc,reply){
 const k=CAD_UNITS[doc.unit],out=new Map();
 for(const [id,[x,y]] of Object.entries(reply?.points_mm||{}))out.set(id,[x/k,y/k]);
 return out;
}

function outlineParts(doc){
 const sketch=doc.commands.find(c=>c.op==='sketch');
 if(!sketch)throw new CadRefusal('CAD_SKETCH_OPEN','Draw a sketch first.');
 return sketch;
}
function unsplit(doc,lines){
 for(const id of lines)if(doc.commands.some(c=>c.op==='split_side'&&c.line===id))
  throw new CadRefusal('CAD_SKETCH_PROFILE','Merge the two side halves before editing the vertices of this side.',{line:id});
}
function position(solved,id){
 const xy=solved.get(id);
 if(!xy)throw new CadRefusal('CAD_ID_UNKNOWN','Replay the sketch before editing its vertices.',{point:id});
 return xy;
}
const distance=([x0,y0],[x1,y1])=>Math.hypot(x1-x0,y1-y0);
const finish=(doc,after)=>applyChangeRecord(doc,after,changeRecord(doc,after));

/**
 * Insert a vertex into line `lineId` at fraction `t` of its solved length (default: midpoint).
 * The line keeps its ID on the segment from its authored start to the new point; the new point
 * and the new segment (new point to the authored end) take fresh IDs. Constraints keep the sketch
 * fully constrained and the shape unchanged:
 * - a horizontal or vertical line: the new segment gets the same direction constraint and a new
 *   length equal to its solved length; the line's own length constraint, if any, takes the solved
 *   length of the remaining segment;
 * - any other line: the new point is fixed at its solved position; the line's own length
 *   constraint, if any, takes the solved length of the remaining segment.
 */
export function insertVertex(doc,lineId,solved,t=0.5){
 const sketch=outlineParts(doc),line=sketch.lines.find(l=>l.id===lineId);
 if(!line)throw new CadRefusal('CAD_ID_UNKNOWN',`No sketch line ${lineId}.`,{line:lineId});
 if(!(t>0&&t<1))throw new CadRefusal('CAD_RANGE','A vertex must lie strictly inside its line.');
 unsplit(doc,[lineId]);
 const a=position(solved,line.start),b=position(solved,line.end),m=[a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t];
 const rules=sketch.constraints.filter(r=>r.line===lineId);
 const direction=rules.find(r=>r.kind==='horizontal'||r.kind==='vertical');
 const prefixes=['p','l',...(direction?['k','k']:['k'])];
 const {doc:named,ids:[point,segment,...k]}=allocateIds(doc,prefixes);
 const next=structuredClone(named),s=next.commands.find(c=>c.op==='sketch');
 const i=s.lines.findIndex(l=>l.id===lineId),own=s.lines[i];
 s.points.push({id:point,xy:m});
 s.lines.splice(i+1,0,{id:segment,start:point,end:own.end});
 own.end=point;
 const length=s.constraints.find(r=>r.line===lineId&&r.kind==='length');
 if(length)length.value=distance(a,m);
 if(direction)s.constraints.push({id:k[0],kind:direction.kind,line:segment},{id:k[1],kind:'length',line:segment,value:distance(m,b)});
 else s.constraints.push({id:k[0],kind:'fixed',point});
 return finish(doc,next);
}

/**
 * Remove vertex `pointId`, joining its two lines. The line that ends at the point survives (the
 * first of the two in authored order if neither or both end there) and runs to the other line's
 * far end; the other line, the point and every constraint on them are removed. The survivor's
 * direction and length constraints are rebuilt from the solved shape: it keeps a length constraint
 * (its own ID if it had one) equal to its new solved length, and a horizontal or vertical
 * constraint only if its new ends still share y or x. The replay decides whether the result is
 * fully constrained (CAD_SKETCH_CONSTRAINTS otherwise); a refused replay records nothing.
 */
export function removeVertex(doc,pointId,solved){
 const sketch=outlineParts(doc);
 if(!sketch.points.some(p=>p.id===pointId))throw new CadRefusal('CAD_ID_UNKNOWN',`No sketch point ${pointId}.`,{point:pointId});
 if(sketch.points.length<=3)throw new CadRefusal('CAD_SKETCH_PROFILE','A closed outline needs at least three vertices.');
 const touching=sketch.lines.filter(l=>l.start===pointId||l.end===pointId);
 if(touching.length!==2)throw new CadRefusal('CAD_SKETCH_OPEN','The point is not a vertex of the closed outline.',{point:pointId});
 const ending=touching.filter(l=>l.end===pointId),survivor=ending.length===1?ending[0]:touching[0];
 const other=touching.find(l=>l!==survivor);
 unsplit(doc,[survivor.id,other.id]);
 const far=other.start===pointId?other.end:other.start,kept=survivor.start===pointId?survivor.end:survivor.start;
 const p=position(solved,kept),q=position(solved,far);
 const scale=Math.max(1,...[...p,...q].map(Math.abs)),tol=1e-12*scale;
 const old=sketch.constraints.filter(r=>r.line===survivor.id);
 const wanted=[];
 if(Math.abs(p[1]-q[1])<=tol)wanted.push('horizontal');
 else if(Math.abs(p[0]-q[0])<=tol)wanted.push('vertical');
 const missing=wanted.filter(kind=>!old.some(r=>r.kind===kind)).length+(old.some(r=>r.kind==='length')?0:1);
 const {doc:named,ids}=allocateIds(doc,Array(missing).fill('k'));
 const next=structuredClone(named),s=next.commands.find(c=>c.op==='sketch');
 s.points=s.points.filter(x=>x.id!==pointId);
 s.lines=s.lines.filter(l=>l.id!==other.id);
 const line=s.lines.find(l=>l.id===survivor.id);
 if(line.start===pointId)line.start=far;else line.end=far;
 const rebuilt=[];let n=0;
 for(const kind of wanted){const was=old.find(r=>r.kind===kind);rebuilt.push(was?{...was}:{id:ids[n++],kind,line:survivor.id});}
 const was=old.find(r=>r.kind==='length');
 rebuilt.push({...(was??{id:ids[n++],kind:'length',line:survivor.id}),value:distance(p,q)});
 s.constraints=[...s.constraints.filter(r=>r.point!==pointId&&r.line!==other.id&&r.line!==survivor.id),...rebuilt];
 return finish(doc,next);
}
