// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Shells, patterns and drafts of a version 8 CAD document (cad_document_v8.md sections 3 to 5): the
// specs Studio builds from the inspector's fields, the features a pattern may repeat, the faces that
// may give a direction, and the preview of a candidate document, which replays it without recording
// anything until Apply.
import {replayAt} from './workspace-cad-history.mjs';
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {faceRole,referenceParts,patternApplications,PATTERN_LIMIT} from './workspace-cad-v8.mjs';

export const SHAPE_KINDS=Object.freeze({shell:['Shell','셸'],pattern:['Pattern','패턴'],draft:['Draft','구배']});
export const PATTERN_KINDS=Object.freeze({linear:['Linear','직선'],circular:['Circular','원형'],mirror:['Mirror','대칭']});
export const PLANE_AXES=Object.freeze(['x','y','normal']);

/** The built-in planes and the workplanes of a document, in that order. */
export const planesOf=doc=>['XY','YZ','ZX',...(doc?.workplanes??[]).map(w=>w.id)];

/** The features a pattern on `body` may repeat (section 4): join, cut or intersect extrusions and revolves, and holes. */
export function patternableFeatures(doc,body){
 return (doc?.commands??[]).filter(c=>c.body===body&&(c.op==='hole'||((c.op==='extrude'||c.op==='revolve')&&['join','cut','intersect'].includes(c.operation))));
}

/** The bodies of a document, in the order their commands name them. */
export const bodiesOf=doc=>[...new Set((doc?.commands??[]).filter(c=>c.body).map(c=>c.body))];

/**
 * Whether a face may give a direction or an axis (section 3): it has a reference, and it is not a
 * pattern copy's face, an inner wall or a drafted face. Whether its kind gives one is the worker's to say.
 */
export const directionFace=(doc,ref)=>typeof ref==='string'&&!ref.startsWith('?')&&!ref.startsWith('~')&&faceRole(doc,ref)===null;

/** The pattern applications of a document without the command at `skip` (the one being edited). */
export const documentApplications=(doc,skip=null)=>(doc?.commands??[]).filter(c=>c.op==='pattern'&&c.id!==skip).reduce((n,c)=>n+patternApplications(c),0);

class ShapeSpecError extends Error{
 constructor(studio,params={}){super(studio);this.studio=studio;Object.assign(this,params);}
}

// the one body of a list of face references, or a Studio error
function bodyOfFaces(doc,faces){
 if(!faces.length)throw new ShapeSpecError('no_faces');
 const bodies=[...new Set(faces.map(f=>referenceParts(doc,f)?.body))];
 if(bodies.length>1||!bodies[0])throw new ShapeSpecError('bodies',{bodies});
 return bodies[0];
}
const finite=(x,what)=>{if(!Number.isFinite(x))throw new ShapeSpecError('size',{what});return x;};

/**
 * The direction or axis of a pattern from the fields (section 3): {plane, axis, flip} or {face, flip}.
 * A face must be one that may give a direction.
 */
export function directionSpec(doc,{source='plane',plane='XY',axis='x',face=null,flip=false}){
 if(source==='face'){
  if(!face)throw new ShapeSpecError('no_direction_face');
  const role=faceRole(doc,face);
  if(role||!directionFace(doc,face))throw new ShapeSpecError('direction_face',{face,role});
  return {face,flip:!!flip};
 }
 if(!PLANE_AXES.includes(axis))throw new ShapeSpecError('axis');
 return {plane,axis,flip:!!flip};
}

/**
 * A workplane on a face for a mirror plane or a neutral plane (section 3, "Dependents"): the workplane
 * and the first feature that names it are one history entry, so this returns the document with the
 * workplane added, {doc, id}, for the feature to be added to. The face must be one that may host a
 * workplane (not a pattern copy's face, an inner wall or a drafted face, and named).
 */
export function withFacePlane(ops,doc,face){
 if(!face)throw new ShapeSpecError('no_plane_face');
 const role=faceRole(doc,face);
 if(role||!directionFace(doc,face))throw new ShapeSpecError('plane_face',{face,role});
 if(typeof ops?.addWorkplane!=='function')throw new ShapeSpecError('no_workplanes');
 return ops.addWorkplane(doc,{on_face:face,offset:0});
}

/**
 * The spec of a new shell, pattern or draft, keys in the contract's order (section 4). fields:
 * shell {thickness, faces}; pattern {body, features, kind, direction | axis (directionSpec fields),
 * spacing, angle, count, plane}; draft {faces, neutral, angle, flip}. Throws a ShapeSpecError with
 * `studio` the reason (no_faces, bodies, no_features, size, limit, no_direction_face, direction_face).
 */
export function shapeFeatureSpec(doc,kind,f){
 if(kind==='shell'){
  const body=bodyOfFaces(doc,f.faces??[]);
  return {op:'shell',body,thickness:finite(f.thickness,'thickness'),open:[...f.faces]};
 }
 if(kind==='draft'){
  const body=bodyOfFaces(doc,f.faces??[]);
  return {op:'draft',body,angle:finite(f.angle,'angle'),neutral:f.neutral,flip:!!f.flip,faces:[...f.faces]};
 }
 if(kind!=='pattern')throw new ShapeSpecError('kind');
 const features=f.features??[];
 if(!features.length)throw new ShapeSpecError('no_features');
 const spec={op:'pattern',body:f.body,features:[...features],kind:f.kind};
 if(f.kind==='linear')Object.assign(spec,{direction:directionSpec(doc,f.direction??{}),spacing:finite(f.spacing,'spacing'),count:finite(f.count,'count')});
 else if(f.kind==='circular')Object.assign(spec,{axis:directionSpec(doc,f.axis??{}),angle:finite(f.angle,'angle'),count:finite(f.count,'count')});
 else if(f.kind==='mirror')spec.plane=f.plane;
 else throw new ShapeSpecError('kind');
 const total=documentApplications(doc)+patternApplications(spec);
 if(total>PATTERN_LIMIT)throw new ShapeSpecError('limit',{applications:total,limit:PATTERN_LIMIT});
 return spec;
}

/** Studio's words for a ShapeSpecError, {en, ko}. */
export function shapeSpecText(e){
 switch(e?.studio){
  case 'no_faces':return {en:'Select one or more faces first, in the face list or the 3D view.',ko:'먼저 면 목록이나 3D 보기에서 면을 하나 이상 고르세요.'};
  case 'bodies':return {en:`The selected faces are on ${e.bodies.filter(Boolean).join(' and ')||'several bodies'}. Select faces of one body.`,ko:`고른 면이 ${e.bodies.filter(Boolean).join('·')||'여러 바디'}에 있습니다. 한 바디의 면을 고르세요.`};
  case 'no_features':return {en:'Tick one or more features to repeat.',ko:'반복할 형상을 하나 이상 고르세요.'};
  case 'size':return {en:'Enter every number first.',ko:'먼저 숫자를 모두 입력하세요.'};
  case 'limit':return {en:`The patterns of a model make at most ${e.limit} feature copies together, and this one would make ${e.applications}. Lower the count, or repeat fewer features.`,
   ko:`한 모델의 패턴은 모두 합쳐 형상 복사본을 ${e.limit}개까지 만드는데, 이 패턴까지 더하면 ${e.applications}개가 됩니다. 개수를 줄이거나 반복할 형상을 줄이세요.`};
  case 'no_direction_face':return {en:'Select one face to give the direction, or choose a plane and an axis.',ko:'방향을 줄 면 하나를 고르거나 평면과 축을 고르세요.'};
  case 'no_plane_face':return {en:'Select the face to place the plane on first.',ko:'먼저 평면을 놓을 면을 고르세요.'};
  case 'no_workplanes':return {en:'This Studio build cannot add a workplane here.',ko:'이 Studio 빌드는 여기서 작업 평면을 더할 수 없습니다.'};
  case 'plane_face':{
   const why={copy:['a face of a pattern copy','패턴 복사본의 면'],inner:["a shell's inner wall",'셸의 안쪽 벽'],drafted:['a drafted face','구배를 준 면'],wall:['a wall of a sweep or a loft','스윕이나 로프트의 벽'],swept_end:["a sweep's end cap",'스윕의 끝면']}[e.role]??['a face without a name','이름 없는 면'];
   return {en:`Face ${e.face} is ${why[0]}, which cannot hold a plane in this version. Pick another face, or a built-in plane or a workplane.`,ko:`면 ${e.face}은(는) ${why[1]}이어서 이 버전에서는 평면을 놓을 수 없습니다. 다른 면이나 기본 평면, 작업 평면을 고르세요.`};
  }
  case 'direction_face':{
   const why={copy:['a face of a pattern copy','패턴 복사본의 면'],inner:["a shell's inner wall",'셸의 안쪽 벽'],drafted:['a drafted face','구배를 준 면'],wall:['a wall of a sweep or a loft','스윕이나 로프트의 벽'],swept_end:["a sweep's end cap",'스윕의 끝면']}[e.role]??['a face without a name','이름 없는 면'];
   return {en:`Face ${e.face} is ${why[0]}, which cannot give a direction in this version. Pick another face, or a plane and an axis.`,ko:`면 ${e.face}은(는) ${why[1]}이어서 이 버전에서는 방향이 될 수 없습니다. 다른 면이나 평면과 축을 고르세요.`};
  }
  default:return null;
 }
}

/**
 * Preview a candidate document: replay it and record nothing. current() says whether the document the
 * candidate was made from is still the one shown (else the answer is 'stale' and must be ignored). The
 * outcome is {status: 'shown' | 'refused' | 'stale', reply?, code?, params?, path?, doc}. Apply then
 * records the same candidate through the one edit path (runCadEdit).
 */
export async function previewCandidate(request,candidate,{current=()=>true}={}){
 const answer=await replayAt(request,candidate,0);
 if(!current())return {status:'stale'};
 if(!answer.ok)return {status:'refused',code:answer.code,params:answer.params??{},path:answer.path,refused:answer.refused,doc:candidate};
 return {status:'shown',reply:answer.reply,doc:candidate};
}

/** The faces of a previewed reply that a pattern's copies or a shell's inner walls make, or a sweep or loft makes (version 9), for the view's highlight. */
export function previewFaces(doc,reply,feature){
 const names=(reply?.display?.faces??[]).map(f=>f.names?.[0]??null);
 return names.flatMap((ref,i)=>{const r=ref&&referenceParts(doc,ref);return r&&r.feature===feature&&(r.copy||r.inner||r.op==='sweep'||r.op==='loft')?[i]:[];});
}

/**
 * Mount the editor of new shells, patterns and drafts in `host` (cad_document_v8.md section 10, track
 * D). state keeps the kind and the fields across renders. options: word, ops (track A's feature
 * operations; null: read-only), selection ({face, faces} of the face list and the view), label(op)
 * (the history label), preview(candidate, label) (shows the candidate's replay, recording nothing),
 * apply(candidate, label) (records it), say({en, ko}) (the note).
 */
export function mountShapeEditor(host,doc,state,{word,ops,selection,label,preview,apply}){
 state.kind??='shell';state.fields??={};
 const F=state.fields;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const select=(id,options,value,aria)=>{const s=el('select',{id,'aria-label':aria});for(const [v,text] of options)s.add(new Option(text,v));if(value!==undefined&&options.some(([v])=>v===value))s.value=value;s.translate=false;return s;};
 const number=(id,value)=>{const i=el('input',{type:'number',step:'any',id});if(Number.isFinite(value))i.value=String(value);return i;};
 const check=(id,value)=>{const i=el('input',{type:'checkbox',id});i.checked=!!value;return i;};
 const labelled=(text,input)=>el('label',{},text+' ',input);
 const box=el('section',{id:'cad-shape-editor',className:'cad-shape-editor'},el('h3',{},word('Shells, patterns and drafts','셸, 패턴, 구배')));
 const note=el('p',{role:'status',id:'cad-shape-note'});
 const say=t=>cadText(note,t);
 const u=doc.unit,planes=planesOf(doc).map(p=>[p,p]),bodies=bodiesOf(doc);
 const kind=select('cad-shape-kind',Object.entries(SHAPE_KINDS).map(([k,[en,ko]])=>[k,word(en,ko)]),state.kind,word('Feature','형상'));
 const faces=el('p',{id:'cad-shape-faces'});
 const nFaces=(selection.faces??[]).length;
 faces.textContent=word(`Selected faces: ${nFaces}`,`고른 면: ${nFaces}개`);
 // shell
 const thickness=number('cad-shell-thickness',F.thickness);
 const shell=el('div',{dataset:{kind:'shell'}},labelled(word(`Wall thickness (${u})`,`벽 두께 (${u})`),thickness),
  el('p',{className:'cad-shape-hint'},word('The selected faces are left open; the body is hollowed inward.','고른 면은 열린 채로 두고 바디를 안쪽으로 비웁니다.')));
 // pattern
 F.body=bodies.includes(F.body)?F.body:bodies[0];
 const body=select('cad-pattern-body',bodies.map(b=>[b,b]),F.body,word('Body','바디'));
 const candidates=patternableFeatures(doc,F.body);
 F.features=(F.features??[]).filter(id=>candidates.some(c=>c.id===id));
 const features=el('fieldset',{id:'cad-pattern-features'},el('legend',{},word('Features to repeat','반복할 형상')));
 for(const c of candidates){
  const b=check(`cad-pattern-feature-${c.id}`,F.features.includes(c.id));b.dataset.feature=c.id;
  b.onchange=()=>{F.features=candidates.map(x=>x.id).filter(id=>id===c.id?b.checked:F.features.includes(id));changed();};
  features.append(el('label',{translate:false},b,` ${c.id}`));
 }
 if(!candidates.length)features.append(el('p',{},word('This body has no feature a pattern can repeat (a join, cut or intersect extrusion or revolve, or a hole).','이 바디에는 패턴이 반복할 형상(합치기·빼기·교차 돌출이나 회전, 구멍)이 없습니다.')));
 F.patternKind??='linear';
 const pkind=select('cad-pattern-kind',Object.entries(PATTERN_KINDS).map(([k,[en,ko]])=>[k,word(en,ko)]),F.patternKind,word('Pattern','패턴'));
 F.source??='plane';F.plane??='XY';F.axis??='x';
 const source=select('cad-pattern-source',[['plane',word('Plane and axis','평면과 축')],['face',word('Selected face','고른 면')]],F.source,word('Direction from','방향 기준'));
 const plane=select('cad-pattern-plane',planes,F.plane,word('Plane','평면'));
 const axis=select('cad-pattern-axis',PLANE_AXES.map(a=>[a,a==='normal'?word('normal','법선'):a]),F.axis,word('Axis','축'));
 const flip=check('cad-pattern-flip',F.flip);
 const spacing=number('cad-pattern-spacing',F.spacing),count=number('cad-pattern-count',F.count??2);count.step='1';count.min='2';count.max='64';
 const angle=number('cad-pattern-angle',F.patternAngle??360);
 // a mirror or neutral plane may be a new workplane on a face, added with the feature as one entry
 const FACE='@face',withFace=ref=>ref?[...planes,[FACE,word(`On face ${ref}`,`면 ${ref} 위`)]]:planes;
 const faceButton=(id,key,input)=>{const b=el('button',{type:'button',id},word('Use the selected face','고른 면 쓰기'));
  b.onclick=()=>{const ref=selection.face??(selection.faces??[])[0]??null;
   if(!ref){say(shapeSpecText({studio:'no_plane_face'}));return;}
   F[key]=ref;input.replaceChildren(...withFace(ref).map(([v,t])=>new Option(t,v)));input.value=FACE;input.dispatchEvent(new Event('change'));};
  return b;};
 F.mirror??='YZ';
 const mirror=select('cad-pattern-mirror',withFace(F.mirrorFace),F.mirror,word('Mirror plane','대칭 평면'));
 const mirrorFace=faceButton('cad-pattern-mirror-face','mirrorFace',mirror);
 const dirRow=el('p',{className:'cad-pattern-direction'},labelled(word('Direction from','방향 기준'),source),' ',labelled(word('Plane','평면'),plane),' ',labelled(word('Axis','축'),axis),' ',labelled(word('Reverse','반대로'),flip));
 const pattern=el('div',{dataset:{kind:'pattern'}},labelled(word('Body','바디'),body),features,el('p',{},labelled(word('Pattern','패턴'),pkind)),dirRow,
  labelled(word(`Spacing (${u})`,`간격 (${u})`),spacing),' ',labelled(word('Angle (°)','각도 (°)'),angle),' ',labelled(word('Count, original included','개수(원본 포함)'),count),' ',labelled(word('Mirror plane','대칭 평면'),mirror),' ',mirrorFace);
 // draft
 F.neutral??='XY';
 const neutral=select('cad-draft-neutral',withFace(F.neutralFace),F.neutral,word('Neutral plane','중립 평면'));
 const neutralFace=faceButton('cad-draft-neutral-face','neutralFace',neutral);
 const dangle=number('cad-draft-angle',F.draftAngle),dflip=check('cad-draft-flip',F.draftFlip);
 const draft=el('div',{dataset:{kind:'draft'}},labelled(word('Neutral plane','중립 평면'),neutral),' ',neutralFace,' ',labelled(word('Angle (°)','각도 (°)'),dangle),' ',labelled(word('Reverse the pull','당기는 방향 반대로'),dflip),
  el('p',{className:'cad-shape-hint'},word('The selected faces tilt about where they meet the neutral plane; the pull direction is its normal.','고른 면이 중립 평면과 만나는 선을 중심으로 기울며, 당기는 방향은 그 법선입니다.')));
 const read=()=>{
  Object.assign(F,{thickness:thickness.valueAsNumber,body:body.value,patternKind:pkind.value,source:source.value,plane:plane.value,axis:axis.value,flip:flip.checked,
   spacing:spacing.valueAsNumber,count:count.valueAsNumber,patternAngle:angle.valueAsNumber,mirror:mirror.value,neutral:neutral.value,draftAngle:dangle.valueAsNumber,draftFlip:dflip.checked});
  state.kind=kind.value;
 };
 const sync=()=>{
  for(const part of [shell,pattern,draft])part.hidden=part.dataset.kind!==kind.value;
  faces.hidden=kind.value==='pattern';
  const k=pkind.value,face=source.value==='face';
  dirRow.hidden=k==='mirror';plane.closest('label').hidden=axis.closest('label').hidden=face;
  spacing.closest('label').hidden=k!=='linear';angle.closest('label').hidden=k!=='circular';
  count.closest('label').hidden=k==='mirror';mirror.closest('label').hidden=mirrorFace.hidden=k!=='mirror';
  dirRow.firstChild.firstChild.textContent=(k==='circular'?word('Axis from','축 기준'):word('Direction from','방향 기준'))+' ';
 };
 const changed=()=>{read();sync();note.textContent='';note.removeAttribute('data-cad-ko');};
 for(const input of [kind,thickness,body,pkind,source,plane,axis,flip,spacing,count,angle,mirror,neutral,dangle,dflip])input.addEventListener('change',changed);
 body.addEventListener('change',()=>{F.features=[];});
 const build=()=>{
  read();
  const sel=selection.faces??[];
  // a plane on a face: the workplane first, in the same candidate
  let base=doc,mirrorPlane=F.mirror,neutralPlane=F.neutral;
  if(state.kind==='pattern'&&F.patternKind==='mirror'&&F.mirror===FACE){const w=withFacePlane(ops,doc,F.mirrorFace);base=w.doc;mirrorPlane=w.id;}
  if(state.kind==='draft'&&F.neutral===FACE){const w=withFacePlane(ops,doc,F.neutralFace);base=w.doc;neutralPlane=w.id;}
  const dir={source:F.source,plane:F.plane,axis:F.axis,face:selection.face??sel[0]??null,flip:F.flip};
  const spec=shapeFeatureSpec(base,state.kind,state.kind==='shell'?{thickness:F.thickness,faces:sel}
   :state.kind==='draft'?{faces:sel,neutral:neutralPlane,angle:F.draftAngle,flip:F.draftFlip}
   :{body:F.body,features:F.features,kind:F.patternKind,direction:dir,axis:dir,spacing:F.spacing,angle:F.patternAngle,count:F.count,plane:mirrorPlane});
  return {spec,candidate:ops.addFeature(base,spec)};
 };
 const attempt=then=>{
  let made;
  try{made=build();}
  catch(e){say(shapeSpecText(e)??(e.code?cadRefusal({code:e.code,params:e.params,path:e.path},doc):null)??{en:e.message,ko:e.message});return;}
  then(made.candidate,label(made.spec.op));
 };
 const previewButton=el('button',{type:'button',id:'cad-shape-preview'},word('Preview','미리보기'));
 const add=el('button',{type:'button',id:'cad-shape-add'},word('Add','추가'));
 previewButton.onclick=()=>attempt((c,l)=>preview(c,l));
 add.onclick=()=>attempt((c,l)=>apply(c,l));
 box.append(el('p',{},labelled(word('Feature','형상'),kind)),faces,shell,pattern,draft,el('p',{},previewButton,' ',add),note);
 sync();
 if(!ops)for(const c of box.querySelectorAll('button,input,select'))c.disabled=true;
 host.append(box);
 return {box,say};
}

/** The shell, pattern, draft, sweep or loft a candidate adds or changes against its base document, or null. */
export function changedShape(base,candidate){
 const before=new Map((base?.commands??[]).map(c=>[c.id,JSON.stringify(c)]));
 return (candidate?.commands??[]).find(c=>['shell','pattern','draft','sweep','loft'].includes(c.op)&&before.get(c.id)!==JSON.stringify(c))??null;
}
