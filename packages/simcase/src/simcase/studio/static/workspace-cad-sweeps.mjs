// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Sweeps and lofts of a version 9 CAD document (cad_document_v9.md sections 3 to 5): the sketches a
// feature names, the sketches free to be a profile, a path or a section, the specs Studio builds from
// the inspector's fields, the words of a drag on their faces, and the editor. A candidate is previewed
// with the shell, pattern and draft preview (workspace-cad-shapes.mjs) and recorded on Apply.
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {directionSpec,PLANE_AXES,planesOf,bodiesOf,shapeSpecText} from './workspace-cad-shapes.mjs';
import {commandById} from './workspace-cad-v8.mjs';

export const SWEEP_KINDS=Object.freeze({sweep:['Sweep','스윕'],loft:['Loft','로프트']});
export const SECTION_LIMITS=Object.freeze({min:2,max:16});
export const HELIX_TURNS=Object.freeze({min:0.1,max:20});

/**
 * The sketches a command names, in the order the tree shows them: [{role, sketch}], role 'profile'
 * (an extrusion's, revolve's, hole's or sweep's sketch), 'path' or 'section' (with `n`, from 1).
 */
export function sketchesOf(c){
 if(!c||c.op==='sketch')return [];
 if(c.op==='loft')return (c.sections??[]).map((s,i)=>({role:'section',sketch:s.sketch,n:i+1}));
 const out=c.sketch?[{role:'profile',sketch:c.sketch}]:[];
 if(c.op==='sweep'&&c.path?.sketch)out.push({role:'path',sketch:c.path.sketch});
 return out;
}

/** The sketch IDs some feature of a document names, with the feature: Map(sketch → feature ID). */
export function usedSketches(doc){
 const used=new Map();
 for(const c of doc?.commands??[])for(const s of sketchesOf(c))used.set(s.sketch,c.id);
 return used;
}

/** The sketches no feature names yet (each sketch is used by one feature, section 3), in document order. */
export function freeSketches(doc){
 const used=usedSketches(doc);
 return (doc?.commands??[]).filter(c=>c.op==='sketch'&&!used.has(c.id));
}

/** Whether a sketch draws a closed outline Studio can see without solving: a circle or a cycle of curves. */
export function hasClosedOutline(sketch){
 if((sketch?.circles??[]).some(c=>!c.construction))return true;
 const curves=[...(sketch?.lines??[]),...(sketch?.arcs??[])].filter(c=>!c.construction);
 const degree=new Map();
 for(const c of curves)for(const p of [c.start,c.end])degree.set(p,(degree.get(p)??0)+1);
 return curves.length>=2&&[...degree.values()].every(d=>d===2);
}

/** The words of a loft's skin from its number of sections (section 3: the kernel decides, Studio shows which). */
export const loftSkin=n=>n<=2?{en:'Two sections: ruled (straight walls between them)',ko:'단면 2개: 직선 벽(ruled)'}
 :{en:`${n} sections: smooth (degree ${n===3?2:3} across them)`,ko:`단면 ${n}개: 매끈한 면(차수 ${n===3?2:3})`};

class SweepSpecError extends Error{constructor(studio,params={}){super(studio);this.studio=studio;Object.assign(this,params);}}

const finite=(x,what)=>{if(!Number.isFinite(x))throw new SweepSpecError('size',{what});return x;};

/**
 * The spec of a new sweep or loft, keys in the contract's order (section 4). fields: sweep {sketch,
 * path: {source 'sketch', sketch} | {source 'helix', axis (directionSpec fields), pitch, turns, hand},
 * operation, body}; loft {sections: [sketch IDs], operation, body}. A new body is named by the feature
 * list (no `body`). Throws a SweepSpecError with `studio` the reason.
 */
export function sweepFeatureSpec(doc,kind,f){
 const operation=f.operation??'new',withBody=spec=>{if(operation!=='new'){if(!f.body)throw new SweepSpecError('no_body');spec.body=f.body;}return spec;};
 if(kind==='sweep'){
  if(!f.sketch)throw new SweepSpecError('no_profile');
  let path;
  if((f.path?.source??'sketch')==='helix'){
   const p=f.path;
   if(!['right','left'].includes(p.hand))throw new SweepSpecError('hand');
   path={axis:directionSpec(doc,p.axis??{}),pitch:finite(p.pitch,'pitch'),turns:finite(p.turns,'turns'),hand:p.hand};
  }else{
   if(!f.path?.sketch)throw new SweepSpecError('no_path');
   if(f.path.sketch===f.sketch)throw new SweepSpecError('same_sketch');
   path={sketch:f.path.sketch};
  }
  // writers' key order: op, id (from the feature list), sketch, body, operation, path
  const spec={op:'sweep',sketch:f.sketch};
  withBody(spec);spec.operation=operation;spec.path=path;
  return spec;
 }
 if(kind==='loft'){
  const sections=f.sections??[];
  if(sections.length<SECTION_LIMITS.min)throw new SweepSpecError('few_sections',{count:sections.length});
  if(sections.length>SECTION_LIMITS.max)throw new SweepSpecError('many_sections',{count:sections.length});
  if(new Set(sections).size!==sections.length)throw new SweepSpecError('twice');
  const spec={op:'loft'};
  withBody(spec);spec.operation=operation;spec.sections=sections.map(sketch=>({sketch}));
  return spec;
 }
 throw new SweepSpecError('kind');
}

/** Studio's words for a SweepSpecError (and the direction errors it shares with patterns), {en, ko}. */
export function sweepSpecText(e){
 switch(e?.studio){
  case 'no_profile':return {en:'Choose the profile sketch first: a sketch with a closed outline that no feature uses.',ko:'먼저 단면 스케치를 고르세요. 닫힌 윤곽이 있고 어떤 형상도 쓰지 않는 스케치입니다.'};
  case 'no_path':return {en:'Choose the path sketch, or a helix.',ko:'경로 스케치나 나선을 고르세요.'};
  case 'same_sketch':return {en:'The profile and the path must be two different sketches.',ko:'단면과 경로는 서로 다른 스케치여야 합니다.'};
  case 'hand':return {en:'Choose a right- or left-handed helix.',ko:'오른나사나 왼나사를 고르세요.'};
  case 'no_body':return {en:'Choose the body to join, cut or intersect.',ko:'합치거나 빼거나 교차할 바디를 고르세요.'};
  case 'few_sections':return {en:`A loft needs at least ${SECTION_LIMITS.min} sections; it has ${e.count}.`,ko:`로프트에는 단면이 ${SECTION_LIMITS.min}개 이상 있어야 하는데 ${e.count}개입니다.`};
  case 'many_sections':return {en:`A loft has at most ${SECTION_LIMITS.max} sections; it has ${e.count}.`,ko:`로프트의 단면은 ${SECTION_LIMITS.max}개까지인데 ${e.count}개입니다.`};
  case 'twice':return {en:'A sketch can be a section once.',ko:'한 스케치는 한 번만 단면이 될 수 있습니다.'};
  case 'size':return {en:'Enter every number first.',ko:'먼저 숫자를 모두 입력하세요.'};
  default:return shapeSpecText(e);
 }
}

/**
 * The words of a drag on a sweep's or a loft's face (section 5, "Planes, directions and drags"): such a
 * face is not dragged, and its drag names where to edit it, {en, ko}. Null for any other face.
 */
export function sweepDragText(doc,ref){
 const parts=String(ref??'').split('/'),c=commandById(doc,parts[1]);
 if(!c||(c.op!=='sweep'&&c.op!=='loft')||parts.length<4)return null;
 if(c.op==='sweep'){
  const where=c.path?.sketch?[`its profile in sketch ${c.sketch} and its path in sketch ${c.path.sketch}`,`단면은 스케치 ${c.sketch}, 경로는 스케치 ${c.path.sketch}`]
   :[`its profile in sketch ${c.sketch}, and its helix's pitch and turns in the row of ${c.id}`,`단면은 스케치 ${c.sketch}, 나선의 피치와 회전 수는 ${c.id} 행`];
  return {en:`This is a face of sweep ${c.id}, which is not dragged: edit ${where[0]}.`,ko:`스윕 ${c.id}의 면이며 끌어서 바꾸지 않습니다. ${where[1]}에서 고치세요.`};
 }
 const sections=(c.sections??[]).map(s=>s.sketch),role=parts[3];
 if(role==='start'||role==='end'){
  const s=role==='start'?sections[0]:sections.at(-1);
  return {en:`This is the ${role==='start'?'first':'last'} section of loft ${c.id}, which is not dragged: edit sketch ${s}.`,ko:`로프트 ${c.id}의 ${role==='start'?'첫':'마지막'} 단면이며 끌어서 바꾸지 않습니다. 스케치 ${s}에서 고치세요.`};
 }
 return {en:`This is a wall of loft ${c.id}, which is not dragged: edit its sections, sketches ${sections.join(', ')} in order.`,ko:`로프트 ${c.id}의 벽이며 끌어서 바꾸지 않습니다. 단면 스케치 ${sections.join(', ')}을(를) 차례로 고치세요.`};
}

/**
 * Mount the editor of new sweeps and lofts in `host` (section 10, track D). state keeps the kind and
 * the fields across renders. options as the shell, pattern and draft editor's: word, ops, selection
 * ({face, faces}; a selected face may give a helix axis), label(op), preview(candidate, label),
 * apply(candidate, label).
 */
export function mountSweepEditor(host,doc,state,{word,ops,selection,label,preview,apply}){
 state.kind??='sweep';state.fields??={};
 const F=state.fields;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const select=(id,options,value,aria)=>{const s=el('select',{id,'aria-label':aria});for(const [v,text] of options)s.add(new Option(text,v));if(value!==undefined&&options.some(([v])=>v===value))s.value=value;s.translate=false;return s;};
 const number=(id,value)=>{const i=el('input',{type:'number',step:'any',id});if(Number.isFinite(value))i.value=String(value);return i;};
 const labelled=(text,input)=>el('label',{},text+' ',input);
 const box=el('section',{id:'cad-sweep-editor',className:'cad-sweep-editor'},el('h3',{},word('Sweeps and lofts','스윕과 로프트')));
 const note=el('p',{role:'status',id:'cad-sweep-note'});
 const say=t=>cadText(note,t);
 const u=doc.unit,free=freeSketches(doc),closed=free.filter(hasClosedOutline),open=free.filter(s=>!hasClosedOutline(s));
 const ids=list=>list.map(s=>[s.id,s.id]);
 const kind=select('cad-sweep-kind',Object.entries(SWEEP_KINDS).map(([k,[en,ko]])=>[k,word(en,ko)]),state.kind,word('Feature','형상'));
 // operation and body, as an extrusion's
 const bodies=bodiesOf(doc);
 F.operation??='new';
 const operation=select('cad-sweep-operation',['new','join','cut','intersect'].map(o=>[o,o]),F.operation,word('Operation','연산'));
 const body=select('cad-sweep-body',bodies.map(b=>[b,b]),bodies.includes(F.body)?F.body:bodies[0],word('Body','바디'));
 // sweep: a profile (a free sketch with a closed outline) and a path sketch (a free sketch without one) or a helix
 if(!closed.some(s=>s.id===F.profile))F.profile=closed[0]?.id;
 const profile=select('cad-sweep-profile',ids(closed),F.profile,word('Profile sketch','단면 스케치'));
 F.source??='sketch';
 const source=select('cad-sweep-source',[['sketch',word('Path sketch','경로 스케치')],['helix',word('Helix','나선')]],F.source,word('Path','경로'));
 if(!open.some(s=>s.id===F.path))F.path=open[0]?.id;
 const path=select('cad-sweep-path',ids(open),F.path,word('Path sketch','경로 스케치'));
 F.axisSource??='plane';F.axisPlane??='XY';F.axisAxis??='normal';F.hand??='right';
 const axisSource=select('cad-helix-axis-source',[['plane',word('Plane and axis','평면과 축')],['face',word('Selected face','고른 면')]],F.axisSource,word('Axis from','축 기준'));
 const axisPlane=select('cad-helix-plane',planesOf(doc).map(p=>[p,p]),F.axisPlane,word('Plane','평면'));
 const axisAxis=select('cad-helix-axis',PLANE_AXES.map(a=>[a,a==='normal'?word('normal','법선'):a]),F.axisAxis,word('Axis','축'));
 const axisFlip=el('input',{type:'checkbox',id:'cad-helix-flip'});axisFlip.checked=!!F.axisFlip;
 const pitch=number('cad-helix-pitch',F.pitch),turns=number('cad-helix-turns',F.turns??1);turns.min=String(HELIX_TURNS.min);turns.max=String(HELIX_TURNS.max);
 const hand=select('cad-helix-hand',[['right',word('Right-handed','오른나사')],['left',word('Left-handed','왼나사')]],F.hand,word('Hand','방향'));
 const helix=el('div',{className:'cad-helix'},labelled(word('Axis from','축 기준'),axisSource),' ',labelled(word('Plane','평면'),axisPlane),' ',labelled(word('Axis','축'),axisAxis),' ',
  labelled(word('Reverse (the direction of rise)','반대로(오르는 방향)'),axisFlip),el('br'),labelled(word(`Pitch (${u})`,`피치 (${u})`),pitch),' ',labelled(word('Turns','회전 수'),turns),' ',labelled(word('Hand','방향'),hand));
 const sweep=el('div',{dataset:{kind:'sweep'}},labelled(word('Profile sketch','단면 스케치'),profile),' ',labelled(word('Path','경로'),source),' ',labelled(word('Path sketch','경로 스케치'),path),helix,
  el('p',{className:'cad-shape-hint'},word("The profile is swept where it is drawn: its plane must be perpendicular to the path at the path's end in that plane.",'단면은 그려진 자리에서 쓸려 나갑니다. 단면 평면은 그 평면 위의 경로 끝에서 경로에 수직이어야 합니다.')));
 if(!closed.length)sweep.prepend(el('p',{},word('No free sketch draws a closed outline: draw a profile first.','닫힌 윤곽을 그린 빈 스케치가 없습니다. 먼저 단면을 그리세요.')));
 // loft: sections in order, chosen from the free sketches with a closed outline
 F.sections=(F.sections??[]).filter(id=>closed.some(s=>s.id===id));
 const sections=el('ol',{id:'cad-loft-sections','aria-label':word('Sections in order','단면 순서')});
 const skin=el('p',{id:'cad-loft-skin'});
 const addSection=select('cad-loft-add',[],undefined,word('Add a section','단면 더하기'));
 const addButton=el('button',{type:'button',id:'cad-loft-add-button'},word('Add section','단면 더하기'));
 const drawSections=()=>{
  sections.replaceChildren(...F.sections.map((id,i)=>{
   const up=el('button',{type:'button','aria-label':word(`Move section ${i+1} up`,`단면 ${i+1} 위로`)},word('Up','위로'));up.disabled=i===0;
   const down=el('button',{type:'button','aria-label':word(`Move section ${i+1} down`,`단면 ${i+1} 아래로`)},word('Down','아래로'));down.disabled=i===F.sections.length-1;
   const drop=el('button',{type:'button','aria-label':word(`Drop section ${i+1}`,`단면 ${i+1} 빼기`)},word('Drop','빼기'));
   const swap=j=>{const s=[...F.sections];[s[i],s[j]]=[s[j],s[i]];F.sections=s;drawSections();};
   up.onclick=()=>swap(i-1);down.onclick=()=>swap(i+1);drop.onclick=()=>{F.sections=F.sections.filter((_,k)=>k!==i);drawSections();};
   return el('li',{dataset:{sketch:id}},el('span',{translate:false},id),' ',up,down,drop);
  }));
  const rest=closed.filter(s=>!F.sections.includes(s.id));
  addSection.replaceChildren(...rest.map(s=>new Option(s.id,s.id)));addButton.disabled=!rest.length;
  cadText(skin,F.sections.length>=2?loftSkin(F.sections.length):{en:`Choose at least ${SECTION_LIMITS.min} sections, in order along the loft.`,ko:`로프트를 따라 차례로 단면을 ${SECTION_LIMITS.min}개 이상 고르세요.`});
 };
 addButton.onclick=()=>{if(addSection.value){F.sections=[...F.sections,addSection.value];drawSections();}};
 const loft=el('div',{dataset:{kind:'loft'}},sections,el('p',{},addSection,' ',addButton),skin);
 const read=()=>{
  Object.assign(F,{operation:operation.value,body:body.value,profile:profile.value||undefined,source:source.value,path:path.value||undefined,
   axisSource:axisSource.value,axisPlane:axisPlane.value,axisAxis:axisAxis.value,axisFlip:axisFlip.checked,pitch:pitch.valueAsNumber,turns:turns.valueAsNumber,hand:hand.value});
  state.kind=kind.value;
 };
 const sync=()=>{
  for(const part of [sweep,loft])part.hidden=part.dataset.kind!==kind.value;
  body.closest('label').hidden=operation.value==='new';
  const isHelix=source.value==='helix';
  path.closest('label').hidden=isHelix;helix.hidden=!isHelix;
  axisPlane.closest('label').hidden=axisAxis.closest('label').hidden=axisSource.value==='face';
 };
 const changed=()=>{read();sync();note.textContent='';note.removeAttribute('data-cad-ko');};
 for(const input of [kind,operation,body,profile,source,path,axisSource,axisPlane,axisAxis,axisFlip,pitch,turns,hand])input.addEventListener('change',changed);
 const build=()=>{
  read();
  const fields=state.kind==='sweep'
   ?{sketch:F.profile,operation:F.operation,body:F.body,path:F.source==='helix'
     ?{source:'helix',axis:{source:F.axisSource,plane:F.axisPlane,axis:F.axisAxis,face:selection.face??(selection.faces??[])[0]??null,flip:F.axisFlip},pitch:F.pitch,turns:F.turns,hand:F.hand}
     :{source:'sketch',sketch:F.path}}
   :{sections:F.sections,operation:F.operation,body:F.body};
  const spec=sweepFeatureSpec(doc,state.kind,fields);
  return {spec,candidate:ops.addFeature(doc,spec)};
 };
 const attempt=then=>{
  let made;
  try{made=build();}
  catch(e){say(sweepSpecText(e)??(e.code?cadRefusal({code:e.code,params:e.params,path:e.path},doc):null)??{en:e.message,ko:e.message});return;}
  then(made.candidate,label(made.spec.op));
 };
 const previewButton=el('button',{type:'button',id:'cad-sweep-preview'},word('Preview','미리보기'));
 const add=el('button',{type:'button',id:'cad-sweep-add'},word('Add','추가'));
 previewButton.onclick=()=>attempt((c,l)=>preview(c,l));
 add.onclick=()=>attempt((c,l)=>apply(c,l));
 box.append(el('p',{},labelled(word('Feature','형상'),kind),' ',labelled(word('Operation','연산'),operation),' ',labelled(word('Body','바디'),body)),sweep,loft,el('p',{},previewButton,' ',add),note);
 drawSections();sync();
 if(!ops)for(const c of box.querySelectorAll('button,input,select'))c.disabled=true;
 host.append(box);
 return {box,say};
}
