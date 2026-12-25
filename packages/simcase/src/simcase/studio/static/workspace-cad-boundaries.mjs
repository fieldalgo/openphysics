// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {CONDITION_KINDS,ELECTRIC_KINDS,STRUCTURAL_KINDS} from './workspace-cad-ko.mjs';
import {partitionSide} from './workspace-cad-topology.mjs';
import {clickSelection,deleteCondition,useAllCandidates} from './workspace-cad-selection.mjs';
import {resolveConditionItem} from './workspace-cad-physics.mjs';
import {conditionCategory,CAD_UNITS} from './workspace-cad-schema.mjs';

const textNode=(tag,text)=>{const el=document.createElement(tag);el.textContent=text;return el;};
/** The command op an ID prefix stands for, where no document is at hand. */
const PREFIX_OPS=[['extrude','extrude'],['revolve','revolve'],['hole','hole'],['import','import'],['fillet','fillet'],
 ['chamfer','chamfer'],['pattern','pattern'],['shell','shell'],['sweep','sweep'],['loft','loft'],
 ['repair','repair'],['enclosure','enclosure'],['cavity','cavity']];
/** The words of an enclosure's outer faces (version 16 section 6.1). */
const ENCLOSURE_WORDS={x_low:['x low','x 아래'],x_high:['x high','x 위'],y_low:['y low','y 아래'],y_high:['y high','y 위'],
 z_low:['z low','z 아래'],z_high:['z high','z 위'],side:['side','옆면'],low:['low end','아래 끝면'],high:['high end','위 끝면'],surface:['surface','표면']};
const prefixOp=id=>PREFIX_OPS.find(([prefix])=>new RegExp('^'+prefix+'\\d+$').test(id))?.[1]??null;
/**
 * A face reference in words (version 5 section 7, version 7 section 5, version 8 section 5), by the
 * op of the command its second part names (version 8 section 5: never by the shape of an ID; the ID's
 * prefix is used only for an ID that `doc` does not hold, or without a document): an imported face by its STEP entity number, a round
 * or bevel by its edge entry, a cap or side by its feature, a hole's wall and floor; a pattern copy as
 * its original with the copy's number, a shell's inner wall as the outer face it lies under, a sweep's
 * or loft's wall by its curve and its start and end caps (version 9 section 5).
 * `offset_faces`, `delete_faces` and drafts make no faces; a face they keep keeps its reference and so
 * its words. A reference of no known form is shown as it is.
 */
/** Surface kinds of the worker's face table (protocol 4 `surface`) in words; `other` has none. */
export const SURFACE_WORDS=Object.freeze({plane:['plane','평면'],cylinder:['cylinder','원기둥'],cone:['cone','원뿔'],sphere:['sphere','구'],
 torus:['torus','원환'],bspline:['B-spline surface','B-스플라인 곡면']});
const AXES=['x','y','z'];
/** A number in the document unit for a face's words: four significant figures at most, −0 as 0, a minus sign "−". */
const lengthWords=x=>{const v=Number(x.toPrecision(4));return (Object.is(v,-0)?0:v).toString().replace('-','−');};
/** The axis a unit vector lies along (to 1e-6), as 0, 1 or 2, or -1. */
const alongAxis=v=>Array.isArray(v)&&v.length===3?v.findIndex(c=>Math.abs(Math.abs(c)-1)<=1e-6):-1;
const direction=v=>`(${v.map(c=>lengthWords(Number(c.toFixed(3)))).join(', ')})`;
/**
 * Where an imported face is, in words (version 16 section 10, "Face geometry"), [en, ko] or null: a plane along an
 * axis by its position ("plane at x = −400 mm"), any other plane by its normal; a cylinder by its diameter and axis
 * ("cylinder ⌀8 mm, along z"); lengths in the document unit. Other surfaces, and a face without geometry, get none.
 */
export function faceGeometryWords(surface,g,unit='mm'){
 const per=CAD_UNITS[unit]??1,u=CAD_UNITS[unit]?unit:'mm';
 if(surface==='plane'&&Array.isArray(g?.point_mm)&&Array.isArray(g?.normal)){
  const k=alongAxis(g.normal);
  if(k>=0){const at=`${AXES[k]} = ${lengthWords(g.point_mm[k]/per)} ${u}`;return [`plane at ${at}`,`평면 ${at}`];}
  return [`plane, normal ${direction(g.normal)}`,`평면, 법선 ${direction(g.normal)}`];
 }
 if(surface==='cylinder'&&Number.isFinite(g?.radius_mm)&&Array.isArray(g?.axis)){
  const k=alongAxis(g.axis),d=`⌀${lengthWords(2*g.radius_mm/per)} ${u}`;
  return k>=0?[`cylinder ${d}, along ${AXES[k]}`,`원기둥 ${d}, ${AXES[k]} 방향`]:[`cylinder ${d}, axis ${direction(g.axis)}`,`원기둥 ${d}, 축 ${direction(g.axis)}`];
 }
 return null;
}
/**
 * An imported face's words with its surface's kind (stage 8, the structural walk): "Face 297 · plane", and where it
 * is when the reply gives its geometry: "Face 297 · plane at x = −400 mm". Two faces with the same words keep their
 * numbers. Only the words change: the reference, and the words of every other face, stay as cadFaceLabel gives them.
 */
/**
 * The walk of batch 13: in an assembly two instances of one part gave the face list the same words twice ("Face 166 ·
 * plane at z = 5 mm"); a face of an instance is named with the instance first, by its name where it has one
 * ("left · Face 166 · …", else "inst3 · …"). A face of a part document is named as before.
 */
export function instanceFaceLabel(ref,doc,words){
 const q=/^([^:/]+):/.exec(String(ref));
 if(!q||doc?.kind!=='assembly')return words;
 const inst=(doc.instances??[]).find(i=>i.id===q[1]);
 return `${inst?.name||q[1]} · ${words}`;
}
/**
 * The words of a body as the screen shows it (stage 13): in an assembly the instance's name first, the body's id after it
 * in brackets ("left (inst3:body2)"); an instance with no name, a body of a part document, or an id that is not an
 * instance's stays the id alone. Only what is shown changes: the id is what is stored, exported and matched.
 */
export function cadBodyName(doc,body){
 const id=String(body),q=/^([^:/]+):/.exec(id);
 if(!q||doc?.kind!=='assembly')return id;
 const name=(doc.instances??[]).find(i=>i.id===q[1])?.name;
 return name?`${name} (${id})`:id;
}
export function importedFaceLabel(ref,word,doc,surface,geometry=null){
 const words=cadFaceLabel(ref,word,doc),parts=String(ref).split('/');
 const op=doc?.commands?.find?.(c=>c.id===parts[1])?.op??prefixOp(parts[1]??'');
 if(!(parts.length===4&&parts[2]==='face'&&op==='import')||!Object.hasOwn(SURFACE_WORDS,surface))return words;
 const where=faceGeometryWords(surface,geometry,doc?.unit);
 return words+' · '+word(...(where??SURFACE_WORDS[surface]));
}
export function cadFaceLabel(ref,word,doc=null){
 const parts=String(ref).split('/'),feature=parts[1]??'';
 const op=doc?.commands?.find?.(c=>c.id===feature)?.op??prefixOp(feature);
 const tail=n=>[parts[0],...parts.slice(n)].join('/');
 if(op==='pattern'&&parts.length>=6&&/^[1-9]\d*$/.test(parts[2])){
  const original=tail(3),words=cadFaceLabel(original,word,doc);
  return words===original?String(ref):words+' · '+word('copy','사본')+' '+parts[2];
 }
 if(op==='shell'&&parts.length>=5&&parts[2]==='inner'){
  const outer=tail(3),words=cadFaceLabel(outer,word,doc);
  return words===outer?String(ref):word('Inner wall','안쪽 벽')+' · '+words;
 }
 if(parts.length===4&&parts[2]==='face'&&op==='import')return word('Face','면')+' '+parts[3];
 // version 16 sections 5.1, 6.1 and 6.2: a repair's patch, an enclosure's outer face, a cavity's wall
 if(parts.length===4&&parts[2]==='patch'&&op==='repair')return word('Repair patch','보수 패치')+' '+parts[3];
 if(parts.length===3&&op==='enclosure'&&Object.hasOwn(ENCLOSURE_WORDS,parts[2]))return word('Enclosure','외곽 영역')+' · '+word(...ENCLOSURE_WORDS[parts[2]]);
 if(parts.length===4&&parts[2]==='wall'&&op==='cavity')return word('Cavity wall','공동 벽')+' '+parts[3];
 if(parts.length===4&&parts[2]==='round'&&op==='fillet')return word('Round','라운드')+' '+parts[3];
 if(parts.length===4&&parts[2]==='bevel'&&op==='chamfer')return word('Bevel','모따기')+' '+parts[3];
 if(parts.length===5&&parts[3]==='side'&&(op==='extrude'||op==='revolve'))return word('Side','옆면')+' · '+parts[4];
 // a sweep's wall is named by its profile's curve, a loft's by its first section's (version 9 section 5)
 if(parts.length===5&&parts[3]==='side'&&op==='sweep')return word('Sweep wall','스윕 벽')+' · '+parts[4];
 if(parts.length===5&&parts[3]==='side'&&op==='loft')return word('Loft wall','로프트 벽')+' · '+parts[4];
 if(parts.length===5&&parts[3]==='wall'&&op==='hole')return word('Hole wall','구멍 벽면')+' · '+parts[4];
 if(parts.length===5&&parts[3]==='floor'&&op==='hole')return word('Hole floor','구멍 바닥면')+' · '+parts[4];
 const end=parts.length===4?parts[3]:null;
 if(op==='extrude'&&end==='start')return word('Extrusion start','돌출 시작면');
 if(op==='extrude'&&end==='end')return word('Extrusion end','돌출 끝면');
 if(op==='revolve'&&end==='start')return word('Revolution start','회전 시작면');
 if(op==='revolve'&&end==='end')return word('Revolution end','회전 끝면');
 if(op==='sweep'&&end==='start')return word('Sweep start','스윕 시작면');
 if(op==='sweep'&&end==='end')return word('Sweep end','스윕 끝면');
 if(op==='loft'&&end==='start')return word('Loft start','로프트 시작면');
 if(op==='loft'&&end==='end')return word('Loft end','로프트 끝면');
 return String(ref);
}

/** The words for a condition kind (cad_document_v6.md section 6). */
// every condition kind's words, the thermal ones of version 6 with the electric (version 10) and structural
// (version 11) ones: without these an electric or structural condition read as its id ("potential", "force")
export const kindWords=(kind,word)=>{const w=CONDITION_KINDS[kind]??ELECTRIC_KINDS[kind]??STRUCTURAL_KINDS[kind];return w?word(...w):String(kind);};
const signed=x=>String(x).replace('-','−');
/** A condition's value in words: 300 K; 10 W/(m²·K) to 290 K; 500 W/m²; 0.5 <unit>; 0.1 V; x 0.25 <unit>;
 * 2000 Pa; (1000, 0, 0) N; nothing for a fixed support or a symmetry. */
export function conditionValue(c,word,unit='mm'){
 switch(c.kind){
  case 'fixed_temperature':return c.kelvin+' K';
  case 'convection':return word(`${c.coefficient} W/(m²·K) to ${c.ambient_kelvin} K`,`${c.coefficient} W/(m²·K), 주위 ${c.ambient_kelvin} K`);
  case 'heat_flux':return c.flux+' W/m²';
  case 'mesh_size':return word('size ','크기 ')+c.size+' '+unit;
  case 'potential':return signed(c.volts)+' V';
  case 'displacement':return ['dx','dy','dz'].filter(k=>Object.hasOwn(c,k)).map(k=>`${k[1]} ${signed(c[k])} ${unit}`).join(', ');
  case 'pressure':return signed(c.pa)+' Pa';
  case 'force':return `(${[c.fx,c.fy,c.fz].map(signed).join(', ')}) N`;
  default:return '';
 }
}

/** The words for a refusal, chosen by its code and parameters, never by its English sentence. */
export function refusalText(error,word){
 const p=error?.params||{};
 const kind=p.kind?' ('+kindWords(p.kind,word)+')':'';
 switch(error?.code){
  case 'CAD_CONDITION_OVERLAP':return word(`Face ${p.face} belongs to condition ${p.condition}${kind}. Edit the whole condition, or remove these faces from it first.`,
   `면 ${p.face}은(는) 조건 ${p.condition}${kind}에 속합니다. 조건 전체를 고치거나, 먼저 그 조건에서 이 면들을 빼세요.`);
  case 'CAD_RANGE':return word('Enter a temperature between 1 and 2000 K.','1–2000 K 사이의 온도를 입력하세요.');
  case 'CAD_REF_UNRESOLVED':return word('Select at least one face that can take a condition.','조건을 줄 수 있는 면을 하나 이상 선택하세요.');
  case 'CAD_UNRESOLVED':{const value=p.kelvin===undefined?'':` (${p.kelvin} K)`,ko=p.kelvin===undefined?'':`(${p.kelvin} K)`;
   return word(`Condition ${p.condition}${value} has an unresolved face. Choose its faces or delete the condition before meshing or solving.`,
    `조건 ${p.condition}${ko}에 해결되지 않은 면이 있습니다. 메시 생성이나 해석 전에 면을 다시 고르거나 조건을 삭제하세요.`);}
  case 'CAD_ID_UNKNOWN':return word('That condition no longer exists.','그 조건은 더 이상 없습니다.');
  default:return error?.message??String(error);
 }
}

const REASONS={split:['Face split','면 분할'],merge:['Faces merged','면 병합'],deleted:['Face removed','면 삭제']};

/** Conditions over face sets (cad_document_v4.md section 6). Click selects one face; Shift, Ctrl or
 * Cmd adds or removes a face, in the 3D view and in the face list. Conditions of every version 6 kind
 * are listed with their values, and their unresolved items are resolved here; the face list shows
 * each face's thermal condition and mesh size (cad_document_v6.md section 6). Applying, replacing and
 * removing a condition of any kind on the selection is the condition panel's
 * (workspace-cad-materials.mjs), which calls the operations of workspace-cad-physics.mjs. */
/**
 * The words under the selected faces when some lie on bodies the shown study leaves out (version 16 section 18), drawn
 * faded in the model view: {en, ko, bodies} or null. `faces` the selected references (a body's face reference starts
 * with its body), `look` {dimmed, study} as the studies panel shows it. Drawing and words only: nothing is refused here.
 */
export function leftOutFacesText(faces,look){
 const dimmed=new Set(look?.dimmed??[]);
 if(!dimmed.size||!Array.isArray(faces))return null;
 const bodies=[...new Set(faces.filter(f=>typeof f==='string').map(f=>f.split('/')[0]).filter(b=>dimmed.has(b)))];
 if(!bodies.length)return null;
 const one=bodies.length===1,list=bodies.join(', '),study=look.study?` ${look.study}`:'';
 return {bodies,en:`${list} ${one?'is':'are'} not solved by study${study}, which leaves ${one?'it':'them'} out: ${one?'its':'their'} faces take no part in that study, so a support or load on them acts in none of its results.`,
  ko:`${list}은(는) 스터디${study}에서 빠져 풀지 않습니다. 그 면은 이 스터디에 쓰이지 않으므로, 그 면의 지지나 하중은 이 스터디의 결과에 들어가지 않습니다.`};
}

export function mountBoundaryEditor(inspector,host,viewer,doc,reply,selection,{word,apply,drafts}){
 const camera=textNode('label',word('View direction ','보기 방향 ')),view=document.createElement('select');
 view.id='cad-view';
 for(const [value,text] of [['iso',word('Isometric','등각')],...['+x','-x','+y','-y','+z','-z'].map(v=>[v,v.toUpperCase()])])
  view.add(new Option(text,value));
 view.add(new Option(word('Rotated view','회전한 보기'),'orbit'));view.lastChild.disabled=true;
 view.value=selection.camera;view.onchange=()=>viewer.setView(view.value);
 camera.append(view);host.insertBefore(camera,viewer.canvas);
 let extend=false,leftOut={dimmed:[],study:null};
 viewer.canvas.onpointerdown=e=>{extend=e.shiftKey||e.ctrlKey||e.metaKey;};

 const section=document.createElement('section');section.id='cad-boundaries';inspector.append(section);
 // One entry per reference; a face group (version 7 section 5) keeps every face that carries it.
 const choices=new Map();
 for(const f of reply.bodies.flatMap(b=>b.face_table).filter(f=>f.reference)){
  if(!choices.has(f.reference))choices.set(f.reference,[]);
  choices.get(f.reference).push(f);
 }
 // stage 8 (the structural walk): an imported face also says its surface's kind, from the reply's face table
 // and, with the replay's face geometry (version 16 section 10), where it is: in an assembly the placed geometry
 const label=ref=>{const f=choices.get(ref)?.[0];return instanceFaceLabel(ref,doc,importedFaceLabel(ref,word,doc,f?.surface,f?.placed_geometry??f?.geometry));};
 let note='';
 const refusal=e=>e?.name==='CadRefusal'||e?.name==='CadDocumentError';
 const thermalOf=ref=>doc.conditions.find(c=>conditionCategory(c.kind)==='thermal'&&c.faces.includes(ref))??null;
 const sizeOf=ref=>doc.conditions.find(c=>c.kind==='mesh_size'&&c.faces.includes(ref))??null;
 const run=(change)=>{
  if(drafts.size){note=word('Apply or discard the current edit.','현재 편집을 적용하거나 취소하세요.');draw();return;}
  let next;
  try{next=change();}catch(e){if(!refusal(e))throw e;note=refusalText(e,word);draw();return;}
  if(next!==doc)apply(next);
 };
 function choose(next){selection.faces=next;note='';draw();}
 function draw(){
  selection.faces=(selection.faces||[]).filter(r=>choices.has(r));
  const faces=selection.faces,indices=faces.flatMap(r=>choices.get(r).map(f=>f.index));
  viewer.mark(indices);
  // the last chosen reference is the selected one; a face of its group that is already selected stays
  const last=faces.length?choices.get(faces.at(-1)).map(f=>f.index):[];
  if(!last.includes(viewer.selected))viewer.select(last.at(-1)??null);
  section.replaceChildren(textNode('h3',word('Boundary conditions','경계조건')));
  const list=document.createElement('ul');list.id='cad-face-list';
  list.setAttribute('aria-label',word('Faces (Shift or Ctrl adds to the selection)','면 (Shift나 Ctrl로 선택에 추가)'));
  for(const [f] of choices.values()){
   const owner=thermalOf(f.reference),size=sizeOf(f.reference),item=document.createElement('li');
   const button=textNode('button',label(f.reference)+(owner?' · '+conditionValue(owner,word,doc.unit):'')+(size?' · '+conditionValue(size,word,doc.unit):''));
   button.type='button';button.dataset.face=f.reference;button.setAttribute('aria-pressed',String(faces.includes(f.reference)));
   button.onclick=e=>choose(clickSelection(faces,f.reference,e.shiftKey||e.ctrlKey||e.metaKey));
   item.append(button);list.append(item);
  }
  section.append(list);
  // stage 8 (version 16 section 6.1): an enclosure's outer faces in one click, the faces a condition on an air
  // region's outside takes (Shift or Ctrl adds them to the selection, as a face does)
  for(const c of doc.commands??[]){
   if(c.op!=='enclosure')continue;
   const outer=[...choices.keys()].filter(r=>{const p=r.split('/');return p.length===3&&p[0]===c.body&&p[1]===c.id;});
   if(!outer.length)continue;
   const pick=textNode('button',word(`Select the outer faces of ${c.id} (${c.body}, ${outer.length})`,`${c.id}(${c.body})의 바깥 면 ${outer.length}개 고르기`));
   pick.type='button';pick.dataset.enclosure=c.id;pick.className='cad-select-enclosure';
   pick.onclick=e=>choose(e.shiftKey||e.ctrlKey||e.metaKey?[...faces.filter(r=>!outer.includes(r)),...outer]:outer);
   section.append(pick);
  }
  const status=textNode('p',note);status.setAttribute('role','status');section.append(status);
  // version 16 section 18: selected faces of a body the shown study leaves out (drawn faded) say it is not solved
  const out=leftOutFacesText(faces,leftOut);
  if(out){const p=textNode('p',word(out.en,out.ko));p.className='cad-face-left-out';p.dataset.bodies=out.bodies.join(' ');section.append(p);}
  if(!note&&faces.length){
   const area=faces.reduce((a,r)=>choices.get(r).reduce((b,f)=>b+f.area_mm2,a),0);
   status.textContent=word(indices.length===1?'1 face':indices.length+' faces',indices.length+'개 면')+' · '+
    area.toLocaleString(undefined,{maximumSignificantDigits:10})+' mm²';
  }
  if(faces.length===1&&faces[0].split('/')[3]==='side'){
   const id=faces[0].split('/')[4],split=doc.commands.find(c=>c.op==='split_side'&&c.children.includes(id));
   const change=textNode('button',split?word('Merge the two side halves','두 옆면 다시 합치기'):word('Split side at midpoint','옆면을 중점에서 나누기'));
   change.type='button';change.id='cad-partition-side';change.onclick=()=>run(()=>partitionSide(doc,faces[0]));
   section.append(change);
  }
  for(const c of doc.conditions){
   const box=document.createElement('fieldset');box.dataset.condition=c.id;
   const value=conditionValue(c,word,doc.unit);
   box.append(textNode('legend',c.id+' · '+kindWords(c.kind,word)+(value?' · '+value:'')+(c.unresolved.length?' · '+word('Needs faces','면 선택 필요'):'')));
   box.append(textNode('p',c.faces.length?c.faces.map(label).join(', '):word('No face','면 없음')));
   const pick=textNode('button',word('Select its faces','이 조건의 면 선택'));pick.type='button';pick.disabled=!c.faces.length;
   pick.onclick=()=>choose(c.faces.slice());
   const drop=textNode('button',word('Delete condition','조건 삭제'));drop.type='button';drop.dataset.deleteCondition=c.id;
   drop.onclick=()=>run(()=>deleteCondition(doc,c.id));
   box.append(pick,drop);
   for(const [i,item] of c.unresolved.entries()){
    const entry=document.createElement('div');entry.className='cad-unresolved';entry.dataset.unresolvedFace=item.face;
    const [en,ko]=REASONS[item.reason];
    entry.append(textNode('p',word(en,ko)+' · '+item.face));
    entry.append(textNode('p',item.candidates.length?word('Candidates','후보 면')+' · '+item.candidates.map(r=>choices.has(r)?label(r):r).join(', ')
     :word('No candidate face. Select faces or delete the condition.','후보 면이 없습니다. 면을 선택하거나 조건을 삭제하세요.')));
    const use=textNode('button',word('Use selected faces','선택한 면 사용'));use.type='button';use.disabled=!faces.length;
    use.onclick=()=>run(()=>resolveConditionItem(doc,c.id,i,faces));entry.append(use);
    if(item.candidates.length){
     const all=textNode('button',word('Use all candidates','후보 면 모두 사용'));all.type='button';
     all.onclick=()=>run(()=>useAllCandidates(doc,c.id,i));entry.append(all);
    }
    box.append(entry);
   }
   section.append(box);
  }
 }
 draw();
 return {
  // version 16 section 18: the shown study's left-out bodies and its name, as the studies panel draws them faded; the
  // selected faces' line follows (the panel mounts the studies after this editor)
  leftOut:l=>{const next={dimmed:[...(l?.dimmed??[])],study:l?.study??null};
   if(JSON.stringify(next)===JSON.stringify(leftOut))return;leftOut=next;draw();},
  pick:index=>{
   const ref=index===null?null:reply.display.faces[index]?.names[0]??null,more=extend;extend=false;
   if(index!==null&&!ref){
    note=word('This face has no unique boundary reference.','이 면의 출처를 하나로 식별할 수 없습니다.');draw();return;
   }
   choose(clickSelection(selection.faces||[],ref,more));
  },
  camera:kind=>{if(kind==='rotate')selection.camera='orbit';
   else if([...view.options].some(o=>o.value===kind))selection.camera=kind;
   view.value=selection.camera;}};
}
