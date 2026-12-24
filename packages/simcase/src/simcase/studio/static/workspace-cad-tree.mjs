// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The feature tree of a version 5 CAD document (cad_document_v5.md section 9): `commands` in order,
// each sketch shown under the feature that uses it, with the editing operations of the tree (new
// sketch, add, edit, move and delete a feature, edit dimensions). Each operation is one history
// entry with an English and a Korean label. A refused operation records nothing; the panel keeps the
// last valid model and names the command or workplane by the refusal's path.
//
// The document side of the operations belongs to the feature list
// (workspace-cad-features.mjs): the panel passes them in as `ops` {addSketch, addFeature,
// editFeature, moveFeature, deleteFeature}. Without them the tree is shown read-only.
import {rememberForm} from './workspace-typed-forms.mjs';
import {cadLabel,applyCadEdit} from './workspace-cad-history.mjs';
import {transferThroughEdit} from './workspace-cad-changes.mjs';
import {cadOperationNotice,markCadOperationNotice} from './workspace-cad-physics.mjs';
import {cadRemapEffects} from './workspace-cad-features.mjs';
import {CAD_REPLAY,cadReplayBody} from './workspace-cad-document.mjs';
import {cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {repairLines} from './workspace-cad-import.mjs';
import {acceptTestWords,isAcceptTests} from './workspace-cad-accept.mjs';
import {featureReply,repairReport} from './workspace-cad-prep.mjs';
import {sketchesOf,loftSkin} from './workspace-cad-sweeps.mjs';

export const FEATURE_OPS=Object.freeze(['extrude','revolve','hole','boolean','split_side','import','fillet','chamfer','offset_faces','delete_faces','shell','pattern','draft','sweep','loft','repair','defeature','enclosure','cavity']);
/** Editable parameters of each feature (section 9 "edit a feature"). */
export const FEATURE_PARAMETERS=Object.freeze({
 extrude:['depth','operation','flip','body'],revolve:['angle','axis','operation','flip','body'],
 hole:['diameter','depth','body'],boolean:['operation','tools','body'],
 // version 7 (cad_document_v7.md sections 4 and 7)
 import:['item','occurrence'],fillet:['radius','edges'],chamfer:['distance','edges'],offset_faces:['distance','faces'],delete_faces:['faces'],
 // version 8 (cad_document_v8.md section 4): every field but body and kind
 shell:['thickness','open'],pattern:['features','direction','axis','plane','spacing','angle','count'],draft:['angle','neutral','flip','faces'],
 // version 9 (cad_document_v9.md section 4): every field
 sweep:['sketch','body','operation','path'],loft:['body','operation','sections'],
 // version 16 (cad_document_v16.md sections 5 and 6): every field but body
 repair:['gap_mm','short_edge_mm','sliver_mm','patch_holes'],defeature:['holes_mm','fillets_mm','chamfers_mm','keep'],
 enclosure:['shape','around','margin','axis','subtract'],cavity:['from','void']});
// version 16 sections 5 and 6: the clean-up and region features, changed only through their preview
const PREP_OPS=['repair','defeature','enclosure','cavity'];
const OPERATIONS={extrude:['new','join','cut','intersect'],revolve:['new','join','cut','intersect'],boolean:['union','cut','intersect'],sweep:['new','join','cut','intersect'],loft:['new','join','cut','intersect']};

/**
 * The tree rows in document order: a feature with the sketch it uses (`sketch`), or a sketch no
 * feature uses yet (an open sketch, kind 'sketch'). [{kind, command, index, sketch, sketchIndex,
 * sketches}]: `sketches` lists every sketch the feature names with its role (version 9: a sweep's
 * profile and path, a loft's sections in order), `sketch` the first of them.
 */
export function featureTree(doc){
 const used=new Map();
 doc.commands.forEach(c=>{for(const s of sketchesOf(c))used.set(s.sketch,c.id);});
 const rows=[];
 doc.commands.forEach((command,index)=>{
  if(command.op==='sketch'){
   if(!used.has(command.id))rows.push({kind:'sketch',command,index,sketch:null,sketchIndex:null});
   return;
  }
  const sketches=sketchesOf(command).map(s=>{const i=doc.commands.findIndex(c=>c.op==='sketch'&&c.id===s.sketch);return {...s,command:i>=0?doc.commands[i]:null,index:i>=0?i:null};}).filter(s=>s.command);
  rows.push({kind:command.op,command,index,sketch:sketches[0]?.command??null,sketchIndex:sketches[0]?.index??null,sketches});
 });
 return rows;
}

/** The plane a sketch is on, for the tree: "XY", "wp4 on body3/extrude2/sketch1/end (+2 mm)". */
export function planeText(doc,plane){
 const w=(doc.workplanes??[]).find(x=>x.id===plane);
 if(!w)return plane;
 if(w.on_face)return `${w.id} on ${w.on_face}`+(w.offset?` (${w.offset>0?'+':''}${w.offset} ${doc.unit})`:'');
 return `${w.id} (explicit)`;
}

/** A feature's one-line summary: "extrude2 · new body3 · depth 6 mm". */
export function featureText(doc,c){
 const u=doc.unit;
 switch(c.op){
  case 'extrude':return `${c.id} · ${c.operation??'new'} ${c.body} · depth ${c.depth} ${u}${c.flip?' · flipped':''}`;
  case 'revolve':return `${c.id} · ${c.operation} ${c.body} · ${c.angle}° about ${c.axis}${c.flip?' · flipped':''}`;
  case 'hole':return `${c.id} · ${c.body} · ⌀ ${c.diameter} ${u} · ${c.depth==='through'?'through':'depth '+c.depth+' '+u}`;
  case 'boolean':return `${c.id} · ${c.operation} ${c.body} with ${c.tools.join(', ')}`;
  case 'split_side':return `split ${c.line} into ${c.children.join(', ')}`;
  // version 16 section 4.1: the import's display name, when it has one
  case 'import':{const f=(doc.files??[]).find(x=>x.id===c.file);return `${c.id} · ${c.body}${typeof c.name==='string'?` “${c.name}”`:''} from ${f?.name??c.file} · #${c.item}${c.occurrence?.length?' ['+c.occurrence.join('.')+']':''}`;}
  case 'fillet':return `${c.id} · round ${c.body} · r ${c.radius} ${u} · ${c.edges.length} ${c.edges.length===1?'edge':'edges'}`;
  case 'chamfer':return `${c.id} · bevel ${c.body} · ${c.distance} ${u} · ${c.edges.length} ${c.edges.length===1?'edge':'edges'}`;
  case 'offset_faces':return `${c.id} · ${c.body} · ${c.faces.length} ${c.faces.length===1?'face':'faces'} by ${c.distance} ${u}`;
  case 'delete_faces':return `${c.id} · ${c.body} · delete ${c.faces.length} ${c.faces.length===1?'face':'faces'}`;
  // version 8
  case 'shell':return `${c.id} · shell ${c.body} · wall ${c.thickness} ${u} · ${c.open.length} open ${c.open.length===1?'face':'faces'}`;
  case 'pattern':{
   const what=c.features.join(', ');
   if(c.kind==='mirror')return `${c.id} · mirror ${what} in ${c.plane}`;
   if(c.kind==='circular')return `${c.id} · ${c.count} × ${what} about ${directionText(c.axis)} · ${c.angle}°`;
   return `${c.id} · ${c.count} × ${what} along ${directionText(c.direction)} · ${c.spacing} ${u}`;
  }
  // version 9
  case 'sweep':{
   const along=c.path?.sketch?`along ${c.path.sketch}`:`along a ${c.path?.hand==='left'?'left':'right'}-handed helix · pitch ${c.path?.pitch} ${u} · ${c.path?.turns} ${c.path?.turns===1?'turn':'turns'}`;
   return `${c.id} · ${c.operation} ${c.body??''} · ${c.sketch} ${along}`.replace(/ {2,}/g,' ');
  }
  case 'loft':return `${c.id} · ${c.operation} ${c.body??''} · ${(c.sections??[]).map(x=>x.sketch).join(' → ')} · ${(c.sections??[]).length<=2?'ruled':'smooth'}`.replace(/ {2,}/g,' ');
  case 'draft':return `${c.id} · draft ${c.faces.length} ${c.faces.length===1?'face':'faces'} of ${c.body} · ${c.angle}° from ${c.neutral}${c.flip?' · pull reversed':''}`;
  // version 16 (sections 5 and 6)
  case 'repair':return `${c.id} · repair ${c.body} · gaps up to ${c.gap_mm} mm${c.patch_holes?' · holes patched':''}`;
  case 'defeature':{
   const sizes=[['holes_mm','holes ⌀ ≤'],['fillets_mm','fillets r ≤'],['chamfers_mm','chamfers ≤']].filter(([k])=>typeof c[k]==='number').map(([k,w])=>`${w} ${c[k]} mm`);
   return `${c.id} · defeature ${c.body} · ${sizes.join(' · ')}${c.keep?.length?` · keeps ${c.keep.length} face${c.keep.length===1?'':'s'}`:''}`;
  }
  case 'enclosure':return `${c.id} · new ${c.body} · ${c.shape} around ${c.around==='all'?'all bodies':(c.around??[]).join(', ')}${c.subtract===false?' · overlapping':''}`;
  case 'cavity':return `${c.id} · new ${c.body} · void ${(c.void??0)+1} of ${c.from}`;
  default:return c.id??c.op;
 }
}

/** The same summary in Korean (ids, references and numbers as in featureText): "extrude2 · 새 body3 · 깊이 6 mm". */
export function featureTextKo(doc,c){
 const u=doc.unit,op={new:'새',join:'합치기',cut:'빼기',intersect:'교집합'};
 switch(c.op){
  case 'extrude':return `${c.id} · ${op[c.operation??'new']??c.operation} ${c.body} · 깊이 ${c.depth} ${u}${c.flip?' · 뒤집음':''}`;
  case 'revolve':return `${c.id} · ${op[c.operation]??c.operation} ${c.body} · ${c.axis} 축으로 ${c.angle}°${c.flip?' · 뒤집음':''}`;
  case 'hole':return `${c.id} · ${c.body} · ⌀ ${c.diameter} ${u} · ${c.depth==='through'?'관통':'깊이 '+c.depth+' '+u}`;
  case 'boolean':return `${c.id} · ${op[c.operation]??c.operation} ${c.body}, 도구 ${c.tools.join(', ')}`;
  case 'split_side':return `${c.line}을(를) ${c.children.join(', ')}(으)로 나눔`;
  case 'import':{const f=(doc.files??[]).find(x=>x.id===c.file);return `${c.id} · ${c.body}${typeof c.name==='string'?` “${c.name}”`:''} · ${f?.name??c.file}에서 · #${c.item}${c.occurrence?.length?' ['+c.occurrence.join('.')+']':''}`;}
  case 'fillet':return `${c.id} · 모서리 둥글리기 ${c.body} · r ${c.radius} ${u} · 모서리 ${c.edges.length}개`;
  case 'chamfer':return `${c.id} · 모따기 ${c.body} · ${c.distance} ${u} · 모서리 ${c.edges.length}개`;
  case 'offset_faces':return `${c.id} · ${c.body} · 면 ${c.faces.length}개를 ${c.distance} ${u} 띄움`;
  case 'delete_faces':return `${c.id} · ${c.body} · 면 ${c.faces.length}개 삭제`;
  case 'shell':return `${c.id} · 셸 ${c.body} · 벽 ${c.thickness} ${u} · 열린 면 ${c.open.length}개`;
  case 'pattern':{
   const what=c.features.join(', ');
   if(c.kind==='mirror')return `${c.id} · ${what}을(를) ${c.plane}에 대칭`;
   if(c.kind==='circular')return `${c.id} · ${what} ${c.count}개 · ${directionTextKo(c.axis)} 축으로 ${c.angle}°`;
   return `${c.id} · ${what} ${c.count}개 · ${directionTextKo(c.direction)} 방향 ${c.spacing} ${u} 간격`;
  }
  case 'sweep':{
   const along=c.path?.sketch?`${c.path.sketch}를 따라`:`${c.path?.hand==='left'?'왼':'오른'}나선을 따라 · 피치 ${c.path?.pitch} ${u} · ${c.path?.turns}바퀴`;
   return `${c.id} · ${op[c.operation]??c.operation} ${c.body??''} · ${c.sketch} ${along}`.replace(/ {2,}/g,' ');
  }
  case 'loft':return `${c.id} · ${op[c.operation]??c.operation} ${c.body??''} · ${(c.sections??[]).map(x=>x.sketch).join(' → ')} · ${(c.sections??[]).length<=2?'직선':'매끈하게'}`.replace(/ {2,}/g,' ');
  case 'draft':return `${c.id} · ${c.body}의 면 ${c.faces.length}개 기울이기 · ${c.neutral} 기준 ${c.angle}°${c.flip?' · 당기는 방향 반대':''}`;
  case 'repair':return `${c.id} · 수리 ${c.body} · 틈 ${c.gap_mm} mm까지${c.patch_holes?' · 구멍 덮음':''}`;
  case 'defeature':{
   const sizes=[['holes_mm','구멍 ⌀ ≤'],['fillets_mm','필렛 r ≤'],['chamfers_mm','모따기 ≤']].filter(([k])=>typeof c[k]==='number').map(([k,w])=>`${w} ${c[k]} mm`);
   return `${c.id} · 작은 형상 지우기 ${c.body} · ${sizes.join(' · ')}${c.keep?.length?` · 면 ${c.keep.length}개 남김`:''}`;
  }
  case 'enclosure':return `${c.id} · 새 ${c.body} · ${({box:'상자',cylinder:'원기둥',sphere:'구'})[c.shape]??c.shape}, ${c.around==='all'?'모든 바디':(c.around??[]).join(', ')} 둘레${c.subtract===false?' · 겹침':''}`;
  case 'cavity':return `${c.id} · 새 ${c.body} · ${c.from}의 빈 공간 ${(c.void??0)+1}`;
  default:return c.id??c.op;
 }
}

/** A direction or an axis in Korean: "XY x", "XY 법선, 반대", "면 body3/extrude2/sketch1/end". */
export function directionTextKo(d){
 if(!d)return '?';
 return (d.face?`면 ${d.face}`:`${d.plane} ${d.axis==='normal'?'법선':d.axis}`)+(d.flip?', 반대':'');
}

/** A direction or an axis of version 8 (section 3): "XY x", "XY normal, reversed", "face body3/extrude2/sketch1/end". */
export function directionText(d){
 if(!d)return '?';
 return (d.face?`face ${d.face}`:`${d.plane} ${d.axis}`)+(d.flip?', reversed':'');
}

/**
 * The tree's operations from the feature list module (workspace-cad-features.mjs). Each
 * returns the edited document with the conditions of its input; the view carries the conditions
 * across on the one path (transferThroughEdit, contract section 9) before it replays and records.
 */
export function treeOperations(features){
 return Object.freeze({
  addSketch:(doc,{plane='XY',onFace=null,offset=0}={})=>features.addSketch(doc,onFace?{on_face:onFace,offset}:{plane}).doc,
  addFeature:(doc,spec)=>features.addFeature(doc,spec).doc,
  editFeature:(doc,id,set)=>features.editFeature(doc,id,set),
  moveFeature:(doc,id,to)=>features.moveFeature(doc,id,to),
  deleteFeature:(doc,id)=>features.deleteFeature(doc,id),
  // version 7 (section 7): a drag's offset of one face; absent before the stage 5a operations
  ...(features.offsetFaceDrag?{offsetFaceDrag:(doc,face,distance)=>features.offsetFaceDrag(doc,face,distance)}:{}),
  // version 8 (cad_document_v8.md section 3): a workplane added with the first feature that names it
  ...(features.addWorkplane?{addWorkplane:(doc,plane)=>features.addWorkplane(doc,plane)}:{}),
  // stage 7c (cad_stage7c.md section 1.4): the text of a kept STEP file replaced
  ...(features.replaceCadFile?{replaceCadFile:(doc,file,entry)=>features.replaceCadFile(doc,file,entry)}:{}),
 });
}

/** Whether an edit changes the geometry (commands, workplanes or unit), so conditions must be carried across. An
 * import's name and appearance (version 16 section 4.1) are display only: renaming or recolouring moves nothing. */
export function movesGeometry(before,after){
 const shown=c=>c?.op==='import'&&('name' in c||'appearance' in c)?Object.fromEntries(Object.entries(c).filter(([k])=>k!=='name'&&k!=='appearance')):c;
 const shape=d=>JSON.stringify([d?.unit,d?.workplanes,(d?.commands??[]).map(shown)]);
 return shape(before)!==shape(after);
}

/**
 * Studio's one entry point for a CAD edit, as the view runs it: a version 5 edit that moves geometry
 * first carries the conditions across (transferThroughEdit, with the reply of the model on screen),
 * then the transferred document is replayed and recorded as one history entry (applyCadEdit). The
 * outcome is applyCadEdit's ({status: recorded | unchanged | refused | stale, ...}) plus `doc`, the
 * document recorded. A refused edit leaves the history and the document as they were; the caller
 * keeps the last valid reply on screen and words the refusal from its code, params and path.
 * An assembly (version 13) is not carried across this way: its references are qualified by instance and
 * kept by the document operations themselves (cad_document_v13.md section 6: a replacement or part edit
 * leaves its items to confirm; a unit change or a placement leaves every reference as it was).
 */
export async function runCadEdit({history,doc,reply,request,label=null,current=()=>true,contacts=null},candidate){
 if(candidate?.version>=5&&candidate.kind!=='assembly'&&movesGeometry(doc,candidate)){
  const notice=cadOperationNotice(candidate);
  const moved=await transferThroughEdit(doc,reply,candidate,d=>request(CAD_REPLAY,cadReplayBody(d)));
  if(!current())return {status:'stale'};
  if(!moved.ok)return {status:'refused',ok:false,refused:moved.refused,code:moved.code,path:moved.path,params:moved.params};
  candidate=moved.doc;
  // stage 7c section 1.4: the transfer carries conditions from the document before, by face number; a
  // remapped import's faces are numbered anew, so they are unresolved again whatever their numbers
  if(notice?.remapped?.length){
   const ids=new Set(notice.remapped.map(r=>r.import));
   candidate=markCadOperationNotice(cadRemapEffects(candidate,doc.commands.filter(c=>ids.has(c.id)).map(c=>({id:c.id,body:c.body}))),notice);
  }
 }
 // stage 7c section 1.3 (cad_stage7c.md): a replacement carries the contact pairs over by their geometry,
 // from the reply on screen and the edit's replay, in the same history entry. `contacts` is
 // {match(docBefore, doc, replyBefore, replyAfter, {scope}), scope}: the matching of
 // workspace-cad-assembly.mjs (applyCadContactMatch), passed in by the caller.
 const finish=contacts&&reply?(next,after)=>contacts.match(doc,next,reply,after,{scope:contacts.scope??null}):null;
 const answer=await applyCadEdit(history,request,candidate,{label,current,finish});
 return {...answer,doc:answer.doc??candidate};
}

/** History labels of the tree operations, in both languages. */
export const treeLabels={
 addSketch:plane=>cadLabel(`New sketch on ${plane}`,`${plane}에 새 스케치`),
 addFeature:op=>cadLabel(`Add ${({offset_faces:'face offset',delete_faces:'face delete',defeature:'small-feature removal'})[op]??op}`,`${({extrude:'돌출',revolve:'회전',hole:'구멍',boolean:'불리언',fillet:'필렛',chamfer:'모따기',offset_faces:'면 오프셋',delete_faces:'면 삭제',import:'가져오기',shell:'셸',pattern:'패턴',draft:'구배',sweep:'스윕',loft:'로프트',defeature:'작은 형상 지우기',repair:'수리',enclosure:'둘러싼 영역',cavity:'빈 공간'})[op]??op} 추가`),
 edit:(id,keys)=>cadLabel(`Edit ${id} ${keys.map(k=>({holes_mm:'hole size',fillets_mm:'fillet size',chamfers_mm:'chamfer size',keep:'kept groups'})[k]??k).join(', ')}`,`${id} ${keys.map(k=>({holes_mm:'구멍 크기',fillets_mm:'필렛 크기',chamfers_mm:'모따기 크기',keep:'남길 묶음',depth:'깊이',angle:'각도',flip:'방향',operation:'연산',diameter:'지름',axis:'축',tools:'도구',body:'바디',radius:'반지름',distance:'거리',edges:'모서리',faces:'면',item:'솔리드',occurrence:'배치',thickness:'두께',open:'열린 면',features:'형상',direction:'방향',plane:'대칭 평면',spacing:'간격',count:'개수',neutral:'중립 평면',path:'경로',sections:'단면',sketch:'스케치'})[k]??k).join(', ')} 변경`),
 move:(id,up)=>cadLabel(`Move ${id} ${up?'up':'down'}`,`${id} ${up?'위로':'아래로'} 이동`),
 remove:id=>cadLabel(`Delete ${id}`,`${id} 삭제`),
};

/**
 * Mount the tree in `host`. options: word, apply(next, label), ops (the document operations; null: read-only),
 * openSketch(id) (shows the sketcher), selected (the sketch shown), refusal ({code, params, path}
 * of the last refused operation, to mark its row), facePick (true while a face is being picked).
 */
export function mountFeatureTree(host,doc,reply,{word,apply,ops=null,openSketch,selected=null,refusal=null,startFacePick=null,facePick=false,preview=null,previewed=null}){
 const root=document.createElement('div');root.className='cad-tree';root.id='cad-feature-tree';
 const list=document.createElement('ol');list.setAttribute('aria-label',word('Feature tree','형상 트리'));root.append(list);
 const note=document.createElement('p');note.setAttribute('role','status');note.id='cad-tree-note';
 const refusedIndex=Number(/^\/commands\/(\d+)/.exec(refusal?.path??'')?.[1]??NaN);
 const run=(make,label)=>{
  // a make that shows a preview instead returns null, and nothing is applied
  try{const next=make();if(next!==null)apply(next,label);}
  catch(e){const text=cadRefusal({code:e.code,params:e.params,path:e.path},doc);if(text)cadText(note,text);else note.textContent=e.message;note.dataset.code=e.code??'';}
 };
 const rows=featureTree(doc);
 const featureRows=rows.filter(r=>r.kind!=='sketch');
 rows.forEach(row=>{
  const item=document.createElement('li');item.dataset.command=row.command.id??row.command.op;item.dataset.kind=row.kind;
  if(row.index===refusedIndex||(row.sketches??[]).some(s=>s.index===refusedIndex)||row.sketchIndex===refusedIndex)item.dataset.refused=refusal.code;
  // the line in English, its Korean in data-cad-ko (ids, references and numbers kept as written)
  const title=document.createElement('span');title.className='cad-feature-title';
  if(row.kind==='sketch'){title.translate=false;title.textContent=`${row.command.id} · ${planeText(doc,row.command.plane)}`;}
  else{title.textContent=featureText(doc,row.command);title.setAttribute('data-cad-ko',featureTextKo(doc,row.command));}
  item.append(title);
  if(row.kind==='import'){
   // version 16 section 4.1: the import's colour, display only
   const color=row.command.appearance?.color;
   if(Array.isArray(color)&&color.length===3){const sw=document.createElement('span');sw.className='cad-step-swatch';sw.setAttribute('aria-hidden','true');
    sw.style.background='#'+color.map(x=>Math.round(Math.min(1,Math.max(0,x))*255).toString(16).padStart(2,'0')).join('');title.before(sw,' ');}
   // what repair did, from the model reply (worker protocol 6), once the import replays
   const lines=repairLines(reply?.bodies?.find(b=>b.id===row.command.body)?.import?.repaired);
   if(lines.length){const ul=document.createElement('ul');ul.className='cad-import-repair';ul.setAttribute('aria-label',word('What repair did','복구가 한 일'));
    for(const l of lines){const li=document.createElement('li');cadText(li,l);ul.append(li);}item.append(ul);}
   // version 16 section 4.9: an import that accepts its solid although the kernel's strict check fails it; the replay
   // names the tests (`accepted`), and a solid that passes every test carries none, so nothing is said of it
   const accepted=row.command.accept==='kernel_check'?reply?.bodies?.find(b=>b.id===row.command.body)?.accepted:null;
   if(isAcceptTests(accepted)){const p=document.createElement('p');p.className='cad-import-accepted';p.setAttribute('role','note');
    const t=accepted.map(acceptTestWords);
    cadText(p,{en:`⚠ Accepted although the kernel's strict check fails it: ${t.map(x=>x.en).join('; ')}. Every result that uses this body says so.`,
     ko:`⚠ 커널의 엄격한 검사를 통과하지 못했지만 받아들임: ${t.map(x=>x.ko).join('; ')}. 이 바디를 쓰는 모든 결과가 이를 알립니다.`});item.append(p);}
  }
  // version 16 section 5.1: what a repair did, from the model reply (and a sewn tolerance that grew, Q14)
  if(row.kind==='repair'){
   const lines=repairReport(featureReply(reply,row.command.id));
   if(lines.length){const ul=document.createElement('ul');ul.className='cad-repair-report';ul.setAttribute('aria-label',word('What the repair did','수리가 한 일'));
    for(const l of lines){const li=document.createElement('li');cadText(li,l);ul.append(li);}item.append(ul);}
  }
  if(row.kind!=='sketch'&&row.kind!=='split_side'){
   const id=row.command.id,pos=featureRows.indexOf(row);
   const up=button(word('Up','위로'),word(`Move ${id} up`,`${id} 위로 이동`));
   const down=button(word('Down','아래로'),word(`Move ${id} down`,`${id} 아래로 이동`));
   const del=button(word('Delete','삭제'),word(`Delete ${id}`,`${id} 삭제`));
   up.disabled=pos===0;down.disabled=pos===featureRows.length-1;
   // a move swaps with the neighbouring feature; the sketch moves with its feature only when the user moves it
   up.onclick=()=>run(()=>ops.moveFeature(doc,id,featureRows[pos-1].index),treeLabels.move(id,true));
   down.onclick=()=>run(()=>ops.moveFeature(doc,id,featureRows[pos+1].index),treeLabels.move(id,false));
   del.onclick=()=>run(()=>ops.deleteFeature(doc,id),treeLabels.remove(id));
   item.append(' ',up,down,del,parameterForm(doc,row.command,{word,run,ops,preview,previewed}));
  }
  // every sketch the row names, each with its role (version 9: a sweep's profile and path, a loft's sections)
  const named=row.kind==='sketch'?[{role:null,command:row.command}]:(row.sketches??[]);
  if(named.length){
   const sub=document.createElement('ul');
   const roles={profile:['profile','단면'],path:['path','경로'],section:['section','단면']};
   for(const {role,n,command:sketch} of named){
    const leaf=document.createElement('li');leaf.dataset.sketchRole=role??'';
    if(row.kind!=='sketch'){
     const s=document.createElement('span');s.translate=false;
     const tag=(row.kind==='sweep'||row.kind==='loft')&&role?word(`${roles[role][0]}${n?' '+n:''}: `,`${roles[role][1]}${n?' '+n:''}: `):'';
     s.textContent=`${tag}${sketch.id} · ${planeText(doc,sketch.plane)}`;leaf.append(s,' ');
    }
    const open=button(selected===sketch.id?word('Editing','편집 중'):word('Edit sketch','스케치 편집'),word(`Edit sketch ${sketch.id}`,`스케치 ${sketch.id} 편집`));
    open.setAttribute('aria-pressed',String(selected===sketch.id));open.dataset.sketch=sketch.id;
    open.onclick=()=>openSketch(sketch.id);leaf.append(open);sub.append(leaf);
   }
   if(row.kind==='sketch')item.append(sub,addFeatureForm(doc,row.command,{word,run,ops}));
   else item.append(sub);
  }
  list.append(item);
 });
 root.append(newSketchForm(doc,reply,{word,run,ops,startFacePick,facePick}),booleanForm(doc,{word,run,ops}),note);
 if(!ops){
  // no document operations yet: the tree shows the model but edits nothing
  for(const control of root.querySelectorAll('form button,form input,form select,button[aria-label^="Move"],button[aria-label^="Delete"]'))control.disabled=true;
  note.textContent=word('Feature editing is not available in this Studio build.','이 Studio 빌드에서는 형상 편집을 쓸 수 없습니다.');
 }
 host.append(root);
 return root;
}

function button(text,label){
 const b=document.createElement('button');b.type='button';b.textContent=text;if(label)b.setAttribute('aria-label',label);return b;
}
function field(form,caption,input){
 const label=document.createElement('label');label.append(caption+' ',input);form.append(label);return input;
}
function numberInput(value){const i=document.createElement('input');i.type='number';i.step='any';i.required=true;if(value!==undefined)i.value=String(value);return i;}
function selectInput(options,value){const s=document.createElement('select');for(const o of options)s.add(new Option(o,o));if(value!==undefined)s.value=value;s.translate=false;return s;}

/** The parameters of one feature, edited as one operation on Apply. */
function parameterForm(doc,c,options){return rememberForm(buildParameterForm(doc,c,options));}
function buildParameterForm(doc,c,{word,run,ops,preview=null,previewed=null}){
 // the walk of batch 13: while this feature's edit is previewed, its clean-up and region fields show the values previewed,
 // not the recorded ones; what is compared and applied is still against the recorded command
 const shown=previewed?.commands?.find?.(x=>x.id===c.id)??c;
 const form=document.createElement('form');form.className='cad-feature-params';form.dataset.feature=c.id;
 const inputs={};
 const u=doc.unit;
 if(c.op==='extrude'||c.op==='hole'){
  if(c.op==='hole'&&c.depth==='through'){inputs.depth=field(form,word('Depth','깊이'),selectInput(['through'],'through'));}
  else inputs.depth=field(form,word(`Depth (${u})`,`깊이 (${u})`),numberInput(c.depth));
 }
 if(c.op==='hole')inputs.diameter=field(form,word(`Diameter (${u})`,`지름 (${u})`),numberInput(c.diameter));
 if(c.op==='revolve'){
  inputs.angle=field(form,word('Angle (°)','각도 (°)'),numberInput(c.angle));
  const sketch=doc.commands.find(s=>s.op==='sketch'&&s.id===c.sketch);
  inputs.axis=field(form,word('Axis','축'),selectInput(['x','y',...(sketch?.lines??[]).filter(l=>l.construction).map(l=>l.id)],c.axis));
 }
 if(c.op==='fillet')inputs.radius=field(form,word(`Radius (${u})`,`반지름 (${u})`),numberInput(c.radius));
 // version 8 (section 4)
 const planes=['XY','YZ','ZX',...(doc.workplanes??[]).map(w=>w.id)];
 if(c.op==='shell')inputs.thickness=field(form,word(`Wall thickness (${u})`,`벽 두께 (${u})`),numberInput(c.thickness));
 if(c.op==='draft'){inputs.angle=field(form,word('Angle (°)','각도 (°)'),numberInput(c.angle));inputs.neutral=field(form,word('Neutral plane','중립 평면'),selectInput(planes,c.neutral));}
 if(c.op==='pattern'){
  if(c.kind==='linear')inputs.spacing=field(form,word(`Spacing (${u})`,`간격 (${u})`),numberInput(c.spacing));
  if(c.kind==='circular')inputs.angle=field(form,word('Angle (°)','각도 (°)'),numberInput(c.angle));
  if(c.kind!=='mirror'){const n=numberInput(c.count);n.step='1';n.min='2';n.max='64';inputs.count=field(form,word('Count, original included','개수(원본 포함)'),n);}
  if(c.kind==='mirror')inputs.plane=field(form,word('Mirror plane','대칭 평면'),selectInput(planes,c.plane));
  // a direction or an axis: on a plane, its plane and axis; on a face, the face as it is; either reversed
  const key=c.kind==='linear'?'direction':c.kind==='circular'?'axis':null,d=key?c[key]:null;
  if(d){
   const parts={};
   if(d.face){const s=document.createElement('span');s.translate=false;s.textContent=d.face;field(form,c.kind==='linear'?word('Direction: face','방향: 면'):word('Axis: face','축: 면'),s);}
   else{parts.plane=field(form,c.kind==='linear'?word('Direction plane','방향 평면'):word('Axis plane','축 평면'),selectInput(planes,d.plane));
    parts.axis=field(form,word('Axis','축'),selectInput(['x','y','normal'],d.axis));}
   const box=document.createElement('input');box.type='checkbox';box.checked=!!d.flip;parts.flip=field(form,word('Reverse','반대로'),box);
   inputs[key]={composite:parts,read:()=>d.face?{face:d.face,flip:parts.flip.checked}:{plane:parts.plane.value,axis:parts.axis.value,flip:parts.flip.checked}};
  }
 }
 // version 16 (sections 5 and 6): the *_mm sizes are absolute mm whatever the unit; a margin is in the unit. An optional
 // size left empty stays as it is (absent stays absent).
 const optional=(key,caption)=>{const i=numberInput(shown[key]);i.required=false;i.min='0';const f=field(form,caption,i);
  inputs[key]={composite:true,read:()=>i.value===''?c[key]:i.valueAsNumber};return f;};
 if(c.op==='repair'){
  inputs.gap_mm=field(form,word('Sewing gap (mm, at most 1)','꿰매기 틈 (mm, 1 이하)'),numberInput(shown.gap_mm));
  const p=document.createElement('input');p.type='checkbox';p.checked=!!c.patch_holes;
  inputs.patch_holes={composite:true,read:()=>p.checked?true:c.patch_holes===undefined?undefined:false};field(form,word('Cover missing faces','빠진 면 덮기'),p);
  optional('short_edge_mm',word('Short-edge length (mm)','짧은 모서리 길이 (mm)'));optional('sliver_mm',word('Sliver width (mm)','얇은 면 너비 (mm)'));
 }
 if(c.op==='defeature'){
  optional('holes_mm',word('Largest hole diameter (mm)','가장 큰 구멍 지름 (mm)'));optional('fillets_mm',word('Largest fillet radius (mm)','가장 큰 필렛 반지름 (mm)'));
  optional('chamfers_mm',word('Largest chamfer width (mm)','가장 큰 모따기 너비 (mm)'));
 }
 if(c.op==='enclosure'){
  const m=c.margin;
  if(typeof m==='number')inputs.margin=field(form,word(`Margin (${u})`,`여백 (${u})`),numberInput(typeof shown.margin==='number'?shown.margin:m));
  else if(m&&Array.isArray(m.x)){
   const ends={};for(const a of ['x','y','z'])for(const i of [0,1])ends[a+i]=field(form,word(`${a} ${i?'high':'low'} (${u})`,`${a} ${i?'높은 쪽':'낮은 쪽'} (${u})`),numberInput(m[a][i]));
   inputs.margin={composite:true,read:()=>Object.fromEntries(['x','y','z'].map(a=>[a,[ends[a+0].valueAsNumber,ends[a+1].valueAsNumber]]))};
  }else if(m&&Array.isArray(m.axial)){
   const r=field(form,word(`Radial margin (${u})`,`반지름 방향 여백 (${u})`),numberInput(m.radial));
   const lo=field(form,word(`Axial low (${u})`,`축 방향 낮은 쪽 (${u})`),numberInput(m.axial[0])),hi=field(form,word(`Axial high (${u})`,`축 방향 높은 쪽 (${u})`),numberInput(m.axial[1]));
   inputs.margin={composite:true,read:()=>({radial:r.valueAsNumber,axial:[lo.valueAsNumber,hi.valueAsNumber]})};
  }
  // a box or a sphere has no axis (the grammar refuses one)
  if(c.shape==='cylinder')inputs.axis=field(form,word('Axis','축'),selectInput(['x','y','z'],c.axis??'z'));
  const s=document.createElement('input');s.type='checkbox';s.checked=c.subtract!==false;
  inputs.subtract={composite:true,read:()=>s.checked?(c.subtract===undefined?undefined:true):false};field(form,word('Leave out the enclosed bodies','둘러싼 바디는 빼기'),s);
 }
 if(c.op==='cavity'){
  const bodies=[...new Set(doc.commands.filter(x=>typeof x.body==='string'&&x.id!==c.id).map(x=>x.body))];
  inputs.from=field(form,word('Hollow body','속이 빈 바디'),selectInput(bodies,c.from));
  const n=numberInput((c.void??0)+1);n.step='1';n.min='1';field(form,word('Void number (from 1)','빈 공간 번호 (1부터)'),n);
  inputs.void={composite:true,read:()=>{const v=n.valueAsNumber-1;return v===0&&c.void===undefined?undefined:v;}};
 }
 if(c.op==='chamfer'||c.op==='offset_faces')inputs.distance=field(form,word(`Distance (${u})`,`거리 (${u})`),numberInput(c.distance));
 // version 9: a helix's pitch, turns, hand and axis reversal; a loft's sections reordered or dropped
 if(c.op==='sweep'&&c.path&&!c.path.sketch){
  const pitch=numberInput(c.path.pitch),turns=numberInput(c.path.turns),hand=selectInput(['right','left'],c.path.hand);
  field(form,word(`Pitch (${u})`,`피치 (${u})`),pitch);field(form,word('Turns','회전 수'),turns);field(form,word('Hand','방향'),hand);
  const flip=document.createElement('input');flip.type='checkbox';flip.checked=!!c.path.axis?.flip;field(form,word('Reverse the axis','축 반대로'),flip);
  inputs.path={composite:true,read:()=>({axis:{...c.path.axis,flip:flip.checked},pitch:pitch.valueAsNumber,turns:turns.valueAsNumber,hand:hand.value})};
 }
 if(c.op==='loft'){
  const order=document.createElement('ol');order.className='cad-loft-order';
  const names=(c.sections??[]).map(x=>x.sketch);
  names.forEach((id,i)=>{
   const li=document.createElement('li'),span=document.createElement('span');span.translate=false;span.textContent=id;
   const up=button(word('Up','위로'),word(`Move section ${i+1} of ${c.id} up`,`${c.id}의 단면 ${i+1} 위로`)),down=button(word('Down','아래로'),word(`Move section ${i+1} of ${c.id} down`,`${c.id}의 단면 ${i+1} 아래로`));
   const drop=button(word('Drop','빼기'),word(`Drop section ${i+1} of ${c.id}`,`${c.id}의 단면 ${i+1} 빼기`));
   up.disabled=i===0;down.disabled=i===names.length-1;drop.disabled=names.length<=2;
   const edit=next=>run(()=>ops.editFeature(doc,c.id,{sections:next.map(sketch=>({sketch}))}),treeLabels.edit(c.id,['sections']));
   up.onclick=()=>{const n=[...names];[n[i-1],n[i]]=[n[i],n[i-1]];edit(n);};
   down.onclick=()=>{const n=[...names];[n[i+1],n[i]]=[n[i],n[i+1]];edit(n);};
   drop.onclick=()=>edit(names.filter((_,k)=>k!==i));
   li.append(span,' ',up,down,drop);order.append(li);
  });
  const skin=document.createElement('p');skin.className='cad-loft-skin';cadText(skin,loftSkin(names.length));
  form.append(order,skin);
 }
 // version 7: an edge or a face is dropped from the list as one edit (adding is done in the 3D view)
 for(const key of ['edges','faces','open','features','keep','around'])if(Array.isArray(c[key])){
  const list=document.createElement('ul');list.className='cad-feature-items';list.dataset.key=key;
  c[key].forEach((entry,i)=>{
   const text=key==='edges'?`${entry.id??''} ${entry.faces.join(' ∩ ')}`.trim():entry;
   const li=document.createElement('li'),span=document.createElement('span');span.translate=false;span.textContent=text;
   const noun={edges:['edge','모서리'],faces:['face','면'],open:['open face','열린 면'],features:['feature','형상'],keep:['kept face','남긴 면'],around:['enclosed body','둘러싼 바디']}[key];
   const drop=button(word('Drop','빼기'),word(`Drop ${noun[0]} ${i+1} of ${c.id}`,`${c.id}의 ${noun[1]} ${i+1} 빼기`));
   // a defeature's keep list may become empty
   drop.disabled=c[key].length===1&&key!=='keep';
   const rest=c[key].filter((_,j)=>j!==i);
   // version 16: a change to a clean-up or region feature is previewed first, as adding one is
   const set={[key]:rest};
   drop.onclick=()=>PREP_OPS.includes(c.op)&&preview?run(()=>{preview(ops.editFeature(doc,c.id,set),treeLabels.edit(c.id,[key]));return null;},null)
    :run(()=>ops.editFeature(doc,c.id,set),treeLabels.edit(c.id,[key]));
   li.append(span,' ',drop);list.append(li);
  });
  form.append(list);
 }
 if(OPERATIONS[c.op])inputs.operation=field(form,word('Operation','연산'),selectInput(OPERATIONS[c.op],c.operation));
 if('flip' in c){const box=document.createElement('input');box.type='checkbox';box.checked=!!c.flip;inputs.flip=field(form,word('Flip','반대 방향'),box);}
 const go=document.createElement('button');go.textContent=word('Apply','적용');
 // version 16: a clean-up or region feature is changed only through its preview (no direct Apply)
 if(!(PREP_OPS.includes(c.op)&&preview))form.append(go);
 const changes=()=>{
  const set={};
  for(const [key,input] of Object.entries(inputs)){
   const value=input.composite?input.read():input.type==='checkbox'?input.checked:input.type==='number'?input.valueAsNumber:input.value;
   if(JSON.stringify(value)!==JSON.stringify(c[key]))set[key]=value;
  }
  return set;
 };
 form.dataset.previewOnly=String(PREP_OPS.includes(c.op)&&!!preview);
 form.onsubmit=e=>{e.preventDefault();
  const set=changes();
  if(Object.keys(set).length)run(()=>ops.editFeature(doc,c.id,set),treeLabels.edit(c.id,Object.keys(set)));
 };
 // version 8: a shell, pattern or draft edit is previewed by its replay before it is recorded
 if(preview&&['shell','pattern','draft','sweep','loft',...PREP_OPS].includes(c.op)){
  const look=button(word('Preview','미리보기'),word(`Preview the edit of ${c.id}`,`${c.id} 편집 미리보기`));look.className='cad-feature-preview';
  look.onclick=()=>{const set=changes();if(Object.keys(set).length)run(()=>{preview(ops.editFeature(doc,c.id,set),treeLabels.edit(c.id,Object.keys(set)));return null;},null);};
  form.append(' ',look);
 }
 return form;
}

/** Add a feature on an open sketch: extrude, revolve or hole. */
function addFeatureForm(doc,sketch,{word,run,ops}){
 const form=document.createElement('form');form.className='cad-add-feature';form.dataset.sketch=sketch.id;
 const bodies=[...new Set(doc.commands.filter(c=>c.body).map(c=>c.body))];
 const hasCurves=(sketch.lines?.length||sketch.arcs?.length||sketch.circles?.length);
 const op=field(form,word('Feature','형상'),selectInput(hasCurves?['extrude','revolve']:['hole'],hasCurves?'extrude':'hole'));
 const operation=field(form,word('Operation','연산'),selectInput(['new','join','cut','intersect'],'new'));
 const body=field(form,word('Body','바디'),selectInput(bodies,bodies[0]));
 const depth=field(form,word(`Depth (${doc.unit})`,`깊이 (${doc.unit})`),numberInput());
 const angle=field(form,word('Angle (°)','각도 (°)'),numberInput(360));
 const axis=field(form,word('Axis','축'),selectInput(['x','y',...(sketch.lines??[]).filter(l=>l.construction).map(l=>l.id)],'y'));
 const diameter=field(form,word(`Diameter (${doc.unit})`,`지름 (${doc.unit})`),numberInput());
 const through=document.createElement('input');through.type='checkbox';field(form,word('Through','관통'),through);
 const sync=()=>{
  const k=op.value;
  for(const [input,show] of [[operation,k!=='hole'],[angle,k==='revolve'],[axis,k==='revolve'],[diameter,k==='hole'],[through,k==='hole'],
   [depth,k==='extrude'||(k==='hole'&&!through.checked)],[body,k==='hole'||operation.value!=='new']]){
   input.closest('label').hidden=!show;input.disabled=!show;
  }
 };
 op.onchange=operation.onchange=through.onchange=sync;sync();
 const go=document.createElement('button');go.textContent=word('Add feature','형상 추가');form.append(go);
 form.onsubmit=e=>{e.preventDefault();
  // a new extrusion or revolve names no body: the feature list allocates it from next_id
  const spec={op:op.value,sketch:sketch.id};
  if(op.value!=='hole')spec.operation=operation.value;
  if(op.value==='hole'||operation.value!=='new')spec.body=body.value;
  if(op.value==='extrude')spec.depth=depth.valueAsNumber;
  if(op.value==='revolve')Object.assign(spec,{angle:angle.valueAsNumber,axis:axis.value});
  if(op.value==='hole')Object.assign(spec,{diameter:diameter.valueAsNumber,depth:through.checked?'through':depth.valueAsNumber});
  run(()=>ops.addFeature(doc,spec),treeLabels.addFeature(op.value));
 };
 return form;
}

/** A new sketch: on a built-in plane or a workplane, or on a face picked in the 3D view. */
function newSketchForm(doc,reply,{word,run,ops,startFacePick,facePick}){
 const form=document.createElement('form');form.className='cad-new-sketch';form.id='cad-new-sketch';
 const legend=document.createElement('strong');legend.textContent=word('New sketch','새 스케치');form.append(legend,' ');
 const planes=['XY','YZ','ZX',...(doc.workplanes??[]).map(w=>w.id)];
 const plane=field(form,word('Plane','평면'),selectInput(planes,'XY'));plane.id='cad-new-sketch-plane';
 const go=document.createElement('button');go.textContent=word('Sketch on plane','평면에 스케치');form.append(go);
 form.onsubmit=e=>{e.preventDefault();run(()=>ops.addSketch(doc,{plane:plane.value}),treeLabels.addSketch(plane.value));};
 if(startFacePick){
  const offset=numberInput(0);offset.id='cad-face-offset';field(form,word(`Offset (${doc.unit})`,`간격 (${doc.unit})`),offset);
  const pick=button(facePick?word('Pick a face in the 3D view… (Esc cancels)','3D 보기에서 면을 고르세요… (Esc로 취소)'):word('Sketch on a face','면에 스케치'));
  pick.id='cad-face-sketch';pick.setAttribute('aria-pressed',String(facePick));
  pick.disabled=!reply;
  pick.onclick=()=>startFacePick(()=>offset.valueAsNumber||0);
  form.append(pick);
 }
 return form;
}

/** A boolean of one body with other bodies. */
function booleanForm(doc,{word,run,ops}){
 const bodies=[...new Set(doc.commands.filter(c=>c.body).map(c=>c.body))];
 const form=document.createElement('form');form.className='cad-boolean';form.id='cad-boolean';
 if(bodies.length<2){form.hidden=true;return form;}
 const body=field(form,word('Body','바디'),selectInput(bodies,bodies[0]));
 const operation=field(form,word('Operation','연산'),selectInput(OPERATIONS.boolean,'union'));
 const tool=field(form,word('Tool body','도구 바디'),selectInput(bodies,bodies[1]));
 const go=document.createElement('button');go.textContent=word('Combine bodies','바디 결합');form.append(go);
 form.onsubmit=e=>{e.preventDefault();run(()=>ops.addFeature(doc,{op:'boolean',body:body.value,operation:operation.value,tools:[tool.value]}),treeLabels.addFeature('boolean'));};
 return form;
}
