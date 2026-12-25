// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The assembly panels of a version 13 CAD document (cad_document_v13.md sections 4 to 8): the instance
// tree, the placement of the selected instance, the assembly constraints with the solve's diagnostics,
// and the faces to confirm after a part replacement. Every edit is a document operation of section 8
// (workspace-cad-assembly.mjs), passed in as `ops`, applied through the panel's apply(next, label) — one
// history entry, Studio's runCadEdit path — and refused edits are worded from their code and params.
// The panels never solve: the solve and its diagnostics are the document module's (solveCadAssembly,
// cadAssemblyDiagnostics); an operation without `ops` leaves its control disabled.
import {cadAssemblyDiagnostics,cadAssemblyNotice,cadRefusal,cadText} from './workspace-cad-ko.mjs';
import {canonicalRotation,instanceRows,placementOf,splitQualified} from './workspace-cad-instances.mjs';
import {cadPartDocument} from './workspace-cad-schema.mjs';
import {CAD_REPLAY} from './workspace-cad-document.mjs';

export const ASSEMBLY_LABELS=Object.freeze({
 addInstance:part=>({en:`Add an instance of ${part}`,ko:`${part}의 인스턴스 추가`}),
 deleteInstance:id=>({en:`Delete instance ${id}`,ko:`인스턴스 ${id} 삭제`}),
 placement:id=>({en:`Place ${id}`,ko:`${id} 배치`}),
 replace:(id,part)=>({en:`Replace the part of ${id} by ${part}`,ko:`${id}의 부품을 ${part}(으)로 교체`}),
 duplicate:part=>({en:`Duplicate part ${part}`,ko:`부품 ${part} 복제`}),
 addConstraint:kind=>({en:`Add ${kind} constraint`,ko:`${{fixed:'고정',mate:'맞댐',concentric:'동심'}[kind]??kind} 구속 추가`}),
 editConstraint:id=>({en:`Edit constraint ${id}`,ko:`구속 ${id} 변경`}),
 deleteConstraint:id=>({en:`Delete constraint ${id}`,ko:`구속 ${id} 삭제`}),
});
const KINDS=[['fixed','Fixed where it stands','지금 자리에 고정'],['mate','Mate two planar faces','두 평면 맞댐'],['concentric','Concentric cylinders or cones','원기둥·원뿔 동심']];

/** The two faces of a constraint from a face selection (section 6): instance-qualified, of two different instances, or a problem {en, ko}. */
export function constraintFaces(selection){
 const faces=[...(selection??[])].filter(f=>typeof f==='string'&&!f.startsWith('?'));
 if(faces.length!==2)return {problem:{en:'Select exactly two faces, one on each of two instances.',ko:'두 인스턴스에서 하나씩, 면을 정확히 두 개 고르세요.'}};
 const [a,b]=faces.map(splitQualified);
 if(!a.instance||!b.instance)return {problem:{en:'Select the faces in the assembly view, so that each names its instance.',ko:'면이 인스턴스를 이름하도록 조립체 보기에서 고르세요.'}};
 if(a.instance===b.instance)return {problem:{en:`Both faces are on ${a.instance}; a constraint joins two different instances.`,ko:`두 면이 모두 ${a.instance}에 있습니다. 구속은 서로 다른 두 인스턴스를 잇습니다.`}};
 return {faces};
}

/** The face references of a part definition in a protocol 9 reply (or its bodies), unqualified and unique, or null when the reply has none of it. */
export function partReferences(faceTables,part){
 const bodies=(Array.isArray(faceTables)?faceTables:faceTables?.bodies??[]).filter(b=>b.part===part);
 if(!bodies.length)return null;
 return [...new Set(bodies.flatMap(b=>(b.face_table??[]).map(f=>splitQualified(f.reference).ref)).filter(r=>r&&!r.startsWith('?')))];
}

/**
 * The face references of part definition `part` of `doc` for a replacement (section 6: "the reference with
 * the same text in the new part definition when that resolves"): from the reply's placed instances of it
 * when there are any, else from a replay of the part definition alone as a part document through
 * request(CAD_REPLAY, {doc}) (a part with no instance yet, as after Duplicate its part). null when neither
 * resolves (no request, or the replay refused): the replacement then offers no candidates.
 */
export async function partDefinitionReferences(doc,part,{faceTables=null,request=null}={}){
 const placed=partReferences(faceTables,part);
 if(placed)return placed;
 const definition=(doc?.parts??[]).find(p=>p.id===part);
 if(!definition||typeof request!=='function')return null;
 let reply;
 try{reply=await request(CAD_REPLAY,{doc:cadPartDocument(doc,definition)});}catch{return null;}
 if(!reply?.ok)return null;
 return [...new Set((reply.bodies??[]).flatMap(b=>(b.face_table??[]).map(f=>f.reference)).filter(r=>typeof r==='string'&&r&&!r.startsWith('?')))];
}

/**
 * The faces to confirm (section 6): every unresolved item of the conditions and constraints that names
 * an instance, with its reason and candidates: [{owner, kind: 'condition' | 'constraint', index, reason,
 * part, candidates}].
 */
export function unresolvedItems(doc){
 const out=[];
 for(const c of doc?.conditions??[])(c.unresolved??[]).forEach((u,index)=>out.push({owner:c.id,kind:'condition',index,reason:u.reason??null,part:u.part??null,candidates:u.candidates??[]}));
 for(const c of doc?.constraints??[])(c.unresolved??[]).forEach((u,index)=>out.push({owner:c.id,kind:'constraint',index,reason:u.reason??null,part:u.part??null,candidates:u.candidates??[]}));
 return out;
}

/**
 * Mount the assembly panels in host. options: word(en, ko), apply(next, label), ops (the
 * workspace-cad-assembly.mjs module; null: read-only), state ({selected}), selection ({faces}: the
 * instance-qualified faces picked in the view), faceTables (the worker's protocol 9 face tables, for the
 * diagnostics and for every operation that solves: setCadPlacement, addCadConstraint, editCadConstraint),
 * notice (the last edit's cadOperationNotice, or null), onSelect(id) (an instance picked in the tree: the
 * caller draws again, so that the placement form and Replace act on it), request (Studio's POST, for the
 * replay of a part definition that Replace needs; see partDefinitionReferences). Operations that make an ID answer {doc, id}.
 */
export function mountAssemblyPanels(host,doc,{word,apply,ops=null,state,selection={faces:[]},faceTables=null,notice=null,onSelect=null,request=null}){
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const root=el('div',{className:'cad-assembly',id:'cad-assembly'}),note=el('p',{role:'status',id:'cad-assembly-note'});
 const words=t=>cadText(note,t);
 if(notice){const n=cadAssemblyNotice(notice);if(n)words(n);}
 const refuse=e=>{const t=cadRefusal({code:e.code,params:e.params,path:e.path},doc);if(t)words(t);else note.textContent=String(e.message??e);note.dataset.code=e.code??'';};
 const has=name=>typeof ops?.[name]==='function';
 // same(): said when the operation leaves the document as it was (a move the constraints undo)
 // options: passed to apply (stage 7c: {contacts: {scope}} for a replacement, whose contacts are matched)
 const run=(name,make,label,same=null,options=undefined)=>{if(!has(name))return;let next;try{next=make();}catch(e){refuse(e);return;}
  if(next&&typeof next==='object'&&'doc' in next&&!('format' in next))next=next.doc;   // an operation that answers {doc, id}
  if(next===doc||JSON.stringify(next)===JSON.stringify(doc)){same?.();return;}
  if(options)apply(next,label,options);else apply(next,label);};
 const rows=instanceRows(doc);
 if(!rows.some(r=>r.id===state.selected))state.selected=rows[0]?.id??null;

 // the instance tree
 const tree=el('section',{id:'cad-instances'},el('h3',{},word('Instances','인스턴스')));
 const list=el('ul',{'aria-label':word('Instances','인스턴스')});
 for(const r of rows){
  const pick=el('button',{type:'button','aria-pressed':String(r.id===state.selected),dataset:{instance:r.id}});
  // the instance's and its part's names as written (translate no), the placement in the page's language: the
  // whole button marked translate no kept its English placement on the Korean page (the language layer skips it)
  const named=(text)=>{const s=el('span',{className:'cad-instance-name'},text);s.translate=false;return s;};
  pick.append(named(r.name?`${r.name} (${r.id})`:r.id),' · ',named(r.partName??r.part),' · ',el('span',{className:'cad-instance-placement'},word(r.words.en,r.words.ko)));
  pick.onclick=()=>{if(state.selected===r.id)return;state.selected=r.id;
   if(onSelect)onSelect(r.id);else{root.remove();mountAssemblyPanels(host,doc,{word,apply,ops,state,selection,faceTables,notice,request});}};
  const del=el('button',{type:'button',dataset:{deleteInstance:r.id},'aria-label':word(`Delete instance ${r.id}`,`인스턴스 ${r.id} 삭제`)},word('Delete','삭제'));
  del.disabled=!has('deleteCadInstance');del.onclick=()=>run('deleteCadInstance',()=>ops.deleteCadInstance(doc,r.id),ASSEMBLY_LABELS.deleteInstance(r.id));
  const shared=r.shared.length?el('span',{className:'cad-instance-shared'},word(` · shares its part with ${r.shared.join(', ')}`,` · 부품을 ${r.shared.join(', ')}와(과) 공유`)):'';
  list.append(el('li',{dataset:{instance:r.id,part:r.part}},pick,shared,' ',del));
 }
 const partSel=el('select',{id:'cad-instance-part','aria-label':word('Part','부품')});
 for(const p of doc.parts??[]){const o=new Option(`${p.name} (${p.id})`,p.id);o.translate=false;partSel.add(o);}
 const add=el('button',{type:'button',id:'cad-instance-add'},word('Add instance','인스턴스 추가'));
 add.disabled=!has('addCadInstance');add.onclick=()=>run('addCadInstance',()=>ops.addCadInstance(doc,{part:partSel.value}),ASSEMBLY_LABELS.addInstance(partSel.value));
 // version 16 section 27: a STEP or IGES file's parts added to this assembly, through File › Import CAD file…'s dialog
 const fromFile=el('button',{type:'button',id:'cad-assembly-add-file'},word('Add part from file…','파일에서 부품 추가…'));
 fromFile.onclick=()=>document.getElementById('step-file')?.click();
 tree.append(list,el('p',{},partSel,' ',add,' ',fromFile));
 root.append(tree);

 // the selected instance: placement, part replacement, duplicate
 const inst=(doc.instances??[]).find(i=>i.id===state.selected);
 if(inst){
  const box=el('section',{id:'cad-placement',dataset:{instance:inst.id}},el('h3',{},word(`Placement of ${inst.id}`,`${inst.id}의 배치`)));
  const p=inst.placement??{},t=p.translation??[0,0,0],r=p.rotation??{axis:[0,0,1],angle:0};
  const num=(v,label,id)=>el('input',{type:'number',step:'any',value:String(v),id,'aria-label':label});
  const tx=num(t[0],'x','cad-place-x'),ty=num(t[1],'y','cad-place-y'),tz=num(t[2],'z','cad-place-z');
  const ax=num(r.axis[0],word('axis x','축 x'),'cad-place-ax'),ay=num(r.axis[1],word('axis y','축 y'),'cad-place-ay'),az=num(r.axis[2],word('axis z','축 z'),'cad-place-az');
  const angle=num(r.angle,word('angle (°)','각도 (°)'),'cad-place-angle');
  const form=el('form',{id:'cad-placement-form'},el('p',{},word(`Translation (${doc.unit}) `,`이동 (${doc.unit}) `),tx,' ',ty,' ',tz),
   el('p',{},word('Turn about the axis ','축 둘레 회전 '),ax,' ',ay,' ',az,' ',angle,' °'),el('button',{},word('Apply','적용')));
  form.onsubmit=e=>{e.preventDefault();
   const axis=[ax.valueAsNumber,ay.valueAsNumber,az.valueAsNumber],a=angle.valueAsNumber;
   if(a&&!canonicalRotation(axis,a))return words({en:'The axis of a turn cannot be zero.',ko:'회전축은 0일 수 없습니다.'});
   // written in its one form (section 4); the operation solves after it, so held degrees of freedom come back
   const next=placementOf([tx.valueAsNumber,ty.valueAsNumber,tz.valueAsNumber],a?{axis,angle:a}:null);
   run('setCadPlacement',()=>ops.setCadPlacement(doc,inst.id,next,faceTables),ASSEMBLY_LABELS.placement(inst.id),
    ()=>words({en:`Nothing moved: the constraints hold ${inst.id} where it is. Its free motions are listed under the constraints.`,
     ko:`움직인 것이 없습니다. 구속이 ${inst.id}을(를) 지금 자리에 붙잡고 있습니다. 자유로운 움직임은 구속 아래에 있습니다.`}));
  };
  if(!has('setCadPlacement'))for(const c of form.querySelectorAll('input,button'))c.disabled=true;
  const others=el('select',{id:'cad-instance-replace-part','aria-label':word('Replace the part by','교체할 부품')});
  for(const q of doc.parts??[])if(q.id!==inst.part){const o=new Option(`${q.name} (${q.id})`,q.id);o.translate=false;others.add(o);}
  const replace=el('button',{type:'button',id:'cad-instance-replace'},word('Replace part','부품 교체'));
  replace.disabled=!has('replaceCadInstancePart')||!others.options.length;
  // the new part's face references, so that same-named faces are offered as candidates (section 6): from
  // the worker's last reply, or from a replay of the part definition when no instance of it was in it
  // (a part with no instance in the reply is replayed alone first)
  replace.onclick=async()=>{const part=others.value;replace.disabled=true;
   const refs=await partDefinitionReferences(doc,part,{faceTables,request});
   // drawn again meanwhile (another edit, Undo): this panel's document is no longer the model's
   if(!root.isConnected)return;
   replace.disabled=false;
   // stage 7c section 1.4: the pairs of the instance are matched by their geometry in the same history entry
   run('replaceCadInstancePart',()=>ops.replaceCadInstancePart(doc,inst.id,part,refs),ASSEMBLY_LABELS.replace(inst.id,part),null,
    {contacts:{scope:new Set([inst.id])}});};
  const dup=el('button',{type:'button',id:'cad-part-duplicate'},word('Duplicate its part (edit this instance apart)','부품 복제(이 인스턴스만 따로 편집)'));
  dup.disabled=!has('duplicateCadPart');dup.onclick=()=>run('duplicateCadPart',()=>ops.duplicateCadPart(doc,inst.part),ASSEMBLY_LABELS.duplicate(inst.part));
  const shared=(doc.instances??[]).filter(i=>i.part===inst.part).map(i=>i.id);
  const warn=el('p',{className:'cad-part-shared'});
  // section 8: a part edit changes every instance of it; Studio says so before the edit
  if(shared.length>1)cadText(warn,{en:`Editing part ${inst.part} changes every instance of it: ${shared.join(', ')}. Duplicate its part first to change ${inst.id} alone.`,
   ko:`부품 ${inst.part}을(를) 편집하면 모든 인스턴스가 바뀝니다: ${shared.join(', ')}. ${inst.id}만 바꾸려면 먼저 부품을 복제하세요.`});
  box.append(form,el('p',{},others,' ',replace,' ',dup),warn);
  root.append(box);
 }

 // the constraints and the diagnostics
 const cons=el('section',{id:'cad-constraints'},el('h3',{},word('Assembly constraints','조립 구속')));
 const clist=el('ul',{'aria-label':word('Assembly constraints','조립 구속')});
 for(const c of doc.constraints??[]){
  const what=c.kind==='fixed'?{en:`${c.id} · fixed · ${c.instance}`,ko:`${c.id} · 고정 · ${c.instance}`}
   :{en:`${c.id} · ${c.kind} · ${(c.faces??[]).join(' ↔ ')}${c.kind==='mate'&&c.offset?` · offset ${c.offset} ${doc.unit}`:''}`,ko:`${c.id} · ${c.kind==='mate'?'맞댐':'동심'} · ${(c.faces??[]).join(' ↔ ')}${c.kind==='mate'&&c.offset?` · 간격 ${c.offset} ${doc.unit}`:''}`};
  const item=el('li',{dataset:{constraint:c.id,unresolved:String((c.unresolved??[]).length>0)}});const span=el('span',{translate:false});cadText(span,what);item.append(span);
  if(c.kind==='mate'){
   const off=el('input',{type:'number',step:'any',value:String(c.offset??0),'aria-label':word(`Offset of ${c.id} (${doc.unit})`,`${c.id} 간격 (${doc.unit})`)});
   const set=el('button',{type:'button'},word('Set offset','간격 설정'));set.disabled=!has('editCadConstraint');
   set.onclick=()=>run('editCadConstraint',()=>ops.editCadConstraint(doc,c.id,{offset:off.valueAsNumber},faceTables),ASSEMBLY_LABELS.editConstraint(c.id));
   item.append(' ',off,' ',set);
  }
  const del=el('button',{type:'button'},word('Delete','삭제'));del.disabled=!has('deleteCadConstraint');
  del.onclick=()=>run('deleteCadConstraint',()=>ops.deleteCadConstraint(doc,c.id),ASSEMBLY_LABELS.deleteConstraint(c.id));
  item.append(' ',del);clist.append(item);
 }
 const kind=el('select',{id:'cad-constraint-kind','aria-label':word('Constraint kind','구속 종류')});
 for(const [k,en,ko] of KINDS)kind.add(new Option(word(en,ko),k));
 const offset=el('input',{type:'number',step:'any',value:'0',id:'cad-constraint-offset','aria-label':word(`Offset (${doc.unit})`,`간격 (${doc.unit})`)});
 const addC=el('button',{type:'button',id:'cad-constraint-add'},word('Add constraint','구속 추가'));addC.disabled=!has('addCadConstraint');
 addC.onclick=()=>{
  if(kind.value==='fixed'){if(!state.selected)return;run('addCadConstraint',()=>ops.addCadConstraint(doc,{kind:'fixed',instance:state.selected},faceTables),ASSEMBLY_LABELS.addConstraint('fixed'));return;}
  const f=constraintFaces(selection.faces);if(f.problem)return words(f.problem);
  const c={kind:kind.value,faces:f.faces};if(kind.value==='mate'&&offset.valueAsNumber)c.offset=offset.valueAsNumber;
  run('addCadConstraint',()=>ops.addCadConstraint(doc,c,faceTables),ASSEMBLY_LABELS.addConstraint(kind.value));
 };
 const diag=el('p',{id:'cad-assembly-diagnostics',role:'status'});
 if(has('cadAssemblyDiagnostics')){try{const d=ops.cadAssemblyDiagnostics(doc,faceTables);cadText(diag,cadAssemblyDiagnostics(d));diag.dataset.dof=String(d?.degrees_of_freedom??'');}catch(e){refuse(e);}}
 cons.append(clist,el('p',{},kind,' ',offset,' ',addC,' ',el('span',{},word('(a mate or concentric constraint takes the two faces selected in the view; fixed takes the selected instance)','(맞댐·동심은 보기에서 고른 두 면, 고정은 고른 인스턴스)'))),diag);
 root.append(cons);

 // faces to confirm after an edit or a replacement (section 6): nothing lands on a face without the user
 const items=unresolvedItems(doc);
 if(items.length){
  const box=el('section',{id:'cad-assembly-unresolved'},el('h3',{},word('Faces to confirm','확인할 면')));
  const ul=el('ul',{});
  for(const u of items){
   const why=u.reason==='replaced'?{en:`its instance's part was replaced (was ${u.part})`,ko:`인스턴스의 부품을 교체함(이전 ${u.part})`}:u.reason==='deleted'?{en:'its face no longer exists',ko:'면이 더 이상 없음'}:{en:'its face was split or merged',ko:'면이 나뉘거나 합쳐짐'};
   const li=el('li',{dataset:{owner:u.owner,index:String(u.index)}});const s=el('span',{});cadText(s,{en:`${u.owner}: ${why.en}`,ko:`${u.owner}: ${why.ko}`});li.append(s);
   if(u.candidates.length)li.append(el('span',{translate:false},` · ${word('candidates','후보')}: ${u.candidates.join(', ')}`));
   // the face selected in the view resolves the item (resolveItem / resolveCadConstraintItem)
   const op=u.kind==='constraint'?'resolveCadConstraintItem':'resolveConditionItem';
   const use=el('button',{type:'button',dataset:{resolve:`${u.owner}/${u.index}`}},word('Use the selected face','고른 면 사용'));
   use.disabled=!has(op);
   use.onclick=()=>{const f=[...(selection.faces??[])].filter(x=>typeof x==='string'&&!x.startsWith('?'));
    if(f.length!==1)return words({en:'Select exactly one face in the view first.',ko:'먼저 보기에서 면을 하나만 고르세요.'});
    run(op,()=>u.kind==='constraint'?ops.resolveCadConstraintItem(doc,u.owner,u.index,f[0]):ops.resolveConditionItem(doc,u.owner,u.index,f),
     {en:`Resolve ${u.owner} on ${f[0]}`,ko:`${u.owner}을(를) ${f[0]}(으)로 정함`});};
   li.append(' ',use);
   ul.append(li);
  }
  box.append(ul,el('p',{},word('Select the face in the view and resolve the item, or remove it; Studio does not choose a face for you.','보기에서 면을 골라 항목을 정하거나 빼세요. Studio가 면을 대신 고르지 않습니다.')));
  root.append(box);
 }
 root.append(note);
 host.append(root);
 return root;
}
