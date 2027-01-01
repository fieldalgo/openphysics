// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The contact pairs after a part is replaced or a STEP file imported again, as Studio shows them (CAD
// stage 7c sections 1.3 to 1.6, docs/packages/simcase/cad_stage7c.md): the rows of the last change, the
// flags of the session (`changed` and `ambiguous` rows until the user chooses a state, `inert` entries
// found on opening a document), the warning before a run (CAD_CONTACT_UNCONFIRMED, which never blocks)
// and its words. The flags are not stored in the document; a reopen derives the `inert` ones again.
import {cadContactFlags} from './workspace-cad-assembly.mjs';

const FLAGGED=new Set(['changed','ambiguous']);
/** The two body IDs of a contact tag `~a|b`. */
export const tagBodies=tag=>typeof tag==='string'&&tag.startsWith('~')&&tag.includes('|')?tag.slice(1).split('|'):null;
const samePair=(i,a,b)=>(i.bodies[0]===a&&i.bodies[1]===b)||(i.bodies[0]===b&&i.bodies[1]===a);

/**
 * The session's contact state. rows(): the last change's notice rows; flags(): the unconfirmed pairs
 * {contact, status, state} (the state the next run will use, from the document); afterMatch(rows, doc,
 * dropped): a change's rows flag its changed and ambiguous pairs again, a row whose separated entry was
 * dropped marked `dropped`; reopen(doc, reply): an opened document's
 * entries whose bodies do not touch, `inert`; confirm(tag): the user chose the pair's state;
 * refresh(doc, reply): the states read again after an edit, and an `inert` flag dropped once its entry is
 * gone or its bodies touch again; clear(): another document; snapshot() and restore(state): the rows and
 * flags of one history entry, which Undo and Redo bring back.
 */
export function createCadContactSession(){
 let rows=[],flags=[];
 const stateOf=(doc,f)=>{
  // an inert entry, or a pair before with no pair after it: nothing the run uses
  if(f.status==='inert'||f.touching===false)return 'none';
  const b=tagBodies(f.contact);
  return b&&(doc?.interfaces??[]).some(i=>samePair(i,...b))?'separated':'bonded';
 };
 return {
  rows:()=>rows,
  flags:()=>flags.map(({contact,status,state})=>({contact,status,state})),
  // dropped: the notice's `interfaces` (entries dropped because an old body ID no longer exists, section
  // 1.3); a separated entry dropped from an ambiguous pair loses that state for good, warned all session
  afterMatch(next,doc,dropped=[]){
   const lost=new Set((dropped??[]).map(b=>[...b].sort().join('|')));
   rows=next.map(r=>{const b=tagBodies(r.before);return b&&lost.has([...b].sort().join('|'))?{...r,dropped:true}:{...r};});
   const fresh=next.filter(r=>FLAGGED.has(r.status)).map(r=>({contact:r.after??r.before,status:r.status,state:r.state,touching:r.after!==null}));
   flags=[...flags.filter(f=>!fresh.some(g=>g.contact===f.contact)),...fresh];
   if(doc)flags=flags.map(f=>({...f,state:stateOf(doc,f)}));
  },
  reopen(doc,reply){rows=[];flags=cadContactFlags(doc,reply).map(({contact,status,state})=>({contact,status,state}));},
  confirm(tag){flags=flags.filter(f=>f.contact!==tag);rows=rows.map(r=>(r.after??r.before)===tag?{...r,confirmed:true}:r);},
  refresh(doc,reply){
   const touching=reply?new Set((reply.contacts??[]).map(c=>[...c.bodies].sort().join('|'))):null;
   flags=flags.filter(f=>{
    if(f.status!=='inert')return true;
    const b=tagBodies(f.contact);
    if(!b||!(doc?.interfaces??[]).some(i=>samePair(i,...b)))return false;
    return !(touching&&touching.has([...b].sort().join('|')));
   }).map(f=>({...f,state:stateOf(doc,f)}));
   rows=rows.map(r=>r.after?{...r,state:(doc?.interfaces??[]).some(i=>samePair(i,...tagBodies(r.after)))?'separated':'bonded'}:r);
  },
  clear(){rows=[];flags=[];},
  // the state of one history entry (Model3dHistory's `state`), so that Undo and Redo restore it
  snapshot:()=>structuredClone({rows,flags}),
  restore(state){rows=structuredClone(state?.rows??[]);flags=structuredClone(state?.flags??[]);},
 };
}

/** Studio's one contact session (a page shows one model at a time). */
export const cadContacts=createCadContactSession();

/** The warning before a run (section 1.5), or null: {code, params: {pairs}}; it never blocks the run. */
export function cadContactWarning(flags){
 return flags.length?{code:'CAD_CONTACT_UNCONFIRMED',params:{pairs:flags.map(({contact,status,state})=>({contact,status,state}))}}:null;
}

const STATUS={kept:['kept','유지'],remapped:['remapped','다시 연결'],changed:['changed','바뀜'],ambiguous:['ambiguous','모호함'],
 appeared:['appeared','새로 생김'],gone:['gone','사라짐'],inert:['inert','효과 없음']};
const STATE={bonded:['bonded (default)','접합(기본값)'],separated:['separated','분리'],none:['no effect','효과 없음']};
const pick=(table,key,k)=>(table[key]??[key,key])[k];
/** One row's status and state: "ambiguous → bonded (default)". */
export const contactStatusText=(status,state)=>({en:`${pick(STATUS,status,0)} → ${pick(STATE,state,0)}`,ko:`${pick(STATUS,status,1)} → ${pick(STATE,state,1)}`});

/** The words of CAD_CONTACT_UNCONFIRMED, {en, ko}: each pair with the state the run will use. */
export function cadContactWarningText(warning){
 const pairs=warning?.params?.pairs??[];
 if(!pairs.length)return null;
 const list=k=>pairs.map(p=>`${p.contact} ${k?contactStatusText(p.status,p.state).ko:contactStatusText(p.status,p.state).en}`).join('; ');
 return {en:`Contacts not confirmed after the last change; the run uses: ${list(0)}. Choose Keep separated or Make bonded to confirm.`,
  ko:`마지막 변경 뒤 확인하지 않은 접촉이 있습니다. 실행은 다음 상태를 씁니다: ${list(1)}. 분리 유지 또는 접합으로 확인하세요.`};
}

/** What a reopen cannot derive again (section 1.5), said beside the rows and in the prompt before saving. */
const SAVE_NOTE={en:'Confirm every flagged row before saving: a changed row that is not confirmed, and a dropped separated entry, are not flagged again after the document is reopened.',
 ko:'저장하기 전에 표시된 행을 모두 확인하세요. 확인하지 않은 바뀜 행과 삭제된 분리 항목은 문서를 다시 열면 다시 표시되지 않습니다.'};

/**
 * The prompt before saving (section 1.5), {en, ko}, or null when no row is flagged: the flagged rows
 * (changed, ambiguous, inert, and the dropped ones among them) and what a reopen cannot derive again.
 */
export function contactSavePrompt(session=cadContacts){
 const flags=session.flags();
 if(!flags.length)return null;
 const dropped=new Set(session.rows().filter(r=>r.dropped).map(r=>r.after??r.before));
 const list=k=>flags.map(f=>`${f.contact} ${contactStatusText(f.status,f.state)[k]}${dropped.has(f.contact)?(k==='en'?' (separated entry dropped)':' (분리 항목 삭제됨)'):''}`).join('; ');
 return {en:`Contacts not confirmed: ${list('en')}. ${SAVE_NOTE.en} Save anyway?`,ko:`확인하지 않은 접촉: ${list('ko')}. ${SAVE_NOTE.ko} 그래도 저장할까요?`};
}

/** The rows Studio lists (section 1.5): flagged rows first (changed, ambiguous, inert), then the rest in order. */
export function contactRows(session){
 const flagged=new Set(session.flags().map(f=>f.contact));
 const rows=session.rows().map(r=>({...r,tag:r.after??r.before,flagged:flagged.has(r.after??r.before)}));
 for(const f of session.flags())if(!rows.some(r=>r.tag===f.contact))rows.push({before:f.contact,after:null,status:f.status,state:f.state,tag:f.contact,flagged:true});
 const rank=r=>r.flagged?0:1;
 return rows.map((r,i)=>[r,i]).sort((x,y)=>rank(x[0])-rank(y[0])||x[1]-y[1]).map(([r])=>r);
}

/**
 * Mount the contact rows in host (section 1.5): each row's before and after tags, its status, the state a
 * run will use and both areas; a flagged row offers Keep separated and Make bonded (an `inert` one,
 * Remove), each a setInterfaceState through `apply(next, label)`, and confirms the row. `setState` is
 * setInterfaceState (workspace-cad-physics.mjs). Returns the section, or null without rows.
 */
export function mountContactRows(host,doc,{word,apply,setState,session=cadContacts}){
 const rows=contactRows(session);
 if(!rows.length)return null;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const box=el('section',{id:'cad-contact-rows'},el('h3',{},word('Contacts after the change','변경 뒤 접촉')));
 const ul=el('ul',{});
 const area=v=>Number.isFinite(v)?`${Number(v.toPrecision(6))} mm²`:'—';
 for(const r of rows){
  const li=el('li',{dataset:{contact:r.tag,status:r.status,flagged:String(r.flagged)}});
  const what=contactStatusText(r.status,r.state);
  if(r.dropped)li.dataset.dropped='true';
  const tags=r.before&&r.after&&r.before!==r.after?`${r.before} → ${r.after}`:(r.after??r.before);
  const text=el('span',{translate:false});text.textContent=`${tags} · `;
  const status=el('span',{});status.textContent=word(what.en,what.ko);
  li.append(text,status,el('span',{translate:false},` · ${area(r.area_before_mm2)} → ${area(r.area_after_mm2)}`));
  // section 1.5: a dropped separated entry cannot be derived again after a reopen
  if(r.dropped)li.append(el('span',{className:'cad-contact-dropped'},word(
   ' · its separated entry was dropped (a body ID no longer exists): that state is lost',
   ' · 분리 항목이 삭제됨(몸체 ID가 더는 없음): 그 상태는 사라졌습니다')));
  const bodies=tagBodies(r.tag);
  const choose=(state,label)=>{
   try{
    // section 1.5: a state for a pair that does not touch is refused, apart from removing an entry
    if(r.after===null&&state==='separated')throw Object.assign(new Error(`${r.tag} does not touch.`),{code:'CAD_ID_UNKNOWN',params:{contact:r.tag}});
    const next=setState(doc,bodies[0],bodies[1],state);session.confirm(r.tag);apply(next,label);
   }catch(e){li.dataset.code=e.code??'';}
  };
  const entry=bodies&&(doc?.interfaces??[]).some(i=>samePair(i,...bodies));
  if(r.flagged&&bodies&&typeof setState==='function'){
   if(r.status==='inert'||r.after===null){
    // a pair that no longer touches: its entry, if any, has no effect and can only be removed
    if(!entry){ul.append(li);continue;}
    const remove=el('button',{type:'button',dataset:{contactRemove:r.tag}},word('Remove','제거'));
    remove.onclick=()=>choose('bonded',{en:`Remove the interface ${r.tag}`,ko:`경계면 ${r.tag} 제거`});
    li.append(' ',remove);
   }else{
    const keep=el('button',{type:'button',dataset:{contactSeparated:r.tag}},word('Keep separated','분리 유지'));
    const bond=el('button',{type:'button',dataset:{contactBonded:r.tag}},word('Make bonded','접합'));
    keep.onclick=()=>choose('separated',{en:`Keep ${r.tag} separated`,ko:`${r.tag} 분리 유지`});
    bond.onclick=()=>choose('bonded',{en:`Make ${r.tag} bonded`,ko:`${r.tag} 접합`});
    li.append(' ',keep,' ',bond);
   }
  }
  ul.append(li);
 }
 box.append(ul);
 if(rows.some(r=>r.flagged))box.append(el('p',{className:'cad-contact-note'},word(SAVE_NOTE.en,SAVE_NOTE.ko)));
 host.append(box);
 return box;
}

/**
 * A run record's `unconfirmed_contacts` (section 1.6) as Results says it, {en, ko}, or null for a run
 * started with every pair confirmed (or before stage 7c).
 */
export function unconfirmedRunText(record){
 const pairs=Array.isArray(record?.unconfirmed_contacts)?record.unconfirmed_contacts:[];
 if(!pairs.length)return null;
 const list=k=>pairs.map(p=>`${p.contact} ${contactStatusText(p.status,p.state)[k]}`).join('; ');
 return {en:`Run with contacts not confirmed: ${list('en')}.`,ko:`확인하지 않은 접촉으로 실행함: ${list('ko')}.`};
}

/**
 * A record's `contacts_without_area` (version 17 section 13) as Results says it, {en, ko}, or null for a run without it: the
 * bodies, the place and what to do. `name(body)` gives a body's shown name. A sweep's points keep only the summary's share, so a
 * sweep says at how many of its values there is one.
 */
export function contactAreaText(record,name=b=>b){
 const points=Array.isArray(record?.values?.points)?record.values.points:null;
 if(points){
  const at=points.filter(p=>(p.summary??[]).some(([n])=>n==='contact_without_area_share')).length;
  return at?{en:`At ${at} of the ${points.length} values two conductors meet only along an edge or at a point, and a current passes there. Such a contact has no area, so the currents and the heat of these points change with the mesh: do not use them. Run such a point to see where it is.`,
   ko:`값 ${points.length}개 가운데 ${at}개에서 두 도체가 변이나 점으로만 닿아 있고 거기로 전류가 지나갑니다. 그런 접촉에는 넓이가 없어 이 점들의 전류와 열은 메시에 따라 달라지므로 쓰지 마세요. 그 점을 실행하면 어디인지 보입니다.`}:null;
 }
 const c=record?.contacts_without_area;if(!c)return null;
 const [a,b]=c.bodies.map(name),at=`(${c.at_mm.map(x=>String(Number(x.toPrecision(4))+0)).join(', ')}) mm`;
 return {en:`${b===undefined?`Two parts of ${a}`:`${a} and ${b}`} meet only along an edge or at a point, near ${at}, and a current passes there. Such a contact has no area, so the currents and the heat of this run change with the mesh: do not use them. Let the two touch over a face, or leave a gap between them, and run again.`,
  ko:`${b===undefined?`${a}의 두 부분이`:`${a}, ${b}이(가)`} ${at} 근처에서 변이나 점으로만 닿아 있고 거기로 전류가 지나갑니다. 그런 접촉에는 넓이가 없어 이 실행의 전류와 열은 메시에 따라 달라지므로 쓰지 마세요. 둘이 면으로 닿게 하거나 사이를 떼고 다시 실행하세요.`};
}
