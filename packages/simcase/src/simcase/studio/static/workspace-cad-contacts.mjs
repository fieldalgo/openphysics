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
 * {contact, status, state} (the state the next run will use, from the document); afterMatch(rows, doc):
 * a change's rows flag its changed and ambiguous pairs again; reopen(doc, reply): an opened document's
 * entries whose bodies do not touch, `inert`; confirm(tag): the user chose the pair's state;
 * refresh(doc, reply): the states read again after an edit, and an `inert` flag dropped once its entry is
 * gone or its bodies touch again; clear(): another document.
 */
export function createCadContactSession(){
 let rows=[],flags=[];
 const stateOf=(doc,f)=>{
  if(f.status==='inert')return 'none';
  const b=tagBodies(f.contact);
  return b&&(doc?.interfaces??[]).some(i=>samePair(i,...b))?'separated':'bonded';
 };
 return {
  rows:()=>rows,
  flags:()=>flags.map(({contact,status,state})=>({contact,status,state})),
  afterMatch(next,doc){
   rows=next.map(r=>({...r}));
   const fresh=next.filter(r=>FLAGGED.has(r.status)).map(r=>({contact:r.after??r.before,status:r.status,state:r.state}));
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
 * track A's setInterfaceState (workspace-cad-physics.mjs). Returns the section, or null without rows.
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
  const tags=r.before&&r.after&&r.before!==r.after?`${r.before} → ${r.after}`:(r.after??r.before);
  const text=el('span',{translate:false});text.textContent=`${tags} · `;
  const status=el('span',{});status.textContent=word(what.en,what.ko);
  li.append(text,status,el('span',{translate:false},` · ${area(r.area_before_mm2)} → ${area(r.area_after_mm2)}`));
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
 if(rows.some(r=>r.flagged))box.append(el('p',{className:'cad-contact-note'},word(
  'Confirm every flagged row before saving: a changed row that is not confirmed is not flagged again after the document is reopened.',
  '저장하기 전에 표시된 행을 모두 확인하세요. 확인하지 않은 바뀜 행은 문서를 다시 열면 다시 표시되지 않습니다.')));
 host.append(box);
 return box;
}
