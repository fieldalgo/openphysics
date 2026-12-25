// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Browser recovery of the pages of their own (2D magnetics, plates and shells, 2D physics, 3D frames): while a page holds
// edits or runs that no file does, its session text, as Save writes it, is kept in a database of its own, one record for
// each page. The browser asks before a reload all the same: a record is no file. A record of another tab, or of before a reload, that a new one replaces is kept once as the earlier one.

import {withObject} from './workspace-open-asks.mjs';
const DATABASE='openphysics-studio-pages',STORE='pages';
/** The largest text kept; over it the document is kept with its newest runs that fit. */
export const MAX_PAGE_RECOVERY_BYTES=16*1024*1024;

/** The session text with the newest runs that fit in the limit: {text, runs}. write(records) -> text. */
export function newestThatFit(write,records,limit){
 for(let n=records.length;;n--){const text=write(n?records.slice(-n):[]);if(text.length<=limit||!n)return {text,runs:n};}
}

/** A small store: list() -> [record], put(record), remove(page). Every promise rejects when the browser has no database. */
export function pageStore(factory=globalThis.indexedDB,tab=globalThis.crypto?.randomUUID?.()??String(Math.random())){
 const transact=(mode,work)=>new Promise((resolve,reject)=>{
  if(!factory){reject(new Error('Browser database unavailable.'));return;}
  const opening=factory.open(DATABASE,1);
  opening.onupgradeneeded=()=>{const db=opening.result;if(!db.objectStoreNames.contains(STORE))db.createObjectStore(STORE);};
  opening.onerror=()=>reject(opening.error??new Error('Cannot open browser database.'));
  opening.onblocked=()=>reject(new Error('Browser database upgrade is blocked by another tab.'));
  opening.onsuccess=()=>{const db=opening.result;let out;
   try{const tx=db.transaction(STORE,mode);work(tx.objectStore(STORE),value=>{out=value;});
    tx.oncomplete=()=>{db.close();resolve(out);};tx.onabort=()=>{db.close();reject(tx.error??new Error('Browser recovery transaction aborted.'));};
   }catch(e){db.close();reject(e);}};
 });
 return {
  tab,
  list:()=>transact('readonly',(s,give)=>{const all=s.getAll();all.onsuccess=()=>give(all.result.filter(readable));}),
  put:record=>transact('readwrite',s=>{const old=s.get(record.page);old.onsuccess=()=>{
   if(old.result&&old.result.tab!==tab)s.put({...old.result,earlier:true},`${record.page}:earlier`);
   s.put({...record,version:1,tab},record.page);};}),
  /** Removes this tab's record of a page; one of another tab stays. */
  remove:page=>transact('readwrite',s=>{const old=s.get(page);old.onsuccess=()=>{if(old.result?.tab===tab)s.delete(page);};}),
  /** Removes a record that was restored: its page's new record takes its place. */
  taken:record=>transact('readwrite',s=>{const key=record.earlier?`${record.page}:earlier`:record.page,old=s.get(key);
   old.onsuccess=()=>{if(old.result?.savedAt===record.savedAt&&old.result?.tab===record.tab)s.delete(key);};}),
 };
}
const readable=r=>r?.version===1&&typeof r.page==='string'&&typeof r.session==='string'&&typeof r.title==='string'&&Number.isFinite(Date.parse(r.savedAt));

/**
 * Keeps the pages: ``look()`` after every drawing. pages: {id: view}, each with keeps() (whether it holds
 * edits or runs that no file does; values only typed are not kept), stamp() (changes with what it would keep), records() and recoveryText(limit) -> {text, runs}. A page whose content a file holds has no record.
 * onLeftOut(id, kept, all): the record holds fewer runs than the page, said once for each such count.
 */
export function pageKeeper(pages,store,{delay=300,now=()=>new Date().toISOString(),onLeftOut=()=>{}}={}){
 const kept=new Map(),timers=new Map(),said=new Map();              // page → the stamp its record holds (null: none)
 const wanted=view=>view.keeps()?view.stamp():null;
 async function write(id){
  timers.delete(id);const view=pages[id],stamp=wanted(view);if(stamp===(kept.get(id)??null))return;
  try{
   if(stamp===null)await store.remove(id);
   else{const {text,runs}=view.recoveryText(MAX_PAGE_RECOVERY_BYTES),all=view.records().length;await store.put({page:id,title:view.title(),savedAt:now(),session:text,runs,all});
    const count=runs<all?`${runs}/${all}`:'';if(count&&count!==said.get(id))onLeftOut(id,runs,all);said.set(id,count);}
   kept.set(id,stamp);
  }catch{ /* no database: nothing is kept, and the browser asks before a reload */ }
 }
 return {
  look(){for(const [id,view] of Object.entries(pages)){if(timers.has(id)||wanted(view)===(kept.get(id)??null))continue;timers.set(id,setTimeout(()=>write(id),delay));}},
 };
}

const WORDS={
 en:{heading:'Kept in this browser',restore:name=>`Restore ${name}`,without:(kept,all)=>`${kept} of ${all} runs`,runs:n=>`${n} ${n===1?'run':'runs'}`,none:'no runs',earlier:'an earlier copy',
  leftOut:(kept,all)=>`The copy kept in this browser holds ${kept?`the newest ${kept} of ${all} runs`:`none of the ${all} runs`} (16 MiB limit). Save keeps them all.`,
  restored:(name,runs)=>`Restored ${name} (${runs}) from this browser, not recomputed. File › Save keeps it in a file.`},
 ko:{heading:'이 브라우저에 남아 있는 것',restore:name=>`${name} 되살리기`,without:(kept,all)=>`실행 ${all}개 중 ${kept}개`,runs:n=>`실행 ${n}개`,none:'실행 없음',earlier:'그 앞의 것',
  leftOut:(kept,all)=>`이 브라우저에 남긴 것에는 실행 ${all}개 ${kept?`가운데 새로운 ${kept}개만 들어 있습니다`:'중 하나도 들어 있지 않습니다'}(16 MiB 한도). 저장하면 모두 남습니다.`,
  restored:(name,runs)=>`이 브라우저에서 ${withObject(name)} 되살렸습니다(${runs}). 다시 계산하지 않았습니다. File › Save로 파일에 저장하십시오.`},
};
export const pageRecoveryWords=lang=>WORDS[lang]??WORDS.en;
export const keptRuns=(record,lang='en')=>{const w=pageRecoveryWords(lang);return record.runs<record.all?w.without(record.runs,record.all):record.runs?w.runs(record.runs):w.none;};
