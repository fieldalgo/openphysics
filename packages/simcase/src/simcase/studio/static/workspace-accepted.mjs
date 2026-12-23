// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Values a document accepts a warning on, {"value": "1e12 S/m", "accept": {"W-MAGNITUDE": "<reason>"}}. The pages show
// and edit the value alone, so their forms need no second notation; the acceptances are kept beside the document and put back
// wherever the document leaves the page (a request, a file, a comparison with a run). An acceptance belongs to its value at
// its place: with another value there it is not written, and with the old value back (Undo) it is written again. In a list
// its place is the item, which may be moved or deleted.

const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const isAccepted=v=>isObject(v)&&Object.keys(v).length===2&&Object.hasOwn(v,'value')&&isObject(v.accept);

/** {doc, accepted}: the document with every accepted value written plainly (itself when it has none), and the list of
 * {path, entry} to put them back. */
export function withoutAcceptances(document){
 const accepted=[];
 const walk=(node,path)=>{
  if(isAccepted(node)){accepted.push({path,entry:node});return node.value;}
  if(Array.isArray(node))return node.map((v,i)=>walk(v,[...path,i]));
  if(isObject(node))return Object.fromEntries(Object.entries(node).map(([k,v])=>[k,walk(v,[...path,k])]));
  return node;};
 const doc=walk(document,[]);
 return accepted.length?{doc,accepted}:{doc:document,accepted};
}
/** The document with the acceptances on the values that are still the accepted ones (itself when there is none). */
export function withAcceptances(document,accepted){
 let out=document;
 for(const {path,entry} of accepted){
  const at=path.slice(0,-1).reduce((n,k)=>n!==null&&typeof n==='object'&&Object.hasOwn(n,k)?n[k]:undefined,out),last=path.at(-1);
  if(at===null||typeof at!=='object'||!Object.hasOwn(at,last)||JSON.stringify(at[last])!==JSON.stringify(entry.value))continue;
  if(out===document){out=JSON.parse(JSON.stringify(document));}
  path.slice(0,-1).reduce((n,k)=>n[k],out)[last]=JSON.parse(JSON.stringify(entry));
 }
 return out;
}
/** Said when a list was changed and it cannot be told which of its items a reason belongs to now. */
export const REASON_DROPPED=Object.freeze({
 en:'The reason given for an accepted value was dropped: it cannot be told which item of the list it belongs to now.',
 ko:'받아들인 값의 이유를 뗐습니다. 목록의 어느 항목에 붙던 이유인지 이제 가릴 수 없습니다.'});
const text=JSON.stringify;
/** Whether two lists have other items or the same ones in another order; an item changed at its place is neither. */
const rearranged=(a,b)=>a.length!==b.length||text(a)!==text(b)&&text(a.map(text).sort())===text(b.map(text).sort());
/** Whether an edit rearranged a list that one of the paths goes through. */
function listsMoved(before,next,paths){
 return paths.some(path=>{
  let a=before,b=next;
  for(const key of path){
   if(Array.isArray(a)&&Array.isArray(b)&&rearranged(a,b))return true;
   a=a?.[key];b=b?.[key];}
  return false;});
}
/** Where item k of the list `a` is in the rearranged list `b`: its index, null when it is gone, or undefined when equal
 * items make it impossible to tell. */
function whereNow(a,b,k){
 if(!rearranged(a,b))return k;
 const mine=text(a[k]),had=a.flatMap((v,i)=>text(v)===mine?[i]:[]),has=b.flatMap((v,i)=>text(v)===mine?[i]:[]);
 if(!has.length)return a.length>b.length?null:undefined;
 if(had.length===1)return has[0];                                  // a copy is put after its original
 return has.length===had.length&&a.length!==b.length?has[had.indexOf(k)]:undefined;
}
/** The acceptances of the document a page has open. `open(document)` gives it with plain values. `edited(fn,doc)` and
 * `taken(next,doc)` do so for an edit of `doc`: a reason goes with its item when a list is rearranged, and `dropped()` says once
 * that one was dropped because its item could not be told ('' otherwise). `written(doc)` is the document as it leaves the page. */
export function acceptanceKeeper(){
 let accepted=[],lost=false,states=new Map();                      // states: the acceptances of each document of the history
 const of=doc=>states.get(text(doc))??accepted;
 const keep=(doc,list)=>{accepted=list;states.set(text(doc),list);if(states.size>200)states.delete(states.keys().next().value);return doc;};
 const placed=(doc,list)=>withoutAcceptances(withAcceptances(doc,list)).accepted;
 const follow=(before,next,list)=>placed(before,list).flatMap(({path,entry})=>{
  let a=before,b=next;const now=[];
  for(const key of path){
   const at=Array.isArray(a)&&Array.isArray(b)?whereNow(a,b,key):key;
   if(at===undefined)lost=true;
   if(at===undefined||at===null)return [];
   now.push(at);a=a[key];b=b?.[at];}
  return [{path:now,entry}];});
 const taken=(document,before=null)=>{
  const found=withoutAcceptances(document),list=before?of(before):accepted;
  const moved=before&&listsMoved(before,found.doc,placed(before,list).map(e=>e.path));
  return keep(found.doc,[...found.accepted,...moved?follow(before,found.doc,list):list]);};
 const edited=(fn,before)=>{
  const next=withoutAcceptances(fn(before)),list=of(before),here=placed(before,list);
  if(here.length&&(text(next.doc)===text(before)||listsMoved(before,next.doc,here.map(e=>e.path)))){
   // the same edit of the document with its reasons takes them along, unless it reads one of those values
   let exact=null;try{const got=withoutAcceptances(fn(withAcceptances(before,list)));if(text(got.doc)===text(next.doc))exact=got.accepted;}catch{ /* it reads one */ }
   if(exact&&(text(next.doc)!==text(before)||exact.some(e=>!here.some(h=>text(h)===text(e)))))return keep(next.doc,exact);}
  return taken(next.accepted.length?withAcceptances(next.doc,next.accepted):next.doc,before);};
 return {taken,edited,open:document=>{accepted=[];states=new Map();lost=false;return taken(document);},dropped:(language=globalThis.document?.documentElement?.lang)=>{const was=lost;lost=false;return was?REASON_DROPPED[language==='ko'?'ko':'en']:'';},
  written:doc=>withAcceptances(doc,of(doc)),plainly:document=>withoutAcceptances(document).doc,
  /** A refused path without the ".value" of an annotated value, as the page's rows and fields know it. */
  shownPath:path=>typeof path==='string'?path.replace(/\.value$/,''):path};
}
