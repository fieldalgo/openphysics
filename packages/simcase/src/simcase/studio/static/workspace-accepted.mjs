// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Values a document accepts a warning on, {"value": "1e12 S/m", "accept": {"W-MAGNITUDE": "<reason>"}}. The pages show
// and edit the value alone, so their forms need no second notation; the acceptances are kept beside the document and put back
// wherever the document leaves the page (a request, a file, a comparison with a run). An acceptance belongs to its value at
// its place: with another value there it is not written, and with the old value back (Undo) it is written again.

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
/** The acceptances of the document a page has open. `open(document)` and `taken(document)` give it with plain values, the first
 * for another document, the second for an edit of this one; `written(doc)` is the document as it leaves the page. */
export function acceptanceKeeper(){
 let accepted=[];
 const taken=document=>{const found=withoutAcceptances(document);accepted=[...found.accepted,...accepted];return found.doc;};
 return {taken,open:document=>{accepted=[];return taken(document);},written:doc=>withAcceptances(doc,accepted),plainly:document=>withoutAcceptances(document).doc,
  /** A refused path without the ".value" of an annotated value, as the page's rows and fields know it. */
  shownPath:path=>typeof path==='string'?path.replace(/\.value$/,''):path};
}
