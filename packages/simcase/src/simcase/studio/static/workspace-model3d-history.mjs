// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's Undo history. A CAD document of version 7 keeps STEP files of up to 10 MiB in
// `files[].text` (docs/packages/simcase/cad_document_v7.md section 3); the history keeps one copy of
// each text, by its sha256, and restores every entry as byte-identical JSON.

// Every change of the current document, in any history, takes the next value of this clock as its
// revision, so a revision names one document state for the whole page (a reply asked at another
// revision, or for a model that was closed, is stale).
let revisionClock=0;

/** Stands for a file's text in a stored entry. A kept text holds no control character, so no text equals it. */
const MARK='\u0000sha256:';
const hasFiles=doc=>Array.isArray(doc?.files)&&doc.files.some(f=>typeof f?.text==='string'&&typeof f?.sha256==='string');

/**
 * The model's Undo history: one entry per user action, each the document's exact JSON text with an
 * English and Korean label ({en, ko}; null for an unlabelled entry). The first entry is the document
 * opened. Undo and Redo return the stored text parsed, so its JSON is byte-identical to what was
 * recorded. A new entry after an Undo discards the Redo branch. Not saved in files.
 *
 * An entry is stored with each file's text replaced by a mark naming its sha256, and the texts are
 * kept once in a table, so N entries of a document with a 10 MiB file hold one copy of it. `items`
 * gives the entries' full texts; `stored` what is kept.
 *
 * Each entry also holds the view's state of that step (`state`, null until set; not part of the
 * document): CAD stage 7c keeps the contact flags of the session there, so that Undo and Redo bring
 * them back with the document (cad_stage7c.md section 1.5).
 */
export class Model3dHistory{
 constructor(doc,limit=100,label=null){
  this.texts=new Map();this.stored=[this.#pack(doc)];this.labels=[label];this.states=[null];this.at=0;this.limit=limit;this.revision=++revisionClock;
 }
 /** An entry as stored: the JSON with each file text as a mark; the texts go to the table. */
 #pack(doc){
  if(!hasFiles(doc))return JSON.stringify(doc);
  const files=doc.files.map(f=>{
   if(typeof f?.text!=='string'||typeof f?.sha256!=='string')return f;
   const key=f.sha256+':'+f.text.length;
   // a text whose sha256 field does not match (a hand edit) is kept apart under its own key
   const known=this.texts.get(key);
   const id=known===undefined||known===f.text?key:key+':'+this.texts.size;
   if(known===undefined||id!==key)this.texts.set(id,f.text);
   return {...f,text:MARK+id};
  });
  return JSON.stringify({...doc,files});
 }
 /** The full JSON text of a stored entry. */
 #unpack(stored){
  if(!stored.includes('\\u0000sha256:'))return stored;
  return stored.replace(/"\\u0000sha256:([^"]*)"/g,(_,id)=>JSON.stringify(this.texts.get(id)));
 }
 /** Drop the texts that no stored entry marks any more. */
 #prune(){
  if(!this.texts.size)return;
  const used=new Set();
  for(const s of this.stored)for(const m of s.matchAll(/"\\u0000sha256:([^"]*)"/g))used.add(m[1]);
  for(const id of [...this.texts.keys()])if(!used.has(id))this.texts.delete(id);
 }
 /** The full JSON text of every entry, oldest first. */
 get items(){return this.stored.map(s=>this.#unpack(s));}
 get doc(){return JSON.parse(this.text);}
 /** The exact JSON text of the current document. */
 get text(){return this.#unpack(this.stored[this.at]);}
 /** Record a new document; an equal one records nothing. Returns whether it was recorded. */
 record(doc,label=null){
  const stored=this.#pack(doc);
  if(stored===this.stored[this.at]){this.#prune();return false;}
  this.stored=this.stored.slice(0,this.at+1);this.labels=this.labels.slice(0,this.at+1);this.states=this.states.slice(0,this.at+1);
  this.stored.push(stored);this.labels.push(label);this.states.push(null);
  if(this.stored.length>this.limit){this.stored.shift();this.labels.shift();this.states.shift();}
  this.#prune();
  this.at=this.stored.length-1;this.revision=++revisionClock;return true;
 }
 /** Write the current entry anew, as a document the same edit led to; its state goes, and Undo still takes back that one edit. */
 amend(doc){this.stored[this.at]=this.#pack(doc);this.states[this.at]=null;this.#prune();this.revision=++revisionClock;}
 /** The view's state of the current entry (null when none was set), and setting it; the document and
  * the revision do not change. */
 get state(){return this.states[this.at]??null;}
 setState(state){this.states[this.at]=state??null;}
 get canUndo(){return this.at>0;}
 get canRedo(){return this.at<this.stored.length-1;}
 /** The label of the entry Undo takes back, and of the entry Redo applies again (null when none). */
 get undoLabel(){return this.canUndo?this.labels[this.at]:null;}
 get redoLabel(){return this.canRedo?this.labels[this.at+1]:null;}
 get length(){return this.stored.length;}
 undo(){if(this.canUndo){this.at--;this.revision=++revisionClock;}return this.doc;}
 redo(){if(this.canRedo){this.at++;this.revision=++revisionClock;}return this.doc;}
}
