// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Side split and merge of a version 4 document. Each operation transfers the conditions through its
// own change record in the same step (cad_document_v4.md sections 6 and 7).
import {applyChangeRecord,CadRefusal} from './workspace-cad-selection.mjs';
import {allocateIds} from './workspace-cad-schema.mjs';

/** Split an original extrusion side at its midpoint, or merge the two halves of a split side. */
export function partitionSide(doc,ref){
 const extrude=doc.commands.find(c=>c.op==='extrude'),sketch=doc.commands.find(c=>c.op==='sketch');
 const prefix=extrude&&sketch&&[extrude.body,extrude.id,sketch.id,'side',''].join('/');
 if(!prefix||!ref?.startsWith(prefix))throw new CadRefusal('CAD_REF_UNRESOLVED','Select an extrusion side.');
 const line=ref.slice(prefix.length);
 const splits=doc.commands.filter(c=>c.op==='split_side');
 const old=splits.find(c=>c.children.includes(line));
 if(old){
  const after={...doc,commands:doc.commands.filter(c=>c!==old)};
  return applyChangeRecord(doc,after,[{from:old.children.map(id=>prefix+id),to:[prefix+old.line]}]);
 }
 if(!sketch.lines.some(l=>l.id===line)||splits.some(c=>c.line===line))
  throw new CadRefusal('CAD_REF_UNRESOLVED','Select an original sketch side.');
 // Child 0 is the half that touches the authored start point of the line (contract section 5).
 const {doc:named,ids:[id,...children]}=allocateIds(doc,['split','part','part']);
 const after={...named,commands:[...doc.commands,{op:'split_side',id,line,children}]};
 return applyChangeRecord(doc,after,[{from:[ref],to:children.map(c=>prefix+c)}]);
}
