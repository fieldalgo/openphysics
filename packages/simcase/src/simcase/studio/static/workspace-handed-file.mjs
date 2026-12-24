// The file that the classic editor (index.html) hands to the workspace, in this tab's storage.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

export const HANDOFF_KEY='openphysics.studio.handed-file.v1';

/** The handed file, taken once (a reload does not open it again), or null when there is none that can be read. */
export function takeHandedFile(storage){
 try{
  const kept=storage.getItem(HANDOFF_KEY);if(kept===null)return null;
  storage.removeItem(HANDOFF_KEY);
  const {name,text}=JSON.parse(kept);return typeof name==='string'&&typeof text==='string'?new File([text],name,{type:'application/json'}):null;
 }catch{return null;}
}
