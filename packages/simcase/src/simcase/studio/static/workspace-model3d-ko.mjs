// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The Korean of the 3D page's physics modules for the page's language switch (workspace-cad-language.mjs): each
// module's STRINGS has an English and a Korean table with the same keys (K9); a text equal to an English entry is
// shown as its Korean entry. The CAD table (workspace-cad-ko.mjs) is asked first; this one fills what it does not have
// (the rows of Structure, Natural frequencies, Contact, Plasticity, Large deformation, the electromagnetic and
// acoustic kinds, conjugate heat and 3D flow, which read in English in Korean before).
import {STRINGS as WAVE} from './workspace-model3d-wave.mjs';
import {STRINGS as NONLINEAR} from './workspace-model3d-nonlinear.mjs';
import {STRINGS as STRUCTURE} from './workspace-model3d-structure.mjs';
import {reducedKorean} from './workspace-model3d-reduced.mjs';      // its table also has patterns and joined rows

const pairs=new Map();
for(const table of [WAVE,NONLINEAR,STRUCTURE])
 for(const [key,english] of Object.entries(table.en)){
  const korean=table.ko[key];
  // a text with {placeholders} is a pattern, not a label; the first module to give a text keeps it
  if(typeof english==='string'&&typeof korean==='string'&&!/\{\w+\}/.test(english)&&!pairs.has(english.trim()))
   pairs.set(english.trim(),korean);
 }

/** The Korean of a 3D page label, or null when the modules have none. */
export function model3dKorean(text){
 const key=String(text).trim();
 const found=pairs.get(key)??reducedKorean(key);
 return found===null?null:String(text).replace(key,()=>found);
}
