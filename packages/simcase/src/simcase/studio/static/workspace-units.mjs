// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The units a field takes: those the document's reader takes for the quantities the field writes
// (workspace-unit-menus.mjs, generated from the registry), so a value of a file can be edited in the unit it is in.
import {MENUS,FACTORS,OFFSETS} from './workspace-unit-menus.mjs';

/** {unit: SI factor} of the units that every one of `quantities` takes. `first` names the units in the order a page
 * offers them (its default unit first); the others follow in the registry's order. */
export function unitsOf(quantities,first=[]){
 const menus=[].concat(quantities).map(q=>{if(!MENUS[q])throw new Error(`No unit menu of ${q}`);return MENUS[q];}),
  taken=menus[0].filter(u=>menus.every(m=>m.includes(u)));
 for(const u of first)if(!taken.includes(u))throw new Error(`${u} is not a unit of ${quantities}`);
 return Object.freeze(Object.fromEntries([...new Set([...first,...taken])].map(u=>[u,FACTORS[u]])));
}
/** A value of a unit in SI (25 degC is 298.15). */
export const inSi=(value,unit)=>value*FACTORS[unit]+(OFFSETS[unit]??0);
