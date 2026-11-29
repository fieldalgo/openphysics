// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

// The ids of a project's models (format F1's "id": m1, m2, ... in the order the models joined, kept
// from an opened project), one per entry rather than one per kind: the entry keys are "workspace",
// "multiphysics" and "model3d:<slot>", the slot being the 3D component's place among the project's
// model3d entries (0 for Component 1). An id is given when its entry first asks for one, so the
// order of the ids is the order the models joined, as before; a dropped entry's id is never given
// again in the same project.

const KEY=/^(workspace|multiphysics|model3d:(0|[1-9]\d*))$/;
const ID=/^m(\d{1,3})$/;

/** The entry key of the n-th model3d entry of a project (0-based): its component slot. */
export const model3dKey=slot=>`model3d:${slot}`;

/** The entry keys of a project file's models in file order: the kind, and for model3d entries the
 * slot by their order among the file's model3d entries. */
export function entryKeys(models){
 let slot=0;
 return models.map(m=>m.kind==='model3d'?model3dKey(slot++):m.kind);
}

export function createProjectIds(){
 let ids=new Map(),next=1;
 const check=key=>{if(typeof key!=='string'||!KEY.test(key))throw new Error(`Not a project entry key: ${JSON.stringify(key)}.`);return key;};
 return {
  /** The id of an entry, given now (m<next>) if it has none. */
  id(key){check(key);if(!ids.has(key))ids.set(key,'m'+next++);return ids.get(key);},
  /** The id of an entry if it has one, else null; gives none. */
  get(key){return ids.get(check(key))??null;},
  /** Forget an entry's id; its number is not given again. */
  drop(key){ids.delete(check(key));},
  /** Start again: no ids, the next is m1. */
  clear(){ids=new Map();next=1;},
  /** The ids of an opened project file's models ({kind, id} in file order); the next id follows the
   * largest. */
  fromEntries(models){
   const keys=entryKeys(models);ids=new Map();next=1;
   models.forEach((m,i)=>{const n=ID.exec(m.id);if(!n)throw new Error(`Not a project model id: ${JSON.stringify(m.id)}.`);
    ids.set(check(keys[i]),m.id);next=Math.max(next,+n[1]+1);});
  },
  /** [key, id] pairs in the order the ids were given. */
  entries(){return [...ids];},
 };
}
