// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Stage 8 (the structural walk, item 9): which result the centre Graphics view shows, if any. One result at a
// time: the steady heat field of a run, or a map of a study run. A panel that shows a result there claims the
// view; another panel that finds the view claimed by someone else shows its own result no longer. Show model
// releases it. The owner is {kind, key, map}: kind 'heat' or 'study', key the run, map the field shown.

let owner=null;

/** The result the centre view shows, or null for the model. */
export function centreOwner(){return owner;}

/** Show a result in the centre view: {kind, key, map}. */
export function claimCentre(next){owner=next?{...next}:null;}

/** Back to the model: always, or only when `kind` and `key` name the result shown. */
export function releaseCentre(kind=null,key=null){
 if(kind===null||(owner?.kind===kind&&(key===null||owner.key===key)))owner=null;
}

/** Whether the centre view shows the result of this kind and key. */
export function ownsCentre(kind,key){return owner?.kind===kind&&owner.key===key;}
