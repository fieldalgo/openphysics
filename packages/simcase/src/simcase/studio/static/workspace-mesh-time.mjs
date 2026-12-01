// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The one formatter of an estimated 3D mesh time, shared by the geometry lab page
// (model3d-mesh-model.mjs, served under /model3d-assets) and Studio 3D (workspace-model3d.mjs).
// The server's seconds are estimated from the element count (docs/packages/simcase/geometry_engine3d.md,
// "Meshing time"): the words round them up, never down, so an estimate is never shown lower than
// it is. Under 60 s they read in whole seconds, from 60 s in whole minutes, so from a minute on the
// words can be up to twice the estimate (60.1 s reads "about 2 min").

/** "about 45 s" for 44.4 s, "about 2 min" for 60.1 s; "time not estimated" for no number of seconds. */
export const meshTimeText=s=>{
 if(typeof s!=='number'||!Number.isFinite(s)||s<0)return 'time not estimated';
 return s<60?`about ${Math.max(1,Math.ceil(s))} s`:`about ${Math.max(1,Math.ceil(s/60))} min`;
};
