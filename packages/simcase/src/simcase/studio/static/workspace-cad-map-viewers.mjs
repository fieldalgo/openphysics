// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D map viewers of the results panels (study maps, structure maps, maps on another mesh, compare
// difference maps): one canvas and one TemperatureView3D per map slot, kept in the panel's state and
// moved into the panel each time it is drawn again. A panel is rebuilt on every render (a face click, a
// language change), and a new WebGL context per render made the browser drop the oldest one, the main 3D
// view, once about sixteen were open. A viewer is released (its context lost and its renderer disposed)
// when its slot shows no map.

/**
 * The viewer of `key` in `cache` (an object kept in the panel's state): {canvas, viewer}, made once by
 * make() (which returns them) and reused on every later render.
 */
export async function keptMapViewer(cache, key, make) {
  let kept = cache[key];
  if (!kept) {
    kept = cache[key] = make();
    if (typeof kept?.then === 'function') kept = cache[key] = await kept;
  }
  return kept;
}

/** Release a viewer's WebGL context and renderer. */
export function releaseMapViewer(kept) {
  const renderer = kept?.viewer?.renderer;
  try { renderer?.forceContextLoss?.(); } catch { /* already lost */ }
  try { renderer?.dispose?.(); } catch { /* nothing to free */ }
}

/** Release and forget the viewer of `key` (its slot shows no map). */
export function dropMapViewer(cache, key) {
  if (cache?.[key]) { releaseMapViewer(cache[key]); delete cache[key]; }
}
