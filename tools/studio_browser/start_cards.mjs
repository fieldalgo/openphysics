// The start page's cards as the workspace's registry lists them, for the browser checks.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// The checks derive what they expect from the registry (workspace-applications.mjs) instead of writing the card count
// or the card list out, so a new card changes what they expect rather than failing them.
const registry = await import(new URL('../../packages/simcase/src/simcase/studio/static/workspace-applications.mjs', import.meta.url).href);

/** The cards' ids in the order the start page draws them (renderApplications: applications, coupled models, views). */
export const START_CARDS = Object.freeze([...registry.APPLICATIONS, ...registry.COUPLED_TEMPLATES, ...registry.VIEW_TEMPLATES].map(card => card.id));

/** The cards per row when `count` cards fill a grid of `columns` columns row by row: [4, 4] for 8 in 4, [4, 3] for 7. */
export function rowCounts(count, columns) {
  if (!(Number.isInteger(count) && count >= 0 && Number.isInteger(columns) && columns > 0)) throw new Error('rowCounts: count and columns');
  return Array.from({length: Math.ceil(count / columns)}, (_, row) => Math.min(columns, count - row * columns));
}

/** `make(id)` for every card, keyed by its id in the registry's order (for a deepEqual of a page's per-card map). */
export function perCard(make) {
  return Object.fromEntries(START_CARDS.map(id => [id, make(id)]));
}
