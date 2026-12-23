// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A settings form as the page drew it. Applying a form in which nothing was changed is no edit: the document keeps its
// values as they are written, in whatever unit and form the file gave them.

const asDrawn=e=>e.type==='checkbox'||e.type==='radio'?e.checked===e.defaultChecked:
 e.options?[...e.options].some(o=>o.defaultSelected)?[...e.options].every(o=>o.selected===o.defaultSelected):e.selectedIndex<=0:
 e.value===e.defaultValue;
/** Whether every named field of the form still holds what the page drew in it. */
export const unchangedForm=form=>[...form.elements].filter(e=>e.name).every(asDrawn);
/** The same for the fields inside any element (a table row with its own Apply button). */
export const unchangedFields=element=>[...element.querySelectorAll('input,select,textarea')].filter(e=>e.name).every(asDrawn);
