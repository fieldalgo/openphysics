// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A reload that has happened. Page.reload may return while the document before is still there, and that one answers the next
// questions: a check that waits for something both documents have (a card, three buttons) goes on, and its next step finds the
// new document, empty. reload(page) returns once the document that answers is another one.

/** `page` is a script's page: eval(expression), call(method) and until(expression, label), which asks again when the answer
 * is false or the document goes away under the question. */
export async function reload(page) {
  await page.eval('window.beforeTheReload=true');
  await page.call('Page.reload');
  await page.until('window.beforeTheReload===undefined', 'the new document of a reload');
}
