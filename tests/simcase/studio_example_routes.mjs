// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Prints {file: {route, doc}} of every shipped example: the workspace page that opens it and the document that page
// sends to run. test_studio_run_examples.py runs them.
import {readFileSync, readdirSync} from 'node:fs';

const at = path => new URL(path, import.meta.url);
const STATIC = '../../packages/simcase/src/simcase/studio/static/', EXAMPLES = '../../examples/simcase/';
const {documentRoute, model3dDocument} = await import(at(STATIC + 'workspace-document-route.mjs'));
const {registerAdapter} = await import(at(STATIC + 'workspace-physics2d.mjs'));
registerAdapter((await import(at(STATIC + 'workspace-physics2d-flow.mjs'))).FLOW_ADAPTER);     // as the page does
const out = {};
for (const name of readdirSync(at(EXAMPLES)).filter(n => n.endsWith('.json')).sort()) {
  const doc = JSON.parse(readFileSync(at(EXAMPLES + name), 'utf8')), route = documentRoute(doc) ?? 'multiphysics';
  out[name] = {route, doc: route === 'model3d' ? model3dDocument(doc).doc : doc};
}
process.stdout.write(JSON.stringify(out));
