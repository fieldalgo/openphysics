// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Prints {file: {route, doc}} of every shipped example: the workspace page that opens it and the document that page
// sends to run. test_studio_run_examples.py runs them. The argument is the static folder of the simcase under test.
import {readFileSync, readdirSync} from 'node:fs';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';

const at = path => new URL(path, import.meta.url), page = name => import(pathToFileURL(join(process.argv[2], name)));
const EXAMPLES = '../../examples/simcase/';
const {documentRoute, model3dDocument} = await page('workspace-document-route.mjs');
const {registerAdapter} = await page('workspace-physics2d.mjs');
registerAdapter((await page('workspace-physics2d-flow.mjs')).FLOW_ADAPTER);     // as the page does
const out = {};
for (const name of readdirSync(at(EXAMPLES)).filter(n => n.endsWith('.json')).sort()) {
  const doc = JSON.parse(readFileSync(at(EXAMPLES + name), 'utf8')), route = documentRoute(doc) ?? 'multiphysics';
  out[name] = {route, doc: route === 'model3d' ? model3dDocument(doc).doc : doc};
}
process.stdout.write(JSON.stringify(out));
