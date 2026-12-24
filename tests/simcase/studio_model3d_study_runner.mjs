// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Reads {name: document} from standard input and prints, for each of a kind that the page runs, what the Study step of the 3D page says of it:
// {notes, study, names, missing, en, ko, sequence: {en, ko}, sentences}. test_studio_study_step3d.py runs it. The argument is the static folder.
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';

const page = name => import(pathToFileURL(join(process.argv[2], `${name}.mjs`)));
const [M, S, T] = await Promise.all(['workspace-model3d', 'workspace-model3d-study', 'workspace-model3d-session'].map(page));
const plain = html => html.replace(/<\/(p|li|h3)>/g, '\n').replace(/<[^>]*>/g, '').replace(/&amp;/g, '&');
const documents = {};
for (const [name, doc] of Object.entries(JSON.parse(readFileSync(0, 'utf8')))) {
  if (!T.MODEL3D_KINDS.includes(Object.values(doc.physics)[0].type)) continue;
  const rows = M.treeRows(doc);
  documents[name] = {notes: rows.map(r => r.note), study: rows.find(r => r.key === 'study').label, names: S.physicsNames(rows), missing: S.missingRows(rows), en: plain(S.studyPlanHtml(rows, 'en')), ko: plain(S.studyPlanHtml(rows, 'ko')),
    sequence: {en: S.sequenceText(rows, false, 'en'), ko: S.sequenceText(rows, false, 'ko')}};
}
process.stdout.write(JSON.stringify({kinds: T.MODEL3D_KINDS, documents}));
