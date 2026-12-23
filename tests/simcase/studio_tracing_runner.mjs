// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The Particles and rays page's own answers for test_studio_tracing.py: reads {record, language} on stdin, passes the
// record through the page's functions (workspace-tracing.mjs) and writes what the page would draw and say:
//   {position, markers: [per output time {shape: rows}], segments, upTo, table, statuses, notArrived, drawn, note,
//    warnings: [line], texts: [describe(path, last time)]}
// The argument is the URL of the Studio's static folder.
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const T=await import(root+'workspace-tracing.mjs');
const W=await import(root+'workspace-warnings.mjs');
const {record,language}=JSON.parse(readFileSync(0,'utf8'));
T.setLanguage(language??'en');
const m=T.modelOf(record);m.first=T.firstOfReleases(record.document);
const s=T.segments(m);
process.stdout.write(JSON.stringify({
 position:[...m.position],markers:Array.from({length:m.times},(_,k)=>T.markers(m,k)),segments:[...s.indices],upTo:s.upTo,
 table:T.arrivalTable(record),statuses:T.statusRows(record),notArrived:T.notArrivedText(record),drawn:T.drawnText(record),
 note:T.pathNote(record),warnings:W.warningLines(record.warnings,language??'en'),
 texts:Array.from({length:Math.min(m.count,40)},(_,i)=>T.describe(m,i,m.times-1)),
}));
