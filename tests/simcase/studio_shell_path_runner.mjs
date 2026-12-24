// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What the page shows of a load path's record, for test_studio_shell_path.py: reads {record, states, estimate} on stdin and writes the
// page module's texts, drawn values, curves and session on stdout.
import {readFileSync} from 'node:fs';
const [folder]=process.argv.slice(2),M=await import(folder+'/workspace-shell-path.mjs'),S=await import(folder+'/workspace-shell-session.mjs');
const {record:r,states,estimate}=JSON.parse(readFileSync(0,'utf8')),fields=M.pathFieldsOf(r);
const drawn=k=>Object.fromEntries(fields.flatMap(f=>f.components.map(c=>{const m=M.pathModel(r,k,f.name,c);return [`${f.name}|${c}`,{values:m.values&&Array.from(m.values),bar:m.bar}];})));
const text=S.writeShellSession(r.document,[r]),back=S.readShellSession(JSON.parse(text)).runs[0],start=M.startCurve(r);
process.stdout.write(JSON.stringify({ending:M.ending(r),rows:M.pathRows(r),reopened:M.ending(back),same:S.writeShellSession(r.document,[back])===text,start,
 curve:M.curveOf(r,start),axes:M.curveAxes(r).map(a=>a[0]),estimate:M.pathEstimateText(estimate,r.document),
 states:states.map(k=>({rows:M.stateRows(r,k),supports:M.stateSupports(r,k),line:M.stateLine(r,k),drawn:drawn(k),positions:Array.from(M.pathModel(r,k,'displacement','magnitude').positions)}))}));
