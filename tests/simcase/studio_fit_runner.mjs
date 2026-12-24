// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The parameter-fit page's own answers for test_studio_fit.py: reads one JSON request on stdin, runs the page module
// (fit-model.mjs) on it and writes one JSON answer on stdout. Actions:
//   format  {values}              -> the page's text of each number shown on its own (G12b)
//   spec    {inputs}              -> the spec the page sends for these inputs (G1, S1)
//   plot    {record, band}        -> what the plot draws: rows, curve and band (G2, G12a, G14)
//   view    {record, units}       -> the status, the band text, the parameter rows, the lines, the run warnings
//                                    and the interval note (G5, G7, F23)
//   session {document, spec, csvText, runs} -> {text, reopened: {records as JSON text}, views} (G5)
//   left_out {record, lang}       -> the line of the points left out, the plot's SVG, the Korean keys missing (M9)
// The argument is the URL of the Studio's static folder (the installed package's; the tests run without a checkout).
import {readFileSync} from 'node:fs';

const [root]=process.argv.slice(2);
const M=await import(root+'fit-model.mjs');
const request=JSON.parse(readFileSync(0,'utf8'));
const view=(r,units={})=>({status:M.statusOf(r),band:M.bandText(r),bandReason:M.bandReason(r),rows:M.parameterRows(r,{units}),
 correlation:M.correlationRows(r),goodness:M.goodnessLines(r),misfit:M.misfitOf(r),identifiability:M.identifiabilityLines(r),summary:M.summaryLines(r),starts:M.startLines(r),
 warnings:M.runWarningLines?.(r)??null,note:M.intervalNoteOf?.(r)??null,svg:M.plotSvg(M.plotOf(r)),
 strict:M.strictRefusal?.(r)?M.refusalLines(M.strictRefusal(r)):null});
let answer;
const a=request.action;
if(a==='spec')answer=M.specOf(request.inputs);
else if(a==='format')answer=request.values.map(v=>M.formatNumber(v).text);
else if(a==='plot')answer=M.plotOf(M.checkRecord(request.record),{band:request.band??true});
else if(a==='view')answer=view(M.checkRecord(request.record),request.units??{});
else if(a==='session'){
 const text=M.writeSession({document:request.document,spec:request.spec,csvText:request.csvText,runs:request.runs});
 const back=M.readSession(text);
 answer={text,records:back.runs.map(r=>JSON.stringify(r)),csvText:back.csvText,views:back.runs.map(r=>view(r))};
}else if(a==='left_out'){
 M.setLanguage(request.lang??'en');
 const r=M.checkRecord(request.record);
 answer={line:M.leftOutLine(r),svg:M.plotSvg(M.plotOf(r)),missing:M.missingKeys('ko')};
}else throw new Error(`unknown action ${a}`);
process.stdout.write(JSON.stringify(answer));
