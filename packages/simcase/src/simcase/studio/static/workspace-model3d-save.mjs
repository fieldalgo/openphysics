// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// File › Save of a 3D model over 16 MiB (S16; docs/packages/simcase/workspace.md, "3D models"). No
// format change: the session is model3d session version 1 (F2) and a run saved without its surface
// map is thermal-steady3d-run-v1's values-only form (F3, maps "not kept"), which every reader
// already takes. Under the limit Save writes writeModel3dSession's text, byte for byte, and asks
// nothing. Over it Save asks the "Session over 16 MiB" question, which names the runs Keep writes
// without maps; Keep keeps maps while the text
// fits, the run shown in Results first, then the others newest first, and writes every run from
// the first map that does not fit on without its map, even a run whose smaller map would have
// fitted (the rule of browser recovery, workspace-model3d-recovery.mjs). The tab keeps its maps.
import {writeModel3dSession,sessionParts,MODEL3D_SESSION_VERSION} from './workspace-model3d-session.mjs';
import {model3dRecoveryText,MAX_RECOVERY_BYTES} from './workspace-model3d-recovery.mjs';
import {sessionJson,byteLength,sizeText} from './workspace-multiphysics-session.mjs';

/** The Keep button of the "Session over 16 MiB" dialog for a 3D model. */
export const MODEL3D_KEEP_TEXT='Keep the maps that fit';
/** "Run 1", "Runs 1 and 2", "Runs 1, 2 and 3" (numbers: 1-based). */
export const runWords=numbers=>{const w=numbers.map(String);return (numbers.length>1?'Runs ':'Run ')+(w.length<3?w.join(' and '):w.slice(0,-1).join(', ')+' and '+w.at(-1));};
/** The question Save asks when the 3D session is over 16 MiB (bytes: its size with every map;
 * notKept: the runs, 1-based, that Keep then writes without their maps). */
export const model3dOverflowQuestion=(bytes,notKept)=>{const many=notKept.length>1;return `Session is ${sizeText(bytes)}; the limit is 16 MiB. Keep the maps that fit and save ${runWords(notKept)} without ${many?'their surface maps':'its surface map'}? ${many?'They keep their':'It keeps its'} temperatures, heat rates and mesh counts; Recompute brings a map back.`;};
/** What a session saved without some maps adds to its saved notice (numbers: the runs, 1-based). */
export const mapsNotKeptText=numbers=>numbers.length?` Maps not kept for ${runWords(numbers)}; ${numbers.length>1?'their':'its'} temperatures, heat rates and mesh counts were.`:'';
/** What Messages says after a 3D session Save: the saved line (where(result), from the app) with the
 * runs written without maps, or the delivery's not-written message (a cancelled or failed write is
 * said, as for the other models; before S16 the 3D session Save said nothing). */
export const model3dSessionSaveNotice=(result,notKept,where)=>result.written?`${where(result)}.${mapsNotKeptText(notKept)}${result.after||''}`:result.message;

/**
 * The text File › Save writes for a 3D model: {ok: true, text, bytes, notKept} where notKept are
 * the numbers (1-based) of the runs written without their maps; or {ok: false, question, bytes,
 * notKept} when the session is over 16 MiB and keep is false (Save asks first, naming the runs
 * Keep leaves without maps); or {ok: false, refusal} when even without every map it is over (not
 * reached with ten runs: a run is about 2.5 KB then). shown: the index of the run shown in
 * Results, or null. named: on Keep, the runs the question named (Studio always passes them); when the runs left without maps
 * are now others (another run shown, a run added), Save asks again instead of writing, so a file
 * never lacks a map the question did not name.
 */
export function model3dSaveText(document,records=[],{shown=null,keep=false,named=null}={}){
 // a STEP file text counts once (session version 3)
 const parts=sessionParts(document,records);
 const full={format:'openphysics-studio-session',version:MODEL3D_SESSION_VERSION,application:'model3d',document:parts.document,...(records.length?{runs:parts.runs}:{}),...(parts.texts?{texts:parts.texts}:{})};
 const bytes=byteLength(sessionJson(full));
 if(bytes<=MAX_RECOVERY_BYTES)return {ok:true,text:writeModel3dSession(document,null,records),bytes,notKept:[]};
 const out=model3dRecoveryText(document,records,{shown});
 if(!out.ok)return {ok:false,refusal:`The 3D model is ${sizeText(out.bytes)} without its maps, over the 16 MiB session limit.`};
 const notKept=out.notKept.map(name=>Number(name.slice(4)));
 const asked=named==null||named.length===notKept.length&&named.every((n,i)=>n===notKept[i]);
 if(!keep||!asked)return {ok:false,question:model3dOverflowQuestion(bytes,notKept),bytes,notKept};
 return {ok:true,text:out.text,bytes:out.bytes,notKept};
}
