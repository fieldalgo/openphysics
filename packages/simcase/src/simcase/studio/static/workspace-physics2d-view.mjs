// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: its page in the workspace (the Model library's "2D physics" card). The page is a shell over the
// registered adapters (workspace-physics2d.mjs; the flow adapter first, then conjugate heat, porous media and semiconductors): it opens a shipped example, a document or a
// session; edits values through the adapter's setters (refused in named words before the document changes; the
// check's refusal shown at the row its path names); runs (POST /api/physics2d/run, a child process that Cancel
// ends), then the run's record; draws the field map on its own canvas (zoom and pan, by pointer and keyboard), the
// arrows and streamlines of the record's vector field, the probe, the boundary table, the balance and the
// convergence history, the states and the curve and the record's warnings (each names the tree row of its path, which the tree marks); for a
// transient run, a time slider (the last instant first) shows the fields, arrows, rows and values at an instant and
// the history draws each boundary's series against time; labels every result out of date after an edit; saves and
// opens sessions.
import {acceptanceKeeper} from './workspace-accepted.mjs';
import {warningSentence} from './workspace-warnings.mjs';
// the page lists the warnings itself: each links its tree row
import {addWords} from './workspace-cad-ko.mjs';
import {W,words,sig,registerAdapter,adapters,typesOf,adapterFor,entryOf,matches,staleLabel,meshOf,fieldSpec,fieldModel,
 makeTransform,paintField,arrowsOf,streamline,probeText,boundaryTable,balanceText,valueRows,historyOf,colourOf,warningsOf,tablesOf,
 instantsOf,atInstant,instantText,keptText,stoppedLines,
 fieldsOf,fieldInGroup,curveModel,curveSvg,curveText,nearestPoint,
 ARROW_SPACING_PX} from './workspace-physics2d.mjs';
import {FLOW_ADAPTER} from './workspace-physics2d-flow.mjs';
import {CONJUGATE_ADAPTER} from './workspace-physics2d-conjugate.mjs';
import {POROUS_ADAPTER} from './workspace-physics2d-porous.mjs';
import {SEMICONDUCTOR_ADAPTER} from './workspace-physics2d-semiconductor.mjs';
import {TOPOLOGY_ADAPTER,HOMOGENIZATION_ADAPTER} from './workspace-physics2d-solids.mjs';
import {ACTUATION_ADAPTER} from './workspace-physics2d-actuation.mjs';
import {writePhysics2dSession,readPhysics2dSession,sessionFileName} from './workspace-physics2d-session.mjs';
import {drawPanel,notApplied,keptTexts} from './workspace-keep-field.mjs';
import {unsavedWork,savedRefused} from './workspace-unsaved.mjs';

registerAdapter(FLOW_ADAPTER);
registerAdapter(CONJUGATE_ADAPTER);
registerAdapter(POROUS_ADAPTER);
registerAdapter(SEMICONDUCTOR_ADAPTER);
registerAdapter(TOPOLOGY_ADAPTER);
registerAdapter(HOMOGENIZATION_ADAPTER);
registerAdapter(ACTUATION_ADAPTER);
// the Korean page lists every problem type
const kindNames=words=>Object.fromEntries(Object.entries(words).filter(([k])=>k==='kind'||k.startsWith('kind_')));
for(const a of adapters())addWords(kindNames(a.words.en),kindNames(a.words.ko));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=200,SILENT_MS=1000,MAX_SILENT_POLLS=30,MAX_RECORDS=4,LONG_MS=15*60*1000;

const SERIES_COLOURS=['#2f5f9e','#b5452b','#3c7d3a','#7a4ea0','#a1761b','#2b7f86'];
/** A transient history: each series against time, a shared axis, a legend; the shown instant marked. */
export function seriesSvg(h,{width=360,height=170,at=null}={}){
 if(!h||!h.series?.length)return '';
 const all=h.series.flatMap(s=>s.points),xs=all.map(p=>p[0]),ys=all.map(p=>p[1]);
 const x0=Math.min(...xs),x1=Math.max(...xs),lo=Math.min(...ys,0),hi=Math.max(...ys,0);
 const x=t=>40+(width-50)*(x1>x0?(t-x0)/(x1-x0):0.5),y=v=>10+(height-46)*(hi>lo?(hi-v)/(hi-lo):0.5);
 const label=`${h.title}: `+h.series.map(s=>`${s.name} from ${sig(s.points[0][1],3)} to ${sig(s.points.at(-1)[1],3)} ${h.unit}`).join('; ');
 return `<svg class="p2d-history" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(label)}">`+
  `<line x1="40" x2="${width-10}" y1="${y(0).toFixed(1)}" y2="${y(0).toFixed(1)}" stroke="#c8ccd2"/>`+
  h.series.map((s,i)=>`<polyline fill="none" stroke="${SERIES_COLOURS[i%SERIES_COLOURS.length]}" stroke-width="1.5" points="${s.points.map(([t,v])=>`${x(t).toFixed(1)},${y(v).toFixed(1)}`).join(' ')}"/>`).join('')+
  (at!==null?`<line data-p2d-history-at x1="${x(at).toFixed(1)}" x2="${x(at).toFixed(1)}" y1="10" y2="${height-36}" stroke="#111827" stroke-dasharray="3 2"/>`:'')+
  [hi,lo].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">${sig(v,3)}</text>`).join('')+
  `<text x="${width/2}" y="${height-24}" font-size="10" text-anchor="middle">${esc(`t (${h.x.unit}), ${sig(x0,3)} to ${sig(x1,3)}; ${h.unit}`)}</text>`+
  h.series.map((s,i)=>`<text x="${40+i*Math.floor((width-50)/Math.max(1,h.series.length))}" y="${height-6}" font-size="10" fill="${SERIES_COLOURS[i%SERIES_COLOURS.length]}">${esc(s.name)}</text>`).join('')+`</svg>`;
}

/** The current–voltage history (ivOf): log10 |I| of the points above their rounding scale, the sign kept (a negative
 * current a hollow marker on a dashed line); the points at or below their scale grey at the bottom edge, at their
 * voltage, outside the range; the shown point marked. No curve when no point is above its scale. */
export function ivSvg(h,{width=360,height=180,at=null}={}){
 if(!h)return '';
 if(h.none)return `<p class="note" data-p2d-iv-none>${esc(W.iv_none)}</p>`+(h.zeros.length?`<p class="note" data-p2d-iv-legend>${esc(h.zeros.join(' · '))}</p>`:'');
 const xs=h.x.values,x0=Math.min(...xs),x1=Math.max(...xs),{lo,hi}=h.range,bottom=height-40;
 const x=v=>44+(width-54)*(x1>x0?(v-x0)/(x1-x0):0.5),y=v=>10+(bottom-16)*(hi>lo?(hi-v)/(hi-lo):0.5);
 const drawn=h.series.filter(s=>!s.zero);
 let body='';
 drawn.forEach((s,si)=>{const colour=SERIES_COLOURS[si%SERIES_COLOURS.length],above=s.points.filter(p=>!p.below&&Math.abs(p.current)>p.scale);
  for(let k=1;k<above.length;k++){const a=above[k-1],b=above[k],neg=a.current<0||b.current<0;
   body+=`<line x1="${x(a.x).toFixed(1)}" y1="${y(Math.log10(Math.abs(a.current))).toFixed(1)}" x2="${x(b.x).toFixed(1)}" y2="${y(Math.log10(Math.abs(b.current))).toFixed(1)}" stroke="${colour}" stroke-width="1.5"${neg?' stroke-dasharray="4 3" data-p2d-iv-dashed':''}/>`;}
  for(const p of s.points){const tip=`${s.name} at ${sig(p.x,4)}${h.x.unit?` ${h.x.unit}`:''}: I = ${sig(p.current)} ${h.unit} (rounding scale ${sig(p.scale,3)} ${h.unit})`;
   if(p.below||!(Math.abs(p.current)>p.scale))body+=`<circle cx="${x(p.x).toFixed(1)}" cy="${bottom}" r="3" fill="#9ca3af" data-p2d-iv-point="${esc(s.name)}:${p.i}" data-below="true"><title>${esc(tip)}</title></circle>`;
   else body+=`<circle cx="${x(p.x).toFixed(1)}" cy="${y(Math.log10(Math.abs(p.current))).toFixed(1)}" r="3" fill="${p.current<0?'#ffffff':colour}" stroke="${colour}" stroke-width="1.5" data-p2d-iv-point="${esc(s.name)}:${p.i}" data-below="false" data-negative="${p.current<0}"><title>${esc(tip)}</title></circle>`;}
 });
 const label=`${h.title}: `+drawn.map(s=>`${s.name} ${s.points.map(p=>p.below?'below rounding':sig(p.current,3)).join(', ')}`).join('; ');
 return `<svg class="p2d-history" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(label)}" data-p2d-iv>`+
  `<line x1="44" x2="${width-10}" y1="${bottom}" y2="${bottom}" stroke="#c8ccd2"/>`+body+
  (at!==null?`<line data-p2d-history-at x1="${x(at).toFixed(1)}" x2="${x(at).toFixed(1)}" y1="10" y2="${bottom}" stroke="#111827" stroke-dasharray="3 2"/>`:'')+
  [hi,lo].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">1e${sig(v,3)}</text>`).join('')+
  `<text x="${width/2}" y="${height-24}" font-size="10" text-anchor="middle">${esc(words('iv_axis',{x:`${h.x.label} ${sig(x0,3)} to ${sig(x1,3)}${h.x.unit?` ${h.x.unit}`:''}`,unit:h.unit}))}</text>`+
  drawn.map((s,i)=>`<text x="${44+i*Math.floor((width-54)/Math.max(1,drawn.length))}" y="${height-6}" font-size="10" fill="${SERIES_COLOURS[i%SERIES_COLOURS.length]}">${esc(s.name)}</text>`).join('')+`</svg>`+
  `<p class="note" data-p2d-iv-legend>${esc([W.iv_negative,W.iv_below,...h.zeros].join(' · '))}</p>`;
}

/** A log-axis line of the convergence history as SVG. */
export function historySvg(h,{width=320,height=150}={}){
 if(h?.series)return seriesSvg(h,{width,height});
 if(!h||!h.points.length)return '';
 const ys=h.points.map(([,v])=>h.log?Math.log10(Math.max(v,1e-300)):v),lo=Math.min(...ys),hi=Math.max(...ys),n=h.points.length;
 const x=i=>36+(width-46)*(n>1?i/(n-1):0.5),y=v=>10+(height-36)*(hi>lo?(hi-v)/(hi-lo):0.5);
 const ticks=h.log?[...new Set([Math.floor(lo),Math.ceil(hi)])]:[lo,hi];
 return `<svg class="p2d-history" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(h.title)}: ${h.points.map(([i,v])=>`${i}: ${sig(v,3)}`).join(', ')}">`+
  `<polyline fill="none" stroke="#2f5f9e" stroke-width="1.5" points="${ys.map((v,i)=>`${x(i).toFixed(1)},${y(v).toFixed(1)}`).join(' ')}"/>`+
  ys.map((v,i)=>`<circle cx="${x(i).toFixed(1)}" cy="${y(v).toFixed(1)}" r="2.5" fill="#2f5f9e"/>`).join('')+
  ticks.map(t=>`<text x="2" y="${(y(t)+4).toFixed(1)}" font-size="10">${h.log?`1e${t}`:sig(t,3)}</text>`).join('')+
  `<text x="${width/2}" y="${height-4}" font-size="10" text-anchor="middle">${h.points[0][0]===1?`step (1…${n})`:esc(words('history_step',{first:h.points[0][0],last:h.points.at(-1)[0]}))}</text></svg>`;
}

/** The helpers an adapter's settingsOf writes its forms with ({esc, input, select, form, refusedAt}); ``refusal(row)``
 * gives the refusal's words shown at a row, or null. Exported so that a test drives each adapter's real forms. */
export function settingsHelpers(refusal=()=>null){
 return {esc,
  input:(name,label,value,extra='')=>`<label>${esc(label)} <input name="${esc(name)}" value="${esc(value??'')}" spellcheck="false" aria-label="${esc(label)}"${extra}></label>`,
  select:(name,label,options,value)=>`<label>${esc(label)} <select name="${esc(name)}" aria-label="${esc(label)}">${options.map(([v,t])=>`<option value="${esc(v)}"${v===value?' selected':''}>${esc(t)}</option>`).join('')}</select></label>`,
  form:(attr,legend,body)=>`<form ${attr}><fieldset><legend>${esc(legend)}</legend>${body}<button type="submit">Apply</button></fieldset></form>`,
  refusedAt:row=>{const detail=refusal(row);return detail?`<p class="m3-refused p2d-refused" role="alert" data-p2d-refused="${esc(row)}">${esc(detail)}</p>`:'';}};
}

export function createPhysics2dView(ctx){
 const $=ctx.$;
 // numbers: each kept record's run number, counted from the document's opening (the page keeps the last MAX_RECORDS)
 let numbers=[],runCount=0;
 const keeper=acceptanceKeeper(),written=()=>keeper.written(doc);      // doc has plain values; written() is what leaves the page
 let visible=false,doc=null,model=null,title='',examples=null,records=[],viewed=null,field=null,running=null,message='',refusal=null,checked=null,
  selection='type',probe='',showArrows=true,showMesh=null,clickMode='probe',seeds=[],lines=[],zoom=1,center=null,resize=null,instant=null,colourRange='all',group=0,point=null,
  leaving=Promise.resolve();   // settles once the server has ended the run open() left behind; a new run waits for it (one run at a time)
 const say=(text,kind='')=>{message=text;ctx.notice?.(text,kind);};
 // what is typed and not applied, by row: kept while another row, tab or page is shown
 const texts=keptTexts({row:()=>selection,show:row=>{selection=row;if(ctx.ui.page==='Applications')ctx.ui.page='Model';ctx.render();},
  over:text=>{if(message===text)message='';if($('file-status')?.firstChild?.data===text)ctx.notice?.('');}});
 const work=unsavedWork({text:()=>doc?JSON.stringify(written()):null,records:()=>records,typed:()=>texts.any(),title:()=>title,say:text=>{say(text);render();}});
 /** What Save says; again when the check of the document, asked before it, comes back with a refusal. */
 let savedFile=null;
 const saySaved=file=>{const said=savedRefused(file,refusal)??words('saved',{file});savedFile={file,said};say(said);ctx.onSaved?.();return said;};
 const saveChecked=()=>{if(savedFile&&message===savedFile.said&&savedRefused(savedFile.file,refusal))saySaved(savedFile.file);};
 const adapter=()=>doc?adapterFor(doc):adapters()[0];
 async function loadExamples(){
  if(examples)return examples;
  const lists=await Promise.all(adapters().map(async a=>{
   const reply=await fetch(a.examplesUrl,{credentials:'same-origin'});
   if(!reply.ok)throw new Error('The shipped examples could not be read.');
   return (await reply.json()).map(x=>({...x,adapter:a.id}));}));
  examples=lists.flat();return examples;
 }
 async function check(){
  const asked=doc,within=model;refusal=null;
  try{const answer=await ctx.request('/api/physics2d/check',{doc:written()});if(asked!==doc||within!==model)return;checked=answer;
   if(!answer.ok)refusal={detail:answer.detail,path:keeper.shownPath(answer.path),code:answer.code};}
  catch(e){if(asked===doc&&within===model)refusal={detail:e.message};}
  saveChecked();render();
 }
 function open(next,{asTitle=null,runs=[],recovered=false}={}){
  adapterFor(next);const left=leaveRun();resize?.disconnect();resize=null;
  model={};message=left?W.run_left:'';doc=keeper.open(JSON.parse(JSON.stringify(next)));title=asTitle||doc.name||W.app;records=runs.slice();viewed=records.length?records.length-1:null;
  numbers=records.map((_,i)=>i+1);runCount=records.length;texts.clear();work.opened({recovered});
  field=null;probe='';seeds=[];lines=[];zoom=1;center=null;showMesh=null;point=null;visible=true;ctx.onShow?.();selection='type';checked=null;ctx.ui.page='Model';if(left)ctx.notice?.(message,'');check();render();
  return left;
 }
 function edit(fn,announce=''){
  try{const next=keeper.edited(fn,doc);adapterFor(next);doc=next;message=[announce,keeper.dropped()].filter(Boolean).join(' ');check();}
  catch(e){say(e.message,'error');render();}
 }
 const record=()=>viewed===null?null:records[viewed];
 /** The shown record at the slider's instant (the last instant first); a record without time is itself. */
 const shownAt=rec=>{const n=instantsOf(rec);if(!n)return rec;if(instant===null||instant>=n)instant=n-1;return atInstant(rec,instant);};
 /** The tree rows the shown record's warnings name ({row: codes}), when that record was run on this document. */
 function warnedRows(){
  const rec=record(),out=new Map();
  if(!rec||!doc||!matches(rec,written()))return out;
  for(const w of warningsOf(rec)){if(w.path===null)continue;const row=adapter().rowOfPath(doc,w.path);out.set(row,out.has(row)?`${out.get(row)}, ${w.code}`:w.code);}
  return out;
 }
 /** S0: a job belongs to the document it was started from: `model` names the opened document, `doc` its values at the
  *  start. Another document opened: nothing of it is kept. The same one edited since: its record is kept (labelled out
  *  of date), and its refusal is told as the earlier text's and put at no row. */
 async function run(){
  if(running)return say(W.running);
  if(!doc)return;
  const kept=notApplied($('inspector'),'run',texts);if(kept)return say(kept,'error');
  if(refusal)return say(refusal.detail,'error');
  const job=running={model,doc,sent:written(),id:null,stop:false,since:Date.now()},before=leaving;let cancelled=false;job.left=new Promise(r=>{job.ended=r;});render();
  const elsewhere=()=>job.model!==model,lateSay=()=>{if(!running){say(W.run_elsewhere);render();}};
  try{
   await before;                                   // the server runs one at a time: the run left behind ends first
   if(job.stop){cancelled=true;return;}
   job.id=(await ctx.request('/api/physics2d/run',{doc:job.sent})).run;
   if(job.stop){                                   // cancelled, or left behind, before the server had named the run
    if(elsewhere())await stopOnServer(job).catch(()=>{});else await stopOnServer(job);
    job.ended();}
   const url=`/api/physics2d/runs/${encodeURIComponent(job.id)}`;let status,silent=0,told=false;
   for(;;){
    try{status=await ctx.get(url);silent=0;}
    catch(e){if(!(e instanceof TypeError))throw e;if(++silent>MAX_SILENT_POLLS)throw new Error(W.no_answer);}
    if(silent===0&&status.status!=='running')break;
    if(!told&&Date.now()-job.since>LONG_MS){told=true;if(running===job){say(W.still_running);render();}}
    await new Promise(r=>setTimeout(r,silent?SILENT_MS:POLL_MS));
   }
   cancelled=status.status==='cancelled';
   if(cancelled)return;
   if(elsewhere()){lateSay();return;}
   if(status.status!=='done'){
    const e=status.error||{};
    if(doc!==job.doc)return say(words('run_refused_edited',{detail:e.detail||'The run failed.'}),'error');
    if(e.path!==undefined&&e.path!==null){refusal={detail:e.detail,path:keeper.shownPath(e.path),code:e.code,...(e.stopped?{stopped:e.stopped}:{})};
     selection=adapter().rowOfPath(doc,e.stopped?.contact?`${e.path}.${e.stopped.contact}`:e.path);}
    throw new Error(e.detail||'The run failed.');
   }
   const rec=await ctx.get(`${url}/record`);
   if(elsewhere()){lateSay();return;}
   records.push(rec);numbers.push(++runCount);if(records.length>MAX_RECORDS){records.shift();numbers.shift();}viewed=records.length-1;field=rec.default_field;probe='';seeds=[];lines=[];instant=null;point=null;
   say(ownerOf(rec)?.runWords?.(rec,runCount,sig(status.seconds,3))??words(rec.warnings?.length?'run_warned':'run_done',{n:runCount,seconds:sig(status.seconds,3),warnings:rec.warnings?.length}));
  }catch(e){if(elsewhere())lateSay();else say(e.message,'error');}
  finally{
   job.ended();
   if(running===job){running=null;if(cancelled)say(W.cancelled);render();}
  }
 }
 /** the adapter that wrote a record */
 const ownerOf=rec=>adapters().find(a=>a.id===rec.adapter);
 const stopOnServer=job=>ctx.request(`/api/physics2d/runs/${encodeURIComponent(job.id)}/cancel`,{});
 async function cancel(){
  const job=running;if(!job)return;
  job.stop=true;
  try{if(job.id)await stopOnServer(job);}
  catch(e){if(running===job)say(e.message,'error');}
 }
 /** Another document is opened: its page starts without the run of the one before, which is cancelled. True if one ran. */
 function leaveRun(){
  const job=running;if(!job)return false;
  running=null;job.stop=true;leaving=job.left;
  if(job.id)stopOnServer(job).catch(()=>{}).then(job.ended);       // refused or unanswered: the next Run says that one is still running
  return true;
 }
 const download=(text,name)=>{const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/json'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);};
 /** What it said when the file was written, or null. */
 function saveSession(){
  const kept=notApplied($('inspector'),'save',texts);if(kept){say(kept,'error');return null;}
  try{const text=writePhysics2dSession(written(),records),name=sessionFileName(title);download(text,name);work.saved();return saySaved(name);}
  catch(e){say(e.message,'error');return null;}
 }
 async function openFile(file,asSession){
  try{
   const tree=JSON.parse(await file.text()),s=asSession?readPhysics2dSession(tree):{document:tree,runs:[]};
   adapterFor(s.document);if(!work.mayReplace())return;
   const left=open(s.document,{asTitle:file.name,runs:s.runs});
   say(words('opened',{file:file.name})+(left?`. ${W.run_left}`:''));
  }catch(e){say(e.message,'error');}
 }

 // -- settings, through the adapter
 const helpers=settingsHelpers(row=>refusal&&adapter().rowOfPath(doc,refusal.path)===row?refusal.detail:null);
 /** A sweep that stopped: its lines (stoppedLines), as a warning block under the refusal. */
 const stoppedHtml=st=>`<div class="p2d-warnings" role="alert" data-p2d-stopped><strong>${esc(W.stopped_title)}</strong>${stoppedLines(st).map(l=>`<p data-p2d-stopped-line>${esc(l)}</p>`).join('')}</div>`;
 function settings(){
  if(!doc)return `<p>${esc(W.card_description)}</p>`;
  const a=adapter(),{e}=entryOf(doc),parts=[`<h3>${esc(a.kindWords(e.type))}</h3>`];
  parts.push(a.settingsOf(doc,selection,helpers,record()));
  if(refusal&&!parts.join('').includes('data-p2d-refused'))parts.push(`<p class="m3-refused" role="alert" data-p2d-refused="">${esc(refusal.detail)}</p>`);
  if(refusal?.stopped)parts.push(stoppedHtml(refusal.stopped));
  for(const line of a.checkLines(checked))parts.push(`<p class="note" data-p2d-check-line>${esc(line)}</p>`);
  if(checked?.ok&&checked.estimated_triangles)parts.push(`<p class="note" data-p2d-estimate>${esc(words(checked.estimated_seconds===undefined?'estimate_triangles':'estimate',{triangles:checked.estimated_triangles,seconds:sig(checked.estimated_seconds,2)}))}</p>`);
  if(message)parts.push(`<p role="status" data-p2d-status>${esc(message)}</p>`);
  return parts.join('');
 }
 /** the model tree: role=tree, one tab stop, arrows, Home/End, Enter/Space (K2) */
 function drawTree(){
  const host=$('tree');
  if(!doc){host.innerHTML='';return;}
  const rows=adapter().treeRows(doc,refusal,record()),warned=warnedRows();
  if(!rows.some(([k])=>k===selection))selection=rows[0][0];
  host.innerHTML=`<ul class="mag-tree p2d-tree" role="tree" aria-label="${esc(W.app)}">`+rows.map(([key,label,text])=>
   `<li role="treeitem" aria-selected="${key===selection}" tabindex="${key===selection?0:-1}" data-p2d-select="${esc(key)}"${warned.has(key)?` class="p2d-warned" data-p2d-warned="${esc(warned.get(key))}"`:''}>${esc(label)} <span class="tree-detail">${esc(text)}</span>${warned.has(key)?` <span class="p2d-warn-mark" aria-label="${esc(W.warnings)}: ${esc(warned.get(key))}">⚠</span>`:''}</li>`).join('')+`</ul>`;
  const items=[...host.querySelectorAll('[data-p2d-select]')];
  const choose=el=>{selection=el.dataset.p2dSelect;message='';render();requestAnimationFrame(()=>$('tree').querySelector(`[data-p2d-select="${CSS.escape(selection)}"]`)?.focus());};
  items.forEach((el,i)=>{el.onclick=()=>choose(el);el.onkeydown=ev=>{const k=ev.key;let next=null;
   if(k==='ArrowDown')next=items[Math.min(items.length-1,i+1)];else if(k==='ArrowUp')next=items[Math.max(0,i-1)];else if(k==='Home')next=items[0];else if(k==='End')next=items.at(-1);
   else if(k==='Enter'||k===' '){ev.preventDefault();choose(el);return;}else return;
   ev.preventDefault();items.forEach(x=>x.tabIndex=-1);next.tabIndex=0;next.focus();};});
 }

 // -- graphics
 function toolbar(){
  const types=typesOf(),current=doc?entryOf(doc).e.type:null;
  return `<div class="mag-toolbar p2d-toolbar"><label>${esc(W.problem_types)} <select data-p2d-type>${types.map(t=>`<option value="${esc(t)}"${t===current?' selected':''}>${esc(adapters().find(a=>a.types.includes(t)).kindWords(t))}</option>`).join('')}</select></label>`+
   `<label>${esc(W.open_example)} <select data-p2d-example><option value="">—</option>${(examples||[]).map((x,i)=>`<option value="${i}">${esc(x.title)}</option>`).join('')}</select></label>`+
   `<label>${esc(W.open_file)} <input type="file" accept=".json,application/json" data-p2d-file></label>`+
   `<label>${esc(W.open_session)} <input type="file" accept=".json,application/json" data-p2d-session></label>`+
   `<button type="button" data-p2d-run${running||!doc?' disabled':''}>${esc(running?W.running:W.run)}</button>`+
   `<button type="button" data-p2d-cancel${running?'':' hidden'}>${esc(W.cancel)}</button>`+
   `<button type="button" data-p2d-save${doc?'':' disabled'}>${esc(W.save_session)}</button></div>`;
 }
 function results(whole){
  const rec=shownAt(whole),n=numbers[viewed],ok=matches(rec,written()),count=instantsOf(whole),owner=ownerOf(rec);
  let html=`<p class="p2d-run-label${ok?owner?.resultsOf?' p2d-plain':'':' p2d-stale'}" role="status" data-p2d-stale="${ok?'false':'true'}">${esc(staleLabel(rec,written(),n))}</p>`;
  if(!field||!rec.fields.some(f=>f.name===field))field=rec.default_field;
  const spec=fieldSpec(rec,field);if(spec.group!==undefined)group=spec.group;
  html+=owner?.resultsOf?.(rec)??'';
  if(rec.curve)html+=curveHtml(rec,owner);
  html+=owner?.tablesOf?.(rec)??'';
  html+=`<div class="mag-menus p2d-menus">${rec.groups?.some(g=>g.available)?`<label>${esc(W.group)} <select data-p2d-group>${rec.groups.map((g,i)=>`<option value="${i}"${i===group?' selected':''}${g.available?'':' disabled'}>${esc(owner?.groupTitle?.(g)??g.title)}</option>`).join('')}</select></label>`:''}`+
   `<label>${esc(W.field)} <select data-p2d-field>${fieldsOf(rec,group).map(f=>`<option value="${esc(f.name)}"${f.name===field?' selected':''}>${esc(f.title)}${f.unit?` (${esc(f.unit)})`:''}</option>`).join('')}</select></label>`+
   (rec.vector?`<label><input type="checkbox" data-p2d-arrows${showArrows?' checked':''}> ${esc(W.arrows)}</label>`+
    `<fieldset class="p2d-click"><legend>${esc(W.click_mode)}</legend><label><input type="radio" name="p2d-click" value="probe" data-p2d-click${clickMode==='probe'?' checked':''}> ${esc(W.click_probe)}</label> <label><input type="radio" name="p2d-click" value="seed" data-p2d-click${clickMode==='seed'?' checked':''}> ${esc(W.click_seed)}</label></fieldset>`+
    `<button type="button" data-p2d-clear${lines.length?'':' disabled'}>${esc(W.clear_streamlines)}</button>`:'')+
   (count?`<label class="p2d-time">${esc(whole.sweep?W.sweep:W.time)} <input type="range" min="0" max="${count-1}" step="1" value="${instant}" data-p2d-time aria-valuetext="${esc(instantText(whole,instant))}"></label> <span data-p2d-time-label aria-live="polite">${esc(instantText(whole,instant))}</span>`+(keptText(whole)?` <span class="note" data-p2d-kept>${esc(keptText(whole))}</span>`:'')+` <label>${esc(W.colour_range)} <select data-p2d-range><option value="all"${colourRange==='all'?' selected':''}>${esc(words(whole.sweep?'range_all_points':'range_all',{n:count}))}</option><option value="instant"${colourRange==='instant'?' selected':''}>${esc(whole.sweep?W.range_point:W.range_instant)}</option></select></label>`:'')+
   (meshed(rec)?`<label><input type="checkbox" data-p2d-mesh${meshOn(rec)?' checked':''}> ${esc(W.mesh_lines)}</label>`:'')+
   `<button type="button" data-p2d-zoom="in" aria-label="${esc(W.zoom_in)}">+</button><button type="button" data-p2d-zoom="out" aria-label="${esc(W.zoom_out)}">−</button><button type="button" data-p2d-zoom="fit">${esc(W.zoom_reset)}</button></div>`+
   (spec.note?`<p class="note">${esc(spec.note)}</p>`:'')+
   `<div class="shell-stage p2d-stage"><canvas class="shell-canvas p2d-canvas" data-p2d-canvas tabindex="0" aria-describedby="p2d-view-help"></canvas><div class="shell-bar" data-p2d-bar></div></div>`+
   `<p class="note" data-p2d-flat hidden></p><p class="note" data-p2d-range-note hidden></p><p class="note" data-p2d-log-note hidden></p><p class="note" data-p2d-mask-note hidden></p><p class="note" id="p2d-view-help">${esc(rec.vector?W.view_help:W.view_help_scalar)}</p><p class="note" data-p2d-probe aria-live="polite">${esc(probe||W.probe)}</p>`;
  for(const t of tablesOf(rec))html+=`<h3>${esc(t.title)}</h3><div class="p2d-table"><table class="mag-values" data-p2d-tensor><thead><tr>${t.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${t.rows.map(r=>`<tr>${r.map((v,i)=>i?`<td>${esc(v)}</td>`:`<th scope="row">${esc(v)}</th>`).join('')}</tr>`).join('')}</tbody></table></div><p class="note">${esc(t.note)}</p>`;
  const table=boundaryTable(rec);
  if(table)html+=`<h3>${esc(W.boundaries)}</h3><div class="p2d-table"><table class="mag-values" data-p2d-boundaries><thead><tr>${table.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${table.rows.map((r,k)=>`<tr data-p2d-row="${esc(r[0])}"${table.marks?.[k]?.length?` class="p2d-warned" data-p2d-row-warned="${esc(table.marks[k].join('; '))}"`:''}>${r.map((v,i)=>i?`<td>${esc(v)}</td>`:`<th scope="row">${esc(v)}</th>`).join('')}</tr>`).join('')}</tbody></table></div>`+(table.note?`<p class="note" data-p2d-force-note>${esc(table.note)}</p>`:'');
  const warnings=warningsOf(rec);
  if(warnings.length)html+=`<h3>${esc(W.warnings)}</h3><ul class="p2d-warnings" data-p2d-warnings>${warnings.map(w=>`<li data-p2d-warning="${esc(w.code)}"><strong>${esc(w.code)}</strong> ${esc(warningSentence(w))}${w.path===null?'':` <button type="button" class="link-button" data-p2d-warning-row="${esc(adapter().rowOfPath(doc,w.path))}">${esc(words('warning_at',{path:w.path}))}</button>`}</li>`).join('')}</ul>`;
  const balance=balanceText(rec);if(balance)html+=`<p data-p2d-balance><strong>${esc(W.balance)}:</strong> ${esc(balance)}</p>`;
  const h=historyOf(rec);if(h?.form==='iv')html+=`<h3>${esc(W.over_sweep)}</h3><p class="note">${esc(h.title)}</p>${ivSvg(h,{at:h.x.values[whole.sweep.points[instant].index]})}`;
  else if(h)html+=`<h3>${esc(h.series?W.over_time:W.history)}</h3><p class="note">${esc(h.title)}</p>${h.series?seriesSvg(h,{at:whole.time.values[instant]}):historySvg(h)}`;
  html+=`<h3>${esc(W.values)}</h3><table class="mag-values" data-p2d-values>${valueRows(rec).map(([a,b])=>`<tr><th>${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</table>`+(rec.values_note?`<p class="note" data-p2d-values-note>${esc(rec.values_note)}</p>`:'');
  return html;
 }
 /** The record's curve: its drawing, the adapter's words for its lines and marks, and the point being read. */
 function curveHtml(rec,owner){
  return `<h3>${esc(rec.curve.y.title)} – ${esc(rec.curve.x.title)}</h3><div class="p2d-curve-box" data-p2d-curve tabindex="0" role="group" aria-label="${esc(W.curve_help)}">${curveSvg(rec,point)}</div>`+
   (owner?.curveLegend?.(rec,curveModel(rec).above)??'')+`<p class="note">${esc(W.curve_help)}</p><p class="note" data-p2d-point aria-live="polite">${point===null?'':esc(curveText(rec,point))}</p>`;
 }
 function bindCurve(host,rec){
  const box=host.querySelector('[data-p2d-curve]');if(!box)return;
  const model=curveModel(rec),read=k=>{point=Math.min(model.points.length-1,Math.max(0,k));box.innerHTML=curveSvg(rec,point);host.querySelector('[data-p2d-point]').textContent=curveText(rec,point);};
  box.addEventListener('click',ev=>{const r=box.querySelector('svg').getBoundingClientRect(),s=model.box.width/r.width;read(nearestPoint(model,[(ev.clientX-r.left)*s,(ev.clientY-r.top)*s]));});
  box.addEventListener('keydown',ev=>{const k=ev.key,at=point??-1,next=k==='ArrowRight'||k==='ArrowUp'?at+1:k==='ArrowLeft'||k==='ArrowDown'?at-1:k==='Home'?0:k==='End'?model.points.length-1:null;
   if(next===null)return;ev.preventDefault();read(next);});
 }
 /** whether the page offers the mesh lines of a record: its adapter says so */
 const meshed=rec=>!!ownerOf(rec)?.meshLines;
 const meshOn=rec=>showMesh??ownerOf(rec).meshLines==='on';
 function draw(canvas,rec,name){
  const r=canvas.getBoundingClientRect(),dpr=globalThis.devicePixelRatio||1,w=Math.max(1,Math.round(r.width)),h=Math.max(1,Math.round(r.height));
  canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr);
  const g=canvas.getContext('2d');if(!g)return null;
  const mesh=meshOf(rec),tr=makeTransform(mesh.domain,canvas.width,canvas.height,{zoom,center,margin:12*dpr});
  const image=g.createImageData(canvas.width,canvas.height);
  for(let i=0;i<image.data.length;i+=4){image.data[i]=0xfb;image.data[i+1]=0xfc;image.data[i+2]=0xfd;image.data[i+3]=255;}
  paintField(image,rec,name,tr,{range:colourRange});g.putImageData(image,0,0);
  if(meshed(rec)&&meshOn(rec)){
   g.strokeStyle='rgba(31,41,55,0.35)';g.lineWidth=0.5*dpr;g.beginPath();
   for(let t=0;t<mesh.nt;t++){for(let k=0;k<4;k++){const i=mesh.tri[3*t+k%3],p=tr.toScreen([mesh.xy[2*i],mesh.xy[2*i+1]]);if(k)g.lineTo(p[0],p[1]);else g.moveTo(p[0],p[1]);}}
   g.stroke();
  }
  g.strokeStyle='#1f2937';g.lineWidth=1.5*dpr;g.beginPath();
  for(const [i,j] of mesh.segments){const a=tr.toScreen([mesh.xy[2*i],mesh.xy[2*i+1]]),b=tr.toScreen([mesh.xy[2*j],mesh.xy[2*j+1]]);g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1]);}
  g.stroke();
  if(rec.vector&&showArrows){
   g.strokeStyle='#111827';g.fillStyle='#111827';g.lineWidth=1*dpr;
   for(const a of arrowsOf(rec,tr,ARROW_SPACING_PX*dpr)){
    const dx=a.tip[0]-a.base[0],dy=a.tip[1]-a.base[1],L=Math.hypot(dx,dy);if(L<0.5)continue;
    const ux=dx/L,uy=dy/L,head=Math.min(5*dpr,L/3);
    g.beginPath();g.moveTo(a.base[0],a.base[1]);g.lineTo(a.tip[0],a.tip[1]);g.stroke();
    g.beginPath();g.moveTo(a.tip[0],a.tip[1]);g.lineTo(a.tip[0]-head*ux+head*0.5*uy,a.tip[1]-head*uy-head*0.5*ux);g.lineTo(a.tip[0]-head*ux-head*0.5*uy,a.tip[1]-head*uy+head*0.5*ux);g.closePath();g.fill();
   }
  }
  g.strokeStyle='#fefefe';g.lineWidth=2.5*dpr;
  for(const pass of [0,1]){if(pass){g.strokeStyle='#7a2e1f';g.lineWidth=1.25*dpr;}
   for(const l of lines){g.beginPath();l.points.forEach((p,k)=>{const s=tr.toScreen(p);if(k)g.lineTo(s[0],s[1]);else g.moveTo(s[0],s[1]);});g.stroke();}}
  for(const s of seeds){const p=tr.toScreen(s);g.fillStyle='#7a2e1f';g.beginPath();g.arc(p[0],p[1],3*dpr,0,2*Math.PI);g.fill();}
  return {tr,dpr};
 }
 function seed(rec,p){
  try{
   const line=streamline(rec,p);seeds.push(p);lines.push(line);
   probe=words('seed_stopped',{x:sig(p[0],4),y:sig(p[1],4),steps:line.steps,why:W[`why_${line.stopped}`]??line.stopped});
  }catch(e){say(e.message,'error');}
  render();
 }
 /** Another type of the same adapter changes the document; a type whose documents differ opens its first example. */
 function chooseType(type){
  if(doc&&adapter().types.includes(type)&&adapter().newType&&!adapter().opensExampleForType)return edit(x=>adapterFor(x).newType(x,type));
  // another adapter's type, or a type its adapter opens from an example: the first shipped example of that type
  // (an adapter's setters do not turn one problem into another)
  const a=adapters().find(x=>x.types.includes(type)),typeOf=x=>Object.values(x.document?.physics||{})[0]?.type;
  let i=(examples||[]).findIndex(x=>x.adapter===a?.id&&typeOf(x)===type);if(i<0)i=(examples||[]).findIndex(x=>x.adapter===a?.id);
  if(i>=0)open(examples[i].document,{asTitle:examples[i].title});else{say(`No shipped example of ${type}.`,'error');render();}
 }
 function graphics(host){
  const rec=record();
  let html=toolbar();
  if(running)html+=`<p role="status" data-p2d-running>${esc(W.running)}</p>`;
  if(doc)html+=`<p class="note" data-p2d-scope>${esc(words('page_scope',{types:typesOf().join(', ')}))}</p>`;
  if(rec)html+=results(rec);else if(doc)html+=`<p class="note">${esc(W.no_run)}</p>`;
  host.innerHTML=html;
  host.querySelector('[data-p2d-type]')?.addEventListener('change',ev=>chooseType(ev.target.value));
  host.querySelector('[data-p2d-example]')?.addEventListener('change',ev=>{const i=ev.target.value;if(i!==''&&work.mayReplace())open(examples[Number(i)].document,{asTitle:examples[Number(i)].title});});
  host.querySelector('[data-p2d-file]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,false);});
  host.querySelector('[data-p2d-session]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,true);});
  host.querySelector('[data-p2d-run]')?.addEventListener('click',()=>run());
  host.querySelector('[data-p2d-cancel]')?.addEventListener('click',()=>cancel());
  host.querySelector('[data-p2d-save]')?.addEventListener('click',()=>saveSession());
  if(!rec)return;
  host.querySelector('[data-p2d-time]')?.addEventListener('input',ev=>{instant=Number(ev.target.value);probe='';seeds=[];lines=[];render();
   requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-time]')?.focus());});
  host.querySelector('[data-p2d-field]')?.addEventListener('change',ev=>{field=ev.target.value;probe='';render();});
  host.querySelector('[data-p2d-range]')?.addEventListener('change',ev=>{colourRange=ev.target.value==='instant'?'instant':'all';render();});
  host.querySelector('[data-p2d-group]')?.addEventListener('change',ev=>{group=Number(ev.target.value);field=fieldInGroup(rec,field,group);probe='';render();});
  bindCurve(host,rec);
  host.querySelector('[data-p2d-arrows]')?.addEventListener('change',ev=>{showArrows=ev.target.checked;render();});
  host.querySelector('[data-p2d-mesh]')?.addEventListener('change',ev=>{showMesh=ev.target.checked;render();});
  host.querySelectorAll('[data-p2d-click]').forEach(r=>r.onchange=()=>{clickMode=r.value;});
  host.querySelector('[data-p2d-clear]')?.addEventListener('click',()=>{seeds=[];lines=[];render();});
  host.querySelectorAll('[data-p2d-warning-row]').forEach(b=>b.onclick=()=>{selection=b.dataset.p2dWarningRow;message='';render();
   requestAnimationFrame(()=>$('tree').querySelector(`[data-p2d-select="${CSS.escape(selection)}"]`)?.focus());});
  const at=shownAt(rec),canvas=host.querySelector('[data-p2d-canvas]'),model=fieldModel(at,field,{range:colourRange});
  const unit=model.unit?` ${model.unit}`:'';   // a dimensionless field (a Peclet number) has no unit
  const top=model.zero?`0${unit}`:`${sig(model.max)}${unit}`,bottom=model.zero?`0${unit}`:`${sig(model.min)}${unit}`;   // a uniform field reads its value
  host.querySelector('[data-p2d-bar]').innerHTML=`<span data-p2d-bar-max>${esc(top)}</span><span class="shell-gradient${model.flat?' p2d-flat':''}" aria-hidden="true"></span><span data-p2d-bar-min>${esc(bottom)}</span>`;
  const rangeLine=host.querySelector('[data-p2d-range-note]');if(rangeLine){rangeLine.hidden=!model.rangeNote;rangeLine.textContent=model.rangeNote??'';}
  if(model.ramp==='density')host.querySelector('.shell-gradient').classList.add('p2d-density');
  if(model.labels){
   host.querySelector('[data-p2d-bar]').innerHTML=`<ul class="p2d-legend">${model.labels.map(l=>`<li><span aria-hidden="true"></span>${esc(l)}</li>`).join('')}</ul>`;
   host.querySelectorAll('.p2d-legend span').forEach((s,i)=>{s.style.background=`rgb(${colourOf(i,model.min,model.max).join(',')})`;});
  }
  const flatLine=host.querySelector('[data-p2d-flat]');if(flatLine){flatLine.hidden=!model.flat;flatLine.textContent=model.flatNote;}
  for(const [sel,text] of [['[data-p2d-log-note]',model.logNote],['[data-p2d-mask-note]',model.maskNote?`${model.maskNote} (grey)`:'']]){const line=host.querySelector(sel);if(line){line.hidden=!text;line.textContent=text??'';}}
  canvas.setAttribute('aria-label',model.labels?`${model.title}: ${model.labels.join(', ')}`:model.flat?model.flatNote:`${model.title}${model.unit?` (${model.unit})`:''} from ${sig(model.min)} to ${sig(model.max)}${unit}`);
  const shown=field,redraw=()=>draw(canvas,at,shown);          // of the record on the page, whatever is opened next
  let view=redraw();
  resize?.disconnect();resize=new ResizeObserver(()=>{view=redraw();});resize.observe(canvas);
  const worldAt=ev=>{const r=canvas.getBoundingClientRect();return view.tr.toWorld([(ev.clientX-r.left)*view.dpr,(ev.clientY-r.top)*view.dpr]);};
  const zoomBy=(f,about=null)=>{const c=view.tr.center;const a=about??c;center=[a[0]+(c[0]-a[0])/f,a[1]+(c[1]-a[1])/f];zoom=Math.min(256,Math.max(0.25,zoom*f));view=redraw();};
  host.querySelectorAll('[data-p2d-zoom]').forEach(b=>b.onclick=()=>{const k=b.dataset.p2dZoom;if(k==='fit'){zoom=1;center=null;view=redraw();}else zoomBy(k==='in'?2:0.5);});
  let drag=null;
  canvas.addEventListener('pointerdown',ev=>{drag={x:ev.clientX,y:ev.clientY,moved:false,c:view.tr.center};canvas.setPointerCapture?.(ev.pointerId);});
  canvas.addEventListener('pointermove',ev=>{if(!drag)return;const dx=ev.clientX-drag.x,dy=ev.clientY-drag.y;if(Math.abs(dx)+Math.abs(dy)>3)drag.moved=true;
   if(drag.moved){const s=view.tr.scale/view.dpr;center=[drag.c[0]-dx/s,drag.c[1]+dy/s];view=redraw();}});
  canvas.addEventListener('pointerup',ev=>{const was=drag;drag=null;if(!was||was.moved)return;const p=worldAt(ev);
   if(clickMode==='seed'&&at.vector)seed(at,p);else{probe=probeText(at,shown,p);const line=host.querySelector('[data-p2d-probe]');if(line)line.textContent=probe;}});
  canvas.addEventListener('wheel',ev=>{ev.preventDefault();zoomBy(ev.deltaY>0?1/1.25:1.25,worldAt(ev));},{passive:false});
  canvas.addEventListener('keydown',ev=>{const k=ev.key,c=view.tr.center,step=0.1*Math.min(canvas.width,canvas.height)/view.tr.scale;
   if(k==='ArrowLeft')center=[c[0]-step,c[1]];else if(k==='ArrowRight')center=[c[0]+step,c[1]];else if(k==='ArrowUp')center=[c[0],c[1]+step];else if(k==='ArrowDown')center=[c[0],c[1]-step];
   else if(k==='+'||k==='='){ev.preventDefault();zoomBy(2);return;}else if(k==='-'){ev.preventDefault();zoomBy(0.5);return;}
   else if(k==='0'){zoom=1;center=null;}
   else if(k==='Enter'){ev.preventDefault();if(at.vector)seed(at,c);else{probe=probeText(at,shown,c);render();}return;}else return;
   ev.preventDefault();view=redraw();});
 }
 function render(){if(visible)ctx.render();}
 function renderPage(){
  const page=ctx.ui.page,main=document.querySelector('main');
  main.dataset.page=page;main.classList.toggle('connecting',false);main.classList.toggle('choosing',page==='Applications');
  $('view-title').textContent=page==='Applications'?'Model library':W.app;
  $('view-detail').textContent=page==='Applications'?'Choose a model':(doc?`${adapter().kindWords(entryOf(doc).e.type)} · ${title}`:W.card_status);
  document.querySelectorAll('[data-view]').forEach(b=>b.hidden=true);
  for(const id of ['run-optical','run-heat','run-joule','run-model3d','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
  $('breadcrumb').textContent=`${W.app} / ${selection}`;
  const note=document.querySelector('.workspace > .note');if(note)note.textContent=words('page_scope',{types:typesOf().join(', ')});
  drawTree();
  const inspector=$('inspector');drawPanel(inspector,title,`${page}/${selection}`,()=>{inspector.innerHTML=settings();if(doc)adapter().bindSettingsOf(inspector,edit);},()=>render(),texts);
  const host=$('canvas');
  if(page==='Applications'){resize?.disconnect();ctx.applications(host);return;}
  if(!examples)loadExamples().then(()=>render(),e=>say(e.message,'error'));
  graphics(host);
 }
 return {
  kind:'physics2d',active:()=>visible,
  /** whether the page has its Korean: its adapter has taught it to the language switch */
  korean:()=>visible&&!!doc&&!!adapter().korean,
  async openExample(index=0){const list=await loadExamples();open(list[index].document,{asTitle:list[index].title});},
  open,
  show(){visible=true;ctx.onShow?.();ctx.ui.page='Model';ctx.render();},
  leave(){texts.quiet();visible=false;resize?.disconnect();resize=null;},
  renderPage,run,cancel,
  /** whether the page holds what no file does (a reload asks), and the question before another document is opened;
   * documentSaved(file): a file with the document alone was written: what to say of a refusal in it, or null */
  unsaved:()=>work.any(),mayReplace:()=>work.mayReplace(),documentSaved:file=>{work.saved({runs:false});return savedRefused(file,refusal);},notApplied:does=>notApplied($('inspector'),does,texts),
  saveSession,document:()=>doc&&written(),records:()=>records.slice(),runNumbers:()=>numbers.slice(),refusal:()=>refusal,checked:()=>checked,
  selection:()=>selection,status:()=>message,edit,
  sessionText:()=>writePhysics2dSession(written(),records),
  title:()=>title,stamp:()=>JSON.stringify([written(),numbers]),
  recoveryText(limit){const text=writePhysics2dSession(written(),records);return text.length<=limit?{text,runs:records.length}:{text:writePhysics2dSession(written(),[]),runs:0};},
  streamlines:()=>lines.slice(),
 };
}
