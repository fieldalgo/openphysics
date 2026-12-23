// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: its page in the workspace (the Model library's "2D physics" card). The page is a shell over the
// registered adapters (workspace-physics2d.mjs; the flow adapter first): it opens a shipped example, a document or a
// session; edits values through the adapter's setters (refused in named words before the document changes; the
// check's refusal shown at the row its path names); runs (POST /api/physics2d/run, a child process that Cancel
// ends), then the run's record; draws the field map on its own canvas (zoom and pan, by pointer and keyboard), the
// arrows and streamlines of the record's vector field, the probe, the boundary table, the balance and the
// convergence history, the states and the curve; labels every result out of date after an edit; saves and opens sessions.
import {acceptanceKeeper} from './workspace-accepted.mjs';
import {warningsHtml} from './workspace-warnings.mjs';
import {addWords} from './workspace-cad-ko.mjs';
import {W,words,sig,registerAdapter,adapters,typesOf,adapterFor,entryOf,matches,staleLabel,meshOf,fieldSpec,fieldModel,
 makeTransform,paintField,arrowsOf,streamline,probeText,boundaryTable,balanceText,valueRows,historyOf,colourOf,tablesOf,
 fieldsOf,fieldInGroup,curveModel,curveSvg,curveText,nearestPoint,
 ARROW_SPACING_PX} from './workspace-physics2d.mjs';
import {FLOW_ADAPTER} from './workspace-physics2d-flow.mjs';
import {TOPOLOGY_ADAPTER,HOMOGENIZATION_ADAPTER} from './workspace-physics2d-solids.mjs';
import {ACTUATION_ADAPTER} from './workspace-physics2d-actuation.mjs';
import {writePhysics2dSession,readPhysics2dSession,sessionFileName} from './workspace-physics2d-session.mjs';

registerAdapter(FLOW_ADAPTER);registerAdapter(TOPOLOGY_ADAPTER);registerAdapter(HOMOGENIZATION_ADAPTER);registerAdapter(ACTUATION_ADAPTER);
// the Korean page lists every problem type
const kindNames=words=>Object.fromEntries(Object.entries(words).filter(([k])=>k.startsWith('kind_')));
for(const a of adapters())addWords(kindNames(a.words.en),kindNames(a.words.ko));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=200,SILENT_MS=1000,MAX_SILENT_POLLS=30,MAX_RECORDS=4,LONG_MS=15*60*1000;

/** A log-axis line of the convergence history as SVG. */
export function historySvg(h,{width=320,height=150}={}){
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

export function createPhysics2dView(ctx){
 const $=ctx.$;
 const keeper=acceptanceKeeper(),written=()=>keeper.written(doc);      // doc has plain values; written() is what leaves the page
 let visible=false,doc=null,model=null,leaving=Promise.resolve(),title='',examples=null,records=[],viewed=null,field=null,running=null,message='',refusal=null,checked=null,
  selection='type',probe='',showArrows=true,showMesh=null,clickMode='probe',seeds=[],lines=[],zoom=1,center=null,resize=null,group=0,point=null;
 const say=(text,kind='')=>{message=text;ctx.notice?.(text,kind);};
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
  const asked=doc;refusal=null;
  try{const answer=await ctx.request('/api/physics2d/check',{doc:written()});if(asked!==doc)return;checked=answer;
   if(!answer.ok)refusal={detail:answer.detail,path:keeper.shownPath(answer.path),code:answer.code};}
  catch(e){if(asked===doc)refusal={detail:e.message};}
  render();
 }
 function open(next,{asTitle=null,runs=[]}={}){
  adapterFor(next);const left=leaveRun();resize?.disconnect();resize=null;
  model={};message=left?W.run_left:'';doc=keeper.open(JSON.parse(JSON.stringify(next)));title=asTitle||doc.name||W.app;records=runs.slice();viewed=records.length?records.length-1:null;
  field=null;probe='';seeds=[];lines=[];zoom=1;center=null;showMesh=null;point=null;visible=true;ctx.onShow?.();selection='type';checked=null;ctx.ui.page='Model';if(left)ctx.notice?.(message,'');check();render();
  return left;
 }
 function edit(fn,announce=''){
  try{const next=keeper.edited(fn,doc);adapterFor(next);doc=next;message=[announce,keeper.dropped()].filter(Boolean).join(' ');check();}
  catch(e){say(e.message,'error');render();}
 }
 const record=()=>viewed===null?null:records[viewed];
 /** A job belongs to the document it was started from: `model` names the opened document, `doc` its values at the start.
  *  Its result is kept only while that document is open; its refusal is put at a row only while the values are the same. */
 async function run(){
  if(running)return say(W.running);
  if(!doc)return;
  if(refusal)return say(refusal.detail,'error');
  const job=running={model,doc,sent:written(),id:null,stop:false,since:Date.now()},before=leaving;let cancelled=false;job.end=new Promise(r=>{job.ended=r;});render();
  try{
   await before;                                   // the server runs one at a time: the run left behind ends first
   if(job.stop){cancelled=true;return;}
   job.id=(await ctx.request('/api/physics2d/run',{doc:job.sent})).run;
   if(job.stop)await stopOnServer(job);            // cancelled, or left behind, before the server had named the run
   const url=`/api/physics2d/runs/${encodeURIComponent(job.id)}`;let status,silent=0,told=false;
   for(;;){
    try{status=await ctx.get(url);silent=0;}
    catch(e){if(!(e instanceof TypeError))throw e;if(++silent>MAX_SILENT_POLLS)throw new Error(W.no_answer);}
    if(silent===0&&status.status!=='running')break;
    if(!told&&Date.now()-job.since>LONG_MS){told=true;if(running===job){say(W.still_running);render();}}
    await new Promise(r=>setTimeout(r,silent?SILENT_MS:POLL_MS));
   }
   cancelled=status.status==='cancelled';
   if(job.model!==model||cancelled)return;
   if(status.status!=='done'){
    const e=status.error||{};
    if(job.doc===doc&&e.path!==undefined&&e.path!==null){refusal={detail:e.detail,path:keeper.shownPath(e.path),code:e.code};selection=adapter().rowOfPath(doc,refusal.path);}
    throw new Error(e.detail||'The run failed.');
   }
   const rec=await ctx.get(`${url}/record`);
   if(job.model!==model)return;
   records.push(rec);if(records.length>MAX_RECORDS)records.shift();viewed=records.length-1;field=rec.default_field;probe='';seeds=[];lines=[];point=null;
   const vars={n:records.length,seconds:sig(status.seconds,3),warnings:rec.warnings?.length};
   say(ownerOf(rec)?.runWords?.(rec,vars.n,vars.seconds)??words(rec.warnings?.length?'run_warned':'run_done',vars));
  }catch(e){if(job.model===model)say(e.message,'error');}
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
  running=null;job.stop=true;leaving=job.end;
  if(job.id)stopOnServer(job).catch(()=>{});       // refused or unanswered: the next Run says that one is still running
  return true;
 }
 const download=(text,name)=>{const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/json'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);};
 function saveSession(){
  try{const text=writePhysics2dSession(written(),records),name=sessionFileName(title);download(text,name);say(words('saved',{file:name}));}
  catch(e){say(e.message,'error');}
 }
 async function openFile(file,asSession){
  try{
   const tree=JSON.parse(await file.text()),s=asSession?readPhysics2dSession(tree):{document:tree,runs:[]};
   const left=open(s.document,{asTitle:file.name,runs:s.runs});
   say(words('opened',{file:file.name})+(left?`. ${W.run_left}`:''));
  }catch(e){say(e.message,'error');}
 }

 // -- settings, through the adapter
 const helpers={esc,
  input:(name,label,value,extra='')=>`<label>${esc(label)} <input name="${esc(name)}" value="${esc(value??'')}" spellcheck="false" aria-label="${esc(label)}"${extra}></label>`,
  select:(name,label,options,value)=>`<label>${esc(label)} <select name="${esc(name)}" aria-label="${esc(label)}">${options.map(([v,t])=>`<option value="${esc(v)}"${v===value?' selected':''}>${esc(t)}</option>`).join('')}</select></label>`,
  form:(attr,legend,body)=>`<form ${attr}><fieldset><legend>${esc(legend)}</legend>${body}<button type="submit">Apply</button></fieldset></form>`,
  refusedAt:row=>refusal&&adapter().rowOfPath(doc,refusal.path)===row?`<p class="m3-refused p2d-refused" role="alert" data-p2d-refused="${esc(row)}">${esc(refusal.detail)}</p>`:''};
 function settings(){
  if(!doc)return `<p>${esc(W.card_description)}</p>`;
  const a=adapter(),{e}=entryOf(doc),parts=[`<h3>${esc(a.kindWords(e.type))}</h3>`];
  parts.push(a.settingsOf(doc,selection,helpers,record()));
  if(refusal&&!parts.join('').includes('data-p2d-refused'))parts.push(`<p class="m3-refused" role="alert" data-p2d-refused="">${esc(refusal.detail)}</p>`);
  for(const line of a.checkLines(checked))parts.push(`<p class="note" data-p2d-check-line>${esc(line)}</p>`);
  if(checked?.ok&&checked.estimated_triangles)parts.push(`<p class="note" data-p2d-estimate>${esc(words(checked.estimated_seconds===undefined?'estimate_triangles':'estimate',{triangles:checked.estimated_triangles,seconds:sig(checked.estimated_seconds,2)}))}</p>`);
  if(message)parts.push(`<p role="status" data-p2d-status>${esc(message)}</p>`);
  return parts.join('');
 }
 /** the model tree: role=tree, one tab stop, arrows, Home/End, Enter/Space (K2) */
 function drawTree(){
  const host=$('tree');
  if(!doc){host.innerHTML='';return;}
  const rows=adapter().treeRows(doc,refusal,record());
  if(!rows.some(([k])=>k===selection))selection=rows[0][0];
  host.innerHTML=`<ul class="mag-tree p2d-tree" role="tree" aria-label="${esc(W.app)}">`+rows.map(([key,label,text])=>
   `<li role="treeitem" aria-selected="${key===selection}" tabindex="${key===selection?0:-1}" data-p2d-select="${esc(key)}">${esc(label)} <span class="tree-detail">${esc(text)}</span></li>`).join('')+`</ul>`;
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
 function results(rec){
  const n=viewed+1,ok=matches(rec,written()),owner=ownerOf(rec);
  let html=`<p class="p2d-run-label${ok?owner?.resultsOf?' p2d-plain':'':' p2d-stale'}" role="status" data-p2d-stale="${ok?'false':'true'}">${esc(staleLabel(rec,written(),n))}</p>`;
  if(!field||!rec.fields.some(f=>f.name===field))field=rec.default_field;
  const spec=fieldSpec(rec,field);if(spec.group!==undefined)group=spec.group;
  html+=owner?.resultsOf?.(rec)??'';
  html+=warningsHtml(rec.warnings);
  if(rec.curve)html+=curveHtml(rec,owner);
  html+=owner?.tablesOf?.(rec)??'';
  html+=`<div class="mag-menus p2d-menus">${rec.groups?.some(g=>g.available)?`<label>${esc(W.group)} <select data-p2d-group>${rec.groups.map((g,i)=>`<option value="${i}"${i===group?' selected':''}${g.available?'':' disabled'}>${esc(owner?.groupTitle?.(g)??g.title)}</option>`).join('')}</select></label>`:''}`+
   `<label>${esc(W.field)} <select data-p2d-field>${fieldsOf(rec,group).map(f=>`<option value="${esc(f.name)}"${f.name===field?' selected':''}>${esc(f.title)}${f.unit?` (${esc(f.unit)})`:''}</option>`).join('')}</select></label>`+
   (rec.vector?`<label><input type="checkbox" data-p2d-arrows${showArrows?' checked':''}> ${esc(W.arrows)}</label>`+
    `<fieldset class="p2d-click"><legend>${esc(W.click_mode)}</legend><label><input type="radio" name="p2d-click" value="probe" data-p2d-click${clickMode==='probe'?' checked':''}> ${esc(W.click_probe)}</label> <label><input type="radio" name="p2d-click" value="seed" data-p2d-click${clickMode==='seed'?' checked':''}> ${esc(W.click_seed)}</label></fieldset>`+
    `<button type="button" data-p2d-clear${lines.length?'':' disabled'}>${esc(W.clear_streamlines)}</button>`:'')+
   (meshed(rec)?`<label><input type="checkbox" data-p2d-mesh${meshOn(rec)?' checked':''}> ${esc(W.mesh_lines)}</label>`:'')+
   `<button type="button" data-p2d-zoom="in" aria-label="${esc(W.zoom_in)}">+</button><button type="button" data-p2d-zoom="out" aria-label="${esc(W.zoom_out)}">−</button><button type="button" data-p2d-zoom="fit">${esc(W.zoom_reset)}</button></div>`+
   (spec.note?`<p class="note">${esc(spec.note)}</p>`:'')+
   `<div class="shell-stage p2d-stage"><canvas class="shell-canvas p2d-canvas" data-p2d-canvas tabindex="0" aria-describedby="p2d-view-help"></canvas><div class="shell-bar" data-p2d-bar></div></div>`+
   `<p class="note" data-p2d-flat hidden></p><p class="note" id="p2d-view-help">${esc(rec.vector?W.view_help:W.view_help_scalar)}</p><p class="note" data-p2d-probe aria-live="polite">${esc(probe||W.probe)}</p>`;
  for(const t of tablesOf(rec))html+=`<h3>${esc(t.title)}</h3><div class="p2d-table"><table class="mag-values" data-p2d-tensor><thead><tr>${t.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${t.rows.map(r=>`<tr>${r.map((v,i)=>i?`<td>${esc(v)}</td>`:`<th scope="row">${esc(v)}</th>`).join('')}</tr>`).join('')}</tbody></table></div><p class="note">${esc(t.note)}</p>`;
  const table=boundaryTable(rec);
  if(table)html+=`<h3>${esc(W.boundaries)}</h3><div class="p2d-table"><table class="mag-values" data-p2d-boundaries><thead><tr>${table.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${table.rows.map(r=>`<tr>${r.map((v,i)=>i?`<td>${esc(v)}</td>`:`<th scope="row">${esc(v)}</th>`).join('')}</tr>`).join('')}</tbody></table></div>`+(table.note?`<p class="note" data-p2d-force-note>${esc(table.note)}</p>`:'');
  const balance=balanceText(rec);if(balance)html+=`<p data-p2d-balance><strong>${esc(W.balance)}:</strong> ${esc(balance)}</p>`;
  const h=historyOf(rec);if(h)html+=`<h3>${esc(W.history)}</h3><p class="note">${esc(h.title)}</p>${historySvg(h)}`;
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
  paintField(image,rec,name,tr);g.putImageData(image,0,0);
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
  const a=adapter();if(a.types.includes(type)&&a.newType)return edit(x=>a.newType(x,type));
  const x=(examples||[]).find(y=>entryOf(y.document).e.type===type);
  if(x)open(x.document,{asTitle:x.title});else{say(`There is no example of ${type} to open.`,'error');render();}
 }
 function graphics(host){
  const rec=record();
  let html=toolbar();
  if(running)html+=`<p role="status" data-p2d-running>${esc(W.running)}</p>`;
  if(doc)html+=`<p class="note" data-p2d-scope>${esc(words('page_scope',{types:typesOf().join(', ')}))}</p>`;
  if(rec)html+=results(rec);else if(doc)html+=`<p class="note">${esc(W.no_run)}</p>`;
  host.innerHTML=html;
  host.querySelector('[data-p2d-type]')?.addEventListener('change',ev=>{if(doc)chooseType(ev.target.value);});
  host.querySelector('[data-p2d-example]')?.addEventListener('change',ev=>{const i=ev.target.value;if(i!=='')open(examples[Number(i)].document,{asTitle:examples[Number(i)].title});});
  host.querySelector('[data-p2d-file]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,false);});
  host.querySelector('[data-p2d-session]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,true);});
  host.querySelector('[data-p2d-run]')?.addEventListener('click',()=>run());
  host.querySelector('[data-p2d-cancel]')?.addEventListener('click',()=>cancel());
  host.querySelector('[data-p2d-save]')?.addEventListener('click',()=>saveSession());
  if(!rec)return;
  host.querySelector('[data-p2d-field]')?.addEventListener('change',ev=>{field=ev.target.value;probe='';render();});
  host.querySelector('[data-p2d-group]')?.addEventListener('change',ev=>{group=Number(ev.target.value);field=fieldInGroup(rec,field,group);probe='';render();});
  bindCurve(host,rec);
  host.querySelector('[data-p2d-arrows]')?.addEventListener('change',ev=>{showArrows=ev.target.checked;render();});
  host.querySelector('[data-p2d-mesh]')?.addEventListener('change',ev=>{showMesh=ev.target.checked;render();});
  host.querySelectorAll('[data-p2d-click]').forEach(r=>r.onchange=()=>{clickMode=r.value;});
  host.querySelector('[data-p2d-clear]')?.addEventListener('click',()=>{seeds=[];lines=[];render();});
  const canvas=host.querySelector('[data-p2d-canvas]'),model=fieldModel(rec,field);
  const top=model.flat?`0 ${model.unit}`:`${sig(model.max)} ${model.unit}`,bottom=model.flat?`0 ${model.unit}`:`${sig(model.min)} ${model.unit}`;
  host.querySelector('[data-p2d-bar]').innerHTML=`<span data-p2d-bar-max>${esc(top)}</span><span class="shell-gradient${model.flat?' p2d-flat':''}" aria-hidden="true"></span><span data-p2d-bar-min>${esc(bottom)}</span>`;
  if(model.ramp==='density')host.querySelector('.shell-gradient').classList.add('p2d-density');
  if(model.labels){
   host.querySelector('[data-p2d-bar]').innerHTML=`<ul class="p2d-legend">${model.labels.map(l=>`<li><span aria-hidden="true"></span>${esc(l)}</li>`).join('')}</ul>`;
   host.querySelectorAll('.p2d-legend span').forEach((s,i)=>{s.style.background=`rgb(${colourOf(i,model.min,model.max).join(',')})`;});
  }
  const flatLine=host.querySelector('[data-p2d-flat]');if(flatLine){flatLine.hidden=!model.flat;flatLine.textContent=model.flatNote;}
  canvas.setAttribute('aria-label',model.labels?`${model.title}: ${model.labels.join(', ')}`:model.flat?model.flatNote:`${model.title} (${model.unit}) from ${sig(model.min)} to ${sig(model.max)} ${model.unit}`);
  const shown=field,redraw=()=>draw(canvas,rec,shown);          // of the record on the page, whatever is opened next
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
   if(clickMode==='seed'&&rec.vector)seed(rec,p);else{probe=probeText(rec,shown,p);const line=host.querySelector('[data-p2d-probe]');if(line)line.textContent=probe;}});
  canvas.addEventListener('wheel',ev=>{ev.preventDefault();zoomBy(ev.deltaY>0?1/1.25:1.25,worldAt(ev));},{passive:false});
  canvas.addEventListener('keydown',ev=>{const k=ev.key,c=view.tr.center,step=0.1*Math.min(canvas.width,canvas.height)/view.tr.scale;
   if(k==='ArrowLeft')center=[c[0]-step,c[1]];else if(k==='ArrowRight')center=[c[0]+step,c[1]];else if(k==='ArrowUp')center=[c[0],c[1]+step];else if(k==='ArrowDown')center=[c[0],c[1]-step];
   else if(k==='+'||k==='='){ev.preventDefault();zoomBy(2);return;}else if(k==='-'){ev.preventDefault();zoomBy(0.5);return;}
   else if(k==='0'){zoom=1;center=null;}
   else if(k==='Enter'){ev.preventDefault();if(rec.vector)seed(rec,c);else{probe=probeText(rec,shown,c);render();}return;}else return;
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
  const inspector=$('inspector');inspector.innerHTML=settings();if(doc)adapter().bindSettingsOf(inspector,edit);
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
  leave(){visible=false;resize?.disconnect();resize=null;},
  renderPage,run,cancel,edit,
  document:()=>doc&&written(),records:()=>records.slice(),refusal:()=>refusal,checked:()=>checked,
  sessionText:()=>writePhysics2dSession(written(),records),
  streamlines:()=>lines.slice(),
 };
}
