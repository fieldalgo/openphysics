// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D magnetics: its page in the workspace (the Model library's "2D magnetics" card). It opens
// a shipped example, a document or a session; edits values (workspace-magnetics2d.mjs setters, refused in named
// words before the document changes); runs (POST /api/magnetics2d/run, then the run's record); draws a field at
// a kept instant with ThermalStudio.draw (a machine's rotor turned by its angle), the probe, the time series
// (lineGraph) and the values; saves and opens sessions (workspace-magnetics2d-session.mjs).
import {pendingForms,applyAll,keepTyped,rowsTyped,markRows,notRunWords,notSavedWords,appliedWords} from './workspace-pending-edits.mjs';
import {drawPanel} from './workspace-keep-field.mjs';
import {unsavedWork,savedRefused} from './workspace-unsaved.mjs';
import {listedTimes} from './workspace-number.mjs';
import {acceptanceKeeper} from './workspace-accepted.mjs';
import {W,words,EDDY,MACHINE,STATIC,HEATING,isHarmonic,setPhasor,phasorOf,setFrequencies,frequenciesText,readOnlyRow,shownValue,EXAMPLES_URL,entryOf,kindOf,kindWords,sourcesOf,setDrive,setResistance,setMaterialValue,
 setRemanence,setTimes,setRotorSpeed,setRotorAngles,setFluxWall,stopText,treeRows,menuOf,fieldModel,seriesOf,valueRows,fieldNote,
 instantsOf,sig} from './workspace-magnetics2d.mjs';
import {writeMagnetics2dSession,readMagnetics2dSession,sessionFileName,canonicalJson} from './workspace-magnetics2d-session.mjs';
import {lineGraph} from './workspace-model3d-time.mjs';
import './workspace-magnetics2d-ko.mjs';
import {earlierRunHtml,warningsHtml} from './workspace-warnings.mjs';
import {unchangedForm} from './workspace-form.mjs';

const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=250,DEADLINE_MS=10*60*1000;

export function createMagnetics2dView(ctx){
 const $=ctx.$;
 // numbers: each kept record's run number, counted from the document's opening (the page keeps the last 4)
 let numbers=[],runCount=0;
 const keeper=acceptanceKeeper(),written=()=>keeper.written(doc);      // doc has plain values; written() is what leaves the page
 let shown=false,doc=null,title='',examples=null,records=[],viewed=null,field=null,instant=null,running=null,message='',refusal=null,
  selection='kind',probe='',failed=false,opened={};
 const say=(text,kind='')=>{message=text;ctx.notice?.(text,kind);};
 async function loadExamples(){
  if(examples)return examples;
  const reply=await fetch(EXAMPLES_URL,{credentials:'same-origin'});
  if(!reply.ok)throw new Error('The shipped examples could not be read.');
  examples=await reply.json();return examples;
 }
 // text typed and not applied: Run applies it first (pending edits); refused edits are counted, the latest check awaited
 let checking=null,editFailures=0;
 const typedRows=rowsTyped();   // the text typed on rows of the tree that are not shown
 /** What is shown is what is used: the typed text of the settings shown and of the rows left, applied first. */
 const applyTyped=()=>{let seen=editFailures;return applyAll($('inspector'),typedRows,()=>{const x=editFailures!==seen;seen=editFailures;return x;},'form',row=>{selection=row;ctx.render();});};
 // what no file holds: the document's changes, its runs, and text typed and not applied (on the settings shown or a row left)
 const typedNow=()=>typedRows.typed.size>0||shown&&pendingForms($('inspector')).length>0;
 const work=unsavedWork({text:()=>doc?JSON.stringify(written()):null,records:()=>records,typed:typedNow,title:()=>title,say:text=>{say(text);render();}});
 /** What Save says; again when the check of the document, asked before it, comes back with a refusal. */
 let savedFile=null;
 const saySaved=(file,first='')=>{const said=(savedRefused(file,refusal)??words('saved',{file}))+first;savedFile={file,first,said};say(said);ctx.onSaved?.();return said;};
 const saveChecked=()=>{if(savedFile&&message===savedFile.said&&savedRefused(savedFile.file,refusal))saySaved(savedFile.file,savedFile.first);};
 function check(){checking=checkNow();return checking;}
 async function checkNow(){
  const asked=doc;refusal=null;                       // an answer about values the page no longer has is dropped
  try{const answer=await ctx.request('/api/magnetics2d/check',{doc:written()});if(asked!==doc)return;if(!answer.ok)refusal={detail:answer.detail,path:keeper.shownPath(answer.path),code:answer.code};}
  catch(e){if(asked!==doc)return;refusal={detail:e.message};}
  saveChecked();render();
 }
 function open(next,{asTitle=null,runs=[],recovered=false}={}){
  entryOf(next);opened={};message='';typedRows.forget();doc=keeper.open(JSON.parse(JSON.stringify(next)));title=asTitle||doc.name||W.app;records=runs.slice();viewed=records.length?records.length-1:null;numbers=records.map((_,i)=>i+1);runCount=records.length;failed=false;work.opened({recovered});
  field=null;instant=null;shown=true;ctx.onShow?.();selection='kind';probe='';ctx.ui.page='Model';check();render();
 }
 function edit(fn,label){
  try{doc=keeper.edited(fn,doc);message=keeper.dropped();check();}
  catch(e){editFailures++;say(e.message,'error');render();}
 }
 /** A run belongs to the document it was started from (`opened`): when another is open at its end, its result is dropped. */
 async function run(){
  if(running)return say(W.running);
  const {refused,applied}=applyTyped();
  if(refused){say(notRunWords(refused.label,typeof message==='function'?message():message),'error');render();return;}
  if(applied.length){await checking;say(appliedWords(applied));}
  if(refusal)return say(refusal.detail,'error');
  const mine=running={started:Date.now(),opened};render();
  try{
   const start=await ctx.request('/api/magnetics2d/run',{doc:written()});
   const id=start.run;let status;
   for(;;){
    status=await ctx.get(`/api/magnetics2d/runs/${encodeURIComponent(id)}`);
    if(status.status!=='running')break;
    if(Date.now()-running.started>DEADLINE_MS)throw new Error('The run did not finish within 10 minutes.');
    await new Promise(r=>setTimeout(r,POLL_MS));
   }
   if(mine.opened!==opened)return;
   if(status.status!=='done')throw new Error(status.error?.detail||'The run failed.');
   const record=await ctx.get(`/api/magnetics2d/runs/${encodeURIComponent(id)}/record`);
   if(mine.opened!==opened)return;
   records.push(record);numbers.push(++runCount);if(records.length>4){records.shift();numbers.shift();}
   failed=false;viewed=records.length-1;field=record.default_field;instant=record.kept.at(-1);
   say(`Run ${runCount} complete: ${[kindWords(record.kind),menuOf(record).note].filter(Boolean).join(', ')}.`+(applied.length?' '+appliedWords(applied):''));
  }catch(e){if(mine.opened===opened){failed=true;say(e.message,'error');}}
  finally{running=null;render();}
 }
 /** Save and Export write the document shown: its typed text applied first, or null: nothing is written. */
 function beforeWriting(){
  const {refused,applied}=applyTyped();
  if(refused){say(notSavedWords(refused.label,typeof message==='function'?message():message),'error');render();return null;}
  return applied.length?' '+appliedWords(applied):'';
 }
 /** What it said when the file was written, or null. */
 function saveSession(){
  const first=beforeWriting();if(first===null)return null;
  try{
   const text=writeMagnetics2dSession(written(),records),name=sessionFileName(title);
   const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/json'}));a.download=name;a.click();
   setTimeout(()=>URL.revokeObjectURL(a.href),1000);work.saved();const said=saySaved(name,first);render();return said;
  }catch(e){say(e.message,'error');return null;}
 }
 async function openFile(file,asSession){
  try{
   const tree=JSON.parse(await file.text());
   if(asSession){const s=readMagnetics2dSession(tree);if(!work.mayReplace())return;open(s.document,{asTitle:file.name,runs:s.runs});}
   else{entryOf(tree);if(!work.mayReplace())return;open(tree,{asTitle:file.name});}
   say(words('opened',{file:file.name}));
  }catch(e){say(e.message,'error');}
 }

 // -- settings
 const input=(name,label,value,extra='')=>`<label>${esc(label)} <input name="${esc(name)}" value="${esc(value??'')}" spellcheck="false" aria-label="${esc(label)}"${extra}></label>`;
 function settings(){
  if(!doc)return `<p>${esc(W.card_description)}</p>`;
  const {e}=entryOf(doc),parts=[`<h3>${esc(kindWords(e.type))}</h3><p class="note">${esc(W.shapes_note)}</p>`];
  const dot=selection.indexOf('.'),group=dot<0?selection:selection.slice(0,dot),name=selection.slice(group.length+1);     // a name may have dots
  if(group==='materials'){const m=doc.materials[name];
   const k=e.type===HEATING&&m.thermal_conductivity!==undefined,fixed=k&&typeof m.thermal_conductivity!=='string';
   parts.push(`<form data-mag-material="${esc(name)}"><fieldset><legend>${esc(name)}</legend>`+input('relative_permeability',W.relative_permeability,shownValue(m.relative_permeability??1))+
    input('electrical_conductivity',W.electrical_conductivity,shownValue(m.electrical_conductivity??'0 S/m'))+
    (k?input('thermal_conductivity',W.thermal_conductivity,shownValue(m.thermal_conductivity),fixed?' readonly':''):'')+`<button type="submit">Apply</button></fieldset></form>`);}
  else if(group==='frequency')parts.push(`<form data-mag-frequency><fieldset><legend>${esc(W.frequency)}</legend>`+input('frequency',W.frequency,frequenciesText(doc))+
   (e.type===HEATING?'':`<p class="note">${esc(W.frequencies_hint)}</p>`)+`<button type="submit">Apply</button></fieldset></form>`);
  else if(isHarmonic(e.type)&&['conductors','coils'].includes(group)&&e.return_conductor!==name){const v=phasorOf(e[group][name].current);
   parts.push(`<form data-mag-phasor="${esc(name)}"><fieldset><legend>${esc(name)}</legend>`+input('amplitude',W.current,v.amplitude)+input('phase',W.phase,v.phase)+
    `<p class="note">${esc(W.peak_note)}</p><button type="submit">Apply</button></fieldset></form>`);}
  else if(!isHarmonic(e.type)&&['conductors','coils','windings'].includes(group)){const s=e[group][name];
   const d=['current','electric_field','electric_potential'].find(k=>k in s)||'current',v=s[d];
   const sine=typeof v==='object'&&v.waveform==='sine';
   parts.push(`<form data-mag-drive="${esc(name)}"><fieldset><legend>${esc(name)}</legend>`+
    `<label>${esc(W.drives)} <select name="key">${(group==='conductors'?['current','electric_field']:['current','electric_potential']).map(k=>`<option value="${k}"${k===d?' selected':''}>${esc(W[k])}</option>`).join('')}</select></label>`+
    `<label>${esc(W.waveform)} <select name="waveform">${['constant','sine'].map(k=>`<option value="${k}"${(sine?'sine':'constant')===k?' selected':''}>${esc(W[k])}</option>`).join('')}</select></label>`+
    input('value',W.constant,typeof v==='string'?v:'')+input('amplitude',W.amplitude,sine?v.amplitude:'')+input('frequency',W.frequency,sine?v.frequency:'')+
    input('phase',W.phase,sine?v.phase:'0 deg')+`<button type="submit">Apply</button></fieldset></form>`);
   if(group!=='conductors')parts.push(`<form data-mag-resistance="${esc(name)}"><fieldset><legend>${esc(W.resistance)}</legend>`+input('resistance',W.resistance,s.resistance??'')+`<button type="submit">Apply</button></fieldset></form>`);}
  else if(group==='magnets'){const mg=e.permanent_magnets[name];
   parts.push(`<form data-mag-magnet="${esc(name)}"><fieldset><legend>${esc(name)}</legend>`+input('remanence',W.remanent_flux_density,mg.remanent_flux_density)+`<button type="submit">Apply</button></fieldset></form>`);}
  else if(group==='walls'){
   parts.push(`<form data-mag-wall="${esc(name)}"><fieldset><legend>${esc(W.flux_walls)}: ${esc(name)}</legend>`+input('value','A',e.prescribed_magnetic_vector_potential[name])+`<button type="submit">Apply</button></fieldset></form>`);}
  else if(group==='times'){const t=listedTimes(doc.study.time);
   parts.push(`<form data-mag-times><fieldset><legend>${esc(W.times)}</legend>`+input('stop',W.stop_time,stopText(doc))+input('steps',W.steps,t.length-1)+`<button type="submit">Apply</button></fieldset></form>`);}
  else if(group==='speed')parts.push(`<form data-mag-speed><fieldset><legend>${esc(W.speed)}</legend>`+input('speed',W.speed,e.rotor_speed)+`<button type="submit">Apply</button></fieldset></form>`);
  else if(group==='angles')parts.push(`<form data-mag-angles><fieldset><legend>${esc(W.angles)} (deg)</legend>`+input('angles',W.angles,(e.rotor_angles.unit==='deg'?e.rotor_angles.values:e.rotor_angles.values.map(v=>v*180/Math.PI)).join(', '))+`<button type="submit">Apply</button></fieldset></form>`);
  const fixedRow=readOnlyRow(doc,selection);
  if(fixedRow)parts.push(`<table class="mag-values" data-mag-read-only>${fixedRow.map(([a,b])=>`<tr><th>${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</table><p class="note">${esc(W.read_only)}</p>`);
  if(refusal)parts.push(`<p class="m3-refused" role="alert">${esc(refusal.detail)}</p>`);
  if(message)parts.push(`<p role="status">${esc(message)}</p>`);
  return parts.join('');
 }
 function bindSettings(host){
  const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();if(!unchangedForm(f))fn(f,new FormData(f));});
  on('[data-mag-material]',(f,d)=>{const n=f.dataset.magMaterial;const shown={relative_permeability:shownValue(doc.materials[n].relative_permeability??1),electrical_conductivity:shownValue(doc.materials[n].electrical_conductivity??'0 S/m'),thermal_conductivity:shownValue(doc.materials[n].thermal_conductivity)};
   edit(x=>Object.keys(shown).filter(k=>d.has(k)&&d.get(k)!==shown[k]).reduce((y,k)=>setMaterialValue(y,n,k,d.get(k)),x));});       // what was changed, only
  on('[data-mag-phasor]',(f,d)=>edit(x=>setPhasor(x,f.dataset.magPhasor,d.get('amplitude'),d.get('phase'))));
  on('[data-mag-frequency]',(f,d)=>edit(x=>setFrequencies(x,d.get('frequency'))));
  on('[data-mag-drive]',(f,d)=>edit(x=>setDrive(x,f.dataset.magDrive,d.get('key'),d.get('waveform')==='sine'?{waveform:'sine',amplitude:d.get('amplitude'),frequency:d.get('frequency'),phase:d.get('phase')}:{waveform:'constant',value:d.get('value')})));
  on('[data-mag-resistance]',(f,d)=>edit(x=>setResistance(x,f.dataset.magResistance,d.get('resistance'))));
  on('[data-mag-magnet]',(f,d)=>edit(x=>setRemanence(x,f.dataset.magMagnet,d.get('remanence'))));
  on('[data-mag-wall]',(f,d)=>edit(x=>setFluxWall(x,f.dataset.magWall,d.get('value'))));
  on('[data-mag-times]',(f,d)=>edit(x=>setTimes(x,d.get('stop'),d.get('steps'))));
  on('[data-mag-speed]',(f,d)=>edit(x=>setRotorSpeed(x,d.get('speed'))));
  on('[data-mag-angles]',(f,d)=>edit(x=>setRotorAngles(x,String(d.get('angles')).split(',').map(s=>s.trim()).filter(Boolean))));
 }
 function drawTree(){
  const host=$('tree');
  if(!doc){host.innerHTML='';return;}
  host.innerHTML=`<ul class="mag-tree" role="tree">`+treeRows(doc,refusal).map(([key,label,text])=>
   `<li role="treeitem"><button type="button" data-mag-select="${esc(key)}" aria-current="${key===selection}">${esc(label)} <span class="tree-detail">${esc(text)}</span></button></li>`).join('')+`</ul>`;
  host.querySelectorAll('[data-mag-select]').forEach(b=>b.onclick=()=>{selection=b.dataset.magSelect;message='';render();});
 }

 // -- graphics
 function toolbar(){
  return `<div class="mag-toolbar"><label>${esc(W.open_example)} <select data-mag-example><option value="">—</option>${(examples||[]).map((x,i)=>`<option value="${i}">${esc(x.title)}</option>`).join('')}</select></label>`+
   `<label>${esc(W.open_file)} <input type="file" accept=".json,application/json" data-mag-file></label>`+
   `<label>${esc(W.open_session)} <input type="file" accept=".json,application/json" data-mag-session></label>`+
   `<button type="button" data-mag-run${running?' disabled':''}>${esc(running?W.running:W.run)}</button>`+
   `<button type="button" data-mag-save${doc?'':' disabled'}>${esc(W.save_session)}</button></div>`;
 }
 function graphics(host){
  const record=viewed===null?null:records[viewed];
  let html=toolbar();
  if(running&&running.opened!==opened)html+=`<p class="note" role="status" data-mag-left-run>${esc(W.run_left)}</p>`;
  if(record){
   if(canonicalJson(record.document)!==canonicalJson(written()))html+=`<p class="note" role="status" data-mag-stale>${esc(words('stale',{n:numbers[viewed]}))}</p>`;
   if(failed)html+=earlierRunHtml(numbers[viewed]);
   html+=warningsHtml(record.warnings);
   const menu=menuOf(record);if(instant===null||!record.kept.includes(instant))instant=record.kept.at(-1);
   if(!field||!record.fields[field])field=record.default_field;
   html+=`<div class="mag-menus"><label>${esc(W.field)} <select data-mag-field>${Object.entries(record.fields).map(([k,s])=>`<option value="${k}"${k===field?' selected':''}>${esc(s.title)} (${esc(s.unit)})</option>`).join('')}</select></label>`+
    (menu.axis==='none'?'':`<label>${esc({angle:W.angle,frequency:W.frequency}[menu.axis]??W.instant)} <select data-mag-instant>${menu.entries.map(x=>`<option value="${x.k}"${x.k===instant?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`)+
    (menu.note?`<span class="note">${esc(menu.note)}</span>`:'')+`</div>`+
    (fieldNote(record,field)?`<p class="note">${esc(fieldNote(record,field))}</p>`:'')+
    `<canvas class="mag-canvas" data-mag-canvas width="640" height="420" aria-label="${esc(record.fields[field].title)}"></canvas><p class="note" data-mag-probe>${esc(probe||W.probe)}</p>`;
   const x=instantsOf(record),marker=menu.axis==='angle'?x[instant]*180/Math.PI:x[instant];
   const across={angle:{name:W.angle.toLowerCase(),unit:'deg'},frequency:{name:W.frequency.toLowerCase(),unit:'Hz'}}[menu.axis]??null,graphs=seriesOf(record);
   if(graphs.length)html+=`<h3>${esc(menu.axis==='frequency'?W.against_frequency:W.series)}</h3><div class="mag-series">`+graphs.map(s=>lineGraph(s.lines,{title:s.title,yUnit:s.unit,times:across?undefined:x,x:across,marker})).join('')+`</div>`;
   html+=`<h3>${esc(W.values)}</h3><table class="mag-values">${valueRows(record,instant).map(([a,b])=>`<tr><th>${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</table>`;
  }
  host.innerHTML=html;
  host.querySelector('[data-mag-example]')?.addEventListener('change',ev=>{const i=ev.target.value;if(i==='')return;if(!work.mayReplace()){ev.target.value='';return;}open(examples[Number(i)].document,{asTitle:examples[Number(i)].title});});
  host.querySelector('[data-mag-file]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,false);});
  host.querySelector('[data-mag-session]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,true);});
  host.querySelector('[data-mag-run]')?.addEventListener('click',()=>run());
  host.querySelector('[data-mag-save]')?.addEventListener('click',()=>saveSession());
  host.querySelector('[data-mag-field]')?.addEventListener('change',ev=>{field=ev.target.value;probe='';render();});
  host.querySelector('[data-mag-instant]')?.addEventListener('change',ev=>{instant=Number(ev.target.value);probe='';render();});
  const canvas=host.querySelector('[data-mag-canvas]');
  if(canvas&&record){
   const model=fieldModel(record,field,instant),T=globalThis.ThermalStudio;
   canvas.setAttribute('aria-label',`${model.field} (${model.unit}) from ${sig(model.min)} to ${sig(model.max)} ${model.unit}`);
   if(T){T.draw(canvas,model,{arrows:false});
    canvas.onclick=ev=>{const r=canvas.getBoundingClientRect(),tr=T.transform(model,Math.round(r.width),Math.round(r.height));
     const p=tr.inverse(ev.clientX-r.left,ev.clientY-r.top),v=T.sample(model,p);
     probe=v===null?'Outside the mesh.':`${model.field} = ${sig(v)} ${model.unit} at (${sig(p[0],4)}, ${sig(p[1],4)}) m`;
     const line=host.querySelector('[data-mag-probe]');if(line)line.textContent=probe;};}
  }
 }
 function render(){if(shown)ctx.render();}
 function renderPage(){
  const page=ctx.ui.page,main=document.querySelector('main');
  main.dataset.page=page;main.classList.toggle('connecting',false);main.classList.toggle('choosing',page==='Applications');
  $('view-title').textContent=page==='Applications'?'Model library':W.app;
  $('view-detail').textContent=page==='Applications'?'Choose a model':(doc?`${kindWords(kindOf(doc))} · ${title}`:W.card_status);
  document.querySelectorAll('[data-view]').forEach(b=>b.hidden=true);
  for(const id of ['run-optical','run-heat','run-joule','run-model3d','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
  $('breadcrumb').textContent=`${W.app} / ${selection}`;
  const note=document.querySelector('.workspace > .note');if(note)note.textContent=W.shapes_note;
  drawTree();
  const inspector=$('inspector');drawPanel(inspector,title,`${page}/${selection}`,()=>keepTyped(inspector,()=>{inspector.innerHTML=settings();bindSettings(inspector);},typedRows,selection),()=>render());
  markRows($('tree'),typedRows,'data-mag-select');   // the rows left with text typed and not applied
  const host=$('canvas');
  if(page==='Applications'){ctx.applications(host);return;}
  if(!examples)loadExamples().then(()=>render(),e=>say(e.message,'error'));
  graphics(host);
 }
 return {
  kind:'magnetics2d',active:()=>shown,korean:()=>shown,
  async openExample(index=0){const list=await loadExamples();open(list[index].document,{asTitle:list[index].title});},
  open,
  show(){shown=true;ctx.onShow?.();ctx.ui.page='Model';ctx.render();},
  leave(){shown=false;},
  renderPage,run,
  /** whether the page holds what no file does (a reload asks), and the question before another document is opened;
   * documentSaved(file): a file with the document alone was written: what to say of a refusal in it, or null */
  unsaved:()=>work.any(),mayReplace:()=>work.mayReplace(),documentSaved:file=>{work.saved({runs:false});return savedRefused(file,refusal);},
  saveSession,beforeWriting,document:()=>doc&&written(),records:()=>records.slice(),runNumbers:()=>numbers.slice(),
  sessionText:()=>writeMagnetics2dSession(written(),records),
  title:()=>title,stamp:()=>JSON.stringify([written(),numbers]),
  recoveryText(limit){const text=writeMagnetics2dSession(written(),records);return text.length<=limit?{text,runs:records.length}:{text:writeMagnetics2dSession(written(),[]),runs:0};},
 };
}
