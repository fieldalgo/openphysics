// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The sweep page (/sweep): opens a document whose physics are joined, lets one value of it take several, solves every
// point (POST /api/sweep/run, the run of ``simcase run`` in a process that Stop ends) and shows the points as they are
// solved: the state of each, a table, a graph, and what one point gave. The document is kept as its text; the server
// writes the study into it, so no number of it passes through this page. A reload finds the sweeps of this computer.
import * as M from './sweep-model.mjs';

const $=id=>document.getElementById(id),{words,esc}=M;
const POLL_MS=400,WRITE_MS=300;
const state={text:null,file:'',check:null,limit:200,runs:[],run:null,result:null,chosen:null,view:null,number:null,
 document:0,writing:0,writeTimer:null,problem:null,unpicked:false,busy:false,following:null,pointAsked:0,said:null};

async function ask(url,body){
 let reply;try{reply=await fetch(url,body===undefined?{credentials:'same-origin'}:{method:'POST',credentials:'same-origin',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)});}
 catch{const e=new Error(words('unreachable'));e.body={detail:e.message};throw e;}
 const answer=await reply.json().catch(()=>({detail:`HTTP ${reply.status}`}));
 if(!reply.ok){const e=new Error(answer.detail||`HTTP ${reply.status}`);e.body=answer;e.status=reply.status;throw e;}
 return answer;
}
const runUrl=(id,rest='')=>`/api/sweep/runs/${encodeURIComponent(id)}${rest}`;
// A text in the page is set again only when it changed: a status line is then read out once.
const put=(el,text)=>{if(el.textContent!==text)el.textContent=text;};
const html=(el,text)=>{if(el.dataset.shown!==text){el.innerHTML=text;el.dataset.shown=text;}};
const show=(el,on)=>{if(el.hidden===on)el.hidden=!on;};

function refuse(error){state.problem=error;const d=error?.body??(error?{detail:error.message}:null);show($('refusal'),!!d);put($('refusal'),d?d.detail:'');}
function applyWords(){
 document.documentElement.lang=M.language();document.title=`OpenPhysics Studio · ${words('app')}`;
 for(const el of document.querySelectorAll('[data-words]'))put(el,words(el.dataset.words));
 for(const el of document.querySelectorAll('[data-label]'))el.setAttribute('aria-label',words(el.dataset.label));
}

// -- the document and its values
const picked=()=>state.check?.parameters.find(p=>p.path===$('parameter').value)??null;
function renderDocument(){
 const c=state.check,open=!!c&&c.joined.ok&&!c.too_many;
 show($('no-document'),!open);show($('sweep-form'),open);$('save-document').disabled=!state.text;put($('document-name'),state.file);
 if(c&&!c.joined.ok)put($('no-document'),words(c.joined.reason==='modes'?'not_joined_modes':'not_joined'));
 else if(c?.too_many)put($('no-document'),words('many',c.too_many));
 else put($('no-document'),words('no_document'));
 renderTold();renderValues();
}
/** The parameter menu and the fields, filled from the document (after opening one). */
function fillForm(){
 const c=state.check,menu=$('parameter');if(!c?.joined.ok)return;
 const groups=new Map();for(const p of c.parameters)groups.set(p.physics,[...(groups.get(p.physics)??[]),p]);
 menu.innerHTML=`<option value="">${esc(words('pick'))}</option>`+[...groups].map(([name,ps])=>`<optgroup label="${esc(name)}">${ps.map(p=>`<option value="${esc(p.path)}">${esc(`${p.name} = ${p.value}`)}</option>`).join('')}</optgroup>`).join('');
 menu.value=c.sweep&&c.parameters.some(p=>p.path===c.sweep.parameter)?c.sweep.parameter:'';
 document.querySelector('[name=how][value=list]').checked=true;
 $('values').value=c.sweep?c.sweep.values.join(', '):'';fillUnits(c.sweep?.unit);
 if(c.sweep?.values.length>1){$('from').value=c.sweep.values[0];$('to').value=c.sweep.values.at(-1);$('count').value=String(c.sweep.values.length);}else{$('from').value='';$('to').value='';}
}
function fillUnits(unit){
 const p=picked();$('unit').innerHTML=(p?.units??[]).map(u=>`<option>${esc(u)}</option>`).join('');
 if(p?.unit)$('unit').value=p.units.includes(unit)?unit:p.unit;
}
function typed(){
 const p=picked();if(!p)return null;
 const ranged=document.querySelector('[name=how]:checked').value==='range';
 const read=ranged?M.typedRange($('from').value,$('to').value,$('count').value,state.limit):M.typedList($('values').value);
 return read.problem?read:{parameter:p.path,...(p.units.length?{unit:$('unit').value}:{}),...read};
}
function renderValues(){
 const p=picked(),ranged=document.querySelector('[name=how]:checked').value==='range';
 show($('now'),!!p);put($('now'),p?words('now',{value:p.value}):'');
 show($('range-fields'),ranged);show($('list-fields'),!ranged);show($('unit-field'),!!p?.units.length);
 const problem=state.valueProblem?valueWords(state.valueProblem):'';
 show($('values-problem'),!!problem);put($('values-problem'),problem);
 const points=state.check?.ok&&!problem&&!state.unpicked?state.check.points:[];
 const list=points.length>8?[...points.slice(0,4),'…',...points.slice(-2)]:points;
 put($('preview'),state.pending?words('checking'):!p&&!points.length&&!problem?words('unpicked'):points.length?words(points.length===1?'preview_one':'preview',{n:points.length,list:list.join(', ')}):'');
 const running=state.runs.some(r=>r.here&&r.status==='running');
 $('run').disabled=!(state.check?.ok&&!state.pending&&!state.valueProblem&&!state.unpicked&&!running&&!state.busy);$('run').title=running?words('busy'):'';
}
function valueWords(problem){
 if(Array.isArray(problem))return words(problem[0],problem[1]);
 if(problem.index!==undefined&&problem.index!==null)return words('value_refused',{k:problem.index+1,value:problem.value??'',detail:problem.detail});
 return problem.detail;
}
function renderTold(){
 const found=state.check?.diagnostics??[],errors=found.filter(d=>d.severity==='error'),listed=errors.length?errors:found;
 show($('told'),!!listed.length);if(!listed.length)return;
 if(errors.length)$('told').open=true;
 put($('told').querySelector('summary'),words(errors.length?'told_errors':'told_notes',{n:listed.length}));
 html($('told').querySelector('ul'),listed.map(d=>`<li data-sweep-told="${esc(d.code)}"><strong>${esc(d.code)}</strong> ${esc(d.path?words('at',{path:d.path}):'')}<br>${esc(d.message)}</li>`).join(''));
}
/** Opens a document's text; the values in the form are the document's own. */
async function openText(text,file){
 const token=++state.document;++state.writing;clearTimeout(state.writeTimer);state.pending=false;state.valueProblem=null;state.unpicked=false;refuse(null);
 let check;try{check=await ask('/api/sweep/check',{text});}catch(e){if(token===state.document)refuse(e);return false;}
 if(token!==state.document)return false;
 state.text=text;state.file=file;state.check=check;fillForm();renderDocument();renderRun();return true;
}
/** What is typed goes into the document a moment after the last key. */
function changed(wait=WRITE_MS){
 clearTimeout(state.writeTimer);const token=++state.writing,asked=typed();
 state.unpicked=!asked;state.valueProblem=asked?.problem??null;state.pending=!!asked&&!asked.problem;renderValues();
 if(!state.pending)return;
 state.writeTimer=setTimeout(async()=>{
  try{const answer=await ask('/api/sweep/write',{text:state.text,...asked});if(token!==state.writing)return;
   state.text=answer.text;state.check=answer.check;state.valueProblem=null;}
  catch(e){if(token!==state.writing)return;state.valueProblem=e.body;}
  state.pending=false;renderTold();renderValues();renderNote();
 },wait);
}
$('parameter').addEventListener('change',()=>{fillUnits();$('from').value='';$('to').value='';$('values').value=picked()?.value.split(' ')[0]??'';changed(0);});
for(const id of ['values','from','to','count'])$(id).addEventListener('input',()=>changed());
$('unit').addEventListener('change',()=>changed(0));
for(const el of document.querySelectorAll('[name=how]'))el.addEventListener('change',()=>{
 // the values already chosen carry over from one way of writing them to the other
 if(el.value==='list'&&state.check?.sweep)$('values').value=state.check.sweep.values.join(', ');
 renderValues();changed(0);});

// -- runs
async function listRuns(){state.runs=(await ask('/api/sweep/runs')).runs;renderRuns();renderValues();}
function renderRuns(){
 html($('runs'),state.runs.map(r=>`<option value="${esc(r.run)}">${esc(M.runLabel(r))}</option>`).join(''));
 if(state.run)$('runs').value=state.run;
 show($('no-run'),!state.runs.length);show($('run-view'),!!state.result);
}
$('sweep-form').addEventListener('submit',async e=>{
 e.preventDefault();if($('run').disabled)return;
 state.busy=true;renderValues();refuse(null);
 try{const started=await ask('/api/sweep/run',{text:state.text});await listRuns();await openRun(started.run);$('stop').focus();}
 catch(error){refuse(error);}
 finally{state.busy=false;renderValues();}
});
/** Shows a run and, while it goes on, follows it. */
async function openRun(id){
 state.run=id;state.chosen=null;state.view=null;state.number=null;
 try{await loadResult(id);}catch(e){if(state.run===id)refuse(e);return;}
 if(state.run!==id)return;
 renderRuns();renderRun();follow(id);
}
async function loadResult(id){const result=await ask(runUrl(id,'/result'));if(state.run===id)state.result=result;}
async function follow(id){
 if(state.following===id)return;state.following=id;let lost=0;
 try{
  while(state.run===id&&state.result?.status==='running'){
   await new Promise(r=>setTimeout(r,POLL_MS));if(state.run!==id)return;
   let now;try{now=await ask(runUrl(id));lost=0;if(state.problem?.lost)refuse(null);}
   catch(e){if(e.status)throw e;if(++lost===3){e.lost=true;refuse(e);}continue;}
   if(state.run!==id)return;
   // the numbers are asked for only when a point has ended
   const ended=now.points.filter(p=>p.status!=='cancelled').length,had=state.result.rows.filter(r=>r.status!=='cancelled').length;
   if(ended!==had||now.status!=='running')await loadResult(id);
   if(state.run!==id)return;
   Object.assign(state.result,{status:now.status,now:now.now,points:now.points,error:now.error,seconds:now.seconds});
   renderRun();
  }
  await listRuns();renderRun();
 }catch(e){if(state.run===id)refuse(e);}
 finally{if(state.following===id)state.following=null;}
}
$('runs').addEventListener('change',()=>openRun($('runs').value));
$('stop').addEventListener('click',async()=>{const id=state.run;$('stop').disabled=true;put($('status'),words('stopping'));
 try{await ask(runUrl(id,'/stop'),{});}catch(e){refuse(e);}finally{$('stop').disabled=false;}});
$('remove').addEventListener('click',async()=>{if(!state.run||!confirm(words('remove_question')))return;
 try{await ask(runUrl(state.run,'/remove'),{});refuse(null);state.run=null;state.result=null;await listRuns();
  if(state.runs.length)await openRun(state.runs[0].run);else renderRun();put($('status'),words('removed'));}catch(e){refuse(e);}});

// -- the run shown
function renderNote(){const r=state.result;put($('run-note'),r&&state.text&&r.document!==state.text?words('other_document'):'');}
function renderRun(){
 const r=state.result;show($('run-view'),!!r);if(!r)return;
 const running=r.status==='running',p=M.progressOf(r);
 show($('stop'),running&&!!r.now);$('remove').disabled=running;show($('progress'),running);$('progress').max=p.max;$('progress').value=p.value;
 put($('status'),M.runLine(r));renderNote();show($('run-error'),!!r.error&&r.status!=='stopped');put($('run-error'),r.error?.detail??'');
 const solved=r.rows.some(x=>x.status!=='cancelled');show($('csv'),solved);$('csv').href=runUrl(state.run,'/csv');
 $('csv').download=`${M.documentName(r.name).replace(/\.json$/,'')}-sweep.csv`;
 renderNumbers();renderGraph();renderTable();renderPoint();
}
function renderNumbers(){
 const r=state.result,places=M.shownColumns(r,$('every').checked);
 if(!places.includes(state.number))state.number=M.firstColumn(r,places);
 html($('number'),places.map(i=>`<option value="${i}">${esc(M.columnLabel(r.columns[i]))}</option>`).join(''));
 if(state.number!==null)$('number').value=String(state.number);
 for(const el of [$('number'),$('every')])el.disabled=!r.columns.length;
}
const renderGraph=()=>html($('plot'),state.result.rows.some(x=>x.status==='done')?M.graphSvg(state.result,state.number,{chosen:state.chosen,width:Math.min(640,Math.max(320,$('plot').clientWidth||640))}):'');
function renderTable(){
 // a table that changed is built again: the focus goes back to the button that had it
 const at=document.activeElement?.closest?.('#table [data-sweep-look]')?.dataset.sweepLook;
 const r=state.result,states=M.pointStates(r),label=state.number===null?'':M.columnLabel(r.columns[state.number]);
 html($('table'),`<table><thead><tr><th scope="col">${esc(words('value'))}</th><th scope="col">${esc(words('state'))}</th><th scope="col" class="num">${esc(label)}</th><th scope="col" class="num">${esc(words('time'))}</th><td></td></tr></thead><tbody>`+
  r.values.map((value,k)=>{const row=r.rows[k],can=states[k]==='done'||states[k]==='refused',number=row&&states[k]==='done'&&state.number!==null?row.numbers[state.number]:null;
   return `<tr data-sweep-point="${k}"${k===state.chosen?' class="chosen"':''}><th scope="row">${esc(value)}</th><td class="state-${states[k]}">${esc(words(`point:${states[k]}`))}</td><td class="num" title="${esc(number??'')}">${esc(label?M.formatNumber(number):'')}</td><td class="num">${esc(M.formatTime(r.points[k]?.seconds))}</td>`+
    `<td>${can?`<button type="button" data-sweep-look="${k}" aria-pressed="${k===state.chosen}" aria-label="${esc(words('look_at',{k:k+1,value}))}">${esc(words('look'))}</button>`:''}</td></tr>`;}).join('')+'</tbody></table>');
 if(at!==undefined&&!document.activeElement?.closest('#table'))$('table').querySelector(`[data-sweep-look="${at}"]`)?.focus();
}
$('number').addEventListener('change',()=>{state.number=Number($('number').value);renderGraph();renderTable();});
new ResizeObserver(()=>{if(state.result)renderGraph();}).observe($('plot'));
$('every').addEventListener('change',()=>{renderNumbers();renderGraph();renderTable();});
$('plot').addEventListener('click',e=>{const k=e.target.closest('[data-sweep-dot],[data-sweep-missing]');if(k)look(Number(k.dataset.sweepDot??k.dataset.sweepMissing));});
$('table').addEventListener('click',e=>{const b=e.target.closest('[data-sweep-look]');if(b)look(Number(b.dataset.sweepLook));});

// -- one point
async function look(k){
 state.chosen=k;state.view=null;const token=++state.pointAsked,id=state.run;
 renderGraph();renderTable();renderPoint();$('point-heading').focus();
 if(state.result.rows[k]?.status!=='done')return;
 try{const view=await ask(runUrl(id,`/points/${k}`));if(token!==state.pointAsked||state.run!==id)return;state.view=view;renderPoint();}
 catch(e){if(token===state.pointAsked)refuse(e);}
}
function renderPoint(){
 const r=state.result,k=state.chosen,row=k===null?null:r.rows[k];show($('point'),!!row);if(!row)return;
 put($('point-heading'),words('point',{k:k+1,value:r.values[k]}));
 if(row.status==='refused'){
  html($('point-body'),`<h4>${esc(words('why'))}</h4><p class="problem" data-sweep-why>${row.code?`<strong>${esc(row.code)}</strong> `:''}${esc(row.message)}</p>${row.path?`<p>${esc(words('place',{path:row.path}))}</p>`:''}<p class="note">${esc(words('next'))}</p>`);return;}
 const v=state.view,every=r.columns.map((c,i)=>[c,row.numbers[i]]).filter(([,n])=>n!==null&&n!==undefined);
 const open=[...$('point-body').querySelectorAll('details')].filter(d=>d.open).map(d=>d.dataset.part);
 html($('point-body'),`${(row.reused??[]).length?`<p class="note">${esc(words('reused',{physics:row.reused.join(', ')}))}</p>`:''}`+
  `<p><a class="button" download href="${esc(runUrl(state.run,`/points/${k}/files`))}">${esc(words('files'))}</a> <span class="note">${esc(words('same_document'))}</span></p>`+
  (v?.pictures.length?`<h4>${esc(words('pictures'))}</h4>`+v.pictures.map(n=>`<figure><img src="${esc(runUrl(state.run,`/points/${k}/picture/${encodeURIComponent(n)}`))}" alt="${esc(n)}"><figcaption>${esc(n)}</figcaption></figure>`).join(''):'')+
  (v?`<h4>${esc(words('warnings'))}</h4>`+(v.diagnostics.some(d=>d.severity==='warning')?`<ul>${v.diagnostics.filter(d=>d.severity==='warning').map(d=>`<li data-sweep-warning="${esc(d.code)}"><strong>${esc(d.code)}</strong> ${esc(d.path?words('at',{path:d.path}):'')}<br>${esc(d.message)}${d.acknowledged?`<br>${esc(words('accepted',{reason:d.acknowledged}))}`:''}</li>`).join('')}</ul>`:`<p class="note">${esc(words('no_warnings'))}</p>`):'')+
  `<details data-part="numbers"><summary>${esc(words('numbers'))} (${every.length})</summary><div class="table-wrap"><table><tbody>${every.map(([c,n])=>`<tr><th scope="row">${esc(M.columnLabel(c))}</th><td class="num" title="${esc(n)}">${esc(M.formatNumber(n))}</td></tr>`).join('')}</tbody></table></div></details>`+
  (v?.log?`<details data-part="log"><summary>${esc(words('log'))}</summary><pre>${esc(v.log)}</pre></details>`:''));
 for(const d of $('point-body').querySelectorAll('details'))if(open.includes(d.dataset.part))d.open=true;
}

// -- files and the language
$('open-document').addEventListener('click',()=>$('document-file').click());
$('document-file').addEventListener('change',async()=>{const file=$('document-file').files[0];if(!file)return;
 const text=await file.text();$('document-file').value='';$('example').value='';await openText(text,file.name);});
$('example').addEventListener('change',async()=>{const id=$('example').value;if(!id)return;
 try{const e=await ask(`/api/sweep/examples/${encodeURIComponent(id)}`);await openText(e.text,`${e.name}.json`);}catch(e){refuse(e);}});
$('save-document').addEventListener('click',()=>{
 const url=URL.createObjectURL(new Blob([state.text],{type:'application/json'})),a=document.createElement('a');
 a.href=url;a.download=M.documentName(state.check?.name,state.file);document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000);});
$('language').addEventListener('change',()=>{M.setLanguage($('language').value);try{localStorage.setItem('openphysics-sweep-language',M.language());}catch{/* no storage: this page only */}
 applyWords();const at=$('parameter').value;const first=$('parameter').options[0];if(first&&!first.value)first.textContent=words('pick');$('parameter').value=at;
 exampleNames();renderDocument();renderRuns();renderRun();});
const TITLES={bar:{en:'A bar heated by its current: voltage',ko:'전류로 뜨거워지는 막대: 전압'},slab:{en:'A heated light guide: temperature',ko:'데운 광도파로: 온도'},
 strip:{en:'A heated strip that pushes on its walls: voltage',ko:'뜨거워져 벽을 미는 띠: 전압'},plate:{en:'A plate cooled by air: speed (minutes)',ko:'공기로 식히는 판: 속도(몇 분 걸림)'}};
function exampleNames(){for(const o of $('example').options)if(o.value)put(o,(TITLES[o.value]??{})[M.language()]??o.value);}

async function start(){
 let kept=null;try{kept=localStorage.getItem('openphysics-sweep-language');}catch{/* as above */}
 $('language').value=M.setLanguage(kept??(navigator.language?.startsWith('ko')?'ko':'en'));applyWords();renderDocument();
 try{
  const known=await ask('/api/sweep/examples');state.limit=known.limit;
  for(const e of known.examples){const o=document.createElement('option');o.value=e.id;$('example').append(o);}exampleNames();
  await listRuns();
  // after a reload: the newest sweep, and its document when none was opened meanwhile
  if(state.runs.length){const first=state.runs.find(r=>r.status==='running')??state.runs[0];await openRun(first.run);
   if(state.text===null&&state.result)await openText(state.result.document,M.documentName(state.result.name));}
 }catch(e){refuse(e);}
 document.body.dataset.sweepReady='true';
}
// The page's state, for the browser checks (read only).
window.sweepPage={state,model:M};
start();
