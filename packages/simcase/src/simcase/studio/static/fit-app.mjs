// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The parameter-fit page (/fit): opens an example, a document or a session; lists the document's values with the
// fit's verdict on each (POST /api/fit/check); takes the parameters' bounds and start, the CSV and the settings;
// checks them with the fit's own checks before a run; runs one fit at a time (POST /api/fit/run, a child process that
// Cancel ends) and shows its record (fit-model.mjs): the status, the data with error bars, the model, the band, the
// residuals, the parameter table with its flags, the correlations, what the data determine and the run's lines.
import * as M from './fit-model.mjs';

const $=id=>document.getElementById(id);
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=200,CHECK_MS=250;
const state={doc:null,title:'',leaves:[],chosen:new Map(),csvText:'',csvBytes:null,records:[],viewed:null,running:null,
 refusal:null,units:{},checkToken:0,checkTimer:null,examples:[],docToken:0,leftOut:new Map()};

async function request(url,body){
 const reply=await fetch(url,{method:'POST',credentials:'same-origin',headers:{'Content-Type':'application/json'},body:body===undefined?undefined:JSON.stringify(body)});
 const answer=await reply.json().catch(()=>({detail:`HTTP ${reply.status}`}));
 if(!reply.ok){const e=new Error(answer.detail||`HTTP ${reply.status}`);e.body=answer;throw e;}
 return answer;
}
async function get(url){const reply=await fetch(url,{credentials:'same-origin'});const answer=await reply.json();
 if(!reply.ok){const e=new Error(answer.detail||`HTTP ${reply.status}`);e.body=answer;throw e;}return answer;}

function say(text){$('status').textContent=text;}
function showRefusal(e,label='refused'){
 state.refusal=e;const box=$('refusal');
 if(!e){box.hidden=true;box.textContent='';return;}
 box.hidden=false;box.innerHTML=`<strong>${esc(M.words(label))}</strong> `+M.refusalLines(e).map(l=>`<span data-fit-refusal-line>${esc(l)}</span>`).join(' · ');
}
function applyWords(){
 document.documentElement.lang=M.language();
 for(const el of document.querySelectorAll('[data-words]'))el.textContent=M.words(el.dataset.words);
}

// -- inputs
function parametersOf(){
 return state.leaves.filter(l=>state.chosen.get(l.path)?.on).map(l=>{const c=state.chosen.get(l.path);
  return {name:c.name,path:l.path,lower:c.lower,upper:c.upper,start:c.start};});
}
function leftOutOf(){
 const names=new Set(M.csvNames(state.csvText).map(r=>r.name));
 return [...state.leftOut.entries()].filter(([name,c])=>c.on&&names.has(name)).map(([row,c])=>({row,reason:c.reason}));
}
function specOf(){
 return M.specOf({parameters:parametersOf(),result:$('result-list').value,level:$('level').value,scheme:$('scheme').value,
  starts:$('starts').value,maxEvaluations:$('max-evaluations').value,leftOut:leftOutOf(),strict:$('strict').checked});
}
function renderLeftOut(){
 $('left-out').innerHTML=M.csvNames(state.csvText).map(r=>{const c=state.leftOut.get(r.name)??{on:false,reason:''};
  return `<label data-fit-leave="${esc(r.name)}"><input type="checkbox" data-row="${esc(r.name)}" data-k="on"${c.on?' checked':''}> ${esc(M.words('leave_out'))} <code>${esc(r.name)}</code></label>`+
   `<input type="text" spellcheck="false" maxlength="200" data-row="${esc(r.name)}" data-k="reason" aria-label="${esc(`${M.words('reason')} ${r.name}`)}" placeholder="${esc(M.words('reason'))}" value="${esc(c.reason)}">`;
 }).join('');
}
$('left-out').addEventListener('input',e=>{
 const t=e.target,name=t.dataset.row,k=t.dataset.k;if(name===undefined||!k)return;
 const c=state.leftOut.get(name)??{on:false,reason:''};c[k]=k==='on'?t.checked:t.value;state.leftOut.set(name,c);scheduleCheck();
});
function csvBase64(){return M.base64Of(state.csvBytes??M.utf8(state.csvText));}
function renderLeaves(){
 const box=$('leaves');
 box.innerHTML=state.leaves.map((l,i)=>{const c=state.chosen.get(l.path)??{};
  if(!l.accepted)return `<div class="leaf refused" data-fit-leaf="${esc(l.path)}" aria-disabled="true"><code>${esc(l.path)}</code> = ${esc(l.value)}<br><small>${esc(M.words('refused_leaf'))}: ${esc(l.refusal?.detail??'')} (${esc(l.refusal?.code??'')})</small></div>`;
  return `<div class="leaf" data-fit-leaf="${esc(l.path)}"><label><input type="checkbox" data-i="${i}" data-k="on"${c.on?' checked':''}> <code>${esc(l.path)}</code> = ${esc(l.value)}</label>`+
   `<div class="bounds">${['name','lower','upper','start'].map(k=>`<label><small>${esc(M.words(k))}</small><input type="text" spellcheck="false" data-i="${i}" data-k="${k}" value="${esc(c[k]??'')}"${k==='start'?` placeholder="${esc(M.words('start_default',{value:l.value}))}"`:''}></label>`).join('')}</div></div>`;
 }).join('');
}
$('leaves').addEventListener('input',e=>{
 const t=e.target,i=Number(t.dataset.i),k=t.dataset.k;if(!k)return;
 const l=state.leaves[i],c=state.chosen.get(l.path)??{on:false,name:l.path.split('.').at(-1),lower:'',upper:'',start:''};
 c[k]=k==='on'?t.checked:t.value;state.chosen.set(l.path,c);scheduleCheck();
});
for(const id of ['result-list','level','scheme','starts','max-evaluations'])$(id).addEventListener('input',()=>scheduleCheck());
$('csv').addEventListener('input',()=>{state.csvText=$('csv').value;state.csvBytes=null;renderLeftOut();scheduleCheck();});

function scheduleCheck(){clearTimeout(state.checkTimer);state.checkTimer=setTimeout(checkInputs,CHECK_MS);renderStale();}
async function checkInputs(){
 if(!state.doc)return;
 const token=++state.checkToken,params=parametersOf();
 if(!params.length){showRefusal(null);$('run').disabled=true;return;}
 if(leftOutOf().some(e=>!e.reason.trim())){$('run').disabled=true;say(M.words('reason_needed'));return;}
 say(M.words('checking'));
 try{
  const answer=await request('/api/fit/check',{doc:state.doc,spec:specOf(),csv:csvBase64()});
  if(token!==state.checkToken)return;
  if(!answer.ok){showRefusal(answer);$('run').disabled=true;say('');return;}
  showRefusal(null);$('run').disabled=!!state.running;say(M.words('ready',{rows:answer.rows,n:answer.parameters.length}));
 }catch(e){if(token===state.checkToken){showRefusal(e.body??{detail:e.message});$('run').disabled=true;}}
}

async function openDocument(doc,{title=null,spec=null,csvText='',runs=[]}={}){
 state.docToken+=1;                        // a fit started for an earlier document is not added to this one's runs
 state.doc=JSON.parse(JSON.stringify(doc));state.title=title||doc.name||'fit';state.records=runs.slice();
 state.viewed=runs.length?runs.length-1:null;state.chosen=new Map();state.units={};
 state.csvText=csvText;state.csvBytes=null;$('csv').value=csvText;
 $('result-list').value=spec?.data?.result??'';$('level').value=String(spec?.level??0.95);
 $('scheme').value=spec?.jacobian?.scheme??'forward';$('starts').value=String(spec?.starts?.count??1);$('max-evaluations').value=spec?.max_evaluations!==undefined?String(spec.max_evaluations):'';$('strict').checked=spec?.strict===true;
 for(const p of spec?.parameters??[])state.chosen.set(p.path,{on:true,name:p.name,lower:p.lower,upper:p.upper,start:p.start??''});
 state.leftOut=new Map((spec?.left_out??[]).map(e=>[e.row,{on:true,reason:e.reason??''}]));renderLeftOut();
 $('save-session').disabled=false;
 try{
  const answer=await request('/api/fit/check',{doc:state.doc});
  if(!answer.ok){state.leaves=[];showRefusal(answer);}else{state.leaves=answer.leaves;showRefusal(null);}
 }catch(e){state.leaves=[];showRefusal(e.body??{detail:e.message});}
 renderLeaves();renderRuns();renderResults();checkInputs();
}

// -- runs
async function run(){
 if(state.running||!state.doc)return;
 const body={doc:state.doc,spec:specOf(),csv:csvBase64()};
 await track(()=>request('/api/fit/run',body).then(start=>start.run));
}
// Follows one fit from its id to its record: a fit started here (``idOf`` asks for it) or the running fit a reload found.
async function track(idOf){
 state.running={id:null,owner:state.docToken,cancel:false};$('run').disabled=true;$('cancel').hidden=false;say(M.words('running',{runs:0}));
 try{
  const id=await idOf();state.running.id=id;let status;
  if(state.running.cancel)await sendCancel(id);   // Cancel was pressed before the id arrived
  for(;;){
   status=await get(`/api/fit/runs/${encodeURIComponent(id)}`);
   if(status.status!=='running')break;
   say(M.words('running',{runs:status.runs}));
   await new Promise(r=>setTimeout(r,POLL_MS));
  }
  if(status.status==='cancelled'){say(M.words('cancelled'));return;}
  if(status.status!=='done'){showRefusal(status.error??{detail:'The fit failed.'});say('');return;}
  const record=await get(`/api/fit/runs/${encodeURIComponent(id)}/record`);
  M.checkRecord(record);
  if(state.running.owner!==state.docToken){say(M.words('fit_other_document',{status:M.statusWords(record.fit.status)}));return;}
  showRefusal(null);                        // a refusal shown before (a busy server, say) no longer stands
  state.records.push(record);if(state.records.length>M.MAX_RUNS)state.records.shift();
  state.viewed=state.records.length-1;
  say(M.words('fit_done',{n:state.records.length,status:M.statusWords(record.fit.status),runs:record.fit.evaluations,seconds:M.formatNumber(record.seconds).text}));
 }catch(e){showRefusal(e.body??{detail:e.message});say('');}
 finally{state.running=null;$('cancel').hidden=true;$('run').disabled=!state.doc;renderRuns();renderResults();}
}
// A reload during a fit: the running fit, its document and inputs, followed as if started here.
async function resume(){
 let running;
 try{running=await get('/api/fit/running');}catch{return;}
 if(!running||!running.run)return;
 await openDocument(running.document,{title:running.document?.name,spec:running.spec,csvText:running.csv_text??''});
 await track(async()=>running.run);
}
async function cancel(){
 if(!state.running)return;
 const id=state.running.id;
 if(!id){state.running.cancel=true;say(M.words('cancelling'));return;}
 await sendCancel(id);
}
async function sendCancel(id){
 try{await request(`/api/fit/runs/${encodeURIComponent(id)}/cancel`);}catch(e){showRefusal(e.body??{detail:e.message});}
}

// -- results
const record=()=>state.viewed===null?null:state.records[state.viewed];
function renderRuns(){
 $('runs').innerHTML=state.records.map((r,i)=>`<option value="${i}"${i===state.viewed?' selected':''}>${esc(M.runLabel(r,i))}</option>`).join('');
 renderStale();
}
function renderStale(){
 const r=record();
 if(!r){$('stale').textContent='';return;}
 const now={doc:state.doc,spec:specOf(),csvText:state.csvBytes?new TextDecoder().decode(state.csvBytes).replace(/^\ufeff/,''):state.csvText};
 $('stale').textContent=M.matches(r,now)?M.words('current',{n:state.viewed+1}):M.words('stale',{n:state.viewed+1});
}
function renderPlot(){
 const r=record();
 $('plot').innerHTML=r?M.plotSvg(M.plotOf(r,{band:$('show-band').checked})):'';
}
function renderTable(){
 const r=record();if(!r){$('table').innerHTML='';return;}
 const fullPrecision=$('full-precision').checked,rows=M.parameterRows(r,{units:state.units,fullPrecision});
 const cell=(f,attr)=>f?`<td class="num" ${attr} title="${esc(f.title)}">${esc(f.text)}</td>`:`<td class="num" ${attr}>—</td>`;
 const head=`<tr><th>${esc(M.words('name'))}</th><th>${esc(M.words('value'))}</th><th>${esc(M.words('unit'))}</th><th>${esc(M.words('standard_error'))}</th><th>${esc(rows[0]?.intervalLabel??'')}</th><th>${esc(M.words('flags'))}</th></tr>`;
 const body=rows.map(p=>`<tr data-fit-parameter="${esc(p.name)}"><th>${esc(p.name)}</th>`+cell(p.value,'data-fit-value')+
  `<td><select data-fit-unit="${esc(p.name)}" aria-label="${esc(`${M.words('unit')} ${p.name}`)}">${p.units.map((u,i)=>`<option value="${i?'si':'unit'}"${(i?'si':'unit')===(state.units[p.name]??'unit')?' selected':''}>${esc(u)}</option>`).join('')}</select></td>`+
  cell(p.standardError,'data-fit-se')+
  `<td class="num" data-fit-interval>${p.interval?`<span title="${esc(p.interval[0].title)}">${esc(p.interval[0].text)}</span> … <span title="${esc(p.interval[1].title)}">${esc(p.interval[1].text)}</span>`:'—'}${p.conditional?`<span class="conditional" data-fit-conditional>${esc(p.conditional.text)}</span>`:''}${p.boundNotes.map(t=>`<span class="conditional" data-fit-bound-note>${esc(t)}</span>`).join('')}${p.warning?`<span class="conditional" data-fit-interval-warning>${esc(p.warning)}</span>`:''}${p.correlated?`<span class="conditional" data-fit-correlated-mark>${esc(p.correlated)}</span>`:''}${p.runWarning?`<span class="conditional" data-fit-run-warning>${esc(p.runWarning)}</span>`:''}${p.reach.map(f=>`<span class="conditional" data-fit-reach="${esc(f.flag)}">${esc(f.text)}</span>`).join('')}</td>`+
  `<td data-fit-flags>${p.flags.map(f=>`<span class="flag" data-fit-flag="${esc(f.flag)}">${esc(f.text)}</span>`).join('')}</td></tr>`).join('');
 $('table').innerHTML=`<table data-fit-table>${head}${body}</table>`;
}
function renderDetails(){
 const r=record();if(!r){$('details').innerHTML='';$('fit-status').innerHTML='';$('band-text').textContent='';return;}
 const s=M.statusOf(r);
 $('fit-status').innerHTML=`<p><strong>${esc(M.words('status'))}:</strong> <span class="status-${esc(s.status)}" data-fit-status="${esc(s.status)}">${esc(s.text)}</span></p>`+
  `<p class="message"><small>${esc(s.messageLabel)}:</small> <span data-fit-message>${esc(s.message)}</span></p>`;
 $('band-text').textContent=r.curve?M.bandText(r):'';
 const corr=M.correlationRows(r);
 let html='';
 if(corr)html+=`<h3>${esc(M.words('correlation'))}</h3><div class="table-wrap"><table data-fit-correlation><tr><th></th>${corr.map(c=>`<th>${esc(c.name)}</th>`).join('')}</tr>`+
  corr.map(row=>`<tr><th>${esc(row.name)}</th>${row.cells.map(c=>`<td class="num${c.strong?' strong':''}" title="${esc(c.title)}">${esc(c.text)}</td>`).join('')}</tr>`).join('')+`</table></div>`+
  ((r.fit.strongly_correlated??[]).length?`<p class="note">${esc(M.words('strongly_correlated'))}</p>`:'');
 const good=M.goodnessLines(r),misfit=M.misfitOf(r),correlated=M.correlationLines(r);
 if(good.length||misfit||correlated.length)html+=`<h3>${esc(M.words('goodness'))}</h3>`+good.map(l=>`<p data-fit-goodness>${esc(l)}</p>`).join('')+
  (misfit?`<p class="misfit" data-fit-misfit>${esc(misfit)}</p>`:'')+correlated.map(l=>`<p class="misfit" data-fit-correlated>${esc(l)}</p>`).join('');
 html+=`<h3>${esc(M.words('left_out_heading'))}</h3><p data-fit-left-out-line>${esc(M.leftOutLine(r))}</p>`;
 const warned=M.runWarningLines(r);
 if(warned.length)html+=`<h3>${esc(M.words('run_warnings'))}</h3>`+warned.map(l=>`<p data-fit-run-warning-line>${esc(l)}</p>`).join('');
 const note=M.intervalNoteOf(r);
 if(note)html+=`<p class="note" data-fit-interval-note>${esc(note)}</p>`;
 const ident=M.identifiabilityLines(r);
 if(ident.length)html+=`<h3>${esc(M.words('identifiability'))}</h3>`+ident.map(l=>`<p data-fit-identifiability>${esc(l)}</p>`).join('');
 html+=M.summaryLines(r).map(l=>`<p class="note" data-fit-summary>${esc(l)}</p>`).join('');
 const starts=M.startLines(r);
 if(starts.length>1)html+=`<h3>${esc(M.words('starts_table'))}</h3>`+starts.map(l=>`<p class="note">${esc(l)}</p>`).join('');
 $('details').innerHTML=html;
}
// the strict refusal of whichever record is selected, after a fit, a choice in the list or a session reopened (R3)
function renderStrict(){
 const box=$('strict-refusal'),lines=M.strictLines(record());
 if(!lines.length){box.hidden=true;box.textContent='';return;}
 box.hidden=false;box.innerHTML=`<strong>${esc(M.words('strict_refused'))}</strong> `+lines.map(l=>`<span data-fit-strict-line>${esc(l)}</span>`).join(' · ');
}
function renderResults(){renderPlot();renderTable();renderDetails();renderStale();renderStrict();}

$('table').addEventListener('change',e=>{const name=e.target.dataset.fitUnit;if(name===undefined)return;state.units[name]=e.target.value;renderTable();});
$('show-band').addEventListener('change',renderPlot);
$('full-precision').addEventListener('change',renderTable);
$('runs').addEventListener('change',e=>{state.viewed=Number(e.target.value);renderResults();});
$('run').addEventListener('click',run);
$('cancel').addEventListener('click',cancel);
$('language').addEventListener('change',e=>{M.setLanguage(e.target.value);applyWords();renderLeaves();renderLeftOut();renderRuns();renderResults();});

// -- files
function pick(input){return new Promise(resolve=>{input.value='';input.onchange=()=>resolve(input.files[0]??null);input.click();});}
$('open-document').addEventListener('click',async()=>{const file=await pick($('document-file'));if(!file)return;
 try{const doc=JSON.parse(await file.text());await openDocument(doc,{title:file.name.replace(/\.json$/,'')});say(M.words('opened',{file:file.name}));}
 catch(e){showRefusal({detail:e.message});}});
$('open-session').addEventListener('click',async()=>{const file=await pick($('session-file'));if(!file)return;
 try{const s=M.readSession(await file.text());await openDocument(s.document,{spec:s.spec,csvText:s.csvText,runs:s.runs});say(M.words('opened',{file:file.name}));}
 catch(e){showRefusal({detail:e.message});}});
$('open-csv').addEventListener('click',async()=>{const file=await pick($('csv-file'));if(!file)return;
 state.csvBytes=new Uint8Array(await file.arrayBuffer());state.csvText=new TextDecoder().decode(state.csvBytes).replace(/^\ufeff/,'');
 $('csv').value=state.csvText;renderLeftOut();scheduleCheck();});
$('save-session').addEventListener('click',()=>{
 if(!state.doc)return;
 try{
  const text=M.writeSession({document:state.doc,spec:specOf(),csvText:state.csvText,runs:state.records});
  const name=M.sessionFileName(state.title),url=URL.createObjectURL(new Blob([text],{type:'application/json'}));
  const a=document.createElement('a');a.href=url;a.download=name;document.body.append(a);a.click();a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),1000);say(M.words('saved',{file:name}));
 }catch(e){showRefusal({detail:e.message});}
});
$('example').addEventListener('change',async e=>{const x=state.examples.find(v=>v.id===e.target.value);if(x)await openDocument(x.document,{title:x.id,spec:x.spec,csvText:x.csv});});

async function start(){
 applyWords();
 try{state.examples=await (await fetch('/fit-assets/fit-examples.json',{credentials:'same-origin'})).json();}catch{state.examples=[];}
 for(const x of state.examples){const o=document.createElement('option');o.value=x.id;o.textContent=x.title;$('example').append(o);}
 say(M.words('no_document'));
 document.body.dataset.fitReady='true';
 await resume();
}
// The page's state and record functions, for the browser checks (read only).
window.fitPage={state,model:M,render:renderResults,open:openDocument};
start();
