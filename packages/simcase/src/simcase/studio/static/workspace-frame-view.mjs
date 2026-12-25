// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 3D frames: its page in the workspace (the Model library's "3D frames" card). It opens a shipped example, a document
// or a session; renders the fields of the document from the form description (GET /api/form/{type}: the slot table,
// no rules of its own), writes what is typed into the document and asks POST /api/frame/check after every edit (the
// refusal shown at the field its path names, information on its node); switches units through POST /api/form/convert;
// runs (POST /api/frame/run, Cancel, then the run's record); draws the model, the loads, the deformed shape, the
// section-force diagrams with their point-load jumps, and the mode shapes in a three.js view (vendored 0.186.1), with
// the probe, the tables and the mode list; saves and opens documents and sessions (workspace-frame-session.mjs).
import {pendingForms,applyAll,keepTyped,rowsTyped,markRows,notRunWords,notSavedWords,appliedWords} from './workspace-pending-edits.mjs';
import {drawPanel} from './workspace-keep-field.mjs';
import {savedRefused} from './workspace-unsaved.mjs';
import * as THREE from '/vendor/three-0.186.1/three.module.js';
import {markPageTabs} from './workspace-tabs.mjs';
import {acceptanceKeeper} from './workspace-accepted.mjs';
import {STATIC,MODES,BUCKLING,LARGE,BLOCK,EXAMPLES_URL,DIAGRAMS,words,solveTimeText,refusalText,setLanguage,language,shown,shownUnit,entryOf,kindOf,kindWords,blockOf,
 pathText,parsePath,fieldOf,quantityOf,getAt,edit as editDoc,memberRemoval,quantityTexts,unitRequest,applyConverted,fieldForRefusal,
 decode,decodeModel,extentOf,diagramGeometry,deformedGeometry,modeGeometry,loadArrows,jumpMarkers,informationLines,
 shownValues,nodeRows,endRows,stressRows,modeRows,probe as probeAt,scaleWords,scalesOf,savedText,outOfDate,documentText,
 roundScale,autoScale,axisOf,releaseGlyphs,springGlyphs,lineLoadGlyphs,arrowLegend,drawnRows,GROUPS,fieldPaths,anchorPaths,shownPaths,groupOfPath,unitGroups,valueOfText,textOfValue,typedValue,appliedValue,pointFieldOf} from './workspace-frame.mjs';
export {valueOfText,textOfValue};
import {warningsHtml} from './workspace-warnings.mjs';
import {decodePath,stateRows,curve,defaultCurve,curveSvg,statusLine,partRows,reactionRows,deformedState,criticalRows,estimateText,progressText,
 unstableStretches,nodeName,probeText,COMPONENT_NAMES,words as pathWords} from './workspace-frame-path.mjs';
import {writeFrameSession,readFrameSession,sessionFileName} from './workspace-frame-session.mjs';
import {newestThatFit} from './workspace-page-recovery.mjs';

const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=250,DEADLINE_MS=30*60*1000;
const GROUP_WORDS={nodes:'nodes',sections:'sections',members:'members',supports:'held',loads:'loads',study:'study',units:'units'};
const UNTITLED='3D frames';   // the name of a document without one, in the files it is saved to: the same in every language

class FrameView{
 constructor(canvas,onPick){
  this.canvas=canvas;this.onPick=onPick;
  this.renderer=new THREE.WebGLRenderer({canvas,antialias:true,preserveDrawingBuffer:true});
  this.renderer.setPixelRatio(globalThis.devicePixelRatio||1);this.renderer.setClearColor(0xfbfcfd,1);
  this.scene=new THREE.Scene();this.camera=new THREE.OrthographicCamera(-1,1,1,-1,-100,100);
  this.theta=-Math.PI/3;this.phi=Math.PI/2.6;this.zoom=1;this.objects=[];this.pickable=null;this.centre=[0,0,0];this.radius=1;
  let drag=null;
  canvas.addEventListener('pointerdown',ev=>{drag={x:ev.clientX,y:ev.clientY,moved:false};canvas.setPointerCapture?.(ev.pointerId);});
  canvas.addEventListener('pointermove',ev=>{if(!drag){this.hover(ev);return;}const dx=ev.clientX-drag.x,dy=ev.clientY-drag.y;if(Math.abs(dx)+Math.abs(dy)>3)drag.moved=true;
   if(drag.moved){this.theta-=dx*0.01;this.phi=Math.min(Math.PI-0.01,Math.max(0.01,this.phi-dy*0.01));drag.x=ev.clientX;drag.y=ev.clientY;this.render();}});
  canvas.addEventListener('pointerup',ev=>{const was=drag;drag=null;if(was&&!was.moved)this.pick(ev);});
  canvas.addEventListener('wheel',ev=>{ev.preventDefault();this.zoom*=ev.deltaY>0?1.1:1/1.1;this.render();},{passive:false});
  canvas.addEventListener('keydown',ev=>{const k=ev.key;if(k==='ArrowLeft')this.theta+=Math.PI/12;else if(k==='ArrowRight')this.theta-=Math.PI/12;
   else if(k==='ArrowUp')this.phi=Math.max(0.01,this.phi-Math.PI/12);else if(k==='ArrowDown')this.phi=Math.min(Math.PI-0.01,this.phi+Math.PI/12);
   else if(k==='+'||k==='=')this.zoom/=1.1;else if(k==='-')this.zoom*=1.1;else return;ev.preventDefault();this.render();});
  this.resize=new ResizeObserver(()=>this.render());this.resize.observe(canvas);
 }
 clear(){for(const o of this.objects){this.scene.remove(o);o.geometry?.dispose?.();o.material?.dispose?.();}this.objects=[];this.pickable=null;}
 add(o){this.scene.add(o);this.objects.push(o);return o;}
 frame(nodes){const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  for(let i=0;i<nodes.length;i+=3)for(let c=0;c<3;c++){lo[c]=Math.min(lo[c],nodes[i+c]);hi[c]=Math.max(hi[c],nodes[i+c]);}
  this.centre=lo.map((l,c)=>(l+hi[c])/2);this.radius=Math.max(1e-30,Math.hypot(...hi.map((h,c)=>h-lo[c]))/2)*1.15;}
 lines(positions,colour,opacity=1){const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(positions instanceof Float32Array?positions:Float32Array.from(positions),3));
  return this.add(new THREE.LineSegments(g,new THREE.LineBasicMaterial({color:colour,transparent:opacity<1,opacity})));}
 points(positions,colour,size){const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(Float32Array.from(positions),3));
  return this.add(new THREE.Points(g,new THREE.PointsMaterial({color:colour,size,sizeAttenuation:false})));}
 /** arrows as one set of line segments: a shaft ending at the point and a two-stroke head (drawn length = |load| × scale) */
 arrows(list,colour){
  const out=new Float32Array(list.length*18);let o=0;
  for(const a of list){const n=Math.hypot(...a.value);if(!(a.length>0&&n>0))continue;const d=a.value.map(x=>x/n),L=a.length,h=Math.min(L*0.3,this.radius*0.06);
   const s=a.at.map((x,c)=>x-d[c]*L),side=Math.abs(d[2])<0.9?[0,0,1]:[1,0,0],w=[d[1]*side[2]-d[2]*side[1],d[2]*side[0]-d[0]*side[2],d[0]*side[1]-d[1]*side[0]],wn=Math.hypot(...w)||1;
   const b=a.at.map((x,c)=>x-d[c]*h),off=w.map(x=>x/wn*h*0.4);
   for(const p of [s,a.at,a.at,b.map((x,c)=>x+off[c]),a.at,b.map((x,c)=>x-off[c])])for(let c=0;c<3;c++)out[o++]=p[c];}
  if(o)this.lines(out.subarray(0,o),colour);
 }
 render(){
  const r=this.canvas.getBoundingClientRect(),w=Math.max(1,r.width),h=Math.max(1,r.height);
  this.renderer.setSize(w,h,false);const s=this.radius*this.zoom,a=w/h;
  Object.assign(this.camera,{left:-s*a,right:s*a,top:s,bottom:-s,near:-100*this.radius,far:100*this.radius});this.camera.updateProjectionMatrix();
  const c=this.centre,d=new THREE.Vector3(Math.sin(this.phi)*Math.cos(this.theta),Math.sin(this.phi)*Math.sin(this.theta),Math.cos(this.phi));
  this.camera.position.set(c[0]+d.x*this.radius*4,c[1]+d.y*this.radius*4,c[2]+d.z*this.radius*4);this.camera.up.set(0,0,1);this.camera.lookAt(c[0],c[1],c[2]);
  this.renderer.render(this.scene,this.camera);
 }
 /** the nearest pickable point to the pointer (screen distance), or null */
 nearest(ev){
  if(!this.pickable)return null;const r=this.canvas.getBoundingClientRect(),p=this.pickable,v=new THREE.Vector3();
  let best=-1,gap=Infinity;const x=ev.clientX-r.left,y=ev.clientY-r.top;
  for(let j=0;j<p.length/3;j++){v.set(p[3*j],p[3*j+1],p[3*j+2]).project(this.camera);const sx=(v.x+1)/2*r.width,sy=(1-v.y)/2*r.height,d=(sx-x)**2+(sy-y)**2;if(d<gap){gap=d;best=j;}}
  return best>=0&&gap<=24*24?best:null;
 }
 hover(ev){if(this.onHover){const j=this.nearest(ev);if(j!==this.hovered){this.hovered=j;this.onHover(j);}}}
 pick(ev){this.onPick?.(this.nearest(ev));}
 dispose(){this.resize.disconnect();this.clear();this.renderer.dispose();}
}

export function createFrameView(ctx){
 const $=ctx.$;
 let visible=false,doc=null,source=null,title='',examples=null,forms={},records=[],viewed=null,show='model',mode=0,scale=null,running=null,
  message='',refusal=null,checked=null,selection='document',probe=null,view=null,showAxes=false,showSections=false,adding={},memberFilter='',allRows=false,
  pathState=null,curveOf=null;   // the large-displacement path: the state shown (its own number) and the curve's node and component
 // a message and the probe's line are kept as the words they were made from, so that they follow the language
 const textOf=m=>typeof m==='function'?m():m??'';
 let said='';
 const keeper=acceptanceKeeper(),leaving=()=>keeper.written(doc);      // doc has plain values; leaving() is what leaves the page
 const say=text=>{message=text;said=textOf(text);ctx.notice?.(said);};
 const shownTitle=()=>title||words('app');
 const form=()=>forms[kindOf(doc)];
 async function loadExamples(){
  if(examples)return examples;
  const reply=await fetch(EXAMPLES_URL,{credentials:'same-origin'});
  if(!reply.ok)throw new Error(words('examples_failed'));
  examples=await reply.json();return examples;
 }
 async function loadForm(kind){if(!forms[kind])forms[kind]=await ctx.get(`/api/form/${encodeURIComponent(kind)}`);return forms[kind];}
 let checks=0;   // the number of the latest check: an answer to an earlier one is for a document since replaced
 // text typed and not applied: Run applies it first (pending edits); refused edits are counted, the latest check awaited
 let checking=null,editFailures=0;
 const typedRows=rowsTyped();   // the text typed on rows of the tree that are not shown
 /** What is shown is what is used: the fields' typed values (not an "add" form: a node, a member, a load adds nothing
  * that was not asked for), on the settings shown and on the rows left, applied first. */
 const applyTyped=()=>{let seen=editFailures;return applyAll($('inspector'),typedRows,()=>{const x=editFailures!==seen;seen=editFailures;return x;},'form[data-frame-field]',row=>{selection=row;ctx.render();});};
 /** Save and Export write the frame shown: its typed values applied first, or nothing written (null). */
 const beforeWriting=()=>{const {refused,applied}=applyTyped();if(refused){say(notSavedWords(refused.label,typeof message==='function'?message():message));render();return null;}return applied.length?' '+appliedWords(applied):'';};
 /** Text typed and not applied, on the settings shown or on a row left. */
 const typedNow=()=>typedRows.typed.size>0||visible&&pendingForms($('inspector'),'form[data-frame-field]').length>0;
 function check(){checking=checkNow();return checking;}
 async function checkNow(){
  const mine=++checks;refusal=null;
  try{await loadForm(kindOf(doc));if(mine!==checks)return;const answer=await ctx.request('/api/frame/check',{doc:leaving()});if(mine!==checks)return;checked=answer;
   if(!answer.ok)refusal={detail:answer.detail,path:keeper.shownPath(answer.path),code:answer.code,korean:answer.korean};
   else if(!answer.runnable)refusal={...answer.run_refusal,path:keeper.shownPath(answer.run_refusal?.path),soft:true};}
  catch(e){if(mine!==checks)return;refusal={detail:e.message};}
  saveChecked();render();
 }
 let saved=new Set();   // the runs that a session file holds: the opened ones, and those of a session saved here
 let written=null;      // the document that a file holds: the opened one, or the one last saved here (Undo comes back to it)
 const unsaved=()=>records.filter(r=>!saved.has(r)).length,edited=()=>doc!==written;
 let replaced=null;   // A3: the frame the last replace took away, with its runs, to bring back once
 /** Asked before another frame takes the place of runs or edits that no file holds; false: the open frame stays. */
 function mayReplace(){
  const count=doc?unsaved():0,changed=edited()||typedNow();if(!doc||(!count&&!changed)){replaced=null;return true;}   // nothing to lose: not kept, and the frame kept before goes too
  if(globalThis.confirm(words(!count?'replace_edits':changed?'replace_both':'replace_runs',{title:shownTitle(),count}))){
   replaced={doc:JSON.parse(JSON.stringify(leaving())),title,shown:shownTitle(),records:records.slice(),saved:new Set(saved),source,edited:edited()};return true;}
  const kept=shownTitle();say(()=>words('kept',{title:kept}));render();return false;
 }
 function bringBack(){
  const k=replaced;if(!k)return;
  if(!mayReplace())return;
  if(replaced===k)replaced=null;
  open(k.doc,{asTitle:k.title||null,runs:k.records,text:k.source});saved=new Set(k.saved);if(k.edited)written=null;   // its edits are still no file's
  say(()=>words('brought_back',{title:k.shown}));render();
 }
 let runCount=0; // the runs done on this page: the page keeps the newest four
 let opened=0;   // the number of the open document: a run started under an earlier one belongs to that one
 function open(next,{asTitle=null,runs=[],text=null,recovered=false}={}){
  entryOf(next);opened++;typedRows.forget();doc=keeper.open(JSON.parse(JSON.stringify(next)));written=recovered?null:doc;source=text;title=asTitle||doc.name||'';records=runs.slice();saved=new Set(recovered?[]:records);past=[];future=[];viewed=records.length?records.length-1:null;
  show=viewed===null?'model':[STATIC,LARGE].includes(records[viewed].kind)?'deformed':'mode';mode=0;scale=null;pathState=null;curveOf=null;visible=true;ctx.onShow?.();selection='document';probe=null;ctx.ui.page='Model';check();render();
 }
 // the documents before and after the one shown, for Undo and Redo; opening another document starts them again
 let past=[],future=[];const HISTORY=100;
 function change(fn,announce=''){
  try{const next=keeper.edited(fn,doc);past.push(doc);if(past.length>HISTORY)past.shift();future=[];doc=next;const dropped=keeper.dropped();message=dropped?()=>[textOf(announce),dropped].filter(Boolean).join(' '):announce;replaced=null;check();ctx.onState?.();}
  catch(e){editFailures++;say(e.message);render();}
 }
 function step(from,to,said){if(!from.length)return;to.push(doc);doc=from.pop();say(()=>words(said));check();ctx.onState?.();}
 const undo=()=>step(past,future,'undone'),redo=()=>step(future,past,'redone');
 function removeMember(name){
  let found;try{found=memberRemoval(doc,name);}catch(e){say(e.message);return;}
  const {loads,loose}=found;change(d=>editDoc(d,{op:'remove_member',name}));
  say(()=>words(loose.length?'member_removed_loose':'member_removed',{name,loads,nodes:loose.join(', ')}));
 }
 async function switchUnits(group,unit){
  try{const f=form(),sent=doc,{items,request}=unitRequest(f,keeper.written(sent),group,unit);if(!items.length)return;
   const answer=await ctx.request('/api/form/convert',request);
   if(sent!==doc)return say(()=>words('units_late',{unit}));       // the frame was edited or another opened since: the answer is not for it
   change(d=>applyConverted(keeper.written(d),items,answer.items),()=>words('units_written',{count:items.length,unit}));}
  catch(e){say(e.message);render();}
 }
 async function run(){
  if(running)return say(()=>words('running'));
  const {refused,applied}=applyTyped();
  if(refused){say(notRunWords(refused.label,typeof message==='function'?message():message));render();return;}
  if(applied.length){await checking;say(appliedWords(applied));}
  if(refusal){const mine=refusal;return say(()=>refusalText(mine));}
  running={started:Date.now(),estimate:checked?.estimated_seconds??null,id:null};render();
  const mine=opened,runTitle=shownTitle(),elsewhere=()=>mine!==opened;
  try{
   const start=await ctx.request('/api/frame/run',{doc:leaving()});running.id=start.run;let status;
   for(;;){
    status=await ctx.get(`/api/frame/runs/${encodeURIComponent(start.run)}`);
    if(status.status!=='running')break;
    if(status.progress&&running.progress?.state!==status.progress.state){running.progress=status.progress;const el=document.querySelector('[data-frame-progress]');if(el)el.textContent=progressText(status.progress);}
    if(Date.now()-running.started>DEADLINE_MS)throw new Error(words('run_timeout'));
    await new Promise(r=>setTimeout(r,POLL_MS));
   }
   if(elsewhere())return say(()=>words('run_elsewhere',{title:runTitle}));
   if(status.status!=='done'&&status.status!=='stopped'){if(status.error?.path)refusal={detail:status.error.detail,path:keeper.shownPath(status.error.path),code:status.error.code,korean:status.error.korean};throw new Error(status.error?.detail||words('run_failed'));}
   const record=await ctx.get(`/api/frame/runs/${encodeURIComponent(start.run)}/record`);
   if(elsewhere())return say(()=>words('run_elsewhere',{title:runTitle}));
   records.push(record);runCount++;if(records.length>4)records.shift();viewed=records.length-1;show=[STATIC,LARGE].includes(record.kind)?'deformed':'mode';mode=0;scale=null;pathState=null;curveOf=null;
   // a stopped path is a result, never "complete" (its status line says where and why it stopped)
   const n=records.length,first=applied.length?' '+appliedWords(applied):'';say(()=>words(status.status==='stopped'?'stopped_run':'complete',{n,kind:kindWords(record.kind),members:record.model.galerkin_members,seconds:shown(status.seconds)})+first);
  }catch(e){say(elsewhere()?`${runTitle}: ${e.message}`:e.message);}
  finally{running=null;render();}
 }
 async function cancel(){if(running?.id){try{await ctx.request(`/api/frame/runs/${encodeURIComponent(running.id)}/cancel`,{});}catch(e){say(e.message);}}}
 const download=(text,name)=>{const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/json'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);};
 const slug=t=>String(t||'frame').toLowerCase().replace(/\.json$/,'').replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'frame';
 /** What Save says; again when the check of the document, asked before it, comes back with a refusal. */
 let savedSay=null,savedSaid='';
 const saySaved=(name,first)=>{savedSay=()=>(savedRefused(name,refusal,refusal&&refusalText(refusal))??words('saved',{name}))+first;savedSaid=savedSay();say(savedSay);ctx.onSaved?.();return savedSaid;};
 const saveChecked=()=>{if(savedSay&&message===savedSay&&savedSay()!==savedSaid){savedSaid=savedSay();say(savedSay);}};
 /** Both say what they said when the file was written, or null. */
 function saveDocument(){const first=beforeWriting();if(first===null)return null;const name=`${slug(title||UNTITLED)}.json`;download(savedText(leaving(),source),name);written=doc;const said=saySaved(name,first);render();ctx.onState?.();return said;}
 function saveSession(){const first=beforeWriting();if(first===null)return null;try{const text=writeFrameSession(leaving(),records,source),name=sessionFileName(title||UNTITLED);download(text,name);saved=new Set(records);written=doc;const said=saySaved(name,first);render();return said;}catch(e){say(e.message);return null;}}
 async function openFile(file,asSession){
  try{const text=await file.text(),tree=JSON.parse(text);
   if(asSession){const s=readFrameSession(tree);if(!mayReplace())return;open(s.document,{asTitle:file.name,runs:s.runs,text:s.source});}
   else{entryOf(tree);if(!mayReplace())return;open(tree,{asTitle:file.name,text});}
   say(()=>words('opened',{name:file.name}));}catch(e){say(e.message);}
 }

 // -- fields, from the form description
 const entryPath=()=>entryOf(doc).path;
 const pathsOf=group=>fieldPaths(doc,group);
 const shownPathsNow=()=>shownPaths(doc);
 const groupOf=p=>groupOfPath(doc,p);
 function names(){const b=blockOf(doc);return {nodes:Object.keys(b.nodes??{}),sections:Object.keys(b.sections??{}),members:Object.keys(b.members??{})};}
 function inputFor(segs){
  const f=fieldOf(form(),segs),points=pointFieldOf(form(),segs),q=quantityOf(form(),points??f),v=getAt(doc,segs),id=pathText(segs),label=segs.slice(-2).join(' · ');
  const hint=q?` (${(q.description?.[language()]??q.description?.en??q.name).replace(/\.$/,'')}; ${words('hint_units',{menu:q.menu.join(', ')})}${points?`; ${words('points_hint')}`:''})`:f?.values?` (${f.values.join(', ')})`:'';
  let control;
  if(f?.kind==='enum'&&!Array.isArray(v))control=`<select name="value" aria-label="${esc(label)}">${f.values.map(x=>`<option value="${esc(x)}"${x===v?' selected':''}>${esc(x)}</option>`).join('')}</select>`;
  else if(f?.kind==='bool')control=`<select name="value" aria-label="${esc(label)}">${['true','false'].map(x=>`<option${String(v)===x?' selected':''}>${x}</option>`).join('')}</select>`;
  else{const list=f?.kind==='id'?(segs.at(-1)==='section'?names().sections:segs.at(-1)==='member'?names().members:names().nodes):null;
   control=`<input name="value" value="${esc(textOfValue(v))}" spellcheck="false" aria-label="${esc(label)}"${list?` list="frame-names-${esc(segs.at(-1))}"`:''}>`;}
  const refused=refusal&&!refusal.soft&&fieldForRefusal(refusal.path,shownPathsNow())===id;
  const info=(checked?.information??[]).filter(i=>keeper.shownPath(i.path)===id).map(i=>`<p class="note" data-frame-info="${esc(id)}">${esc(i.message)}</p>`).join('');
  return `<form class="frame-field" data-frame-field="${esc(id)}"><label>${esc(label)}${esc(hint)} ${control}</label><button type="submit">${esc(words('apply'))}</button>`+
   `<button type="button" data-frame-unset="${esc(id)}" aria-label="${esc(words('remove_named',{what:label}))}">${esc(words('remove'))}</button></form>`+
   (refused?`<p class="m3-refused" role="alert" data-frame-refused="${esc(id)}">${esc(refusalText(refusal))}</p>`:'')+info;
 }
 /** the keys a form field below an object pattern names: what "add" offers there */
 function childKeys(segs){
  const out=[];
  for(const f of form().fields){const p=parsePathPattern(f.pattern);if(p.length!==segs.length+1)continue;const last=p.at(-1);
   if(typeof last!=='string'||last==='*'||last==='[]')continue;if(p.slice(0,-1).every((s,i)=>s==='*'?typeof segs[i]==='string':s==='[]'?typeof segs[i]==='number':s===segs[i])&&f.kind!=='refused')out.push(last);}
  return [...new Set(out)].filter(k=>getAt(doc,[...segs,k])===undefined);
 }
 const parsePathPattern=pattern=>(pattern.match(/\["(?:[^"\\]|\\.)*"\]|\[\]|\*|[A-Za-z_][A-Za-z0-9_]*/g)??[]).map(t=>t.startsWith('["')?JSON.parse(t.slice(1,-1)):t);
 /** the keys of a menu, a load's with what it is */
 const keyOptions=keys=>keys.map(k=>{const said=`key_${k}`,what=words(said);return `<option value="${esc(k)}">${esc(what===said?k:`${k} (${what})`)}</option>`;}).join('');
 function addKey(segs){const keys=childKeys(segs);if(!keys.length)return '';const id=pathText(segs);
  return `<form class="frame-add-key" data-frame-add-key="${esc(id)}"><label>${esc(words('add_to',{key:segs.at(-1)}))} <select name="key">${keyOptions(keys)}</select></label><input name="value" aria-label="${esc(words('value'))}" spellcheck="false"><button type="submit">${esc(words('add'))}</button></form>`;}
 function unitsPanel(){
  return `<fieldset data-frame-units><legend>${esc(words('units'))}</legend>`+unitGroups(form(),doc).map(g=>`<label>${esc(g.names.join(', '))} <select data-frame-unit="${esc(g.names.join(','))}" aria-label="${esc(words('unit_of',{names:g.names.join(', ')}))}"><option value="">—</option>${g.menu.map(u=>`<option>${esc(u)}</option>`).join('')}</select></label>`).join('')+`</fieldset>`;
 }
 function structure(group){
  const n=names(),opt=list=>list.map(x=>`<option>${esc(x)}</option>`).join('');
  const kind=kindOf(doc);
  if(group==='nodes')return `<form data-frame-op="add_node"><fieldset><legend>${esc(words('add_node'))}</legend><label>${esc(words('name'))} <input name="name"></label><label>x <input name="x"></label><label>y <input name="y"></label><label>z <input name="z"></label><button type="submit">${esc(words('add'))}</button></fieldset></form>`+
   n.nodes.map(x=>`<button type="button" data-frame-remove="node" data-name="${esc(x)}">${esc(words('remove_named',{what:x}))}</button>`).join(' ');
  if(group==='sections')return `<form data-frame-op="add_section"><fieldset><legend>${esc(words('add_section'))}</legend><label>${esc(words('name'))} <input name="name"></label><label>${esc(words('shape'))} <select name="shape">${opt(fieldOf(form(),[...BLOCK,'sections','x','shape'])?.values??[])}</select></label><button type="submit">${esc(words('add'))}</button></fieldset></form>`+
   n.sections.map(x=>addKey([...BLOCK,'sections',x])).join('');
  if(group==='members')return `<form data-frame-op="add_member"><fieldset><legend>${esc(words('add_member'))}</legend><label>${esc(words('name'))} <input name="name"></label><label>${esc(words('start'))} <select name="start">${opt(n.nodes)}</select></label><label>${esc(words('end'))} <select name="end">${opt(n.nodes)}</select></label><label>${esc(words('section'))} <select name="section">${opt(n.sections)}</select></label><label>${esc(words('material'))} <input name="material" value="physmat:structural_steel"></label><button type="submit">${esc(words('add'))}</button></fieldset></form>`+
   `<form data-frame-op="release"><fieldset><legend>${esc(words('releases'))}</legend><label>${esc(words('member'))} <select name="member">${opt(n.members)}</select></label><label>${esc(words('end'))} <select name="end"><option value="start">${esc(words('start'))}</option><option value="end">${esc(words('end'))}</option></select></label><label>${esc(words('component'))} <select name="component">${opt(fieldOf(form(),[...BLOCK,'members','x','released','start',0])?.values??[])}</select></label><button type="submit">${esc(words('add'))}</button></fieldset></form>`+
   (n.members.length?`<p class="note" data-frame-remove-help>${esc(words('remove_member_help'))}</p>`:'')+n.members.map(x=>`<button type="button" data-frame-remove="member" data-name="${esc(x)}">${esc(words('remove_named',{what:x}))}</button>`).join(' ')+
   n.members.map(x=>addKey([...BLOCK,'members',x])).join('');
  if(group==='supports')return `<form data-frame-op="hold"><fieldset><legend>${esc(words('held'))}</legend><label>${esc(words('node'))} <select name="node">${opt(n.nodes)}</select></label><label>${esc(words('components'))} <input name="components" placeholder="clamped" list="frame-held-words"></label><button type="submit">${esc(words('add'))}</button><datalist id="frame-held-words"><option value="clamped"><option value="pinned"></datalist><p class="note" data-frame-held-help>${esc(words('held_help'))}</p></fieldset></form>`+
   `<form data-frame-op="add_spring"><fieldset><legend>${esc(words('add_spring'))}</legend><label>${esc(words('node'))} <select name="node">${opt(n.nodes)}</select></label><label>${esc(words('component'))} <select name="component">${opt(['ux','uy','uz','rx','ry','rz'])}</select></label><label>${esc(words('stiffness'))} <input name="value"></label><button type="submit">${esc(words('add'))}</button></fieldset></form>`;
  if(group==='loads'&&kind!==MODES){const E=entryPath();
   return `<form data-frame-op="add_nodal_load"><fieldset><legend>${esc(words('add_nodal_load'))}</legend><label>${esc(words('node'))} <select name="node">${opt(n.nodes)}</select></label><label>${esc(words('force_field'))} <input name="force" placeholder="0 kN, 0 kN, -10 kN"></label><button type="submit">${esc(words('add'))}</button></fieldset></form>`+
    `<form data-frame-op="add_member_load"><fieldset><legend>${esc(words('add_member_load'))}</legend><label>${esc(words('member'))} <select name="member">${opt(n.members)}</select></label><label>${esc(words('key'))} <select name="key">${keyOptions(childKeysOfList([...E,'member_loads',0]))}</select></label><label>${esc(words('value'))} <input name="value"></label><button type="submit">${esc(words('add'))}</button></fieldset></form>`+
    (entryOf(doc).e.nodal_loads??[]).map((_,i)=>`<button type="button" data-frame-remove-load="nodal_loads" data-index="${i}">${esc(words('remove_named',{what:words('nodal_load_n',{n:i+1})}))}</button>`).join(' ')+
    (entryOf(doc).e.member_loads??[]).map((_,i)=>`<button type="button" data-frame-remove-load="member_loads" data-index="${i}">${esc(words('remove_named',{what:words('member_load_n',{n:i+1})}))}</button>`).join(' ')+
    (entryOf(doc).e.member_loads??[]).map((_,i)=>addKey([...E,'member_loads',i])).join('');}
  if(group==='study'){const E=entryPath();return addKey(E)+addKey(BLOCK);}
  return '';
 }
 function childKeysOfList(segs){const out=[];for(const f of form().fields){const p=parsePathPattern(f.pattern);if(p.length===segs.length+1&&p.at(-2)==='[]'&&p.slice(0,-2).every((s,i)=>s==='*'?typeof segs[i]==='string':s===segs[i])&&p.at(-1)!=='member')out.push(p.at(-1));}return [...new Set(out)];}
 function settings(){
  if(!doc)return `<p>${esc(words('card_description'))}</p>`;
  if(!form())return `<p>…</p>`;
  const parts=[`<h3>${esc(kindWords(kindOf(doc)))}</h3>`];
  const n=names();parts.push(...['nodes','sections','members'].map(k=>`<datalist id="frame-names-${k==='nodes'?'node':k.slice(0,-1)}">${n[k].map(x=>`<option value="${esc(x)}">`).join('')}</datalist>`),
   `<datalist id="frame-names-start">${n.nodes.map(x=>`<option value="${esc(x)}">`).join('')}</datalist><datalist id="frame-names-end">${n.nodes.map(x=>`<option value="${esc(x)}">`).join('')}</datalist>`);
  if(selection==='document')parts.push(`<p>${esc(shownTitle())}</p><button type="button" data-frame-save-document>${esc(words('save_document'))}</button>`);
  else if(selection==='units')parts.push(unitsPanel());
  else{parts.push(structure(selection));
   const fields=pathsOf(selection).map(p=>[pathText(p),p]),anchors=anchorPaths(doc,selection).map(p=>[pathText(p),p]);
   for(const [id,a] of anchors){const mine=fields.filter(([f])=>f.startsWith(id+'.')||f.startsWith(id+'[')).filter(([f])=>!anchors.some(([o])=>o.length>id.length&&o.startsWith(id)&&(f.startsWith(o+'.')||f.startsWith(o+'['))));
    const refused=refusal&&!refusal.soft&&fieldForRefusal(refusal.path,shownPathsNow())===id;
    parts.push(`<h4 class="frame-anchor" data-frame-anchor="${esc(id)}">${esc(a.slice(2).join(' · ')||a.join('.'))}</h4>`+(refused?`<p class="m3-refused" role="alert" data-frame-refused="${esc(id)}">${esc(refusalText(refusal))}</p>`:'')+mine.map(([,p])=>inputFor(p)).join(''));}
   const placed=new Set(anchors.flatMap(([id])=>fields.filter(([f])=>f.startsWith(id+'.')||f.startsWith(id+'[')).map(([f])=>f)));
   parts.push(...fields.filter(([f])=>!placed.has(f)).map(([,p])=>inputFor(p)));}
  for(const line of informationLines(checked?.ok?checked:{}))if(line.code==='one-part')parts.push(`<p class="note" data-frame-one-part>${esc(line.text)}</p>`);
  if(refusal&&!parts.join('').includes('data-frame-refused'))parts.push(`<p class="m3-refused" role="alert" data-frame-refused-elsewhere>${esc(refusalText(refusal))}</p>`);
  if(message)parts.push(`<p role="status" data-frame-status>${esc(textOf(message))}</p>`);
  if(replaced&&doc)parts.push(`<p class="note" role="status" data-replace-note>${esc(words('replaced_note',{title:replaced.shown}))} <button type="button" data-replace-back>${esc(words('replace_back',{title:replaced.shown}))}</button></p>`);
  return parts.join('');
 }
 function bindSettings(host){
  host.querySelector('[data-replace-back]')?.addEventListener('click',()=>bringBack());
  host.querySelectorAll('[data-frame-field]').forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const segs=parsePath(f.dataset.frameField),text=new FormData(f).get('value');
   const value=appliedValue(form(),doc,segs,text);if(value===undefined)return;      // nothing typed: the value stays as the document writes it
   change(d=>editDoc(d,{op:'set',path:segs,value}));});
  host.querySelectorAll('[data-frame-unset]').forEach(b=>b.onclick=()=>change(d=>editDoc(d,{op:'unset',path:parsePath(b.dataset.frameUnset)})));
  host.querySelectorAll('[data-frame-add-key]').forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d0=new FormData(f),segs=[...parsePath(f.dataset.frameAddKey),d0.get('key')];
   change(d=>editDoc(d,{op:'set',path:segs,value:typedValue(form(),segs,d0.get('value'))}));});
  host.querySelectorAll('[data-frame-op]').forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d=Object.fromEntries(new FormData(f)),op=f.dataset.frameOp;
   const o={op,...d};if(op==='add_node')o.at=[d.x,d.y,d.z].map(v=>valueOfText({kind:'shape'},v));
   if(op==='add_section')o.values={};if(op==='hold')o.components=String(d.components||'').split(',').map(x=>x.trim()).filter(Boolean);
   if(op==='add_spring')o.value=d.value;if(op==='add_nodal_load')o.values={force:valueOfText({forms:['SL']},d.force)};
   if(op==='add_member_load'){const segs=[...entryPath(),'member_loads',0,d.key];o.values={[d.key]:typedValue(form(),segs,d.value)};}
   change(x=>editDoc(x,o));});
  host.querySelectorAll('[data-frame-remove]').forEach(b=>b.onclick=()=>b.dataset.frameRemove==='member'?removeMember(b.dataset.name):change(d=>editDoc(d,{op:`remove_${b.dataset.frameRemove}`,name:b.dataset.name})));
  host.querySelectorAll('[data-frame-remove-load]').forEach(b=>b.onclick=()=>change(d=>editDoc(d,{op:'remove_load',list:b.dataset.frameRemoveLoad,index:Number(b.dataset.index)})));
  host.querySelectorAll('[data-frame-unit]').forEach(s=>s.onchange=()=>{if(s.value)switchUnits(s.dataset.frameUnit.split(','),s.value);});
  host.querySelector('[data-frame-save-document]')?.addEventListener('click',()=>saveDocument());
 }
 const groupLabel=g=>g==='document'?shownTitle():words(GROUP_WORDS[g]);
 function drawTree(){
  const host=$('tree');if(!doc){host.innerHTML='';return;}
  const refusedGroup=refusal&&!refusal.soft&&refusal.path?groupOf(parsePath(refusal.path)):null;
  const rows=GROUPS.filter(g=>g!=='loads'||kindOf(doc)!==MODES).map(g=>[g,groupLabel(g),g==='nodes'?names().nodes.length:g==='members'?names().members.length:g==='sections'?names().sections.length:'']);
  host.innerHTML=`<ul class="mag-tree frame-tree" role="tree" translate="no" aria-label="${esc(words('app'))}">`+rows.map(([key,label,count])=>
   `<li role="treeitem" aria-selected="${key===selection}" tabindex="${key===selection?0:-1}" data-frame-select="${esc(key)}"${key===refusedGroup?' data-frame-refused-row':''}>${esc(label)} <span class="tree-detail">${esc(count)}${key===refusedGroup?' ⚠':''}</span></li>`).join('')+`</ul>`;
  const items=[...host.querySelectorAll('[data-frame-select]')];
  const choose=el=>{selection=el.dataset.frameSelect;message='';render();requestAnimationFrame(()=>$('tree').querySelector(`[data-frame-select="${CSS.escape(selection)}"]`)?.focus());};
  items.forEach((el,i)=>{el.onclick=()=>choose(el);el.onkeydown=ev=>{const k=ev.key;let next=null;
   if(k==='ArrowDown')next=items[Math.min(items.length-1,i+1)];else if(k==='ArrowUp')next=items[Math.max(0,i-1)];else if(k==='Home')next=items[0];else if(k==='End')next=items.at(-1);
   else if(k==='Enter'||k===' '){ev.preventDefault();choose(el);return;}else return;ev.preventDefault();items.forEach(x=>x.tabIndex=-1);next.tabIndex=0;next.focus();};});
 }

 // -- graphics
 function toolbar(){
  const est=checked?.ok?(checked.path_estimate&&checked.runnable?estimateText(checked.path_estimate,checked.galerkin_members):checked.path_estimate?'':words(checked.runnable?'estimate':'too_many',{members:checked.galerkin_members,time:solveTimeText(checked.estimated_seconds),max:checked.run_bound})):'';
  return `<div class="mag-toolbar frame-toolbar"><label>${esc(words('open_example'))} <select data-frame-example><option value="">—</option>${(examples||[]).map((x,i)=>`<option value="${i}">${esc(x.title)}</option>`).join('')}</select></label>`+
   `<label>${esc(words('open_file'))} <input type="file" accept=".json,application/json" data-frame-file></label>`+
   `<label>${esc(words('open_session'))} <input type="file" accept=".json,application/json" data-frame-session></label>`+
   `<button type="button" data-frame-run${running||!doc?' disabled':''}>${esc(running?words('running'):words('run'))}</button>`+
   (running?`<button type="button" data-frame-cancel>${esc(words('cancel'))}</button>`:'')+
   `<button type="button" data-frame-save${doc?'':' disabled'}>${esc(words('save_session'))}</button>`+
   (est?`<span class="note" data-frame-estimate>${esc(est)}</span>`:'')+
   (running&&kindOf(doc)===LARGE?`<span class="note" role="status" data-frame-progress>${esc(progressText(running.progress))}</span>`:'')+`</div>`;
 }
 const packed=list=>{let n=0;for(const g of list)n+=g.segments.length;const out=new Float32Array(n);let o=0;for(const g of list){out.set(g.segments,o);o+=g.segments.length;}return out;};
 const GLYPH_COLOURS=Object.freeze({release:0x0f766e,spring:0x9a6700,envelope:0xd1242f});
 const swatch=c=>`<span aria-hidden="true" style="color:#${c.toString(16).padStart(6,'0')}">■</span>`;
 function scaleLabels(scales,dec,shownDoc){
  const out=arrowLegend(scales).map(l=>`<span data-frame-scale="${l.kind}">${esc(l.text)}</span>`);
  if(dec&&shownDoc){if(releaseGlyphs(dec,shownDoc).length)out.push(`<span data-frame-legend="release">${swatch(GLYPH_COLOURS.release)} ${esc(words('legend_release'))}</span>`);
   if(springGlyphs(dec,shownDoc).length)out.push(`<span data-frame-legend="spring">${swatch(GLYPH_COLOURS.spring)} ${esc(words('legend_spring'))}</span>`);
   if(dec.loads&&(dec.loads.segments.length||dec.loads.lines.length))out.push(`<span data-frame-legend="envelope">${swatch(GLYPH_COLOURS.envelope)} ${esc(words('legend_envelope'))}</span>`);}
  return out.length?`<p class="note" data-frame-arrow-scales>${out.join(' · ')}</p>`:'';
 }
 /** the drawn releases, springs and member loads as text rows (keyboard and screen reader get the same facts) */
 function glyphRows(dec,shownDoc){
  const rows=shownDoc?drawnRows(dec,shownDoc):[];if(!rows.length)return '';
  const shownRows=allRows?rows:rows.slice(0,ROWS);
  return `<h3>${esc(words('drawn_items'))}</h3>`+(rows.length>shownRows.length?`<p class="note" data-frame-drawn-note>${esc(words('drawn_rows_note',{shown:shownRows.length,total:rows.length}))} <button type="button" data-frame-all-rows>${esc(words('show_all'))}</button></p>`:'')+
   `<table class="mag-values" data-frame-drawn-rows>${shownRows.map(r=>`<tr data-frame-drawn="${r.what}"><th scope="row">${esc(r.name)}</th><td>${r.texts.map(esc).join('; ')}</td></tr>`).join('')}</table>`;
 }
 const ROWS=200;
 function tables(record,dec){
  let html='';
  const rows=shownValues(record);
  if(rows.length)html+=`<h3>${esc(words('summary'))}</h3><table class="mag-values" data-frame-values>${rows.map(r=>`<tr><th>${esc(r.label)}</th><td>${esc(r.text)}</td></tr>`).join('')}</table>`;
  const nr=nodeRows(record);
  if(nr.length)html+=`<h3>${esc(words('reactions'))} · ${esc(words('spring_forces'))}</h3><table class="mag-values" data-frame-node-rows><tr><th></th><th>${esc(words('node'))}</th><th></th><th>x</th><th>y</th><th>z</th><th></th></tr>${nr.map(r=>`<tr><td>${esc(words(r.table==='reactions'?'reactions':'spring_forces'))}</td><td>${esc(r.node)}</td><td>${esc(words(r.what))}</td>${r.texts.map(t=>`<td>${esc(t)}</td>`).join('')}<td>${esc(r.unit)}</td></tr>`).join('')}</table>`;
  if(dec.stations){
   const keep=r=>!memberFilter||r.member.includes(memberFilter),ends=endRows(dec).filter(keep),stresses=stressRows(record).filter(keep);
   const cut=(list,n)=>allRows?list:list.slice(0,n);
   html+=`<p class="note" data-frame-rows>${esc(words('rows_note',{shown:Math.min(ends.length,allRows?ends.length:ROWS),total:ends.length}))} <label>${esc(words('member_filter'))} <input data-frame-member-filter value="${esc(memberFilter)}" size="12"></label>${!allRows&&ends.length>ROWS?` <button type="button" data-frame-all-rows>${esc(words('show_all'))}</button>`:''}</p>`;
   html+=`<h3>${esc(words('end_forces'))}</h3><table class="mag-values" data-frame-end-rows><tr><th>${esc(words('member'))}</th><th></th>${DIAGRAMS.map(d=>`<th>${d.id} (${d.unit})</th>`).join('')}</tr>${cut(ends,ROWS).map(r=>`<tr><td>${esc(r.member)}</td><td>${esc(words(r.end))}</td>${r.texts.map(t=>`<td>${esc(t)}</td>`).join('')}</tr>`).join('')}</table>`;
   html+=`<h3>${esc(words('stresses'))}</h3><table class="mag-values" data-frame-stress-rows>${cut(stresses,ROWS/2).map(r=>`<tr><td>${esc(r.member)}</td><td>${esc(r.text)}</td><td>${esc(r.at??'')}</td><td>${r.point===undefined?'':esc(words('point',{n:r.point}))}</td></tr>`).join('')}</table>`;
  }
  return html;
 }
 function modeList(dec){
  const rows=modeRows(dec),factor=dec.kind===MODES?words('frequency'):words('load_factor');
  return `<h3>${esc(words('mode'))}</h3><table class="mag-values" data-frame-modes><tr><th>${esc(words('mode'))}</th><th>${esc(factor)}</th>${dec.kind===MODES?`<th>${esc(words('modal_mass'))}</th>`:''}<th>${esc(words('torsion_fraction'))}</th></tr>`+
   rows.map((r,j)=>`<tr><td><label><input type="radio" name="frame-mode" value="${j}" data-frame-mode${j===mode?' checked':''}> ${r.mode}</label></td><td>${esc(r.text)}</td>${dec.kind===MODES?`<td>${esc(r.mass)}</td>`:''}<td>${esc(r.torsion)}</td></tr>`).join('')+`</table>`;
 }
 function draw(dec,record){
  const v=view;v.clear();const nodes=dec.model.nodes;v.frame(nodes);
  const ends=dec.model.ends,base=[];
  for(let k=0;k<ends.length/2;k++){const a=ends[2*k],b=ends[2*k+1];base.push(nodes[3*a],nodes[3*a+1],nodes[3*a+2],nodes[3*b],nodes[3*b+1],nodes[3*b+2]);}
  v.lines(base,0x6b7280,record&&show!=='model'?0.35:1);
  const docNodes=[],inner=[];for(let a=0;a<nodes.length/3;a++)(a<dec.model.docNodes?docNodes:inner).push(nodes[3*a],nodes[3*a+1],nodes[3*a+2]);
  v.points(docNodes,0x111827,6);if(inner.length)v.points(inner,0x6b7280,3);
  if(!record||show==='model')v.pickable=Float64Array.from(docNodes);
  const scales=scalesOf(dec);
  if(showAxes){const len=0.06*scales.extent,ax=[[],[],[]];for(let k=0;k<ends.length/2;k++){const a=ends[2*k],b=ends[2*k+1],m=[0,1,2].map(c=>(nodes[3*a+c]+nodes[3*b+c])/2);
   for(let r=0;r<3;r++){const e=axisOf(dec,k,r);ax[r].push(...m,...m.map((x,c)=>x+len*e[c]));}}
   v.lines(ax[0],0xd1242f);v.lines(ax[1],0x1a7f37);v.lines(ax[2],0x0969da);}
  if(showSections)for(let k=0;k<ends.length/2;k++){const s=dec.model.sections?.[dec.model.member_sections?.[k]];if(!s)continue;const a=ends[2*k],b=ends[2*k+1],m=[0,1,2].map(c=>(nodes[3*a+c]+nodes[3*b+c])/2),y=axisOf(dec,k,1),z=axisOf(dec,k,2);
   const at=(py,pz)=>m.map((x,c)=>x+py*y[c]+pz*z[c]),pts=[];
   if(s.shape==='circle'||s.shape==='tube'){const r=s.radius??s.tube_outer_radius;for(let t=0;t<24;t++){const u=2*Math.PI*t/24,w=2*Math.PI*(t+1)/24;pts.push(...at(r*Math.cos(u),r*Math.sin(u)),...at(r*Math.cos(w),r*Math.sin(w)));}}
   else{const hw=(s.width??s.flange_width??Math.sqrt(s.cross_section_area??0))/2,hh=(s.height??Math.sqrt(s.cross_section_area??0))/2,c4=[[-hw,-hh],[hw,-hh],[hw,hh],[-hw,hh]];for(let t=0;t<4;t++)pts.push(...at(...c4[t]),...at(...c4[(t+1)%4]));}
   v.lines(pts,0x7a2e1f);}
  const arrows=loadArrows(dec,scales);for(const [what,colour] of [['force',0xd1242f],['moment',0x8250df],['gravity',0x57606a]])v.arrows(arrows.filter(a=>a.what===what),colour);
  const shownDoc=record?record.document:doc,lineGlyphs=lineLoadGlyphs(dec,scales);
  if(lineGlyphs.length){v.arrows(lineGlyphs.flatMap(g=>g.arrows),GLYPH_COLOURS.envelope);const env=[],baseLine=[];
   for(const g of lineGlyphs){for(let j=0;j+1<g.envelope.length;j++)env.push(...g.envelope[j],...g.envelope[j+1]);baseLine.push(...g.base[0],...g.base[1]);}
   v.lines(env,GLYPH_COLOURS.envelope,0.8);v.lines(baseLine,GLYPH_COLOURS.envelope);}
  if(shownDoc){const rel=releaseGlyphs(dec,shownDoc),spr=springGlyphs(dec,shownDoc);
   if(rel.length)v.lines(packed(rel),GLYPH_COLOURS.release);
   if(spr.length)v.lines(packed(spr),GLYPH_COLOURS.spring);}
  if(!record)return scales;
  if(record.kind===LARGE&&show==='deformed'){const path=decodePath(record),k=shownState(path),s=scale??1,d=deformedState(record,path,k,s);
   v.lines(d.segments,0x0969da);v.points(Array.from(d.nodes),0x0969da,3);v.pickable=d.nodes;scales.deformedState=s;return scales;}
  if(dec.stations&&show!=='model'){
   const S=dec.stations.count,n=dec.model.memberOf.length;
   if(show==='deformed'){const s=scale??scales.deformed,p=deformedGeometry(dec,s),seg=[];
    const out=new Float32Array(6*n*(S-1));let o=0;for(let i=0;i<n;i++)for(let k=0;k+1<S;k++){const j=3*(i*S+k);for(let q=0;q<6;q++)out[o++]=p[j+q];}
    v.lines(out,0x0969da);v.points(p,0x0969da,3);v.pickable=p;}
   else{const d=DIAGRAMS.find(x=>x.id===show),s=scale??scales[d.id],g=diagramGeometry(dec,d,s),seg=[];
    const out=new Float32Array(6*n*S+6*n*(S-1));let o=0;const put=(a,j)=>{out[o++]=a[3*j];out[o++]=a[3*j+1];out[o++]=a[3*j+2];};
    for(let i=0;i<n;i++)for(let k=0;k<S;k++){const j=i*S+k;put(g.base,j);put(g.tip,j);if(k+1<S){put(g.tip,j);put(g.tip,j+1);}}
    v.lines(out,0x1a7f37);v.pickable=g.tip;
    const marks=jumpMarkers(dec);if(marks.length)v.points(marks.flatMap(m=>m.at),0xd1242f,9);}
  }
  if(dec.modes&&show==='mode'){
   const N=nodes.length/3,key=dec.kind===MODES?'mode_displacement':'buckling_displacement',phi=dec.modes[key];let peak=0;for(let a=0;a<N;a++)peak=Math.max(peak,Math.hypot(phi[3*(mode*N+a)],phi[3*(mode*N+a)+1],phi[3*(mode*N+a)+2]));
   const s=scale??autoScale(peak,scales.extent),p=modeGeometry(dec,mode,s),seg=[];
   const m=dec.model.memberOf.length,out=new Float32Array(6*m);for(let i=0;i<m;i++){const a=3*dec.model.connectivity[2*i],b=3*dec.model.connectivity[2*i+1];out.set([p[a],p[a+1],p[a+2],p[b],p[b+1],p[b+2]],6*i);}
   v.lines(out,0x8250df);v.pickable=null;scales.mode=s;
  }
  return scales;
 }
 const shownState=path=>pathState===null||!(pathState>=0&&pathState<path.count)?path.count-1:pathState;
 /** The large-displacement path: its status, the state slider, the state's values, the curve, the critical points,
  * and the kept state's end forces in each part's own axes. */
 function pathPanel(record){
  const path=decodePath(record),k=shownState(path),m=record.model,names=m.node_names_all??m.node_names;
  const c=curveOf?.node!==undefined&&curveOf?.component?curveOf:{...defaultCurve(path),...(curveOf??{})};
  const cv=curve(path,c.node,c.component),crit=criticalRows(record,path),parts=partRows(record,path,k),re=reactionRows(record,path,k);
  let html=`<p class="${record.status==='stopped'?'m3-refused':'note'}" data-frame-path-status>${esc(statusLine(record,path))}</p>`;
  html+=`<p class="note" data-frame-end-state>${esc(pathWords('end_state',{stability:stateRows(record,path,path.count-1).find(r=>r.key==='stability').text}))}</p>`;
  html+=`<label class="frame-state">${esc(pathWords('state'))} <input type="range" min="0" max="${path.count-1}" step="1" value="${k}" data-frame-state aria-valuetext="${esc(pathWords('state_line',{k,last:path.count-1,lam:shown(path.loadFactor[k]),stability:stateRows(record,path,k).find(r=>r.key==='stability').text}))}"></label>`;
  html+=`<p data-frame-state-line aria-live="polite">${esc(pathWords('state_line',{k,last:path.count-1,lam:shown(path.loadFactor[k]),stability:stateRows(record,path,k).find(r=>r.key==='stability').text}))}</p>`;
  html+=`<table class="mag-values" data-frame-state-rows>${stateRows(record,path,k).map(r=>`<tr data-frame-state-row="${r.key}"><th scope="row">${esc(r.label)}</th><td>${esc(r.text)}</td></tr>`).join('')}</table>`;
  html+=`<p class="note">${esc(pathWords('stability_note'))}</p>`;
  html+=`<h3>${esc(pathWords('curve'))}</h3><div class="mag-menus"><label>${esc(pathWords('curve_node'))} <select data-frame-curve-node>${names.map((n,a)=>`<option value="${a}"${a===c.node?' selected':''}>${esc(n)}</option>`).join('')}</select></label>`+
   `<label>${esc(pathWords('curve_component'))} <select data-frame-curve-component>${COMPONENT_NAMES.map(x=>`<option${x===c.component?' selected':''}>${x}</option>`).join('')}</select></label></div>`;
  html+=`<figure data-frame-curve-figure><figcaption>${esc(pathWords('curve_label',{component:c.component,node:names[c.node],count:path.count}))}</figcaption>${curveSvg(cv,{marked:k})}</figure><p class="note">${esc(pathWords('curve_note'))}</p>`;
  html+=`<h3>${esc(pathWords('critical_points'))}</h3><p class="note" data-frame-critical-search>${esc(crit.search)}</p>`+(crit.none?`<p data-frame-critical-none>${esc(crit.none)}</p>`:'')+
   (crit.rows.length?`<ul data-frame-critical>${crit.rows.map(r=>`<li data-frame-critical-row="${r.index}">${esc(r.text)}</li>`).join('')}</ul>`:'');
  html+=`<p class="note" data-frame-kept>${esc(pathWords('kept_note',{kept:path.kept.length,count:path.count}))}</p>`;
  if(!parts.kept)html+=`<p class="note" data-frame-not-kept>${esc(pathWords('not_kept',{k,before:parts.before??'—',after:parts.after??'—'}))}</p>`;
  else{
   if(re)html+=`<h3>${esc(pathWords('reactions',{k}))}</h3>`+(re.zero?`<p class="note" data-frame-reactions-zero>${esc(pathWords('reactions_zero',{count:re.zero}))}</p>`:'')+`<table class="mag-values" data-frame-path-reactions><tr><th>${esc(words('node'))}</th><th>${esc(words('force'))} (N)</th><th>${esc(words('moment'))} (N m)</th></tr>${re.rows.map(r=>`<tr><td>${esc(r.node)}</td><td>${r.force.map(shown).join(', ')}</td><td>${r.moment.map(shown).join(', ')}</td></tr>`).join('')}</table>`;
   const keep=r=>!memberFilter||r.part.includes(memberFilter),rows=parts.rows.filter(keep),cut=allRows?rows:rows.slice(0,ROWS);
   html+=`<h3>${esc(pathWords('part_ends'))}</h3><p class="note" data-frame-rows>${esc(words('rows_note',{shown:cut.length,total:rows.length}))} <label>${esc(words('member_filter'))} <input data-frame-member-filter value="${esc(memberFilter)}" size="12"></label>${!allRows&&rows.length>ROWS?` <button type="button" data-frame-all-rows>${esc(words('show_all'))}</button>`:''}</p>`+
    `<table class="mag-values" data-frame-part-rows><tr><th>${esc(words('member'))}</th><th></th><th>${esc(words('node'))}</th><th>Fx (N)</th><th>Fy (N)</th><th>Fz (N)</th><th>Mx (N m)</th><th>My (N m)</th><th>Mz (N m)</th><th>${esc(words('axes'))}</th></tr>`+
    cut.map(r=>`<tr data-frame-part-row="${r.element}"><td>${esc(r.part)}</td><td>${esc(words(r.end))}</td><td>${esc(r.node)}</td>${r.texts.map(t=>`<td>${esc(t)}</td>`).join('')}<td>${esc(r.axes)}</td></tr>`).join('')+`</table>`;}
  return html;
 }
 function graphics(host){
  const record=viewed===null?null:records[viewed],dec=record?decode(record):checked?.ok?{model:decodeModel(checked.model),loads:checked.loads}:null;
  let html=toolbar()+warningsHtml(record?.warnings);
  if(dec){
   const options=[['model',words('model')]];
   if(dec.stations)options.push(['deformed',words('deformed')],...DIAGRAMS.map(d=>[d.id,`${words('diagram')} ${d.id}`]));
   if(record?.kind===LARGE)options.push(['deformed',words('deformed')]);
   if(dec.modes)options.push(['mode',words('mode')]);
   if(!options.some(o=>o[0]===show))show='model';
   const sc=scalesOf(dec),current=show==='deformed'?sc.deformed:DIAGRAMS.some(d=>d.id===show)?sc[show]:null;
   html+=`<div class="mag-menus frame-menus"><label>${esc(words('show'))} <select data-frame-show>${options.map(([v2,t])=>`<option value="${v2}"${v2===show?' selected':''}>${esc(t)}</option>`).join('')}</select></label>`+
    `<label>${esc(words('scale'))} <input data-frame-scale-input value="${esc(scale??current??'')}" size="9" aria-label="${esc(words('scale'))}"></label>`+
    `<label><input type="checkbox" data-frame-axes${showAxes?' checked':''}> ${esc(words('axes'))}</label><label><input type="checkbox" data-frame-sections${showSections?' checked':''}> ${esc(words('sections_drawn'))}</label></div>`;
   if(record&&outOfDate(record,leaving()))html+=`<p class="m3-refused" data-frame-out-of-date>${esc(words('out_of_date'))}</p>`;
   html+=`<div class="frame-stage"><canvas class="frame-canvas" data-frame-canvas tabindex="0" aria-label="${esc(words('app'))}"></canvas></div><p class="note" data-frame-scale-label></p>`+scaleLabels(sc,dec,record?record.document:doc)+
    `<p class="note" data-frame-probe aria-live="polite">${esc(textOf(probe)||(record?.kind===LARGE?pathWords('probe_hint'):words('probe')))}</p>`;
   if(record&&dec.stations&&show!=='model')html+=`<p class="note">${esc(words('polyline'))} ${esc(words('after_load'))}</p>`+
    (DIAGRAMS.some(d=>d.id===show)?`<ul class="note" data-frame-jumps>${jumpMarkers(dec).map(m=>`<li>${esc(dec.model.memberNames[m.member])} @ ${esc(shown(m.distance))} m: ${esc(m.text)}</li>`).join('')}</ul>`:'');
   html+=glyphRows(dec,record?record.document:doc);
   if(record?.kind===LARGE)html+=pathPanel(record);
   else if(record)html+=(dec.modes?modeList(dec):'')+tables(record,dec);
  }
  host.innerHTML=`<div translate="no" data-frame-page>${html}</div>`;   // its words are chosen here, not by the page translator
  host.querySelector('[data-frame-example]')?.addEventListener('change',ev=>{const i=ev.target.value;if(i==='')return;if(!mayReplace()){ev.target.value='';return;}open(examples[Number(i)].document,{asTitle:examples[Number(i)].title,text:examples[Number(i)].text});});
  host.querySelector('[data-frame-file]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,false);});
  host.querySelector('[data-frame-session]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,true);});
  host.querySelector('[data-frame-run]')?.addEventListener('click',()=>run());
  host.querySelector('[data-frame-cancel]')?.addEventListener('click',()=>cancel());
  host.querySelector('[data-frame-save]')?.addEventListener('click',()=>saveSession());
  host.querySelector('[data-frame-show]')?.addEventListener('change',ev=>{show=ev.target.value;scale=null;probe=null;render();});
  host.querySelector('[data-frame-scale-input]')?.addEventListener('change',ev=>{const x=Number(ev.target.value);if(Number.isFinite(x)&&x>=0){scale=x;render();}else say(()=>words('scale_number'));});
  host.querySelector('[data-frame-axes]')?.addEventListener('change',ev=>{showAxes=ev.target.checked;render();});
  host.querySelector('[data-frame-sections]')?.addEventListener('change',ev=>{showSections=ev.target.checked;render();});
  host.querySelectorAll('[data-frame-mode]').forEach(r=>r.onchange=()=>{mode=Number(r.value);scale=null;render();});
  host.querySelector('[data-frame-member-filter]')?.addEventListener('change',ev=>{memberFilter=ev.target.value.trim();render();});
  host.querySelectorAll('[data-frame-all-rows]').forEach(b=>b.addEventListener('click',()=>{allRows=true;render();}));
  host.querySelector('[data-frame-state]')?.addEventListener('input',ev=>{pathState=Number(ev.target.value);probe=null;render();requestAnimationFrame(()=>$('canvas').querySelector('[data-frame-state]')?.focus());});
  host.querySelector('[data-frame-curve-node]')?.addEventListener('change',ev=>{curveOf={...(curveOf??{}),node:Number(ev.target.value)};render();});
  host.querySelector('[data-frame-curve-component]')?.addEventListener('change',ev=>{curveOf={...(curveOf??{}),component:ev.target.value};render();});
  const canvas=host.querySelector('[data-frame-canvas]');
  view?.dispose();view=null;
  if(canvas&&dec){
   try{view=new FrameView(canvas,null);const scales=draw(dec,record);
    const label=host.querySelector('[data-frame-scale-label]');
    if(record?.kind===LARGE&&show==='deformed')label.textContent=`${words('deformed')}: ${scaleWords('deformed',scales.deformedState)} · ${pathWords('parts_straight')}`;
    else if(record&&show==='deformed')label.textContent=`${words('deformed')}: ${scaleWords('deformed',scale??scales.deformed)}`;
    else if(record&&show==='mode')label.textContent=`${words('mode')} ${mode+1}: ${scaleWords('deformed',scales.mode)}`;
    else{const d=DIAGRAMS.find(x=>x.id===show);if(record&&d)label.textContent=`${words('diagram')} ${d.id}: ${scaleWords('diagram',scale??scales[d.id],d.unit)}`;}
    const S=dec.stations?.count;
    view.onHover=j=>{if(j===null)return;
     if(record?.kind===LARGE&&show==='deformed'){const path=decodePath(record),k=shownState(path);probe=()=>probeText(record,path,k,j);const el=host.querySelector('[data-frame-probe]');if(el)el.textContent=textOf(probe);return;}
     if(record&&dec.stations&&show!=='model'&&show!=='mode'){const i=Math.floor(j/S),k=j%S,d=DIAGRAMS.find(x=>x.id===show)??DIAGRAMS[0],p=probeAt(dec,d,i,dec.stations.position.values[j]);probe=show==='deformed'?()=>words('probe_deformed',{member:p.member,part:p.part,parts:p.parts,distance:shown(p.distance),u:[0,1,2].map(c=>shown(dec.stations.station_displacement.values[3*j+c])).join(', ')}):()=>probeAt(dec,d,i,dec.stations.position.values[j]).text;}
     else if(show==='model'||!record)probe=dec.model.nodeNames[j]??'';
     const el=host.querySelector('[data-frame-probe]');if(el)el.textContent=textOf(probe);};
    view.render();
   }catch(e){say(()=>words('view_failed',{reason:e.message}));}
  }
 }
 function render(){if(visible)ctx.render();}
 /** Another language chosen: the page is written again in it. The document, the runs and what is chosen are kept, and so are
  * the text typed into a field and not applied, the turned view and the scroll. */
 function languageChanged(){
  if(!visible)return;
  const hosts=[$('inspector'),$('canvas')],controls=h=>[...h.querySelectorAll('input:not([type=file]),select')];
  const typed=hosts.map(h=>controls(h).map(c=>c.type==='checkbox'||c.type==='radio'?null:c.value)),scroll=hosts.map(h=>h.scrollTop);
  const camera=view&&{theta:view.theta,phi:view.phi,zoom:view.zoom},before=said,status=$('file-status');
  render();
  hosts.forEach((h,i)=>{const now=controls(h);if(now.length===typed[i].length)now.forEach((c,k)=>{if(typed[i][k]!==null)c.value=typed[i][k];});h.scrollTop=scroll[i];});
  if(view&&camera){Object.assign(view,camera);view.render();}
  if(typeof message==='function'&&before&&status?.firstChild?.data===before)say(message);
 }
 function renderPage(){
  setLanguage(document.documentElement.lang==='ko'?'ko':'en');
  const page=ctx.ui.page,main=document.querySelector('main');ctx.onState?.();
  main.dataset.page=page;main.classList.toggle('connecting',false);main.classList.toggle('choosing',page==='Applications');
  markPageTabs(document.querySelector('.page-tabs'),page==='Applications'?'Applications':'Model');
  $('view-title').textContent=page==='Applications'?'Model library':words('app');
  $('view-detail').textContent=page==='Applications'?'Choose a model':(doc?`${kindWords(kindOf(doc))} · ${shownTitle()}`:words('card_status'));
  document.querySelectorAll('[data-view]').forEach(b=>b.hidden=true);
  for(const id of ['run-optical','run-heat','run-joule','run-model3d','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
  $('breadcrumb').textContent=`${words('app')} / ${language()==='en'?selection:groupLabel(selection)}`;
  const note=document.querySelector('.workspace > .note');if(note)note.textContent=viewed!==null&&records[viewed]?.kind===LARGE?pathWords('parts_straight'):words('polyline');
  drawTree();
  const inspector=$('inspector');drawPanel(inspector,title,`${page}/${selection}`,()=>keepTyped(inspector,()=>{inspector.innerHTML=`<div translate="no">${settings()}</div>`;bindSettings(inspector);},typedRows,selection),()=>render());
  markRows($('tree'),typedRows,'data-frame-select');   // the rows left with text typed and not applied
  const host=$('canvas');
  if(page==='Applications'){view?.dispose();view=null;ctx.applications(host);return;}
  if(!examples)loadExamples().then(()=>render(),e=>say(e.message));
  if(doc&&!form())loadForm(kindOf(doc)).then(()=>render(),e=>say(e.message));
  graphics(host);
 }
 $('cad-language')?.addEventListener('change',languageChanged);
 return {
  kind:'frames',active:()=>visible,
  async openExample(index=0){const list=await loadExamples();open(list[index].document,{asTitle:list[index].title,text:list[index].text});},
  open,
  show(){visible=true;ctx.onShow?.();ctx.ui.page='Model';ctx.render();},
  leave(){visible=false;view?.dispose();view=null;ctx.onState?.();},
  renderPage,run,setLanguage,mayReplace,undo,redo,canUndo:()=>past.length>0,canRedo:()=>future.length>0,
  /** File › Save on this page: the session when there are runs, else the document */
  save:()=>records.length?saveSession():saveDocument(),beforeWriting,
  saveState:()=>words(!doc?'state_empty':unsaved()?'state_unsaved':edited()?'state_edited':records.length?'state_saved':'state_document',{count:unsaved()}),
  /** whether the page holds what no file does (a reload asks); documentSaved(file): a file with the
   * document alone was written: what to say of a refusal in it, or null */
  unsaved:()=>!!doc&&(unsaved()>0||edited()||typedNow()),documentSaved:file=>{written=doc;ctx.onState?.();return savedRefused(file,refusal,refusal&&refusalText(refusal));},
  title:()=>shownTitle(),stamp:()=>JSON.stringify([doc,runCount,records.length,opened]),
  keeps:()=>!!doc&&(unsaved()>0||edited()),recoveryText:limit=>newestThatFit(runs=>writeFrameSession(leaving(),runs,source),records,limit),
  saveSession,document:()=>doc&&leaving(),records:()=>records.slice(),refusal:()=>refusal,checked:()=>checked,
  sessionText:()=>writeFrameSession(leaving(),records,source),documentText:()=>savedText(leaving(),source),
 };
}
