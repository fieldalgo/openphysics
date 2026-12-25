// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Plates and shells: its page in the workspace (the Model library's "Plates and shells" card). It opens a shipped
// example, a document or a session; edits every key of mechanics.plate2d and mechanics.shell3d
// (workspace-shell.mjs setters, refused in named words before the document changes; the check's refusal is shown at
// the field its path names); runs (POST /api/shell/run, then the run's record, the estimate shown first); draws the
// deformed surface coloured by a field in a three.js view (vendored three.js 0.186.1, as the 3D view), the probe, the
// values, the laminate tables, the ply editor and the through-thickness sketch; saves and opens sessions
// (workspace-shell-session.mjs) and the document (documentText). A shell with large deflection has rows for its path and
// imperfection here; its run can be stopped or cancelled, and its record is drawn by workspace-shell-path-view.mjs.
import {acceptanceKeeper} from './workspace-accepted.mjs';
import {earlierRunHtml,warningsHtml,warningLines,chosenLanguage} from './workspace-warnings.mjs';
import {pendingForms,applyAll,applyPending,keepTyped,rowsTyped,markRows,notRunWords,notSavedWords,appliedWords} from './workspace-pending-edits.mjs';
import {drawPanel} from './workspace-keep-field.mjs';
import {unsavedWork,savedRefused} from './workspace-unsaved.mjs';
import * as THREE from '/vendor/three-0.186.1/three.module.js';
import {W,words,PLATE,SHELL,PATH,isShell,pathFields,setPath,setImperfection,toPath,SIDES,PLATE_SUPPORTS,MEMBRANE_SUPPORTS,COMPONENTS,SURFACES,EXAMPLES_URL,UNITS,PLANFORM_UNITS,entryOf,kindOf,kindWords,
 documentText,setPlanform,setCells,setQuantity,setPoissonRatio,setShearCorrection,setSurface,setSectionKind,setLayer,addLayer,
 removeLayer,moveLayer,setPlyMaterial,setMaterialAxis,setSupport,setMembraneSupport,setHeld,heldOf,setTraction,setPointForce,
 removePointForce,switchUnits,treeRows,fieldOfPath,fieldsOf,componentsOf,fieldModel,autoScale,facetFrame,probeText,
 throughThickness,sameCase,plyInterfaces,valueRows,laminateTables,estimateText,shown,siOf,offAxisFacet} from './workspace-shell.mjs';
import {writeShellSession,readShellSession,sessionFileName,canonicalJson,recordBytes,MAX_BYTES} from './workspace-shell-session.mjs';
import {pathWords,pathEstimateText,progressText,ending} from './workspace-shell-path.mjs';
import {pathStart,pathHtml,bindPath} from './workspace-shell-path-view.mjs';
import {unchangedForm,unchangedFields} from './workspace-form.mjs';
import {newestThatFit} from './workspace-page-recovery.mjs';

const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=250,OTHER_MS=2000,DEADLINE_MS=15*60*1000,PATH_DEADLINE_MS=17*60*1000;     // the server ends a path after 15 minutes itself
/** blue → cyan → green → yellow → red */
export function colourOf(t){
 const x=Math.min(1,Math.max(0,Number.isFinite(t)?t:0)),stops=[[0.19,0.33,0.75],[0.13,0.66,0.84],[0.3,0.73,0.36],[0.96,0.8,0.2],[0.84,0.24,0.18]];
 const f=x*(stops.length-1),i=Math.min(stops.length-2,Math.floor(f)),u=f-i;
 return stops[i].map((a,k)=>a+(stops[i+1][k]-a)*u);
}
class SurfaceView{
 constructor(canvas,onPick){
  this.canvas=canvas;this.onPick=onPick;
  this.renderer=new THREE.WebGLRenderer({canvas,antialias:true,preserveDrawingBuffer:true});
  this.renderer.setPixelRatio(globalThis.devicePixelRatio||1);this.renderer.setClearColor(0xfbfcfd,1);
  this.scene=new THREE.Scene();this.camera=new THREE.OrthographicCamera(-1,1,1,-1,-100,100);
  this.theta=-Math.PI/4;this.phi=Math.PI/3;this.zoom=1;this.mesh=null;this.edges=null;this.arrow=null;this.model=null;
  let drag=null;
  canvas.addEventListener('pointerdown',ev=>{drag={x:ev.clientX,y:ev.clientY,moved:false};canvas.setPointerCapture?.(ev.pointerId);});
  canvas.addEventListener('pointermove',ev=>{if(!drag)return;const dx=ev.clientX-drag.x,dy=ev.clientY-drag.y;if(Math.abs(dx)+Math.abs(dy)>3)drag.moved=true;
   if(drag.moved){this.theta-=dx*0.01;this.phi=Math.min(Math.PI-0.01,Math.max(0.01,this.phi-dy*0.01));drag.x=ev.clientX;drag.y=ev.clientY;this.render();}});
  canvas.addEventListener('pointerup',ev=>{const was=drag;drag=null;if(was&&!was.moved)this.pick(ev);});
  canvas.addEventListener('wheel',ev=>{ev.preventDefault();this.zoom*=ev.deltaY>0?1.1:1/1.1;this.render();},{passive:false});
  canvas.addEventListener('keydown',ev=>{const k=ev.key;if(k==='ArrowLeft')this.theta+=Math.PI/12;else if(k==='ArrowRight')this.theta-=Math.PI/12;
   else if(k==='ArrowUp')this.phi=Math.max(0.01,this.phi-Math.PI/12);else if(k==='ArrowDown')this.phi=Math.min(Math.PI-0.01,this.phi+Math.PI/12);
   else if(k==='+'||k==='=')this.zoom/=1.1;else if(k==='-')this.zoom*=1.1;else if(k==='t')this.setView('top');else if(k==='i')this.setView('iso');else return;
   ev.preventDefault();this.render();});
  this.resize=new ResizeObserver(()=>this.render());this.resize.observe(canvas);
 }
 setView(name){if(name==='top'){this.theta=-Math.PI/2;this.phi=0.0001;}else{this.theta=-Math.PI/4;this.phi=Math.PI/3;}this.zoom=1;this.render();}
 /** Writes a model's corners and colours into buffers; without values the surface is grey. */
 fill(model,pos,col){
  this.model=model;const p=model.positions,t=model.triangles,nt=t.length/3,span=(model.max-model.min)||1;
  for(let i=0;i<nt;i++)for(let k=0;k<3;k++){const v=t[3*i+k];for(let c=0;c<3;c++)pos[9*i+3*k+c]=p[3*v+c];
   col.set(model.values===null?[0.8,0.82,0.85]:colourOf(((model.where==='nodes'?model.values[v]:model.values[i])-model.min)/span),9*i+3*k);}
 }
 lineGeometry(model){const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(new Float32Array(3*model.lines.length),3));this.fillLines(model,g);return g;}
 fillLines({lines,positions},g){const a=g.getAttribute('position').array;for(let i=0;i<lines.length;i++)for(let c=0;c<3;c++)a[3*i+c]=positions[3*lines[i]+c];}
 /** Another state of the model that was loaded: the same triangles, seen from where the view is. */
 update(model){
  const g=this.mesh.geometry,e=this.edges.geometry,at=n=>g.getAttribute(n);
  this.fill(model,at('position').array,at('color').array);this.fillLines(model,e);
  for(const a of [at('position'),at('color'),e.getAttribute('position')])a.needsUpdate=true;
  g.boundingSphere=null;g.boundingBox=null;e.boundingSphere=null;this.render();
 }
 load(model,arrow){
  for(const o of [this.mesh,this.edges,this.arrow])if(o){this.scene.remove(o);o.geometry?.dispose?.();}
  const p=model.positions,nt=model.triangles.length/3,pos=new Float32Array(9*nt),col=new Float32Array(9*nt);
  this.fill(model,pos,col);
  const g=new THREE.BufferGeometry();g.setAttribute('position',new THREE.BufferAttribute(pos,3));g.setAttribute('color',new THREE.BufferAttribute(col,3));
  this.mesh=new THREE.Mesh(g,new THREE.MeshBasicMaterial({vertexColors:true,side:THREE.DoubleSide,polygonOffset:true,polygonOffsetFactor:1,polygonOffsetUnits:1}));
  this.edges=new THREE.LineSegments(model.lines?this.lineGeometry(model):new THREE.WireframeGeometry(g),new THREE.LineBasicMaterial({color:0x374151,transparent:true,opacity:0.25}));
  this.scene.add(this.mesh,this.edges);
  const lo=model.box?.lo.slice()??[Infinity,Infinity,Infinity],hi=model.box?.hi.slice()??[-Infinity,-Infinity,-Infinity];if(!model.box)for(let i=0;i<p.length/3;i++)for(let c=0;c<3;c++){lo[c]=Math.min(lo[c],p[3*i+c]);hi[c]=Math.max(hi[c],p[3*i+c]);}
  this.centre=lo.map((l,c)=>(l+hi[c])/2);this.radius=Math.max(1e-30,Math.hypot(...hi.map((h,c)=>h-lo[c]))/2);
  if(arrow){const dir=new THREE.Vector3(...arrow.e1).normalize();this.arrow=new THREE.ArrowHelper(dir,new THREE.Vector3(...arrow.centroid),this.radius*0.25,0xd1242f);this.scene.add(this.arrow);}
  this.render();
 }
 render(){
  if(!this.model)return;const r=this.canvas.getBoundingClientRect(),w=Math.max(1,r.width),h=Math.max(1,r.height);
  this.renderer.setSize(w,h,false);const a=w/h,s=this.radius*this.zoom*Math.max(1,1/a);
  Object.assign(this.camera,{left:-s*a,right:s*a,top:s,bottom:-s,near:-100*this.radius,far:100*this.radius});this.camera.updateProjectionMatrix();
  const c=this.centre,d=new THREE.Vector3(Math.sin(this.phi)*Math.cos(this.theta),Math.sin(this.phi)*Math.sin(this.theta),Math.cos(this.phi));
  this.camera.position.set(c[0]+d.x*this.radius*4,c[1]+d.y*this.radius*4,c[2]+d.z*this.radius*4);
  this.camera.up.set(0,0,1);if(this.phi<0.01)this.camera.up.set(0,1,0);this.camera.lookAt(c[0],c[1],c[2]);
  this.renderer.render(this.scene,this.camera);
 }
 pick(ev){
  if(!this.mesh)return;const r=this.canvas.getBoundingClientRect(),ray=new THREE.Raycaster();
  ray.setFromCamera(new THREE.Vector2(((ev.clientX-r.left)/r.width)*2-1,-((ev.clientY-r.top)/r.height)*2+1),this.camera);
  const hit=ray.intersectObject(this.mesh)[0];if(!hit){this.onPick(null);return;}
  const t=hit.faceIndex,tri=this.model.triangles,p=this.model.positions;let best=tri[3*t],dist=Infinity;
  for(let k=0;k<3;k++){const v=tri[3*t+k],d=Math.hypot(p[3*v]-hit.point.x,p[3*v+1]-hit.point.y,p[3*v+2]-hit.point.z);if(d<dist){dist=d;best=v;}}
  this.onPick({triangle:t,vertex:best});
 }
 dispose(){this.resize.disconnect();this.renderer.dispose();}
}

export function createShellView(ctx){
 const $=ctx.$;
 // numbers: each kept record's run number, counted from the document's opening (the page keeps the last 4)
 let numbers=[],runCount=0;
 const keeper=acceptanceKeeper(),written=()=>keeper.written(doc);      // doc has plain values; written() is what leaves the page
 let visible=false,doc=null,title='',examples=null,records=[],viewed=null,field=null,component=null,scale=null,running=null,message='',
  refusal=null,checked=null,selection='kind',probe='',picked=null,surface=null,opened={},undo=null,path=null,note='',shipped=null,other=null,looked=false,looking=0,failed=false;
 /** A shipped example, with what its page must say of it (`note`). */
 const openShipped=x=>{open(x.document,{asTitle:x.title});note=x.note?.[chosenLanguage()]??'';shipped=x.name;render();};
 /** Where the keyboard is among the page's own fields and buttons: a drawing replaces them all, also one that only an answer of the
  *  server brings, and `focusBack` puts the keyboard on the same one again. */
 function focusPlace(){
  const el=globalThis.document?.activeElement,id=['canvas','inspector'].find(k=>$(k).contains?.(el));if(!id||!el.attributes)return null;
  const own=[...el.attributes].filter(a=>a.name.startsWith('data-shell-')||a.name==='name'||(a.name==='value'&&el.type==='checkbox')).map(a=>`[${a.name}="${CSS.escape(a.value)}"]`).join('');
  return own?{id,own}:null;
 }
 const focusBack=place=>{if(place)$(place.id).querySelector(place.own)?.focus?.({preventScroll:true});};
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
 // what no file holds: the document's changes, its runs, and text typed and not applied (on the settings shown or a row left)
 const typedNow=()=>typedRows.typed.size>0||visible&&pendingForms($('inspector')).length>0;
 const work=unsavedWork({text:()=>doc?JSON.stringify(written()):null,records:()=>records,typed:typedNow,title:()=>title,say:text=>{say(text);render();}});
 /** What Save says; again when the check of the document, asked before it, comes back with a refusal. */
 let savedFile=null;
 const saySaved=(file,first='')=>{const said=(savedRefused(file,refusal)??words('saved',{file}))+first;savedFile={file,first,said};say(said);ctx.onSaved?.();return said;};
 const saveChecked=()=>{if(savedFile&&message===savedFile.said&&savedRefused(savedFile.file,refusal))saySaved(savedFile.file,savedFile.first);};
 function check(){checking=checkNow();return checking;}
 async function checkNow(){
  const asked=doc;refusal=null;                       // an answer about values the page no longer has is dropped
  try{const answer=await ctx.request('/api/shell/check',{doc:written()});if(asked!==doc)return;checked=answer;if(!answer.ok)refusal={detail:answer.detail,path:keeper.shownPath(answer.path),code:answer.code};}
  catch(e){if(asked!==doc)return;refusal={detail:e.message};}
  saveChecked();render();
 }
 function open(next,{asTitle=null,runs=[],recovered=false}={}){
  entryOf(next);opened={};message='';typedRows.forget();undo=null;path=null;note='';shipped=null;checked=null;doc=keeper.open(JSON.parse(JSON.stringify(next)));title=asTitle||doc.name||W.app;records=runs.slice();viewed=records.length?records.length-1:null;numbers=records.map((_,i)=>i+1);runCount=records.length;failed=false;work.opened({recovered});
  field=null;component=null;scale=null;picked=null;visible=true;ctx.onShow?.();selection='kind';probe='';ctx.ui.page='Model';check();render();
 }
 function edit(fn,announce=''){
  try{doc=keeper.edited(fn,doc);message=[announce,keeper.dropped()].filter(Boolean).join(' ');undo=null;check();}
  catch(e){editFailures++;say(e.message,'error');keepAllTyped(render);}
 }
 /** A static shell's document becomes one with large deflection, in one step that Undo takes back whole. */
 function follow(){
  const before=doc;
  try{let changes=[];doc=keeper.edited(d=>{const next=toPath(d);changes=next.changes;return next.doc;},doc);undo=before;message=words('to_path_done',{changes:changes.join(', ')});selection='path';check();render();$('inspector').querySelector('[data-shell-undo]')?.focus?.();}
  catch(e){say(e.message,'error');}
 }
 function takeBack(){if(!undo)return;doc=undo;undo=null;selection='kind';message=W.undone;check();render();$('inspector').querySelector('[data-shell-follow]')?.focus?.();}
 /** A path that the server still solves and this page does not know: started in another window, or before the page was loaded again. */
 async function lookForOther(){
  const before=other;
  try{const r=await ctx.get('/api/shell/busy');other=!running&&r.run&&r.can_cancel?r:null;}catch{other=null;}
  const words=$('canvas').querySelector('[data-shell-other-words]');
  if(other&&other.run===before?.run&&words)words.textContent=otherText();else if(other||before)render();
  clearTimeout(looking);if(other)looking=setTimeout(()=>{if(visible&&other)lookForOther();},OTHER_MS);         // until it ends
 }
 const otherText=()=>pathWords('other',{name:other.name??'',t:Math.floor(other.seconds)});
 async function cancelOther(){
  const run=other;other=null;
  try{const end=await ctx.request(`/api/shell/runs/${encodeURIComponent(run.run)}/cancel`,{});say(pathWords(end.status==='cancelled'?'cancelled':'other_ended'));render();}catch(e){say(e.message,'error');}
  await lookForOther();
 }
 /** Draws the page again after a refused Apply with what the user had typed, ticked and chosen still in the settings. */
 function keepAllTyped(draw){
  const fields=()=>[...$('inspector').querySelectorAll('input[name],select[name]')],before=fields().map(n=>[n.name,n.value,n.checked]);
  draw();const after=fields();
  if(after.length===before.length&&after.every((n,i)=>n.name===before[i][0]))after.forEach((n,i)=>{n.value=before[i][1];n.checked=before[i][2];});
 }
 /** A run belongs to the document it was started from (`opened`): when another is open at its end, its result is dropped.
  *  Its refusal is put at a row only while the document still has the values (`doc`) that were run. */
 async function run(){
  if(running)return say(W.running);
  const {refused,applied}=applyTyped();
  if(refused){say(notRunWords(refused.label,typeof message==='function'?message():message),'error');render();return;}
  if(applied.length){await checking;say(appliedWords(applied));}
  if(refusal)return say(refusal.detail,'error');
  const isPath=kindOf(doc)===PATH,mine=running={started:Date.now(),estimate:checked?.estimated_seconds??null,opened,doc,sent:written(),isPath,seconds:600};render();
  if(isPath)$('canvas').querySelector('[data-shell-progress]')?.focus?.();
  try{
   const start=await ctx.request('/api/shell/run',{doc:mine.sent});
   const id=mine.id=start.run;let status;mine.seconds=start.path?.seconds??mine.seconds;
   if(mine.asked)await ask(mine,mine.asked);            // pressed before the server had named the run
   for(;;){
    status=await ctx.get(`/api/shell/runs/${encodeURIComponent(id)}`);
    if(status.status!=='running')break;
    if(isPath){mine.progress=status.progress;showProgress();}
    if(Date.now()-mine.started>(isPath?PATH_DEADLINE_MS:DEADLINE_MS))throw new Error(`The run did not finish within ${isPath?17:15} minutes.`);
    await new Promise(r=>setTimeout(r,POLL_MS));
   }
   if(mine.opened!==opened){if(isPath)say(pathWords(status.status==='cancelled'?'cancelled':'left_dropped'));return;}
   if(status.status==='cancelled'){say(pathWords('cancelled'));return;}
   if(!['done','stopped'].includes(status.status)){if(mine.doc===doc&&status.error?.path)refusal={detail:status.error.detail,path:keeper.shownPath(status.error.path),code:status.error.code};
    if(mine.doc===doc&&refusal)selection=fieldOfPath(doc,refusal.path).row;throw new Error(status.error?.detail||'The run failed.');}
   const record=await ctx.get(`/api/shell/runs/${encodeURIComponent(id)}/record`);
   if(mine.opened!==opened)return;
   records.push(record);numbers.push(++runCount);if(records.length>4){records.shift();numbers.shift();}
   failed=false;viewed=records.length-1;field=record.default_field;component=null;scale=null;picked=null;path=null;
   if(isPath){const end=ending(record),count=record.path.state_count;
    if(end.complete)say(pathWords('run_done',{n:runCount,count,time:shown(status.seconds)})+(applied.length?' '+appliedWords(applied):''));else say(pathWords('run_stopped',{n:runCount,count,label:end.label})+(applied.length?' '+appliedWords(applied):''),'error');return;}
   say(`Run ${runCount} complete: ${kindWords(record.kind)}, ${record.values.mesh.triangles} triangles in ${shown(status.seconds)} s.`+(applied.length?' '+appliedWords(applied):''));
  }catch(e){if(mine.opened===opened){failed=true;say(e.message,'error');}if(!mine.id){running=null;await lookForOther();}}
  finally{const there=globalThis.document?.activeElement?.matches?.('[data-shell-progress]');running=null;render();if(there)($('canvas').querySelector('[data-shell-state]')??$('canvas').querySelector('[data-shell-run]'))?.focus();}
 }
 const showProgress=()=>{const el=$('canvas').querySelector('[data-shell-progress]');if(el&&running?.isPath)el.textContent=progressText({...running,now:Date.now()});};
 /** Stop (keep the states so far) or cancel (keep nothing) the path that runs. Pressed before the server has named the run, it is
  *  asked for as soon as it has. */
 async function ask(run,what){
  if(what==='stop')run.stopping=true;run.asked=what;
  if(!run.id)return;
  try{await ctx.request(`/api/shell/runs/${encodeURIComponent(run.id)}/${what}`,{});}
  catch(e){run.asked=null;run.stopping=false;say(e.message,'error');render();}
 }
 function press(what){if(!running?.isPath)return;ask(running,what);render();$('canvas').querySelector('[data-shell-progress]')?.focus?.();}
 const download=(text,name)=>{const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/json'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);};
 /** What is shown is what is used: the text typed and not applied, on the settings shown and on the rows left, is
  * applied first (each form's own Apply); a refused value stops the action, on its row, with its words. */
 function applyTyped(){
  let seen=editFailures;
  return applyAll($('inspector'),typedRows,()=>{const x=editFailures!==seen;seen=editFailures;return x;},'form',row=>{selection=row;ctx.render();});
 }
 /** Save and Export write the document shown: its typed text applied first, or nothing written. */
 function beforeWriting(){
  const {refused,applied}=applyTyped();
  if(refused){say(notSavedWords(refused.label,typeof message==='function'?message():message),'error');render();return null;}
  return applied.length?' '+appliedWords(applied):'';
 }
 /** What it said when the file was written, or null. */
 function saveSession(){
  const first=beforeWriting();if(first===null)return null;let said=null;
  try{const text=writeShellSession(written(),records),name=sessionFileName(title);download(text,name);work.saved();said=saySaved(name,first);}
  catch(e){say(e.message,'error');}
  render();return said;
 }
 function saveDocument(){
  const first=beforeWriting();if(first===null)return;
  const name=`${String(title||'plate').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'plate'}.json`;
  download(documentText(written()),name);work.saved({runs:false});saySaved(name,first);render();
 }
 async function openFile(file,asSession){
  try{
   const tree=JSON.parse(await file.text());
   if(asSession){const s=readShellSession(tree);if(!work.mayReplace())return;open(s.document,{asTitle:file.name,runs:s.runs});}
   else{entryOf(tree);if(!work.mayReplace())return;open(tree,{asTitle:file.name});}
   say(words('opened',{file:file.name}));
  }catch(e){say(e.message,'error');}
 }

 // -- settings
 const input=(name,label,value,extra='')=>`<label>${esc(label)} <input name="${esc(name)}" value="${esc(value??'')}" spellcheck="false" aria-label="${esc(label)}"${extra}></label>`;
 const select=(name,label,options,value)=>`<label>${esc(label)} <select name="${esc(name)}" aria-label="${esc(label)}">${options.map(([v,t])=>`<option value="${esc(v)}"${v===value?' selected':''}>${esc(t)}</option>`).join('')}</select></label>`;
 const form=(attr,legend,body)=>`<form ${attr}><fieldset><legend>${esc(legend)}</legend>${body}<button type="submit">${esc(W.apply)}</button></fieldset></form>`;
 /** the refusal, shown at the input its path names */
 const refusedAt=(row,inputName)=>{if(!refusal)return '';const f=fieldOfPath(doc,refusal.path);
  return f.row===row&&(inputName===undefined||f.input===inputName)?`<p class="m3-refused shell-refused" role="alert" data-shell-refused="${esc(f.input)}">${esc(refusal.detail)}</p>`:'';};
 function unitsForm(){
  const kinds=[['length_unit',W.length_unit,[...new Set([...PLANFORM_UNITS,doc.geometry.length_unit??'m'])],doc.geometry.length_unit??'m'],['modulus','E, G',Object.keys(UNITS.modulus),null],
   ['length',`${W.thickness}, ${W.radius}`,Object.keys(UNITS.length),null],['pressure',`${W.gauge_pressure}, ${W.traction}`,Object.keys(UNITS.traction),null],
   ['force',W.point_forces,Object.keys(UNITS.force),null],['angle',W.rotation,Object.keys(UNITS.angle),null],['temperature_gradient',W.temperature_gradient,Object.keys(UNITS.temperature_gradient),null]];
  if(SIDES.some(s=>Object.keys(heldOf(doc,s).values).length))for(const k of ['held_displacement','held_rotation'])kinds.push([k,W[k],Object.keys(UNITS[k]),null]);
  return `<form data-shell-units data-applies-at-once><fieldset><legend>Units</legend>${kinds.map(([k,label,list,v])=>`<label>${esc(label)} <select name="${k}" data-shell-unit="${k}" aria-label="${esc(label)} unit"><option value="">—</option>${list.map(u=>`<option value="${esc(u)}"${u===v?' selected':''}>${esc(u)}</option>`).join('')}</select></label>`).join('')}</fieldset></form>`;
 }
 function plyEditor(e){
  const mats=Object.keys(doc.materials||{});
  const field=(name,label,value)=>`<label>${esc(label)} <input name="${name}" value="${esc(value??'')}" spellcheck="false"></label>`;
  // each ply is a form: its Apply submits it, and Run, Save and Export apply its typed text as that Apply would
  const rows=e.layers.map((l,i)=>`<form class="shell-ply" aria-label="${esc(W.ply)} ${i+1}" data-shell-ply="${i}"><strong>${esc(W.ply)} ${i+1}</strong>`+
   `<label>${esc(W.material)} <select name="material">${mats.map(m=>`<option value="${esc(m)}"${m===l.material?' selected':''}>${esc(m)}</option>`).join('')}</select></label>`+
   field('thickness',W.thickness,l.thickness)+field('rotation',W.rotation,l.rotation??'0 deg')+
   `<span class="shell-ply-actions"><button type="submit" data-shell-ply-apply="${i}">${esc(W.apply)}</button><button type="button" data-shell-ply-up="${i}" aria-label="${esc(W.move_up)}: ${W.ply} ${i+1}">↑</button>`+
   `<button type="button" data-shell-ply-down="${i}" aria-label="${esc(W.move_down)}: ${W.ply} ${i+1}">↓</button><button type="button" data-shell-ply-add="${i}" aria-label="${esc(W.add_ply)} after ${W.ply} ${i+1}">+</button>`+
   `<button type="button" data-shell-ply-remove="${i}" aria-label="${esc(W.remove_ply)} ${i+1}">−</button></span></form>`).join('');
  return `<div class="shell-plies"><p class="note">${esc(W.plies)} (bottom to top)</p>${rows}</div>`+plySketch();
 }
 /** the through-thickness sketch: plies to scale, and ε(z) at the probed triangle of a laminated plate */
 function plySketch(){
  const {e}=entryOf(doc);if(!Array.isArray(e.layers))return '';
  const z=plyInterfaces(doc),h=z.at(-1)-z[0]||1,H=160,Wd=150,top=10;
  let svg=`<svg class="shell-sketch" viewBox="0 0 330 ${H+20}" role="img" aria-label="${esc(W.through_thickness)}">`;
  e.layers.forEach((l,i)=>{const y0=top+H*(1-(z[i+1]-z[0])/h),hh=H*(z[i+1]-z[i])/h;const a=siOf(l.rotation??'0 deg','angle');
   svg+=`<rect x="10" y="${y0.toFixed(1)}" width="${Wd}" height="${Math.max(1,hh).toFixed(1)}" fill="${i%2?'#e8eef8':'#f6eee2'}" stroke="#4b5563"/>`+
    `<line x1="${(85-30*Math.cos(a)).toFixed(1)}" y1="${(y0+hh/2+8*Math.sin(a)).toFixed(1)}" x2="${(85+30*Math.cos(a)).toFixed(1)}" y2="${(y0+hh/2-8*Math.sin(a)).toFixed(1)}" stroke="#7a2e1f"/>`+
    `<text x="${Wd+16}" y="${(y0+hh/2+4).toFixed(1)}" font-size="11">${esc(`${i+1}: ${l.material}, ${l.rotation??'0 deg'}`)}</text>`;});
  const record=viewed===null?null:records[viewed],ran=record&&keeper.plainly(record.document);
  if(record&&record.kind===PLATE&&record.triangle.strain&&picked&&String(plyInterfaces(ran))===String(z)){      // the plies that were run
   const line=throughThickness(record,ran,picked.triangle),m=Math.max(1e-300,...line.flatMap(p=>p.strain.map(Math.abs)));
   const x=v=>250+60*v/m,y=zz=>top+H*(1-(zz-z[0])/h);
   for(const [c,colour] of [[0,'#0969da'],[1,'#1a7f37'],[2,'#d1242f']])svg+=`<polyline fill="none" stroke="${colour}" points="${line.map(p=>`${x(p.strain[c]).toFixed(1)},${y(p.z).toFixed(1)}`).join(' ')}"/>`;
   svg+=`<line x1="250" y1="${top}" x2="250" y2="${top+H}" stroke="#9ca3af"/></svg><p class="note" data-shell-strain-line>${esc(words('strain_line',{t:picked.triangle}))}: `+
    line.map(p=>`z ${shown(p.z)} m: [${p.strain.map(shown).join(', ')}]`).join('; ')+`</p>`;
   return svg;
  }
  return svg+`</svg>`+(record&&record.kind===SHELL?`<p class="note">${esc(W.plies_only)}</p>`:'');
 }
 function settings(){
  if(!doc)return `<p>${esc(W.card_description)}</p>`;
  const {e}=entryOf(doc),parts=[`<h3>${esc(kindWords(e.type))}</h3>`],dot=selection.indexOf('.'),group=dot<0?selection:selection.slice(0,dot),key=selection.slice(group.length+1);     // a name may have dots
  if(group==='kind'){parts.push(`<p>${esc(title)}</p><button type="button" data-shell-save-document>${esc(W.save_document)}</button>`+(e.type===SHELL?followHtml():'')+unitsForm());}
  else if(group==='planform'){const d=doc.geometry.domain;
   parts.push(form('data-shell-planform',`${W.planform} (${doc.geometry.length_unit??'m'})`,['xmin','xmax','ymin','ymax'].map(k=>input(k,k,d[k])).join(''))+refusedAt('planform'));}
  else if(group==='cells'){const [nx,ny]=doc.mesh.subdivision_count;
   parts.push(form('data-shell-cells',W.cells,input('nx','nx',nx)+input('ny','ny',ny))+refusedAt('cells')+`<p class="note" data-shell-estimate>${esc(estimateNow())}</p>`);}
  else if(group==='surface'){parts.push(form('data-shell-surface',W.surface,select('type',W.surface,SURFACES.map(s=>[s,s]),e.surface?.type)+input('radius',W.radius,e.surface?.radius??''))+refusedAt('surface'));}
  else if(group==='section'||group==='ply'){
   parts.push(`<fieldset><legend>${esc(W.section)}</legend><label><input type="radio" name="section" value="isotropic" data-shell-section${Array.isArray(e.layers)?'':' checked'}> ${esc(W.isotropic)}</label> <label><input type="radio" name="section" value="laminate" data-shell-section${Array.isArray(e.layers)?' checked':''}> ${esc(W.laminate)}</label></fieldset>`);
   if(Array.isArray(e.layers))parts.push(plyEditor(e)+refusedAt('section')+refusedAt('ply'));
   else parts.push(form('data-shell-isotropic',W.isotropic,input('youngs_modulus',W.youngs_modulus,e.youngs_modulus)+input('poisson_ratio',W.poisson_ratio,e.poisson_ratio)+input('thickness',W.thickness,e.thickness))+refusedAt('section'));
   parts.push(form('data-shell-shear',W.shear_correction_factor,input('shear_correction_factor',W.shear_correction_factor,e.shear_correction_factor??'')));}
  else if(group==='material'){const m=doc.materials[key],o=m.orthotropic;
   parts.push(form(`data-shell-material="${esc(key)}"`,`${W.materials}: ${key}`,select('kind','Kind',[['isotropic',W.isotropic],['orthotropic','orthotropic']],o?'orthotropic':'isotropic')+
    (o?input('E1','E1',o.youngs_modulus[0])+input('E2','E2',o.youngs_modulus[1])+input('nu12','ν12',o.poisson_ratio)+input('G12','G12',o.shear_modulus[0])+input('G13','G13',o.shear_modulus[1])+input('G23','G23',o.shear_modulus[2])+
     input('a1','α1',o.linear_expansion_coefficient?.[0]??'')+input('a2','α2',o.linear_expansion_coefficient?.[1]??'')
     :input('E','E',m.youngs_modulus)+input('nu','ν',m.poisson_ratio)+input('a','α',m.linear_expansion_coefficient??'')))+refusedAt(`material.${key}`));}
  else if(group==='axis'){parts.push(form('data-shell-axis',W.material_axis,['x','y','z'].map((c,k)=>input(c,c,e.material_axis?.[k]??'')).join(''))+refusedAt('axis'));}
  else if(group==='supports'){parts.push(form('data-shell-supports',W.supports,SIDES.map(s=>select(s,s,[['',W.free],...PLATE_SUPPORTS.map(v=>[v,v])],e.supports?.[s]??'')).join(''))+refusedAt('supports'));}
  else if(group==='membrane'){parts.push(form('data-shell-membrane',W.membrane_supports,SIDES.map(s=>select(s,s,[['',W.free],...MEMBRANE_SUPPORTS.map(v=>[v,v])],e.membrane_supports?.[s]??'')).join(''))+refusedAt('membrane'));}
  else if(group==='held'){parts.push(form('data-shell-held',W.held,SIDES.map(s=>{const {components,values}=heldOf(doc,s);return `<fieldset><legend>${esc(s)}</legend>${['clamped',...COMPONENTS].map(c=>`<div class="shell-held-row"><label><input type="checkbox" name="${s}" value="${c}"${components.includes(c)?' checked':''}> ${c}</label>`+
   (c==='clamped'?'':` <input name="${s}.${c}" value="${esc(values[c]??'')}" size="9" spellcheck="false" aria-label="${esc(`${s} ${c} ${W.held_value}`)}" placeholder="${components.includes(c)?'0':esc(W.free)}">`)+'</div>').join('')}</fieldset>`;}).join('')+`<p class="note">${esc(W.held_values_note)}</p>`)+refusedAt('held'));}
  else if(group==='loads'){
   parts.push(form('data-shell-pressure',W.gauge_pressure,input('gauge_pressure',W.gauge_pressure,e.gauge_pressure??'')+(e.pressure_load?`<p class="note">${esc(W.pressure_fixed)}</p>`:''))+refusedAt('loads','gauge_pressure')+refusedAt('loads','pressure_load'));
   if(isShell(e.type))parts.push(form('data-shell-traction',W.traction,['x','y','z'].map((c,k)=>input(c,`${W.traction} ${c}`,e.traction?.[k]??'')).join(''))+refusedAt('loads','traction'));
   if(Array.isArray(e.layers))parts.push(form('data-shell-temperature',`${W.temperature_change}, ${W.temperature_gradient}`,input('temperature_change',W.temperature_change,e.temperature_change??'')+input('temperature_gradient',W.temperature_gradient,e.temperature_gradient??''))+refusedAt('loads','temperature_change')+refusedAt('loads','temperature_gradient'));
   const [nx,ny]=doc.mesh.subdivision_count,list=e.point_forces??[];
   parts.push(`<fieldset><legend>${esc(W.point_forces)} (grid vertex i 0…${nx}, j 0…${ny})</legend>`+list.map((p,k)=>`<p>${k+1}: [${p.position.join(', ')}], ${Array.isArray(p.force)?`[${p.force.join(', ')}]`:p.force} <button type="button" data-shell-force-remove="${k}" aria-label="${esc(W.remove_force)} ${k+1}">${esc(W.remove_force)}</button></p>`).join('')+
    form('data-shell-force data-adds',W.add_force,input('i','i','')+input('j','j','')+(e.type===PLATE?input('force','F_z',''):['x','y','z'].map(c=>input(`f${c}`,`F_${c}`,'')).join('')))+`</fieldset>`+refusedAt('loads','point_forces'));}
  else if(group==='path'){const f=pathFields(doc);
   parts.push(form('data-shell-path',W.path,select('control',W.path_control,[['',W.path_default],['arc_length',W.path_arc],['load',W.path_load]],f.control)+
    `<div data-shell-path-load${f.control==='load'?'':' hidden'}>`+input('load_factors',W.load_factors,f.load_factors,' placeholder="0.25, 0.5, 0.75, 1"')+'</div>'+
    `<div data-shell-path-arc${f.control==='arc_length'?'':' hidden'}>`+input('initial_load_factor',W.initial_load_factor,f.initial_load_factor,' placeholder="0.05"')+input('maximum',W.maximum,f.maximum)+
     input('max_steps',W.max_steps,f.max_steps,' placeholder="200"')+input('stop_load_factor',W.stop_load_factor,f.stop_load_factor,f.value?'':' placeholder="1"')+
     `<fieldset><legend>${esc(W.stop_displacement)}</legend>${input('i','i',f.i)}${input('j','j',f.j)}${select('component',W.stop_component,['ux','uy','uz'].map(c=>[c,c]),f.component)}${input('value',W.stop_value,f.value,' placeholder="-12 mm"')}`+
     (f.off_grid?`<p class="m3-refused" role="alert">${esc(words('stop_off_grid',{position:f.off_grid.join(', ')}))}</p>`:'')+'</fieldset></div>'+
    `<p class="note">${esc(W.path_note)}</p>`)+refusedAt('path')+`<p class="note" data-shell-estimate>${esc(estimateNow())}</p>`);}
  else if(group==='imperfection'){const im=e.imperfection;
   parts.push(form('data-shell-imperfection',W.imperfection,input('amplitude',W.amplitude,im?.amplitude??'')+input('x',words('half_waves',{axis:'x'}),im?.half_waves?.x??'')+input('y',words('half_waves',{axis:'y'}),im?.half_waves?.y??'')+
    `<p class="note">${esc(W.imperfection_note)}</p>`)+refusedAt('imperfection'));}
  parts.push(...warningsOf().filter(w=>rowOf(w)===selection||rowOf(w)===group).map(w=>`<p class="note shell-warned" data-shell-warned="${esc(w.code)}">${esc(warningLines([w])[0])}</p>`));
  if(refusal&&!parts.join('').includes('data-shell-refused'))parts.push(`<p class="m3-refused" role="alert">${esc(refusal.detail)}</p>`);
  if(message)parts.push(`<p role="status" data-shell-status>${esc(message)}</p>`);
  if(undo)parts.push(`<button type="button" data-shell-undo>${esc(W.undo)}</button>`);
  return parts.join('');
 }
 const followHtml=()=>`<p class="note">${esc(W.to_path_note)}</p><button type="button" data-shell-follow>${esc(W.to_path)}</button>`;
 /** The warnings of the path shown, while the document still has the values of its run: they stand at their rows too. */
 const current=()=>{const r=viewed===null?null:records[viewed];return r&&canonicalJson(r.document)===canonicalJson(written())?r:null;};
 const warningsOf=()=>{const r=current();return r?.kind===PATH?r.warnings??[]:[];};
 const rowOf=w=>fieldOfPath(doc,w.path).row;
 const estimateNow=()=>!checked?.ok?'':checked.path?pathEstimateText(checked.path,doc,{kept:records.reduce((s,r)=>s+recordBytes(r),0),limit:MAX_BYTES}):estimateText(checked.estimated_seconds,checked.triangles);
 function bindSettings(host){
  const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();if(!unchangedForm(f))fn(f,new FormData(f));});
  on('[data-shell-planform]',(f,d)=>edit(x=>setPlanform(x,{xmin:d.get('xmin'),xmax:d.get('xmax'),ymin:d.get('ymin'),ymax:d.get('ymax')})));
  on('[data-shell-cells]',(f,d)=>edit(x=>setCells(x,d.get('nx'),d.get('ny'))));
  on('[data-shell-surface]',(f,d)=>edit(x=>setSurface(x,d.get('type'),d.get('radius'))));
  on('[data-shell-isotropic]',(f,d)=>edit(x=>setQuantity(setQuantity(setPoissonRatio(x,d.get('poisson_ratio')),'youngs_modulus',d.get('youngs_modulus')),'thickness',d.get('thickness'))));
  on('[data-shell-shear]',(f,d)=>edit(x=>setShearCorrection(x,d.get('shear_correction_factor'))));
  on('[data-shell-material]',(f,d)=>{const n=f.dataset.shellMaterial;edit(x=>setPlyMaterial(x,n,d.get('kind')==='orthotropic'?{kind:'orthotropic',youngs_modulus:[d.get('E1')??'1 GPa',d.get('E2')??'1 GPa'],poisson_ratio:d.get('nu12')??0.3,
   shear_modulus:[d.get('G12')??'1 GPa',d.get('G13')??'1 GPa',d.get('G23')??'1 GPa'],linear_expansion_coefficient:[d.get('a1')??'',d.get('a2')??'']}:{kind:'isotropic',youngs_modulus:d.get('E')??d.get('E1'),poisson_ratio:d.get('nu')??d.get('nu12'),linear_expansion_coefficient:d.get('a')??''}));});
  on('[data-shell-axis]',(f,d)=>edit(x=>setMaterialAxis(x,[d.get('x'),d.get('y'),d.get('z')])));
  on('[data-shell-supports]',(f,d)=>edit(x=>SIDES.reduce((y,s)=>setSupport(y,s,d.get(s)),x)));
  on('[data-shell-membrane]',(f,d)=>edit(x=>SIDES.reduce((y,s)=>setMembraneSupport(y,s,d.get(s)),x)));
  on('[data-shell-held]',(f,d)=>edit(x=>SIDES.reduce((y,s)=>setHeld(y,s,d.getAll(s),Object.fromEntries(COMPONENTS.map(c=>[c,d.get(`${s}.${c}`)??'']))),x)));
  on('[data-shell-path]',(f,d)=>edit(x=>setPath(x,Object.fromEntries(['control','load_factors','initial_load_factor','maximum','max_steps','stop_load_factor','i','j','component','value'].map(k=>[k,d.get(k)??''])))));
  const control=host.querySelector('[data-shell-path] [name=control]');
  if(control)control.onchange=()=>{host.querySelector('[data-shell-path-load]').hidden=control.value!=='load';host.querySelector('[data-shell-path-arc]').hidden=control.value!=='arc_length';};
  on('[data-shell-imperfection]',(f,d)=>edit(x=>setImperfection(x,{amplitude:d.get('amplitude'),x:d.get('x'),y:d.get('y')})));
  host.querySelector('[data-shell-follow]')?.addEventListener('click',()=>follow());
  host.querySelector('[data-shell-undo]')?.addEventListener('click',()=>takeBack());
  on('[data-shell-pressure]',(f,d)=>edit(x=>setQuantity(x,'gauge_pressure',d.get('gauge_pressure'))));
  on('[data-shell-traction]',(f,d)=>edit(x=>setTraction(x,['x','y','z'].every(c=>d.get(c)==='')?null:['x','y','z'].map(c=>d.get(c)))));
  on('[data-shell-temperature]',(f,d)=>edit(x=>setQuantity(setQuantity(x,'temperature_change',d.get('temperature_change')),'temperature_gradient',d.get('temperature_gradient'))));
  on('[data-shell-force]',(f,d)=>{const e=entryOf(doc).e,k=(e.point_forces??[]).length;
   edit(x=>setPointForce(x,k,{i:Number(d.get('i')),j:Number(d.get('j')),force:e.type===PLATE?d.get('force'):['fx','fy','fz'].map(c=>d.get(c))}));});
  host.querySelectorAll('[data-shell-force-remove]').forEach(b=>b.onclick=()=>edit(x=>removePointForce(x,Number(b.dataset.shellForceRemove))));
  host.querySelectorAll('[data-shell-section]').forEach(r=>r.onchange=()=>edit(x=>setSectionKind(x,r.value)));
  host.querySelectorAll('[data-shell-unit]').forEach(s=>s.onchange=()=>{if(s.value)edit(x=>switchUnits(x,s.dataset.shellUnit,s.value));});
  host.querySelector('[data-shell-save-document]')?.addEventListener('click',()=>saveDocument());
  const row=i=>host.querySelector(`[data-shell-ply="${i}"]`);
  const focusAfter=(attr,i)=>{requestAnimationFrame(()=>document.querySelector(`[${attr}="${i}"]`)?.focus());};
  host.querySelectorAll('form[data-shell-ply]').forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const i=Number(f.dataset.shellPly),r=row(i);
   if(!unchangedFields(r))edit(x=>setLayer(x,i,{material:r.querySelector('[name=material]').value,thickness:r.querySelector('[name=thickness]').value,rotation:r.querySelector('[name=rotation]').value}));});
  // a ply's typed text belongs to that ply: it is applied before a ply moves, is added or removed (the forms follow
  // the plies' places, not the plies)
  const pliesFirst=()=>{let seen=editFailures;const {refused}=applyPending($('inspector'),()=>{const x=editFailures!==seen;seen=editFailures;return x;},'form[data-shell-ply]');
   if(refused){say(notRunWords(refused.label,typeof message==='function'?message():message).replace(/^Not run/,'Not changed'),'error');render();return false;}return true;};
  host.querySelectorAll('[data-shell-ply-up]').forEach(b=>b.onclick=()=>{if(!pliesFirst())return;const i=Number(b.dataset.shellPlyUp);edit(x=>moveLayer(x,i,-1),words('ply_moved',{from:i+1,to:i}));focusAfter('data-shell-ply-up',Math.max(0,i-1));});
  host.querySelectorAll('[data-shell-ply-down]').forEach(b=>b.onclick=()=>{if(!pliesFirst())return;const i=Number(b.dataset.shellPlyDown);edit(x=>moveLayer(x,i,1),words('ply_moved',{from:i+1,to:i+2}));focusAfter('data-shell-ply-down',i+1);});
  host.querySelectorAll('[data-shell-ply-add]').forEach(b=>b.onclick=()=>{if(!pliesFirst())return;const i=Number(b.dataset.shellPlyAdd);edit(x=>addLayer(x,i),words('ply_added',{n:i+2}));focusAfter('data-shell-ply-add',i+1);});
  host.querySelectorAll('[data-shell-ply-remove]').forEach(b=>b.onclick=()=>{if(!pliesFirst())return;const i=Number(b.dataset.shellPlyRemove);edit(x=>removeLayer(x,i),words('ply_removed',{n:i+1}));focusAfter('data-shell-ply-remove',Math.max(0,i-1));});
 }
 /** the model tree: role=tree, one tab stop, arrows, Home/End, Enter/Space (K2) */
 function drawTree(){
  const host=$('tree');
  if(!doc){host.innerHTML='';return;}
  const warned=new Set(warningsOf().map(rowOf)),rows=treeRows(doc,refusal).map(([key,label,text])=>[key,label,warned.has(key)&&!text.endsWith('⚠')?`${text} ⚠`:text]);
  host.innerHTML=`<ul class="mag-tree shell-tree" role="tree" aria-label="${esc(W.app)}">`+rows.map(([key,label,text])=>
   `<li role="treeitem" aria-selected="${key===selection}" tabindex="${key===selection?0:-1}" data-shell-select="${esc(key)}">${esc(label)} <span class="tree-detail">${esc(text)}</span></li>`).join('')+`</ul>`;
  const items=[...host.querySelectorAll('[data-shell-select]')];
  const choose=el=>{selection=el.dataset.shellSelect;message='';render();requestAnimationFrame(()=>$('tree').querySelector(`[data-shell-select="${CSS.escape(selection)}"]`)?.focus());};
  items.forEach((el,i)=>{el.onclick=()=>choose(el);el.onkeydown=ev=>{const k=ev.key;let next=null;
   if(k==='ArrowDown')next=items[Math.min(items.length-1,i+1)];else if(k==='ArrowUp')next=items[Math.max(0,i-1)];else if(k==='Home')next=items[0];else if(k==='End')next=items.at(-1);
   else if(k==='Enter'||k===' '){ev.preventDefault();choose(el);return;}else return;
   ev.preventDefault();items.forEach(x=>x.tabIndex=-1);next.tabIndex=0;next.focus();};});
 }

 // -- graphics
 function toolbar(){
  const est=estimateNow(),mine=running?.isPath&&running.opened===opened,asked=running?.asked;
  return `<div class="mag-toolbar shell-toolbar"><label>${esc(W.open_example)} <select data-shell-example><option value="">—</option>${(examples||[]).map((x,i)=>`<option value="${i}"${x.name===shipped?' selected':''}>${esc(x.title)}</option>`).join('')}</select></label>`+
   `<label>${esc(W.open_file)} <input type="file" accept=".json,application/json" data-shell-file></label>`+
   `<label>${esc(W.open_session)} <input type="file" accept=".json,application/json" data-shell-session></label>`+
   `<button type="button" data-shell-run${running||!doc?' disabled':''}>${esc(running?W.running:W.run)}</button>`+
   `<button type="button" data-shell-save${doc?'':' disabled'}>${esc(W.save_session)}</button>`+
   (running?.isPath?(mine?`<button type="button" data-shell-stop${asked?' disabled':''}>${esc(pathWords('stop'))}</button>`:'')+`<button type="button" data-shell-cancel${asked==='cancel'?' disabled':''}>${esc(pathWords('cancel'))}</button>`:'')+
   (mine?`<span class="note" data-shell-progress tabindex="-1"${running.stopping?' role="status"':''}>${esc(progressText({...running,now:Date.now()}))}</span>`:'')+
   (est&&!checked?.path?`<span class="note" data-shell-run-estimate>${esc(est)}</span>`:'')+`</div>`+
   (est&&checked?.path&&!mine&&!current()?`<p class="note" data-shell-run-estimate>${esc(est)}</p>`:'');
 }
 /** A note in the workspace's chosen language, marked with it. */
 const told=(mark,key,vars={})=>{const language=chosenLanguage();return `<p class="note" role="status" translate="no" lang="${language}" ${mark}>${esc(words(key,vars,language))}</p>`;};
 function graphics(host){
  const record=viewed===null?null:records[viewed];
  let html=toolbar();
  if(running&&running.opened!==opened)html+=told('data-shell-left-run','run_left');
  if(other&&!running)html+=`<p class="note shell-note" data-shell-other><span data-shell-other-words>${esc(otherText())}</span> <button type="button" data-shell-cancel-other>${esc(pathWords('cancel_other'))}</button></p>`;
  if(note)html+=`<p class="note shell-note" data-shell-example-note>${esc(note)}</p>`;
  if(record){
   if(!sameCase(keeper.plainly(record.document),doc))html+=told('data-shell-stale','stale',{n:numbers[viewed]});
  }
  if(record?.kind===PATH)html+=pathHtml(record,path??=pathStart(record));
  else if(record){
   const specs=fieldsOf(record);if(!field||!specs.some(f=>f.name===field))field=record.default_field;
   const spec=specs.find(f=>f.name===field),comps=componentsOf(spec);if(!component||!comps.includes(component))component=comps[0];
   if(scale===null)scale=autoScale(record);
   if(failed)html+=earlierRunHtml(numbers[viewed]);
   html+=warningsHtml(record.warnings);
   if(record.kind===SHELL&&kindOf(doc)===SHELL&&(record.warnings??[]).some(w=>['W-SMALL-STRAIN','W-DEFLECTION-LARGE'].includes(w.code)))html+=`<div class="shell-follow">${followHtml()}</div>`;
   html+=`<div class="mag-menus shell-menus"><label>${esc(W.field)} <select data-shell-field>${specs.map(f=>`<option value="${f.name}"${f.name===field?' selected':''}>${esc(f.title)} (${esc(f.unit)})</option>`).join('')}</select></label>`+
    `<label>${esc(W.component)} <select data-shell-component>${comps.map(c=>`<option value="${c}"${c===component?' selected':''}>${esc(c==='magnitude'?W.magnitude:c)}</option>`).join('')}</select></label>`+
    `<label>${esc(W.scale)} <input data-shell-scale value="${esc(scale)}" size="8" aria-label="${esc(W.scale)}"></label>`+
    `<button type="button" data-shell-view="top">${esc(W.top)}</button><button type="button" data-shell-view="iso">${esc(W.iso)}</button></div>`+
    (record.kind===SHELL&&spec.where==='triangles'?`<p class="note">${esc(W.frame_note)}</p>`:'')+
    `<div class="shell-stage"><canvas class="shell-canvas" data-shell-canvas tabindex="0" aria-label="${esc(spec.title)}"></canvas><div class="shell-bar" data-shell-bar></div></div>`+
    `<p class="note" data-shell-probe aria-live="polite">${esc(probe||W.probe)}</p>`;
   html+=`<h3>${esc(W.values)}</h3><table class="mag-values" data-shell-values>${valueRows(record).map(([a,b])=>`<tr><th>${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</table>`;
   const lam=laminateTables(record);
   if(lam)html+=`<h3>${esc(W.laminate_tables)}</h3><div class="shell-laminate" data-shell-laminate>${Object.values(lam).map(t=>`<table><caption>${esc(t.label)} (${esc(t.unit)})</caption>${t.rows.map(r=>`<tr>${r.map(v=>`<td>${esc(v)}</td>`).join('')}</tr>`).join('')}</table>`).join('')}</div>`;
  }
  host.innerHTML=html;
  host.querySelector('[data-shell-example]')?.addEventListener('change',ev=>{const i=ev.target.value;if(i==='')return;if(!work.mayReplace()){ev.target.value='';return;}openShipped(examples[Number(i)]);});
  host.querySelector('[data-shell-file]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,false);});
  host.querySelector('[data-shell-session]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,true);});
  host.querySelector('[data-shell-run]')?.addEventListener('click',()=>run());
  host.querySelector('[data-shell-cancel-other]')?.addEventListener('click',()=>cancelOther());
  host.querySelector('[data-shell-stop]')?.addEventListener('click',()=>press('stop'));
  host.querySelector('[data-shell-cancel]')?.addEventListener('click',()=>press('cancel'));
  host.querySelector('[data-shell-follow]')?.addEventListener('click',()=>follow());
  host.querySelector('[data-shell-save]')?.addEventListener('click',()=>saveSession());
  host.querySelector('[data-shell-field]')?.addEventListener('change',ev=>{field=ev.target.value;component=null;probe='';render();});
  host.querySelector('[data-shell-component]')?.addEventListener('change',ev=>{component=ev.target.value;probe='';render();});
  host.querySelector('[data-shell-scale]')?.addEventListener('change',ev=>{const v=Number(ev.target.value);if(Number.isFinite(v)&&v>=0){scale=v;render();}else say('The deformation scale is a number, 0 or more.','error');});
  const canvas=host.querySelector('[data-shell-canvas]');
  surface?.dispose();surface=null;
  if(record?.kind===PATH)surface=bindPath(host,record,path,{View:SurfaceView,say,redraw:render});
  else if(canvas&&record){
   const model=fieldModel(record,field,component,scale);
   const arrow=record.kind===SHELL&&model.where==='triangles'?facetFrame(record,picked?picked.triangle:offAxisFacet(record)):null;
   if(arrow){const p=model.positions,t=model.triangles,i=picked?picked.triangle:offAxisFacet(record);arrow.centroid=[0,1,2].map(c=>(p[3*t[3*i]+c]+p[3*t[3*i+1]+c]+p[3*t[3*i+2]+c])/3);}
   canvas.setAttribute('aria-label',`${model.title} (${model.component}) from ${model.bar.min} to ${model.bar.max}`);
   host.querySelector('[data-shell-bar]').innerHTML=`<span data-shell-bar-max>${esc(model.bar.max)}</span><span class="shell-gradient" aria-hidden="true"></span><span data-shell-bar-min>${esc(model.bar.min)}</span>`;
   try{
    surface=new SurfaceView(canvas,hit=>{if(!hit){probe='Outside the surface.';}else{picked=hit;probe=probeText(record,field,model.component==='value'?undefined:model.component,model.where==='nodes'?hit.vertex:hit.triangle);}
     render();});
    surface.load(model,arrow);
    host.querySelectorAll('[data-shell-view]').forEach(b=>b.onclick=()=>surface.setView(b.dataset.shellView));
   }catch(e){say(`The 3D view could not start (${e.message}); the values and the probe text are unchanged.`,'error');}
  }
 }
 function render(){if(visible)ctx.render();}
 function renderPage(){
  const page=ctx.ui.page,main=document.querySelector('main');
  main.dataset.page=page;main.classList.toggle('connecting',false);main.classList.toggle('choosing',page==='Applications');
  $('view-title').textContent=page==='Applications'?'Model library':W.app;
  $('view-detail').textContent=page==='Applications'?'Choose a model':(doc?`${kindWords(kindOf(doc))} · ${title}`:W.card_status);
  document.querySelectorAll('[data-view]').forEach(b=>b.hidden=true);
  for(const id of ['run-optical','run-heat','run-joule','run-model3d','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
  $('breadcrumb').textContent=`${W.app} / ${selection}`;
  const foot=document.querySelector('.workspace > .note');if(foot)foot.textContent=viewed!==null&&records[viewed].kind===PATH?pathWords('true_scale'):W.view_note;
  drawTree();
  const place=focusPlace(),inspector=$('inspector');drawPanel(inspector,title,`${page}/${selection}`,()=>keepTyped(inspector,()=>{inspector.innerHTML=settings();bindSettings(inspector);},typedRows,selection),()=>render());
  markRows($('tree'),typedRows,'data-shell-select');   // the rows left with text typed and not applied
  const host=$('canvas');
  if(page==='Applications'){surface?.dispose();surface=null;ctx.applications(host);return;}
  if(!looked){looked=true;lookForOther();}
  if(!examples)loadExamples().then(()=>render(),e=>say(e.message,'error'));
  graphics(host);focusBack(place);
 }
 return {
  kind:'plates-shells',active:()=>visible,
  async openExample(index=0){openShipped((await loadExamples())[index]);},
  open,
  show(){visible=true;ctx.onShow?.();looked=false;ctx.ui.page='Model';ctx.render();},
  leave(){visible=false;surface?.dispose();surface=null;},
  renderPage,run,
  /** whether the page holds what no file does (a reload asks), and the question before another document is opened;
   * documentSaved(file): a file with the document alone was written: what to say of a refusal in it, or null */
  unsaved:()=>work.any(),mayReplace:()=>work.mayReplace(),documentSaved:file=>{work.saved({runs:false});return savedRefused(file,refusal);},
  saveSession,beforeWriting,document:()=>doc&&written(),records:()=>records.slice(),runNumbers:()=>numbers.slice(),refusal:()=>refusal,
  sessionText:()=>writeShellSession(written(),records),
  title:()=>title,stamp:()=>JSON.stringify([written(),numbers]),
  keeps:()=>work.keeps(),recoveryText:limit=>newestThatFit(runs=>writeShellSession(written(),runs),records,limit),documentText:()=>documentText(written()),
 };
}
