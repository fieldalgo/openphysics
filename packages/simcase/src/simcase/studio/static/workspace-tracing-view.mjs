// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Particles and rays: its page in the workspace (the Model library's "Particles and rays" card). It opens a shipped
// example or a document as it is, checks it (POST /api/tracing/check), runs it (POST /api/tracing/run, Cancel, then the
// run's record), and draws the paths in the 3D view of the model page (View3D: the same turning, moving, zooming and
// keys), up to an output time chosen with the slider or played. The arrival table, the counts and the messages are the
// run's own. Nothing here edits a document. The page writes its own words in both languages (workspace-tracing.mjs), so
// its parts are marked translate="no" for the page translator.
import {unsavedWork} from './workspace-unsaved.mjs';
import * as THREE from '/vendor/three-0.186.1/three.module.js';
import {View3D} from '/model3d-assets/model3d-view.mjs';
import {viewCamera} from '/model3d-assets/model3d-model.mjs';
import {warningsHtml} from './workspace-warnings.mjs';
import {ask,SILENT} from './workspace-patience.mjs';
import {EXAMPLES_URL,SHAPES,words,setLanguage,entryOf,kindWords,statusWords,modelOf,segments,markers,colours,colouringsOf,
 rowAt,nearest,describe,arrivalTable,statusRows,notArrivedText,drawnText,drawnAtText,pathNote,timeText,language,firstOfReleases,quantity,
 releaseColour,statusColour} from './workspace-tracing.mjs';

const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=250, LONG_MS=15*60*1000,PLAY_MS=200;
const MARKER_PX={moving:9,stopped:11,escaped:12,ended:13};

/** Vertex colours are read as linear light, the page's colours are sRGB: the linear value of each byte, so that a path has
 * the colour of its key in the legend. */
const LINEAR=Float32Array.from({length:256},(_,i)=>new THREE.Color().setRGB(i/255,0,0,THREE.SRGBColorSpace).r);

/** Drawn after the translucent faces, which would tint them, and over them without mixing colours. */
const AFTER_FACES={transparent:true,blending:THREE.NoBlending};

/** A white marker of one shape on a transparent square; the point's colour multiplies it. */
function markerTexture(shape){
 const c=document.createElement('canvas');c.width=c.height=64;const g=c.getContext('2d');g.fillStyle=g.strokeStyle='#fff';
 if(shape==='moving'){g.beginPath();g.arc(32,32,28,0,2*Math.PI);g.fill();}
 else if(shape==='stopped')g.fillRect(8,8,48,48);
 else if(shape==='escaped'){g.beginPath();g.moveTo(32,4);g.lineTo(61,58);g.lineTo(3,58);g.closePath();g.fill();}
 else if(shape==='picked'){g.lineWidth=7;g.beginPath();g.arc(32,32,27,0,2*Math.PI);g.stroke();}
 else{g.lineWidth=16;g.beginPath();g.moveTo(8,8);g.lineTo(56,56);g.moveTo(56,8);g.lineTo(8,56);g.stroke();}
 return new THREE.CanvasTexture(c);
}

export class PathView extends View3D{
 constructor(canvas,options){
  super(canvas,options);
  this.lineMaterial=new THREE.LineBasicMaterial({vertexColors:true,...AFTER_FACES});
  this.markerMaterial=Object.fromEntries(SHAPES.map(s=>[s,new THREE.PointsMaterial({size:MARKER_PX[s],sizeAttenuation:false,map:markerTexture(s),alphaTest:0.5,vertexColors:true,...AFTER_FACES,depthTest:false})]));
  this.picked=new THREE.PointsMaterial({size:19,sizeAttenuation:false,map:markerTexture('picked'),alphaTest:0.5,color:0x1b2a3c,...AFTER_FACES,depthTest:false});
  this.parts=[];this.model=null;this.instant=0;this.pick=null;
 }
 select(){}
 rebuild(){}
 pickAt(px,py){return this.model?nearest(this.model,this.frame(),this.instant,px,py):null;}
 clear(){for(const o of this.parts){this.scene.remove(o);o.geometry.dispose();}this.parts=[];}
 /** Draw a model (modelOf); the camera is kept when `cam` is given. */
 show(model,cam=null){
  this.clear();this.model=model;this.view={half_extent_m:model.halfExtent};this.cam=cam??viewCamera(this.view,'iso');
  const centred=a=>{const out=new Float32Array(a.length);for(let i=0;i<a.length;i++)out[i]=a[i]-model.centre[i%3];return out;};
  const nodes=new THREE.BufferAttribute(centred(model.nodes),3);
  for(const [kind,colour,opacity] of [['boundary',0x8fa9c4,0.1],['interface',0x4f86c6,0.2]]){
   const index=[];for(const g of model.groups)if(g.kind===kind)for(let i=3*g.first;i<3*(g.first+g.count);i++)index.push(model.triangles[i]);
   if(!index.length)continue;
   const g=new THREE.BufferGeometry();g.setAttribute('position',nodes);g.setIndex(index);
   const mesh=new THREE.Mesh(g,new THREE.MeshBasicMaterial({color:colour,transparent:true,opacity,side:THREE.DoubleSide,forceSinglePass:true,depthWrite:false}));
   const edges=new THREE.LineSegments(new THREE.EdgesGeometry(g,35),new THREE.LineBasicMaterial({color:0x8a97a8}));
   this.parts.push(mesh,edges);
  }
  this.points=new THREE.BufferAttribute(centred(model.position),3);
  this.colour=new THREE.BufferAttribute(new Float32Array(model.position.length),3);
  const s=segments(model);this.upTo=s.upTo;
  const g=new THREE.BufferGeometry();g.setAttribute('position',this.points);g.setAttribute('color',this.colour);g.setIndex(new THREE.BufferAttribute(s.indices,1));
  this.lines=new THREE.LineSegments(g,this.lineMaterial);this.lines.frustumCulled=false;this.lines.renderOrder=2;this.parts.push(this.lines);
  this.marks={};
  for(const shape of SHAPES){
   const h=new THREE.BufferGeometry();h.setAttribute('position',this.points);h.setAttribute('color',this.colour);
   const o=new THREE.Points(h,this.markerMaterial[shape]);o.frustumCulled=false;o.renderOrder=3;this.marks[shape]=o;this.parts.push(o);
  }
  this.ring=new THREE.Points(new THREE.BufferGeometry().setAttribute('position',this.points),this.picked);this.ring.frustumCulled=false;this.ring.renderOrder=4;this.parts.push(this.ring);
  this.scene.add(...this.parts);this.pick=null;this.choose(0);
 }
 paint(by,boundary){
  const bytes=colours(this.model,by,boundary),out=this.colour.array;for(let i=0;i<bytes.length;i++)out[i]=LINEAR[bytes[i]];
  this.colour.needsUpdate=true;this.at(this.instant);
 }
 /** The paths up to output time k, and every particle's marker then. */
 at(k){if(this.model){this.choose(k);this.render();}}
 /** Without this a part of the scene would draw every stored point: it comes before any picture. */
 choose(k){
  this.instant=k;this.lines.geometry.setDrawRange(0,this.upTo[k]);
  const rows=markers(this.model,k);
  for(const shape of SHAPES){this.marks[shape].geometry.setIndex(rows[shape]);this.marks[shape].visible=rows[shape].length>0;}
  this.ring.visible=this.pick!==null;if(this.pick!==null)this.ring.geometry.setIndex([rowAt(this.model,this.pick,k)]);
 }
 /** Ring the path i (null: none). */
 mark(i){this.pick=i;this.at(this.instant);}
}

export function createTracingView(ctx){
 const $=ctx.$;
 let visible=false,doc=null,title='',examples=null,checked=null,refusal=null,record=null,model=null,runs=0,running=null,
  selection='document',by='status',highlight='',instant=0,picked=null,playing=null,surface=null,canvas=null,failed='';
 const say=(text,kind='')=>ctx.notice?.(text,kind);
 async function loadExamples(){
  if(examples)return examples;
  const reply=await fetch(EXAMPLES_URL,{credentials:'same-origin'});
  if(!reply.ok)throw new Error('The shipped examples could not be read.');
  examples=await reply.json();return examples;
 }
 async function check(){
  const asked=doc;refusal=checked=null;
  try{const answer=await ctx.request('/api/tracing/check',{doc:asked});if(asked!==doc)return;if(answer.ok)checked=answer;else refusal=answer;}
  catch(e){if(asked===doc)refusal={detail:e.message};}
  render();
 }
 // the page edits nothing; its run is in no file and goes with its document
 const work=unsavedWork({text:()=>doc?JSON.stringify(doc):null,records:()=>record?[record]:[],typed:()=>false,title:()=>title,say:text=>{say(text);render();}});
 function open(next,{asTitle=null}={}){
  entryOf(next);if(running){if(!running.cancelled)cancel();if(running.unanswered>=SILENT)running=null;}stop();
  doc=JSON.parse(JSON.stringify(next));title=asTitle||doc.name||words('app');record=model=picked=null;work.opened();runs=0;instant=0;highlight='';by='status';
  visible=true;ctx.onShow?.();selection='document';ctx.ui.page='Model';check();render();
 }
 /** The words that ask to wait while leaving the page or opening another document would end the run, or null. */
 const holds=()=>visible&&running&&!running.cancelled&&running.unanswered<SILENT?words('wait'):null;
 /** Cancel the run. Before the server has named it, the wish is kept and sent once it has. */
 async function cancel(){
  if(!running)return;running.cancelled=true;if(!running.id)return;
  try{await ctx.request(`/api/tracing/runs/${encodeURIComponent(running.id)}/cancel`,{});}catch(e){say(e.message,'error');}
 }
 async function run(){
  if(running||!doc)return;
  if(refusal){say(refusal.detail,'error');return;}
  const mine=running={id:null,cancelled:false,unanswered:0,started:Date.now()},asked=doc;stop();render();
  try{
   // the answers are taken however late they come; after 15 s without one the page may be left (workspace-patience.mjs)
   const patiently=(question,again=false)=>ask(question,mine,{again,here:()=>running===mine&&asked===doc,silent:()=>say(words('silent'),'error'),heard:()=>say('')});
   mine.id=(await patiently(()=>ctx.request('/api/tracing/run',{doc:asked}))).run;
   if(running!==mine)mine.cancelled=true;
   if(mine.cancelled&&running!==mine){ctx.request(`/api/tracing/runs/${encodeURIComponent(mine.id)}/cancel`,{}).catch(()=>{});return;}  
   if(mine.cancelled)await cancel();
   const url=`/api/tracing/runs/${encodeURIComponent(mine.id)}`;let status,long=false;
   for(;;){
    status=await patiently(()=>ctx.get(url),true);if(running!==mine)return;
    if(status.status!=='running')break;
    // a long run is only announced: it goes on at the server, so the page keeps following it and offers Cancel
    if(!long&&Date.now()-mine.started>LONG_MS){long=true;if(asked===doc)say(words('still_running',{minutes:LONG_MS/60000}));}
    await new Promise(r=>setTimeout(r,POLL_MS));
   }
   if(asked!==doc)return;                              // another document is open: this run's end is not its news
   if(status.status==='cancelled'){say(words('cancelled'));return;}
   if(status.status!=='done'){if(status.error?.path)refusal=status.error;throw new Error(status.error?.detail||'The run failed.');}
   const answer=await patiently(()=>ctx.get(url+'/record'));if(asked!==doc)return;
   model=modelOf(answer);model.first=firstOfReleases(doc);record=answer;runs++;picked=null;instant=model.times-1;highlight='';selection='run';
   if(!colouringsOf(model).includes(by))by='status';
   surface?.show(model);
   say(words('run_done',{n:runs,total:record.total,seconds:Number(status.seconds.toPrecision(3))}));
  }catch(e){if(asked===doc)say(e.message,'error');}
  finally{if(running===mine)running=null;render();}
 }
 async function openFile(file){
  const wait=holds();if(wait){say(wait);return;}
  try{const next=JSON.parse((await file.text()).replace(/^\uFEFF/,''));entryOf(next);if(!work.mayReplace())return;open(next,{asTitle:file.name});say(words('opened',{file:file.name}));}
  catch(e){say(e.message,'error');}
 }

 // -- time
 function stop(){if(playing!==null){clearInterval(playing);playing=null;showPlay();}}
 function showPlay(){const b=document.querySelector('[data-trace-play]');if(b)b.textContent=words(playing===null?'play':'pause');}
 function play(){
  if(playing!==null){stop();return;}
  if(instant>=model.times-1)setInstant(0);
  playing=setInterval(()=>{if(instant>=model.times-1){stop();return;}setInstant(instant+1);},PLAY_MS);showPlay();
 }
 function setInstant(k){
  instant=Math.min(model.times-1,Math.max(0,k));surface?.at(instant);
  const slider=document.querySelector('[data-trace-time]'),label=document.querySelector('[data-trace-time-label]');
  if(slider){slider.value=String(instant);slider.setAttribute('aria-valuetext',timeText(model,instant));}
  if(label)label.textContent=timeText(model,instant);
  nameCanvas();showPick();
 }
 const nameCanvas=()=>canvas?.setAttribute('aria-label',(model.rays?words('canvas_rays',{total:record.total}):words('canvas',{total:record.total,what:words(record.what),time:timeText(model,instant)}))+'. '+words('help'));
 function showPick(){const p=document.querySelector('[data-trace-pick]');if(p)p.innerHTML=(picked===null?[words('pick')]:describe(model,picked,instant)).map(t=>`<span>${esc(t)}</span>`).join(' ');}

 // -- parts of the page
 function toolbar(){
  return `<div class="mag-toolbar" data-trace-toolbar><label>${esc(words('open_example'))} <select data-trace-example><option value="">—</option>${(examples||[]).map((x,i)=>`<option value="${i}"${x.title===title?' selected':''}>${esc(x.title)}</option>`).join('')}</select></label>`+
   `<label>${esc(words('open_file'))} <input type="file" accept=".json,application/json" data-trace-file></label>`+
   `<button type="button" data-trace-run${running||!checked?' disabled':''}>${esc(words(running?'running':'run'))}</button>`+
   (running?`<button type="button" data-trace-cancel>${esc(words('cancel'))}</button>`:'')+`</div>`;
 }
 const swatch=(c,text,shape='')=>`<span class="trace-key"><span class="trace-swatch${shape?' trace-'+shape:''}" style="--c:rgb(${c.join(',')})" aria-hidden="true"></span>${esc(text)}</span>`;
 const GREY=[95,107,122],shape=s=>s==='completed'?'moving':s==='stopped'||s==='escaped'?s:'ended';
 /** The colours in use, then what is left to explain: the marker shapes, and the faces between regions. */
 function legend(){
  const reached=record.statuses.filter(s=>record.count_by_status[s]),moving=model.rays?'':swatch(GREY,words('legend_moving'),'moving');
  const shapes=by==='status'?reached.map(s=>swatch(statusColour(s),statusWords(s),shape(s))).join('')
   :colourKeys()+reached.filter(s=>s!=='completed').map(s=>swatch(GREY,statusWords(s),shape(s))).join('');
  return shapes+moving+(model.groups.some(g=>g.kind==='interface')?swatch([167,194,226],words('legend_between')):'');
 }
 function colourKeys(){
  if(by==='release')return record.release_names.map((n,i)=>swatch(releaseColour(i),n)).join('');
  if(by==='speed')return `<span class="trace-key">0 <span class="trace-gradient" aria-hidden="true"></span> ${esc(quantity(model.speedScale,'m/s'))}</span>`;
  return '';
 }
 function pictureHtml(){
  const t=arrivalTable(record),opts=colouringsOf(model);
  return warningsHtml(record.warnings,language())+
   `<p class="note" data-trace-drawn>${esc(drawnText(record))} ${esc(pathNote(record))}</p>`+
   `<div class="mag-menus"><label>${esc(words('colour_by'))} <select data-trace-by>${opts.map(o=>`<option value="${o}"${o===by?' selected':''}>${esc(words(o))}</option>`).join('')}</select></label>`+
   `<label>${esc(words('highlight'))} <select data-trace-highlight><option value="">${esc(words('all'))}</option>${record.boundary_names.map((n,i)=>`<option value="${i}"${String(i)===highlight?' selected':''}>${esc(n)}</option>`).join('')}</select></label>`+
   `<button type="button" data-trace-view="iso">${esc(words('iso'))}</button><button type="button" data-trace-view="fit">${esc(words('fit'))}</button></div>`+
   (model.rays?'':`<div class="trace-time"><button type="button" data-trace-play>${esc(words(playing===null?'play':'pause'))}</button><label>${esc(words('time'))} <input type="range" min="0" max="${model.times-1}" step="1" value="${instant}" aria-valuetext="${esc(timeText(model,instant))}" data-trace-time></label> <output data-trace-time-label>${esc(timeText(model,instant))}</output></div>`)+
   `<p class="note" data-trace-drawn-at aria-live="polite">${esc(drawnAt())}</p>`+
   `<div class="trace-stage" data-trace-stage></div>${failed?`<p role="alert">${esc(failed)}</p>`:''}<div class="trace-legend" data-trace-legend>${legend()}</div>`+
   `<p class="note trace-pick" data-trace-pick aria-live="polite"></p>`+
   `<h3>${esc(words('arrivals'))}</h3><div class="p2d-table"><table class="mag-values" data-trace-arrivals><thead><tr>${t.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${t.rows.map(r=>`<tr>${r.cells.map((c,j)=>j?`<td>${esc(c)}</td>`:`<th scope="row">${esc(c)}</th>`).join('')}</tr>`).join('')}</tbody></table></div>`+
   `<h3>${esc(words('statuses'))}</h3><table class="mag-values" data-trace-statuses>${statusRows(record).map(([a,b])=>`<tr><th scope="row">${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</table><p class="note" data-trace-not-arrived>${esc(notArrivedText(record))}</p>`;
 }
 /** The control that has the keyboard, by its data attribute: a drawing of the page replaces every control. */
 function focused(host){
  const el=document.activeElement;if(!host.contains(el))return null;
  const a=[...el.attributes].find(x=>x.name.startsWith('data-trace-'));return a?`[${a.name}="${a.value}"]`:null;
 }
 function graphics(host){
  const had=focused(host);
  host.innerHTML=`<div translate="no" data-trace-page>${toolbar()}${refusal?`<p class="m3-refused" role="alert" data-trace-refused>${esc(refusal.detail)}${refusal.path?` <code>${esc(refusal.path)}</code>`:''}${refusal.code?` <code>${esc(refusal.code)}</code>`:''}</p>`:''}${record?pictureHtml():`<p class="note">${esc(words('no_run'))}</p>`}</div>`;
  const on=(sel,type,fn)=>host.querySelector(sel)?.addEventListener(type,fn);
  on('[data-trace-example]','change',ev=>{const i=ev.target.value,wait=holds();if(wait){say(wait);render();return;}if(i!=='')if(work.mayReplace())open(examples[Number(i)].document,{asTitle:examples[Number(i)].title});else render();});
  on('[data-trace-file]','change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f);});
  on('[data-trace-run]','click',()=>run());on('[data-trace-cancel]','click',()=>cancel());
  const again=()=>{if(had)(host.querySelector(had+':not([disabled])')??host.querySelector(had==='[data-trace-cancel=""]'?'[data-trace-run]':'[data-trace-cancel]'))?.focus({preventScroll:true});};
  if(!record){again();return;}
  on('[data-trace-by]','change',ev=>{by=ev.target.value;repaint();});
  on('[data-trace-highlight]','change',ev=>{highlight=ev.target.value;repaint();});
  on('[data-trace-play]','click',()=>play());
  on('[data-trace-time]','input',ev=>{stop();setInstant(Number(ev.target.value));});
  host.querySelectorAll('[data-trace-view]').forEach(b=>b.onclick=()=>b.dataset.traceView==='fit'?surface?.fit():surface?.setView('iso'));
  place(host.querySelector('[data-trace-stage]'));showPick();again();
 }
 const drawnAt=()=>highlight===''?'':drawnAtText(record,model,Number(highlight));
 function repaint(){const at=document.querySelector('[data-trace-drawn-at]');if(at)at.textContent=drawnAt();surface?.paint(by,highlight===''?null:Number(highlight));const l=document.querySelector('[data-trace-legend]');if(l)l.innerHTML=legend();}
 /** One canvas for the page's life: it is moved into each new drawing, so the camera and the WebGL context stay. */
 function place(stage){
  try{
   if(!surface){
    canvas=document.createElement('canvas');canvas.className='trace-canvas';canvas.tabIndex=0;canvas.dataset.traceCanvas='';canvas.setAttribute('role','img');
    stage.append(canvas);surface=new PathView(canvas,{onPick:i=>{picked=i;surface.mark(i);showPick();}});surface.show(model);
   }else stage.append(canvas);
   surface.instant=instant;surface.pick=picked;surface.paint(by,highlight===''?null:Number(highlight));nameCanvas();
  }catch(e){if(!failed){failed=words('view_failed',{why:e.message});say(failed,'error');}}
 }
 function drawTree(){
  const host=$('tree');if(!doc){host.innerHTML='';return;}
  const rows=[['document',words('document'),words(refusal?'refused':checked?'checked':'running')],['run',words('run_node'),running?words('running'):record?words('paths_in',{total:record.total,seconds:Number(record.seconds.toPrecision(3))}):words('not_run')]];
  host.innerHTML=`<ul class="mag-tree p2d-tree" role="tree" translate="no" aria-label="${esc(words('app'))}">`+rows.map(([key,label,text])=>`<li role="treeitem" aria-selected="${key===selection}" tabindex="${key===selection?0:-1}" data-trace-select="${key}">${esc(label)}: <span class="tree-detail">${esc(text)}</span></li>`).join('')+'</ul>';
  const items=[...host.querySelectorAll('[data-trace-select]')];
  const choose=el=>{selection=el.dataset.traceSelect;drawTree();settings();$('tree').querySelector(`[data-trace-select="${selection}"]`)?.focus();};
  items.forEach((el,i)=>{el.onclick=()=>choose(el);el.onkeydown=ev=>{
   if(ev.key==='Enter'||ev.key===' '){ev.preventDefault();choose(el);return;}
   const next={ArrowDown:items[i+1],ArrowUp:items[i-1],Home:items[0],End:items.at(-1)}[ev.key];if(!next)return;
   ev.preventDefault();items.forEach(x=>{x.tabIndex=-1;});next.tabIndex=0;next.focus();};});
 }
 /** The settings panel: the document in words and as text, or the run's messages. Nothing in it can be edited. */
 function settings(){
  const host=$('inspector');if(!doc){host.innerHTML='';return;}
  const list=(selection==='run'&&record?record:checked)?.diagnostics??[];
  const messages=`<h3>${esc(words('messages'))}</h3>`+(list.length?`<ul class="trace-messages">${list.map(d=>`<li><strong>${esc(words(d.code.startsWith('W-')?'warning':'information'))}</strong> ${esc(d.message)} <code>${esc(d.path)}</code> <code>${esc(d.code)}</code></li>`).join('')}</ul>`:`<p class="note">${esc(words('no_messages'))}</p>`);
  const text=(selection==='run'&&record?record.summary.join('\n'):checked?.summary)??'';
  host.innerHTML=`<div translate="no"><h2>${esc(title)}</h2><p class="note">${esc(kindWords(entryOf(doc).type))}</p>`+(text?`<h3>${esc(words('summary'))}</h3><pre class="trace-text" tabindex="0">${esc(text)}</pre>`:'')+messages+
   (selection==='document'?`<details><summary>${esc(words('source'))}</summary><pre class="trace-text" tabindex="0">${esc(JSON.stringify(doc,null,2))}</pre></details>`:'')+'</div>';
 }
 function render(){if(visible)ctx.render();}
 function renderPage(){
  setLanguage(document.documentElement.lang==='ko'?'ko':'en');
  const page=ctx.ui.page,main=document.querySelector('main'),library=page==='Applications';
  main.dataset.page=page;main.classList.toggle('connecting',false);main.classList.toggle('choosing',library);
  $('view-title').textContent=library?'Model library':words('app');
  $('view-detail').textContent=library?'Choose a model':doc?`${kindWords(entryOf(doc).type)} · ${title}`:'';
  document.querySelectorAll('[data-view]').forEach(b=>{b.hidden=true;});
  for(const id of ['run-optical','run-heat','run-joule','run-model3d','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
  $('breadcrumb').textContent=words('app')+(doc?` / ${title}`:'');
  const note=document.querySelector('.workspace > .note');if(note)note.textContent=words('view_note');
  drawTree();settings();
  if(library){stop();ctx.applications($('canvas'));return;}
  if(!examples)loadExamples().then(()=>render(),e=>say(e.message,'error'));
  graphics($('canvas'));
 }
 $('cad-language')?.addEventListener('change',()=>render());
 return {
  kind:'tracing',active:()=>visible,open,run,cancel,holds,renderPage,
  async openExample(index=0){const list=await loadExamples();open(list[index].document,{asTitle:list[index].title});},
  show(){visible=true;ctx.onShow?.();ctx.ui.page='Model';ctx.render();},
  leave(){visible=false;stop();if(running)cancel();},
  document:()=>doc,record:()=>record,refusal:()=>refusal,mayReplace:()=>work.mayReplace(),
 };
}
