// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Shells with large deflection: how a load path's record is drawn on the page of plates and shells. How the path ended comes first
// and stands beside every part; one slider sets the state of the curve's marker, the surface, the probe and the tables together
// (`show`), without drawing the page again. What it shows comes from workspace-shell-path.mjs.
import {W} from './workspace-shell.mjs';
import {componentWords,curveAxes,curveOf,curveScale,curveSvg,decodePath,ending,legendOf,materialAxis,notKeptText,pathFieldsOf,pathModel,
 pathNotes,pathProbe,pathRows,pathWords as P,startCurve,stateLine,stateRows,stateSupports,COMPONENTS_U} from './workspace-shell-path.mjs';
import {warningsHtml} from './workspace-warnings.mjs';

const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
/** What the page shows of a path: the last state, its displacement, the curve of `startCurve`. */
export const pathStart=record=>({k:decodePath(record).last,field:'displacement',component:'magnitude',fixed:true,curve:startCurve(record),hit:null});
const rowsHtml=rows=>rows.map(([a,b])=>`<tr><th>${esc(a)}</th><td>${esc(b)}</td></tr>`).join('');
const options=(list,chosen)=>list.map(([v,t])=>`<option value="${esc(v)}"${v===chosen?' selected':''}>${esc(t)}</option>`).join('');
const KEY={stable:'<line x1="1" y1="6" x2="25" y2="6" stroke="#0969da" stroke-width="2"/>',unstable:'<line x1="1" y1="6" x2="25" y2="6" stroke="#c62828" stroke-width="2" stroke-dasharray="7 4"/>',
 doubt:'<line x1="2" y1="6" x2="25" y2="6" stroke="#57606a" stroke-width="2.5" stroke-dasharray="1.5 6" stroke-linecap="round"/>',critical:'<line x1="6" y1="6" x2="20" y2="6" stroke="#8250df" stroke-opacity=".35" stroke-width="10" stroke-linecap="round"/>',
 peak:'<line x1="6" y1="6" x2="20" y2="6" stroke="#bf6a02" stroke-opacity=".35" stroke-width="10" stroke-linecap="round"/>',shown:'<circle cx="13" cy="6" r="4.5" fill="none" stroke="#1f2328" stroke-width="2"/>'};

export function pathHtml(record,ui){
 const p=decodePath(record),end=ending(record),specs=pathFieldsOf(record);
 const spec=specs.find(f=>f.name===ui.field)??specs[0];ui.field=spec.name;if(!spec.components.includes(ui.component))ui.component=spec.components[0];
 const cv=curveOf(record,ui.curve),beside=` <small data-shell-end-label>(${esc(end.label)})</small>`,notes=pathNotes(record);
 return `<p class="shell-path-end${end.complete?'':' stopped'}" data-shell-path-end="${esc(end.by??'complete')}">${esc(end.text)}</p>`+warningsHtml(record.warnings)+
  `<div class="shell-slider"><label>${esc(P('state'))} <input type="range" min="0" max="${p.last}" step="1" value="${ui.k}" data-shell-state aria-label="${esc(P('state'))}"${p.last?'':' disabled'}></label><output data-shell-state-line aria-live="polite"></output></div>`+
  `<div class="shell-path-panes"><section><h3>${esc(P('curve'))}${beside}</h3>`+
   `<div class="mag-menus shell-menus"><label>${esc(P('curve_component'))} <select data-shell-curve-component>${options(COMPONENTS_U.map(c=>[c,c]),ui.curve.component)}</select></label>`+
   `<label>${esc(P('curve_axis'))} <select data-shell-curve-axis>${options(curveAxes(record),ui.curve.axis)}</select></label><button type="button" data-shell-curve-pick${ui.hit?'':' disabled'}>${esc(P('curve_pick'))}</button></div>`+
   curveSvg(cv,`${P('curve')} (${end.label}): ${cv.yLabel}; ${cv.xLabel}`)+
   `<ul class="shell-legend">${legendOf(cv).map(([k,t])=>`<li data-legend="${k}"><svg width="26" height="12" aria-hidden="true">${KEY[k]}</svg>${esc(t)}</li>`).join('')}</ul>`+
   `<p class="note">${esc(P('curve_note'))} ${esc(P(`curve_vertex_${ui.curve.why}`))}${ui.curve.axis!=='lambda'&&cv.marks.some(m=>m.kind==='peak')?` ${esc(P('curve_peak'))}`:''}</p></section>`+
  `<section><h3>${esc(P('state'))} <span data-shell-view-state></span>${beside}</h3><div class="mag-menus shell-menus"><label>${esc(W.field)} <select data-shell-field>${options(specs.map(f=>[f.name,`${W[f.name]??f.name} (${f.unit})`]),ui.field)}</select></label>`+
   `<label>${esc(W.component)} <select data-shell-component>${options(spec.components.map(c=>[c,componentWords(c)]),ui.component)}</select></label>`+
   `<label><input type="checkbox" data-shell-fixed${ui.fixed?' checked':''}> ${esc(P('fix_range'))}</label>`+
   `<button type="button" data-shell-view="top">${esc(W.top)}</button><button type="button" data-shell-view="iso">${esc(W.iso)}</button></div>`+
   `<p class="note" data-shell-not-kept hidden></p>`+
   `<div class="shell-stage"><canvas class="shell-canvas" data-shell-canvas tabindex="0"></canvas><div class="shell-bar" data-shell-bar></div></div>`+
   `<p class="note" data-shell-probe aria-live="polite"></p>`+
   `<p class="note">${esc(P('true_scale'))} <span data-shell-range>${esc(P(ui.fixed?'range_path':'range_state'))}.</span>${record.values.imperfection?` ${esc(P('bent'))}`:''}${spec.where==='triangles'?` ${esc(p.axis?P('axis_note',{axis:materialAxis(record)}):P('principal_note'))}`:''}</p></section></div>`+
  `<div class="shell-path-tables"><section><h3>${esc(P('summary'))}${beside}</h3><table class="mag-values" data-shell-path-values>${rowsHtml(pathRows(record))}</table><p class="note" data-shell-stable-note>${esc(P('stable_note'))}</p>`+
   (notes.length?`<h4>${esc(P('notes'))}</h4><ul data-shell-notes>${notes.map(t=>`<li>${esc(t)}</li>`).join('')}</ul>`:'')+`</section>`+
  `<section><h3>${esc(P('state'))}${beside}</h3><table class="mag-values" data-shell-state-values></table><h3 data-shell-supports-title></h3><table class="mag-values" data-shell-supports></table></section></div>`;
}

/** Binds what `pathHtml` drew and shows its state; gives the view, or null where it cannot start. */
export function bindPath(host,record,ui,{View,say,redraw}){
 const at=name=>host.querySelector(`[data-shell-${name}]`),p=decodePath(record),cv=curveOf(record,ui.curve),scale=curveScale(cv),title=()=>W[ui.field]??ui.field,canvas=at('canvas');
 let view=null;
 const probe=()=>{at('probe').textContent=ui.hit?pathProbe(record,ui.k,ui.field,ui.component,ui.hit,title()):P('probe');};
 /** Everything that belongs to one state, set together: marker, words, tables, surface, colour bar, probe. */
 function show(k){
  ui.k=k;const model=pathModel(record,k,ui.field,ui.component,ui.fixed),line=stateLine(record,k),point=cv.points[k],slider=at('state');
  if(Number(slider.value)!==k)slider.value=String(k);
  slider.setAttribute('aria-valuetext',line);at('state-line').textContent=line;at('view-state').textContent=`${k}`;
  const marker=at('marker');marker.setAttribute('cx',scale.x(point.x).toFixed(2));marker.setAttribute('cy',scale.y(point.y).toFixed(2));marker.dataset.at=String(k);
  at('state-values').innerHTML=rowsHtml(stateRows(record,k));at('supports-title').textContent=P('supports',{k});at('supports').innerHTML=rowsHtml(stateSupports(record,k));
  const missing=at('not-kept');missing.hidden=model.values!==null;missing.textContent=model.values===null?notKeptText(record,k):'';
  at('bar').innerHTML=model.bar?`<span data-shell-bar-max>${esc(model.bar.max)}</span><span class="shell-gradient" aria-hidden="true"></span><span data-shell-bar-min>${esc(model.bar.min)}</span>`:'';
  canvas.setAttribute('aria-label',`${title()} (${componentWords(ui.component)}), ${line}${model.bar?`: ${model.bar.min} … ${model.bar.max}`:''}`);
  canvas.dataset.state=String(k);probe();
  if(view)view.update(model);
 }
 at('state').addEventListener('input',ev=>show(Number(ev.target.value)));
 host.querySelectorAll('[data-shell-curve] circle[data-state]').forEach(c=>c.addEventListener('click',()=>show(Number(c.dataset.state))));
 const again=(name,set)=>at(name)?.addEventListener('change',ev=>{set(ev.target);redraw();});
 again('field',t=>{ui.field=t.value;});again('component',t=>{ui.component=t.value;});again('fixed',t=>{ui.fixed=t.checked;});
 again('curve-component',t=>{ui.curve={...ui.curve,component:t.value};});again('curve-axis',t=>{ui.curve={...ui.curve,axis:t.value};});
 at('curve-pick').addEventListener('click',()=>{if(ui.hit){ui.curve={...ui.curve,vertex:ui.hit.vertex,why:'picked'};redraw();}});
 try{
  view=new View(canvas,hit=>{ui.hit=hit;at('curve-pick').disabled=!hit;probe();});
  view.load(pathModel(record,ui.k,ui.field,ui.component,ui.fixed));
  host.querySelectorAll('[data-shell-view]').forEach(b=>b.onclick=()=>view.setView(b.dataset.shellView));
 }catch(e){view=null;say(`The 3D view could not start (${e.message}); the curve, the tables and the states are unchanged.`,'error');}
 show(ui.k);
 return view;
}
