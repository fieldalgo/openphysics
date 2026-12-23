// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Stage 8 (the structural walk, item 9): the frame of a result drawn in the centre Graphics view. One header
// line names the run and the field, and says first when the result was computed on another shape of the model;
// Show model goes back to the model; a colour bar under it gives the range the colours span. The model tree and
// the ribbon stay as they are while a result is shown.
import {temperatureColor} from './workspace-model3d.mjs';
import {acceptedWarning,repairedAccepted} from './workspace-cad-accept.mjs';

const sig=v=>Number(Number(v).toPrecision(6));

/** What the header says first of a run that is not the current model's, {en, ko}, or null for a current one. */
export function staleResultText(status){
 if(!status||status.current)return null;
 if((status.differs??[]).includes('geometry'))return {en:'This result was computed on an earlier shape of the model. Its colours are drawn on that shape, not on the model in the tree.',
  ko:'이 결과는 모델의 이전 형상에서 계산했습니다. 색은 트리의 모델이 아니라 그 형상 위에 그립니다.'};
 return {en:'This result is of an earlier version of the model (same shape). Results lists what changed.',
  ko:'이 결과는 모델의 이전 판(같은 형상)의 것입니다. 무엇이 바뀌었는지는 결과에 나옵니다.'};
}

/**
 * The warnings the header of a result says before its title, [{kind, en, ko}], from the records the view draws
 * (one, or two for a comparison): `accepted`, a body imported although the kernel's strict check fails it (version 16
 * section 4.9), once per body. The slot also holds later warnings about how a result came about.
 */
export function resultWarnings(records){
 const seen=new Set(),bodies=[],repaired=new Set();
 for(const r of records??[]){
  for(const b of Array.isArray(r?.accepted_bodies)?r.accepted_bodies:[])if(!seen.has(b.body)){seen.add(b.body);bodies.push(b);}
  for(const b of repairedAccepted(r?.document))repaired.add(b);
 }
 const accepted=bodies.length?acceptedWarning({accepted_bodies:bodies},undefined,{repaired}):null;
 return accepted?[{kind:'accepted',...accepted}]:[];
}

/** The CSS gradient of the map from lo to hi, as Studio's other colour bars draw it. */
export function rampCss(lo,hi,color=temperatureColor){
 return 'linear-gradient(to right,'+[0,0.25,0.5,0.75,1].map(u=>lo+(hi-lo)*u)
  .map(t=>`rgb(${color(t,lo,hi).map(c=>Math.round(c*255)).join(',')})`).join(',')+')';
}

/**
 * The header of a result in the centre view: {stale, title, onModel, word, pick, records}. stale: staleResultText's
 * words or null; title: the run and the field, plain text; onModel: Show model. pick ({en, ko}) => text. records:
 * the run records drawn, whose warnings (resultWarnings) come first, each its own line, in #cad-result-warnings.
 */
export function resultHead({stale=null,title,onModel,word,pick,records=[]}){
 const head=document.createElement('div');head.id='cad-result-head';head.className='cad-result-head';
 const warnings=resultWarnings(records);
 if(warnings.length){
  const box=document.createElement('div');box.id='cad-result-warnings';box.setAttribute('role','note');
  for(const w of warnings){const p=document.createElement('p');p.className='cad-result-warning';p.dataset.kind=w.kind;p.textContent=pick(w);box.append(p);}
  head.append(box);
 }
 if(stale){const p=document.createElement('p');p.id='cad-result-stale';p.setAttribute('role','status');p.textContent=pick(stale);head.append(p);}
 const line=document.createElement('p');line.className='cad-result-title';
 const name=document.createElement('strong');name.id='cad-result-title';name.textContent=title;
 const back=document.createElement('button');back.type='button';back.id='cad-result-model';back.textContent=word('Show model','모델 보기');
 back.onclick=onModel;line.append(name,' ',back);head.append(line);
 return head;
}

/** A colour bar: {lo, hi, unit, title, word}; blue at lo, red at hi, six significant digits, or the ends as the
 * legend writes them (loText, hiText: a stress in MPa, for one). */
export function colourBar({lo,hi,unit,title,word,color=temperatureColor,loText=null,hiText=null}){
 const bar=document.createElement('div');bar.className='m3-colourbar';bar.id='cad-result-colourbar';bar.setAttribute('role','img');
 const a=loText??`${sig(lo)} ${unit}`,b=hiText??`${sig(hi)} ${unit}`;
 bar.setAttribute('aria-label',`${title} ${word('from','')} ${a} (${word('blue','파랑')}) ${word('to','~')} ${b} (${word('red','빨강')})`.replace(/ {2,}/g,' '));
 const span=(t,c)=>{const s=document.createElement('span');if(c)s.className=c;if(t!==null)s.textContent=t;return s;};
 const ramp=span(null,'m3-ramp');ramp.style.background=rampCss(lo,hi,color);       // CSSOM, not an inline style attribute (CSP)
 bar.append(span(title,'m3-cb-title'),span(a),ramp,span(b));
 bar.dataset.lo=String(lo);bar.dataset.hi=String(hi);bar.dataset.unit=unit;
 return bar;
}

/**
 * Draw a map of a run in the centre Graphics view, when this result holds it (workspace-cad-centre.mjs):
 * {kind, key, map, title, stale, word, render, viewers (the panel's kept viewers), surface (or null), legend
 * ({en, ko}), noSurface ({en, ko} said when there is nothing to draw), mapName, unit, classes {canvas, view,
 * legend}, aria, extra (elements under the legend), records (the run records drawn, for the header's warnings)}. The header's Show model releases the view and draws again.
 */
export async function drawCentreMap(o){
 const {ownsCentre,centreOwner,releaseCentre}=await import('./workspace-cad-centre.mjs');
 const {keptMapViewer,dropMapViewer}=await import('./workspace-cad-map-viewers.mjs');
 const {cadText}=await import('./workspace-cad-ko.mjs');
 const host=document.getElementById('canvas');
 if(!host||!ownsCentre(o.kind,o.key)||centreOwner().map!==o.map)return;
 const word=o.word,el=(tag,cls)=>{const n=document.createElement(tag);if(cls)n.className=cls;return n;};
 const head=resultHead({stale:o.stale??null,title:o.title,word,pick:t=>word(t.en,t.ko),records:o.records??[],onModel:()=>{releaseCentre(o.kind,o.key);o.render();}});
 const legend=el('p',o.classes.legend),view=el('div',o.classes.view);
 if(!o.surface){dropMapViewer(o.viewers,o.key);if(o.noSurface)cadText(legend,o.noSurface);host.replaceChildren(head,legend,...(o.extra??[]));return;}
 const {TemperatureView3D}=await import('./workspace-model3d-results.mjs');
 const {canvas,viewer}=await keptMapViewer(o.viewers,o.key,()=>{
  const canvas=document.createElement('canvas');canvas.tabIndex=0;canvas.className=o.classes.canvas;
  return {canvas,viewer:new TemperatureView3D(canvas,{})};});
 if(!ownsCentre(o.kind,o.key)||centreOwner().map!==o.map)return;      // another result took the view while loading
 canvas.setAttribute('aria-label',o.aria);view.replaceChildren(canvas);
 cadText(legend,o.legend);
 const lo=o.surface.temperature_min,hi=o.surface.temperature_max;
 host.replaceChildren(head,colourBar({lo:lo.value,hi:hi.value,unit:o.unit??hi.unit,title:o.mapName,word}),legend,...(o.extra??[]),view);
 viewer.load(o.surface);
}
