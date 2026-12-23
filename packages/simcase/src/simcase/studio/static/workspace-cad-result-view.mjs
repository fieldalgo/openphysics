// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Stage 8 (the structural walk, item 9): the frame of a result drawn in the centre Graphics view. One header
// line names the run and the field, and says first when the result was computed on another shape of the model;
// Show model goes back to the model; a colour bar under it gives the range the colours span. The model tree and
// the ribbon stay as they are while a result is shown.
import {temperatureColor} from './workspace-model3d.mjs';

const sig=v=>Number(Number(v).toPrecision(6));

/** What the header says first of a run that is not the current model's, {en, ko}, or null for a current one. */
export function staleResultText(status){
 if(!status||status.current)return null;
 if((status.differs??[]).includes('geometry'))return {en:'This result was computed on an earlier shape of the model. Its colours are drawn on that shape, not on the model in the tree.',
  ko:'이 결과는 모델의 이전 형상에서 계산했습니다. 색은 트리의 모델이 아니라 그 형상 위에 그립니다.'};
 return {en:'This result is of an earlier version of the model (same shape). Results lists what changed.',
  ko:'이 결과는 모델의 이전 판(같은 형상)의 것입니다. 무엇이 바뀌었는지는 결과에 나옵니다.'};
}

/** The CSS gradient of the map from lo to hi, as Studio's other colour bars draw it. */
export function rampCss(lo,hi,color=temperatureColor){
 return 'linear-gradient(to right,'+[0,0.25,0.5,0.75,1].map(u=>lo+(hi-lo)*u)
  .map(t=>`rgb(${color(t,lo,hi).map(c=>Math.round(c*255)).join(',')})`).join(',')+')';
}

/**
 * The header of a result in the centre view: {stale, title, onModel, word, pick}. stale: staleResultText's
 * words or null; title: the run and the field, plain text; onModel: Show model. pick ({en, ko}) => text.
 */
export function resultHead({stale=null,title,onModel,word,pick}){
 const head=document.createElement('div');head.id='cad-result-head';head.className='cad-result-head';
 if(stale){const p=document.createElement('p');p.id='cad-result-stale';p.setAttribute('role','status');p.textContent=pick(stale);head.append(p);}
 const line=document.createElement('p');line.className='cad-result-title';
 const name=document.createElement('strong');name.id='cad-result-title';name.textContent=title;
 const back=document.createElement('button');back.type='button';back.id='cad-result-model';back.textContent=word('Show model','모델 보기');
 back.onclick=onModel;line.append(name,' ',back);head.append(line);
 return head;
}

/** A colour bar: {lo, hi, unit, title, word}; blue at lo, red at hi, six significant digits. */
export function colourBar({lo,hi,unit,title,word,color=temperatureColor}){
 const bar=document.createElement('div');bar.className='m3-colourbar';bar.id='cad-result-colourbar';bar.setAttribute('role','img');
 bar.setAttribute('aria-label',`${title} ${word('from','')} ${sig(lo)} ${unit} (${word('blue','파랑')}) ${word('to','~')} ${sig(hi)} ${unit} (${word('red','빨강')})`.replace(/ {2,}/g,' '));
 const span=(t,c)=>{const s=document.createElement('span');if(c)s.className=c;if(t!==null)s.textContent=t;return s;};
 const ramp=span(null,'m3-ramp');ramp.style.background=rampCss(lo,hi,color);       // CSSOM, not an inline style attribute (CSP)
 bar.append(span(title,'m3-cb-title'),span(`${sig(lo)} ${unit}`),ramp,span(`${sig(hi)} ${unit}`));
 bar.dataset.lo=String(lo);bar.dataset.hi=String(hi);bar.dataset.unit=unit;
 return bar;
}
