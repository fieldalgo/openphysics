// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: its page in the workspace (the Model library's "2D physics" card). The page is a shell over the
// registered adapters (workspace-physics2d.mjs; the flow adapter first, then conjugate heat, porous media, semiconductors, electrochemistry and 2D contact): it opens a shipped example, a document or a
// session; edits values through the adapter's setters (refused in named words before the document changes; the
// check's refusal shown at the row its path names); runs (POST /api/physics2d/run, a child process that Cancel
// ends), then the run's record; draws the field map on its own canvas (zoom and pan, by pointer and keyboard), the
// arrows and streamlines of the record's vector field, the probe, the boundary table, the balance and the
// convergence history, the states and the curve and the record's warnings (each names the tree row of its path, which the tree marks); for a
// transient run, a time slider (the last instant first) shows the fields, arrows, rows and values at an instant and
// the history draws each boundary's series against time; labels every result out of date after an edit; saves and
// opens sessions.
import {cutLine,cutCsv,cutSvg,ORDER_WORDS,VERTEX_OF_P2} from './workspace-physics2d-cutline.mjs';
import {acceptanceKeeper} from './workspace-accepted.mjs';
import {compareRuns,differenceRecord,differenceCells,cutPair} from './workspace-physics2d-compare.mjs';
import {warningSentence} from './workspace-warnings.mjs';
import {applyAll,keepTyped,rowsTyped,markRows,notSavedWords,pendingForms,RESTORED} from './workspace-pending-edits.mjs';
import {drawPanel} from './workspace-keep-field.mjs';
import {unsavedWork,savedRefused} from './workspace-unsaved.mjs';
// the page lists the warnings itself: each links its tree row
import {addWords} from './workspace-cad-ko.mjs';
import {W,words,sig,registerAdapter,adapters,typesOf,adapterFor,entryOf,matches,staleLabel,canonicalJson,meshOf,fieldSpec,fieldModel,
 makeTransform,paintField,arrowsOf,streamline,probeText,boundaryTable,balanceText,valueRows,historyOf,historiesOf,colourOf,warningsOf,tablesOf,
 instantsOf,atInstant,instantText,axisAt,progressText,historyMarkAt,streamlineWords,keptText,stoppedLines,axisOf,deformationScale,outlineOf,profileOf,marksLegend,marksOf,isolinesOf,isolineSegments,isolineText,
 fieldsOf,fieldInGroup,curveModel,curveSvg,curveText,nearestPoint,
 ARROW_SPACING_PX} from './workspace-physics2d.mjs';
import {FLOW_ADAPTER} from './workspace-physics2d-flow.mjs';
import {CONJUGATE_ADAPTER} from './workspace-physics2d-conjugate.mjs';
import {POROUS_ADAPTER} from './workspace-physics2d-porous.mjs';
import {SEMICONDUCTOR_ADAPTER} from './workspace-physics2d-semiconductor.mjs';
import {ELECTROCHEM_ADAPTER} from './workspace-physics2d-electrochem.mjs';
import {CONTACT_ADAPTER} from './workspace-physics2d-contact.mjs';
import {ACOUSTICS_ADAPTER} from './workspace-physics2d-acoustics.mjs';
import {TOPOLOGY_ADAPTER,HOMOGENIZATION_ADAPTER} from './workspace-physics2d-solids.mjs';
import {ACTUATION_ADAPTER} from './workspace-physics2d-actuation.mjs';
import {SPECIES_ADAPTER} from './workspace-physics2d-species.mjs';
import {writePhysics2dSession,readPhysics2dSession,sessionFileName} from './workspace-physics2d-session.mjs';
import {newestThatFit} from './workspace-page-recovery.mjs';

registerAdapter(FLOW_ADAPTER);
registerAdapter(CONJUGATE_ADAPTER);
registerAdapter(POROUS_ADAPTER);
registerAdapter(SEMICONDUCTOR_ADAPTER);
registerAdapter(ELECTROCHEM_ADAPTER);
registerAdapter(CONTACT_ADAPTER);
registerAdapter(ACOUSTICS_ADAPTER);
registerAdapter(TOPOLOGY_ADAPTER);
registerAdapter(HOMOGENIZATION_ADAPTER);
registerAdapter(ACTUATION_ADAPTER);
registerAdapter(SPECIES_ADAPTER);
// the Korean page lists every problem type
const kindNames=words=>Object.fromEntries(Object.entries(words).filter(([k])=>k==='kind'||k.startsWith('kind_')));
for(const a of adapters())addWords(kindNames(a.words.en),kindNames(a.words.ko));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=200,SILENT_MS=1000,MAX_SILENT_POLLS=30,MAX_RECORDS=4,LONG_MS=15*60*1000;

const SERIES_COLOURS=['#2f5f9e','#b5452b','#3c7d3a','#7a4ea0','#a1761b','#2b7f86'];
/** A transient history: each series against time, a shared axis, a legend; the shown instant marked. `from` (S20, a
 * time): only the points at or after it; a logarithmic history (`log`) draws log10 of its values. */
/** One history under the map: its title and plot, or, when the adapter's collapsedHistory(history) says so (a
 * residual), a closed <details> with the title as its summary, kept open once the reader opens it (open: a Set of
 * titles). */
export function historyBlock(h,svg,adapter,open=new Set()){
 if(!adapter?.collapsedHistory?.(h))return `<p class="note" data-p2d-history-title>${esc(h.title)}</p>${svg}`;
 return `<details data-p2d-history-details="${esc(h.title)}"${open.has(h.title)?' open':''}><summary class="note" data-p2d-history-title>${esc(h.title)}</summary>${svg}</details>`;
}
export function seriesSvg(h,{width=360,height=170,at=null,from=null}={}){
 if(!h||!h.series?.length)return '';
 if(from!==null){const kept=h.series.map(s=>({...s,points:s.points.filter(p=>p[0]>=from)})).filter(s=>s.points.length);
  if(!kept.length)return '';h={...h,series:kept};}
 if(h.log)h={...h,series:h.series.map(s=>({...s,points:s.points.map(([t,v])=>[t,Math.log10(Math.max(Math.abs(v),1e-300))])})),unit:`log10 ${h.unit||'1'}`};
 const all=h.series.flatMap(s=>s.points),xs=all.map(p=>p[0]),ys=all.map(p=>p[1]);
 const x0=Math.min(...xs),x1=Math.max(...xs),lo=h.log?Math.min(...ys):Math.min(...ys,0),hi=h.log?Math.max(...ys):Math.max(...ys,0);
 const x=t=>40+(width-50)*(x1>x0?(t-x0)/(x1-x0):0.5),y=v=>10+(height-46)*(hi>lo?(hi-v)/(hi-lo):0.5);
 const label=`${h.title}: `+h.series.map(s=>`${s.name} from ${sig(s.points[0][1],3)} to ${sig(s.points.at(-1)[1],3)} ${h.unit}`).join('; ');
 return `<svg class="p2d-history" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(label)}">`+
  (h.log?'':`<line x1="40" x2="${width-10}" y1="${y(0).toFixed(1)}" y2="${y(0).toFixed(1)}" stroke="#c8ccd2"/>`)+
  h.series.map((s,i)=>`<polyline fill="none" stroke="${SERIES_COLOURS[i%SERIES_COLOURS.length]}" stroke-width="1.5" points="${s.points.map(([t,v])=>`${x(t).toFixed(1)},${y(v).toFixed(1)}`).join(' ')}"/>`).join('')+
  (at!==null?`<line data-p2d-history-at x1="${x(at).toFixed(1)}" x2="${x(at).toFixed(1)}" y1="10" y2="${height-36}" stroke="#111827" stroke-dasharray="3 2"/>`:'')+
  [hi,lo].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">${sig(v,3)}</text>`).join('')+
  `<text x="${width/2}" y="${height-24}" font-size="10" text-anchor="middle">${esc(`${h.x.title??'t'} (${h.x.unit}), ${sig(x0,3)} to ${sig(x1,3)}; ${h.unit}`)}</text>`+
  h.series.map((s,i)=>`<text x="${40+i*Math.floor((width-50)/Math.max(1,h.series.length))}" y="${height-6}" font-size="10" fill="${SERIES_COLOURS[i%SERIES_COLOURS.length]}">${esc(s.name)}</text>`).join('')+`</svg>`;
}

/** A node mark (S12) in SVG at (x, y): shapes, not only colours. */
export function markSvg(mark,x,y,r=3.5){
 const c='#111827',f=n=>n.toFixed(1);
 if(mark==='open')return `<circle data-p2d-mark="open" cx="${f(x)}" cy="${f(y)}" r="${r}" fill="#ffffff" stroke="${c}"/>`;
 if(mark==='contact')return `<circle data-p2d-mark="contact" cx="${f(x)}" cy="${f(y)}" r="${r}" fill="${c}"/>`;
 if(mark==='stick')return `<rect data-p2d-mark="stick" x="${f(x-r)}" y="${f(y-r)}" width="${2*r}" height="${2*r}" fill="${c}"/>`;
 if(mark==='slip')return `<polygon data-p2d-mark="slip" points="${f(x)},${f(y-r)} ${f(x+r)},${f(y+r)} ${f(x-r)},${f(y+r)}" fill="${c}"/>`;
 return `<path data-p2d-mark="unpaired" d="M${f(x-r)},${f(y-r)}L${f(x+r)},${f(y+r)}M${f(x-r)},${f(y+r)}L${f(x+r)},${f(y-r)}" stroke="#b5452b" stroke-width="1.5"/>`;
}
/** A pair's profile (S11): the contact pressure (and, with friction, the tangential traction, dashed) against the arc
 * length on the left axis, the gap on its own axis (right, dotted); one polyline per chain, never joined across a gap;
 * each node's mark on the pressure curve. */
export function profileSvg(pr,{width=360,height=190,units={pressure:'Pa',gap:'m'}}={}){
 const pts=pr.chains.flatMap(c=>c.points);if(!pts.length)return '';
 const s1=Math.max(...pts.map(p=>p.s),0),ps=pts.flatMap(p=>[p.pressure,...(p.traction!==undefined?[p.traction]:[])]);
 const lo=Math.min(0,...ps),hi=Math.max(...ps,0),g=pts.map(p=>p.gap),glo=Math.min(...g),ghi=Math.max(...g),bottom=height-40;
 const x=v=>44+(width-94)*(s1>0?v/s1:0.5),y=v=>10+(bottom-16)*(hi>lo?(hi-v)/(hi-lo):0.5),yg=v=>10+(bottom-16)*(ghi>glo?(ghi-v)/(ghi-glo):0.5);
 const line=(c,key,yy,style)=>`<polyline data-p2d-profile-${key} fill="none" ${style} points="${c.points.map(p=>`${x(p.s).toFixed(1)},${yy(p[key]).toFixed(1)}`).join(' ')}"/>`;
 const label=`${pr.name}: ${words('profile_max',{value:sig(pr.maxPressure),unit:units.pressure})}; ${words('profile_chains',{n:pr.chains.length})}`;
 return `<svg class="p2d-history p2d-profile" data-p2d-profile="${esc(pr.name)}" data-p2d-chains="${pr.chains.length}" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(label)}">`+
  pr.chains.map(c=>line(c,'pressure',y,'stroke="#2f5f9e" stroke-width="1.5"')+(pr.friction?line(c,'traction',y,'stroke="#3c7d3a" stroke-width="1.25" stroke-dasharray="4 2"'):'')+
   line(c,'gap',yg,'stroke="#6b7280" stroke-width="1" stroke-dasharray="1 2"')+c.points.map(p=>markSvg(p.mark,x(p.s),y(p.pressure))).join('')).join('')+
  [hi,lo].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">${sig(v,3)}</text>`).join('')+
  [ghi,glo].map(v=>`<text x="${width-48}" y="${(yg(v)+4).toFixed(1)}" font-size="10" fill="#6b7280">${sig(v,3)}</text>`).join('')+
  `<text x="${width/2}" y="${height-24}" font-size="10" text-anchor="middle">${esc(`${words('profile_axis',{s:sig(s1,3)})}; ${W.profile_pressure}${pr.friction?`, ${W.profile_traction} (${W.profile_dashed})`:''} (${units.pressure}); ${W.profile_gap} (${units.gap}, ${W.profile_right})`)}</text>`+
  `<text x="44" y="${height-6}" font-size="10" data-p2d-profile-max>${esc(words('profile_max',{value:sig(pr.maxPressure),unit:units.pressure}))}</text></svg>`;
}

/** The current–voltage history (ivOf): log10 |I| of the points above their rounding scale, the sign kept (a negative
 * current a hollow marker on a dashed line); the points at or below their scale grey at the bottom edge, at their
 * voltage, outside the range; the shown point marked. No curve when no point is above its scale. */
export function ivSvg(h,{width=360,height=180,at=null}={}){
 if(!h)return '';
 if(h.none)return `<p class="note" data-p2d-iv-none>${esc(W.iv_none)}</p>`+(h.zeros.length?`<p class="note" data-p2d-iv-legend>${esc(h.zeros.join(' · '))}</p>`:'');
 const xs=h.x.values,x0=Math.min(...xs),x1=Math.max(...xs),{lo,hi}=h.range,bottom=height-40;
 const x=v=>44+(width-54)*(x1>x0?(v-x0)/(x1-x0):0.5),y=v=>10+(bottom-16)*(hi>lo?(hi-v)/(hi-lo):0.5);
 const drawn=h.series.filter(s=>!s.zero);
 let body='';
 drawn.forEach((s,si)=>{const colour=SERIES_COLOURS[si%SERIES_COLOURS.length],above=s.points.filter(p=>!p.below&&Math.abs(p.current)>p.scale);
  for(let k=1;k<above.length;k++){const a=above[k-1],b=above[k],neg=a.current<0||b.current<0;
   body+=`<line x1="${x(a.x).toFixed(1)}" y1="${y(Math.log10(Math.abs(a.current))).toFixed(1)}" x2="${x(b.x).toFixed(1)}" y2="${y(Math.log10(Math.abs(b.current))).toFixed(1)}" stroke="${colour}" stroke-width="1.5"${neg?' stroke-dasharray="4 3" data-p2d-iv-dashed':''}/>`;}
  for(const p of s.points){const tip=`${s.name} at ${sig(p.x,4)}${h.x.unit?` ${h.x.unit}`:''}: I = ${sig(p.current)} ${h.unit} (rounding scale ${sig(p.scale,3)} ${h.unit})`;
   if(p.below||!(Math.abs(p.current)>p.scale))body+=`<circle cx="${x(p.x).toFixed(1)}" cy="${bottom}" r="3" fill="#9ca3af" data-p2d-iv-point="${esc(s.name)}:${p.i}" data-below="true"><title>${esc(tip)}</title></circle>`;
   else body+=`<circle cx="${x(p.x).toFixed(1)}" cy="${y(Math.log10(Math.abs(p.current))).toFixed(1)}" r="3" fill="${p.current<0?'#ffffff':colour}" stroke="${colour}" stroke-width="1.5" data-p2d-iv-point="${esc(s.name)}:${p.i}" data-below="false" data-negative="${p.current<0}"><title>${esc(tip)}</title></circle>`;}
 });
 const label=`${h.title}: `+drawn.map(s=>`${s.name} ${s.points.map(p=>p.below?'below rounding':sig(p.current,3)).join(', ')}`).join('; ');
 return `<svg class="p2d-history" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(label)}" data-p2d-iv>`+
  `<line x1="44" x2="${width-10}" y1="${bottom}" y2="${bottom}" stroke="#c8ccd2"/>`+body+
  (at!==null?`<line data-p2d-history-at x1="${x(at).toFixed(1)}" x2="${x(at).toFixed(1)}" y1="10" y2="${bottom}" stroke="#111827" stroke-dasharray="3 2"/>`:'')+
  [hi,lo].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">1e${sig(v,3)}</text>`).join('')+
  `<text x="${width/2}" y="${height-24}" font-size="10" text-anchor="middle">${esc(words('iv_axis',{x:`${h.x.label} ${sig(x0,3)} to ${sig(x1,3)}${h.x.unit?` ${h.x.unit}`:''}`,unit:h.unit}))}</text>`+
  drawn.map((s,i)=>`<text x="${44+i*Math.floor((width-54)/Math.max(1,drawn.length))}" y="${height-6}" font-size="10" fill="${SERIES_COLOURS[i%SERIES_COLOURS.length]}">${esc(s.name)}</text>`).join('')+`</svg>`+
  `<p class="note" data-p2d-iv-legend>${esc([W.iv_negative,W.iv_below,...h.zeros].join(' · '))}</p>`;
}

/** The one-third octave band values of a spectrum's series, one table each; '' without bands. */
export function bandTables(h){
 return (h?.series??[]).filter(s=>s.bands?.length).map(s=>`<h4>${esc(words('bands_title',{name:s.name}))}</h4><div class="p2d-table"><table class="mag-values" data-p2d-bands="${esc(s.name)}"><thead><tr><th scope="col">${esc(W.band)}</th><th scope="col">${esc(s.unit&&s.unit!=='1'?s.unit:W.value??'Value')}</th><th scope="col">${esc(W.band_note)}</th></tr></thead><tbody>${
  s.bands.map(b=>`<tr><th scope="row">${esc(String(b.nominal))}</th><td>${b.value===null?'—':esc(String(sig(b.value,4)))}</td><td>${esc(b.note)}</td></tr>`).join('')}</tbody></table></div>`).join('');
}

/** S18: a history over frequency, one small graph per series (each its own linear y axis and unit), a null a gap in
 * the line and a mark at the bottom; the shown frequency marked. */
export function spectrumSvg(h,{width=360,height=120,at=null}={}){
 if(!h||!h.series?.length)return '';
 const xs=h.x.values,lo=Math.min(...xs),hi=Math.max(...xs),fx=h.x.log?Math.log10:v=>v,x0=fx(lo),x1=fx(hi);
 const x=v=>44+(width-54)*(x1>x0?(fx(v)-x0)/(x1-x0):0.5);
 return h.series.map((s,si)=>{
  const ys=s.points.filter(p=>p[1]!==null).map(p=>p[1]),y0=ys.length?Math.min(...ys,0):0,y1=ys.length?Math.max(...ys,0):1,bottom=height-30;
  const y=v=>10+(bottom-16)*(y1>y0?(y1-v)/(y1-y0):0.5),colour=SERIES_COLOURS[si%SERIES_COLOURS.length];
  const runs=[];let run=[];for(const p of s.points){if(p[1]===null){if(run.length)runs.push(run);run=[];}else run.push(p);}if(run.length)runs.push(run);
  const unit=s.unit?` ${s.unit}`:'',gaps=s.points.filter(p=>p[1]===null);
  const label=`${s.name}: `+s.points.map(([f,v])=>`${sig(f,4)} ${h.x.unit} ${v===null?words('spectrum_gap',{x:sig(f,4),unit:h.x.unit}):`${sig(v,4)}${unit}`}`).join(', ');
  return `<svg class="p2d-history" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(label)}" data-p2d-spectrum="${esc(s.name)}">`+
   runs.map(r=>`<polyline fill="none" stroke="${colour}" stroke-width="1.5" points="${r.map(([f,v])=>`${x(f).toFixed(1)},${y(v).toFixed(1)}`).join(' ')}"/>`).join('')+
   (s.bands??[]).filter(b=>b.value!==null).map(b=>`<line x1="${x(Math.max(b.lower,lo)).toFixed(1)}" x2="${x(Math.min(b.upper,hi)).toFixed(1)}" y1="${y(b.value).toFixed(1)}" y2="${y(b.value).toFixed(1)}" stroke="#111827" stroke-width="2"${b.note?' stroke-dasharray="4 3"':''} data-p2d-band="${b.nominal}"><title>${esc(`${b.nominal} Hz: ${sig(b.value,4)}${unit}${b.note?` (${b.note})`:''}`)}</title></line>`).join('')+
   s.points.map(([f,v],i)=>v===null?`<circle cx="${x(f).toFixed(1)}" cy="${bottom}" r="3" fill="#9ca3af" data-p2d-spectrum-gap="${i}"><title>${esc(words('spectrum_gap',{x:sig(f,4),unit:h.x.unit}))}</title></circle>`:
    `<circle cx="${x(f).toFixed(1)}" cy="${y(v).toFixed(1)}" r="2.5" fill="${colour}" data-p2d-spectrum-point="${i}"><title>${esc(`${sig(f,4)} ${h.x.unit}: ${sig(v)}${unit}`)}</title></circle>`).join('')+
   (at!==null?`<line data-p2d-history-at x1="${x(at).toFixed(1)}" x2="${x(at).toFixed(1)}" y1="10" y2="${bottom}" stroke="#111827" stroke-dasharray="3 2"/>`:'')+
   [y1,y0].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">${sig(v,3)}</text>`).join('')+
   `<text x="${width/2}" y="${height-16}" font-size="10" text-anchor="middle">${esc(words('spectrum_axis',{label:h.x.label,unit:h.x.unit,lo:sig(lo,4),hi:sig(hi,4),log:h.x.log?W.spectrum_log:''}))}</text>`+
   `<text x="44" y="${height-3}" font-size="10" fill="${colour}">${esc(`${s.name}${s.unit?` (${s.unit})`:''}`)}</text>`+
   (gaps.length?`<text x="${width-10}" y="${height-3}" font-size="10" text-anchor="end" fill="#6b7280">${esc(gaps.map(([f])=>words('spectrum_gap',{x:sig(f,4),unit:h.x.unit})).join('; '))}</text>`:'')+`</svg>`;
 }).join('');
}

/** A log-axis line of the convergence history as SVG. */
export function historySvg(h,{width=320,height=150}={}){
 if(h?.series)return seriesSvg(h,{width,height});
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

export const choiceHolds=(needs,now)=>Object.entries(needs).every(([name,values])=>values.includes(now[name]??''));
/** Every form's `when` fields follow its selects, also when a choice typed before a redraw is put back. */
export function bindChoices(host){
 host.querySelectorAll('form').forEach(form=>{const groups=[...form.querySelectorAll('[data-p2d-when]')];if(!groups.length)return;
  const follow=()=>{const now=Object.fromEntries([...form.querySelectorAll('select')].map(s=>[s.name,s.value]));
   for(const g of groups){const on=choiceHolds(JSON.parse(g.dataset.p2dWhen),now);g.hidden=!on;g.disabled=!on;}};
  form.addEventListener('change',follow);form.addEventListener(RESTORED,follow);follow();});
}
/** The helpers an adapter's settingsOf writes its forms with ({esc, input, select, form, more, when, refusedAt, layout, refusal}); ``refusal(row)``
 * gives the refusal's words shown at a row, or null. Exported so that a test drives each adapter's real forms. */
export function settingsHelpers(refusal=()=>null){
 return {esc,
  // `hint`: a line beside the field (the values it can have)
  input:(name,label,value,extra='',hint='')=>`<label>${esc(label)} <input name="${esc(name)}" value="${esc(value??'')}" spellcheck="false" aria-label="${esc(label)}"${extra}>${hint?` <small class="p2d-hint">${esc(hint)}</small>`:''}</label>`,
  select:(name,label,options,value)=>`<label>${esc(label)} <select name="${esc(name)}" aria-label="${esc(label)}">${options.map(([v,t])=>`<option value="${esc(v)}"${v===value?' selected':''}>${esc(t)}</option>`).join('')}</select></label>`,
  form:(attr,legend,body)=>`<form ${attr}><fieldset><legend>${esc(legend)}</legend>${body}<button type="submit">Apply</button></fieldset></form>`,
  // optional fields behind one line, closed unless `open` (a value or a refusal is inside); its fields are part of the form either way
  more:(title,html,open=false)=>`<details class="p2d-more"${open?' open':''}><summary>${esc(title)}</summary>${typeof html==='function'?html():html}</details>`,
  // fields that belong to a choice of the same form: `needs` {select's name: [values]}, `now` {select's name: its value}. They are
  // hidden, and left out of the form's data, while the choice is another (bindChoices follows the selects)
  when:(needs,now,html)=>`<fieldset class="p2d-when" data-p2d-when="${esc(JSON.stringify(needs))}"${choiceHolds(needs,now)?'':' hidden disabled'}>${html()}</fieldset>`,
  refusedAt:row=>{const detail=refusal(row);return detail?`<p class="m3-refused p2d-refused" role="alert" data-p2d-refused="${esc(row)}">${esc(detail)}</p>`:'';}};
}

export function createPhysics2dView(ctx){
 const $=ctx.$;
 const typedRows=rowsTyped();   // the text typed on rows of the tree that are not shown (what is shown is what is used)
 // numbers: each kept record's run number, counted from the document's opening (the page keeps the last MAX_RECORDS)
 let numbers=[],runCount=0;
 const keeper=acceptanceKeeper(),written=()=>keeper.written(doc);      // doc has plain values; written() is what leaves the page
 let visible=false,doc=null,model=null,title='',examples=null,records=[],viewed=null,field=null,running=null,message='',refusal=null,checked=null,
  selection='type',probe='',showArrows=true,showMesh=null,clickMode='probe',seeds=[],lines=[],cutEnds=null,cutStart=null,replaced=null,compareNumber=null,showDifference=false,zoom=1,center=null,resize=null,instant=null,colourRange='all',historyFrom=null,hiddenIsolines=new Set(),openHistories=new Set(),group=0,point=null,
  asking=false,   // S9: the cost confirmation is showing
  leaving=Promise.resolve(),   // settles once the server has ended the run open() left behind; a new run waits for it (one run at a time)
  deform={whole:null,s:null},   // S10: the deformation scale the reader set, for the record it was set on
  openedText=null,checking=null,editFailures=0;   // the document as opened (an edit since asks before another opens); the latest check; refused edits
 const say=(text,kind='')=>{message=text;ctx.notice?.(text,kind);};
 const adapter=()=>doc?adapterFor(doc):adapters()[0];
 async function loadExamples(){
  if(examples)return examples;
  const lists=await Promise.all(adapters().map(async a=>{
   const reply=await fetch(a.examplesUrl,{credentials:'same-origin'});
   if(!reply.ok)throw new Error('The shipped examples could not be read.');
   return (await reply.json()).map(x=>({...x,adapter:a.id}));}));
  // an adapter that reads its unit menus from the server (menusUrl) gets them once, with the examples
  await Promise.all(adapters().filter(a=>a.menusUrl&&a.useMenus).map(async a=>{
   try{const reply=await fetch(a.menusUrl,{credentials:'same-origin'});if(reply.ok)a.useMenus((await reply.json()).quantities);}
   catch{/* no menus: the forms list no units, and the reader still answers each edit */}}));
  examples=lists.flat();return examples;
 }
 // what no file holds: the document's changes, its runs, and text typed and not applied (on the settings shown or a row left)
 const typedNow=()=>typedRows.typed.size>0||visible&&pendingForms($('inspector')).length>0;
 const work=unsavedWork({text:()=>doc?JSON.stringify(written()):null,records:()=>records,typed:typedNow,title:()=>title,say:text=>{say(text);render();}});
 /** What Save says; again when the check of the document, asked before it, comes back with a refusal. */
 let savedFile=null;
 const saySaved=(file,first='')=>{const said=(savedRefused(file,refusal)??words('saved',{file}))+first;savedFile={file,first,said};say(said);ctx.onSaved?.();return said;};
 const saveChecked=()=>{if(savedFile&&message===savedFile.said&&savedRefused(savedFile.file,refusal))saySaved(savedFile.file,savedFile.first);};
 function check(){checking=checkNow();return checking;}
 async function checkNow(){
  const asked=doc,within=model;refusal=null;
  try{const answer=await ctx.request('/api/physics2d/check',{doc:written()});if(asked!==doc||within!==model)return;checked=answer;
   if(!answer.ok)refusal={detail:answer.detail,path:keeper.shownPath(answer.path),code:answer.code};}
  catch(e){if(asked===doc&&within===model)refusal={detail:e.message};}
  saveChecked();render();
 }
 /** Asked before another model takes the place of this one when it was edited since it opened or holds runs: false keeps
  * it (as File › Open asks before a project replaces the tab's models). */
 function mayReplace(){
  // a model with nothing to lose is not kept; the one kept before goes too (only the model last replaced comes back)
  if(!doc||!work.any()){replaced=null;return true;}          // a session file has the document and its runs
  const edited=canonicalJson(doc)!==openedText,n=work.runs();
  // text typed and not applied counts too (what is shown is what is used): on the settings shown or on a row left
  const typed=typedNow();
  if(!edited&&!n&&!typed){replaced=null;return true;}
  const what=n?words(edited?'replace_runs_edits':'replace_runs',{n}):edited?W.replace_edits:W.replace_typed;
  if(globalThis.confirm(words('replace_model',{title,what}))){
   replaced={doc:JSON.parse(JSON.stringify(written())),openedText,title,records:records.slice(),numbers:numbers.slice(),runCount,work:work.keep()};return true;}
  say(words('replace_kept',{title}));render();return false;
 }
 /** A3: the model the last replace took away, with its document (still counted as edited, if it was) and its runs, none
  * of them counted as held by a file that did not hold them; it replaces the shown one, which is asked about and kept
  * in turn as any replace. */
 function bringBack(){
  const k=replaced;if(!k)return;
  if(!mayReplace())return;
  if(replaced===k)replaced=null;
  open(k.doc,{asTitle:k.title,runs:k.records});numbers=k.numbers.slice();runCount=k.runCount;openedText=k.openedText;work.restore(k.work);
  say(words('brought_back',{title:k.title}));render();
 }
 function open(next,{asTitle=null,runs=[],recovered=false}={}){
  // the same text again (its session saved and opened here) keeps the time or sweep index; another model does not
  const same=doc!==null&&JSON.stringify(next)===JSON.stringify(written());
  adapterFor(next);const left=leaveRun();resize?.disconnect();resize=null;typedRows.forget();asking=false;
  model={};message=left?W.run_left:'';doc=keeper.open(JSON.parse(JSON.stringify(next)));openedText=recovered?null:canonicalJson(doc);title=asTitle||doc.name||W.app;records=runs.slice();viewed=records.length?records.length-1:null;
  numbers=records.map((_,i)=>i+1);runCount=records.length;work.opened({recovered});
  // nothing of another document stays: its status text (a failure's words) and its time or sweep index
  field=null;probe='';seeds=[];lines=[];cutEnds=null;cutStart=null;compareNumber=null;showDifference=false;zoom=1;center=null;showMesh=null;point=null;visible=true;ctx.onShow?.();selection='type';checked=null;historyFrom=null;hiddenIsolines=new Set();openHistories=new Set();
  if(!same)instant=null;
  ctx.ui.page='Model';if(left)ctx.notice?.(message,'');check();render();
  return left;
 }
 function edit(fn,announce=''){
  // announce: words, or a function that gives them once fn has made the edit (what it removed)
  try{const next=keeper.edited(fn,doc);adapterFor(next);doc=next;message=[typeof announce==='function'?announce():announce,keeper.dropped()].filter(Boolean).join(' ');replaced=null;check();}   // an edit: the model replaced before stays gone
  catch(e){editFailures++;say(e.message,'error');render();}
 }
 const record=()=>viewed===null?null:records[viewed];
 /** The time or sweep slider: show instant k of the shown record. */
 function showInstant(k){instant=k;probe='';seeds=[];lines=[];render();}
 /** S10: the deformation scale of the shown run: the reader's, else the starting scale (5% of the domain's size). */
 const scaleOf=whole=>deform.whole===whole&&Number.isFinite(deform.s)?deform.s:deformationScale(whole);
 /** The shown record at the slider's instant (the last instant first); a record without time is itself. */
 const shownAt=rec=>{const n=instantsOf(rec);if(!n)return rec;if(instant===null||instant>=n)instant=n-1;return atInstant(rec,instant);};
 /** The tree rows the shown record's warnings name ({row: codes}), when that record was run on this document. */
 function warnedRows(){
  const rec=record(),out=new Map();
  if(!rec||!doc||!matches(rec,written()))return out;
  for(const w of warningsOf(rec)){if(w.path===null)continue;const row=adapter().rowOfPath(doc,w.path);out.set(row,out.has(row)?`${out.get(row)}, ${w.code}`:w.code);}
  return out;
 }
 /** S9: an adapter that sets confirmAboveSeconds asks before a run whose check estimates more; the others run as before. */
 const needsConfirm=()=>{const limit=adapter().confirmAboveSeconds;return Number.isFinite(limit)&&Number.isFinite(checked?.estimated_seconds)&&checked.estimated_seconds>limit;};
 /** S0: a job belongs to the document it was started from: `model` names the opened document, `doc` its values at the
  *  start. Another document opened: nothing of it is kept. The same one edited since: its record is kept (labelled out
  *  of date), and its refusal is told as the earlier text's and put at no row. */
 async function run({confirmed=false}={}){
  if(running)return say(W.running);
  if(!doc)return;
  // A2: text typed into the settings and not applied is applied first, as each form's Apply would; a refused one stops
  // the run with its words, its text kept in the field
  const {refused,applied}=applyTyped();
  if(refused){say(words('not_run_pending',{what:refused.label,detail:message}),'error');render();return;}
  if(applied.length){await checking;if(refusal){render();return say(refusal.detail,'error');}}
  if(refusal)return say(refusal.detail,'error');
  if(!confirmed&&needsConfirm()){asking=true;render();return;}
  asking=false;
  const job=running={model,doc,sent:written(),id:null,stop:false,since:Date.now()},before=leaving;let cancelled=false;job.left=new Promise(r=>{job.ended=r;});render();
  const elsewhere=()=>job.model!==model,lateSay=()=>{if(!running){say(W.run_elsewhere);render();}};
  try{
   await before;                                   // the server runs one at a time: the run left behind ends first
   if(job.stop){cancelled=true;return;}
   job.id=(await ctx.request('/api/physics2d/run',{doc:job.sent})).run;
   if(job.stop){                                   // cancelled, or left behind, before the server had named the run
    if(elsewhere())await stopOnServer(job).catch(()=>{});else await stopOnServer(job);
    job.ended();}
   const url=`/api/physics2d/runs/${encodeURIComponent(job.id)}`;let status,silent=0,told=false;
   for(;;){
    try{status=await ctx.get(url);silent=0;}
    catch(e){if(!(e instanceof TypeError))throw e;if(++silent>MAX_SILENT_POLLS)throw new Error(W.no_answer);}
    if(silent===0&&status.status!=='running')break;
    if(silent===0&&running===job&&!elsewhere()){job.progress=progressText(status);   // beside Cancel, without a redraw
     const line=globalThis.document?.querySelector?.('[data-p2d-progress]');if(line)line.textContent=job.progress;}
    if(!told&&Date.now()-job.since>LONG_MS){told=true;if(running===job){say(W.still_running);render();}}
    await new Promise(r=>setTimeout(r,silent?SILENT_MS:POLL_MS));
   }
   cancelled=status.status==='cancelled';
   if(cancelled)return;
   if(elsewhere()){lateSay();return;}
   if(status.status!=='done'){
    const e=status.error||{};
    if(doc!==job.doc)return say(words('run_refused_edited',{detail:e.detail||'The run failed.'}),'error');
    if(e.path!==undefined&&e.path!==null){refusal={detail:e.detail,path:keeper.shownPath(e.path),code:e.code,...(e.stopped?{stopped:e.stopped}:{}),...(e.unsettled?{unsettled:e.unsettled}:{})};
     selection=adapter().rowOfPath(doc,e.stopped?.contact?`${e.path}.${e.stopped.contact}`:e.path);}
    throw new Error(e.detail||'The run failed.');
   }
   const rec=await ctx.get(`${url}/record`);
   if(elsewhere()){lateSay();return;}
   records.push(rec);numbers.push(++runCount);if(records.length>MAX_RECORDS){records.shift();numbers.shift();}viewed=records.length-1;field=rec.default_field;probe='';seeds=[];lines=[];cutEnds=null;cutStart=null;instant=null;historyFrom=null;point=null;
   const warned=(rec.warnings??[]).filter(w=>!String(w.code).startsWith('I-')).length;      // a note (an I code: a default that was taken) is listed, not counted
   say((ownerOf(rec)?.runWords?.(rec,runCount,sig(status.seconds,3))??words(warned?'run_warned':'run_done',{n:runCount,seconds:sig(status.seconds,3),warnings:warned}))+(applied.length?' '+words('applied_first',{what:applied.join(', ')}):''));
  }catch(e){if(elsewhere())lateSay();else say(e.message,'error');}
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
  running=null;job.stop=true;leaving=job.left;
  if(job.id)stopOnServer(job).catch(()=>{}).then(job.ended);       // refused or unanswered: the next Run says that one is still running
  return true;
 }
 const download=(text,name)=>{const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/json'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);};
 /** What is shown is what is used: the text typed and not applied, on the settings shown and on the rows left, is
  * applied first (each form's own Apply); a refused value stops the action, on its row, with its words. */
 function applyTyped(){
  let seen=editFailures;
  return applyAll($('inspector'),typedRows,()=>{const f=editFailures!==seen;seen=editFailures;return f;},'form',row=>{selection=row;ctx.render();});
 }
 /** Save and Export write the document shown: its typed text applied first, or null: nothing is written. */
 function beforeWriting(){
  const {refused,applied}=applyTyped();
  if(refused){say(notSavedWords(refused.label,message),'error');render();return null;}
  return applied.length?' '+words('applied_first',{what:applied.join(', ')}):'';
 }
 /** What it said when the file was written, or null. */
 function saveSession(){
  const first=beforeWriting();if(first===null)return null;
  try{const text=writePhysics2dSession(written(),records),name=sessionFileName(title);download(text,name);
   work.saved();openedText=canonicalJson(doc);const said=saySaved(name,first);render();return said;}
  catch(e){say(e.message,'error');render();return null;}
 }
 async function openFile(file,asSession){
  try{
   const tree=JSON.parse(await file.text()),s=asSession?readPhysics2dSession(tree):{document:tree,runs:[]};
   if(!asSession)adapterFor(tree);
   if(!mayReplace())return;
   const left=open(s.document,{asTitle:file.name,runs:s.runs});
   say(words('opened',{file:file.name})+(left?`. ${W.run_left}`:''));
  }catch(e){say(e.message,'error');}
 }

 // -- settings, through the adapter
 const helpers={...settingsHelpers(row=>refusal&&adapter().rowOfPath(doc,refusal.path)===row?refusal.detail:null),
  refusal:()=>refusal,layout:()=>checked?.layout??null};   // what the check route says of the geometry (an adapter's own form)
 /** A sweep that stopped: its lines (stoppedLines), as a warning block under the refusal. */
 const stoppedHtml=st=>`<div class="p2d-warnings" role="alert" data-p2d-stopped><strong>${esc(W.stopped_title)}</strong>${stoppedLines(st).map(l=>`<p data-p2d-stopped-line>${esc(l)}</p>`).join('')}</div>`;
 function settings(){
  if(!doc)return `<p>${esc(W.card_description)}</p>`;
  const a=adapter(),{e}=entryOf(doc),parts=[`<h3>${esc(a.kindWords(e.type))}</h3>`];
  parts.push(a.settingsOf(doc,selection,helpers,record()));
  if(refusal&&!parts.join('').includes('data-p2d-refused'))parts.push(`<p class="m3-refused" role="alert" data-p2d-refused="">${esc(refusal.detail)}</p>`);
  if(refusal?.stopped)parts.push(stoppedHtml(refusal.stopped));
  if(refusal?.unsettled&&a.unsettledLines)parts.push(`<div class="p2d-warnings" role="alert" data-p2d-unsettled><strong>${esc(a.words?.en?.unsettled_title??'')}</strong>${a.unsettledLines(refusal.unsettled).map(l=>`<p data-p2d-unsettled-line>${esc(l)}</p>`).join('')}</div>`);
  for(const line of a.checkLines(checked))parts.push(`<p class="note" data-p2d-check-line>${esc(line)}</p>`);
  // a fast end only (adaptive steps: nothing bounds the slow end before the run) reads as "at least"
  if(checked?.ok&&checked.estimated_triangles)parts.push(`<p class="note" data-p2d-estimate>${esc(words(checked.estimated_seconds===undefined?'estimate_triangles':checked.estimate_basis==='fast_end'?'estimate_floor':'estimate',{triangles:checked.estimated_triangles,seconds:sig(checked.estimated_seconds,2)}))}</p>`);
  if(message)parts.push(`<p role="status" data-p2d-status>${esc(message)}</p>`);
  return parts.join('');
 }
 /** the model tree: role=tree, one tab stop, arrows, Home/End, Enter/Space (K2) */
 function drawTree(){
  const host=$('tree');
  if(!doc){host.innerHTML='';return;}
  const rows=adapter().treeRows(doc,refusal,record()),warned=warnedRows();
  if(!rows.some(([k])=>k===selection))selection=rows[0][0];
  host.innerHTML=`<ul class="mag-tree p2d-tree" role="tree" aria-label="${esc(W.app)}">`+rows.map(([key,label,text])=>
   `<li role="treeitem" aria-selected="${key===selection}" tabindex="${key===selection?0:-1}" data-p2d-select="${esc(key)}"${warned.has(key)?` class="p2d-warned" data-p2d-warned="${esc(warned.get(key))}"`:''}>${esc(label)} <span class="tree-detail">${esc(text)}</span>${warned.has(key)?` <span class="p2d-warn-mark" aria-label="${esc(W.warnings)}: ${esc(warned.get(key))}">⚠</span>`:''}</li>`).join('')+`</ul>`;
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
   (running?`<span class="note" data-p2d-progress aria-live="polite">${esc(running.progress??'')}</span>`:'')+
   `<button type="button" data-p2d-save${doc?'':' disabled'}>${esc(W.save_session)}</button></div>`;
 }
 /** The cut line: its end points (typed or two clicks), the chart of the shown field with its gaps and region
  * crossings, the orders of the fields read, and its CSV (workspace-physics2d-cutline.mjs). */
 function cutOf(rec){if(!cutEnds)return null;try{return cutLine(differenceShown(rec)??shownAt(rec),cutEnds[0],cutEnds[1]);}catch(e){return {error:e.message};}}
 function cutSection(rec){
  const c=rec.mesh.coordinates||['x','y'],v=k=>cutEnds?String(cutEnds[k>>1][k&1]):'',cut=cutOf(rec);
  let html=`<h3>${esc(W.cut_title)}</h3><form class="p2d-cut" data-p2d-cut><fieldset><legend>${esc(W.cut_title)}</legend>`+
   `<label>${esc(W.cut_from)} ${esc(c[0])} (m) <input name="x0" value="${esc(v(0))}" size="9" inputmode="decimal"></label> <label>${esc(c[1])} (m) <input name="y0" value="${esc(v(1))}" size="9" inputmode="decimal"></label> `+
   `<label>${esc(W.cut_to)} ${esc(c[0])} (m) <input name="x1" value="${esc(v(2))}" size="9" inputmode="decimal"></label> <label>${esc(c[1])} (m) <input name="y1" value="${esc(v(3))}" size="9" inputmode="decimal"></label> `+
   `<button type="submit">${esc(W.cut_draw)}</button> <button type="button" data-p2d-cut-clear${cutEnds?'':' disabled'}>${esc(W.cut_clear)}</button></fieldset></form>`+
   `<p class="note">${esc(W.cut_help)}</p>`;
  if(!cut)return html;
  if(cut.error)return html+`<p class="m3-refused" role="alert" data-p2d-cut-error>${esc(cut.error)}</p>`;
  if(!cut.rows.length)return html+`<p class="note" data-p2d-cut-none>${esc(W.cut_none)}</p>`;
  const none=(differenceShown(rec)??shownAt(rec)).fields.find(x=>x.name===field&&x.absent);
  if(none)return html+`<p class="note" role="status" data-p2d-cut-absent>${esc(none.absent_note??words('last_step_only',{field:none.title}))}</p>`;
  const f=cut.fields.find(x=>x.name===field)??cut.fields[0];
  html+=`<p class="note" data-p2d-cut-summary aria-live="polite">${esc(words('cut_summary',{n:cut.rows.length,length:sig(cut.length,4),gaps:cut.gaps.length,interfaces:cut.interfaces.length}))}</p>`+
   `<p class="note" data-p2d-cut-order>${esc(words('cut_order',{field:f.title,order:ORDER_WORDS[f.order]+(f.vertex_of?` (${VERTEX_OF_P2})`:'')}))}</p>`+cutSvg(cut,f.name)+
   (cut.interfaces.length?`<ul class="note" data-p2d-cut-crossings>${cut.interfaces.slice(0,20).map(i=>`<li>${esc(words('cut_crossing',{from:i.from,to:i.to,s:sig(i.s,6)}))}</li>`).join('')}</ul>`:'')+
   `<button type="button" data-p2d-cut-csv>${esc(W.cut_csv)}</button>`;
  return html;
 }
 /** The record of b − a while the map shows it: what the map, the probe and the cut line read; else null. A field
  * without a difference is empty in it, with the reason: run a's own values never stand under the difference's words. */
 function differenceShown(whole){
  const c=showDifference?comparison(whole):null,d=c?.ok&&c.mesh.same?differenceRecord(...c.records,c.names):null;
  return d?Object.assign(d,{minus:`${c.names[1]} minus ${c.names[0]}`}):null;
 }
 /** Two runs (workspace-physics2d-compare.mjs): the shown run (a) against another kept run (b) of this document. */
 function comparison(whole){
  const k=numbers.indexOf(compareNumber);if(compareNumber===null||k<0||records[k]===whole)return null;
  const n=numbers[viewed],names=[words('run_name',{n}),words('run_name',{n:compareNumber})];
  const c=compareRuns(whole,records[k],{instant:instant??0,names,stale:[!matches(whole,written()),!matches(records[k],written())]});
  c.names=names;c.whole=[whole,records[k]];return c;
 }
 function compareSection(whole){
  const others=numbers.filter((m,i)=>records[i]!==whole);if(!others.length)return '';
  let html=`<h3>${esc(W.compare_title)}</h3><label>${esc(W.compare_with)} <select data-p2d-compare><option value="">${esc(W.compare_off)}</option>${others.map(m=>`<option value="${m}"${m===compareNumber?' selected':''}>${esc(words('run_name',{n:m}))}</option>`).join('')}</select></label>`;
  const c=comparison(whole);if(!c)return html;
  const head=first=>`<thead><tr><th scope="col">${esc(first)}</th><th scope="col">a</th><th scope="col">b</th><th scope="col">${esc(W.compare_diff)}</th><th scope="col">${esc(W.compare_percent)}</th></tr></thead>`;
  // the bands' values: also where run b was not solved at the shown frequency
  const said=notes=>notes[0]===notes[1]?notes[0]??'':notes.map((n,i)=>n===null?words(i?'compare_only_a':'compare_only_b',{a:c.names[0],b:c.names[1]}):n&&`${'ab'[i]}: ${n}`).filter(Boolean).join('; ');
  const bands=(c.bands??[]).map(s=>`<h4>${esc(words('compare_bands',{name:s.name}))}</h4><div class="p2d-table"><table class="mag-values" data-p2d-compare-bands="${esc(s.name)}">${head(`${W.band}${s.unit&&s.unit!=='1'?` · ${s.unit}`:''}`)}<tbody>${s.rows.map(r=>`<tr><th scope="row">${esc(String(r.nominal))}</th>${differenceCells(r,4).map(v=>`<td>${esc(v)}</td>`).join('')}${said(r.notes)?`<td class="note">${esc(said(r.notes))}</td>`:''}</tr>`).join('')}</tbody></table></div>`).join('');
  if(!c.ok)return html+`<p class="note" role="status" data-p2d-compare-refused>${esc(c.reason)}</p>`+(bands?`<div class="p2d-compare">${bands}</div>`:'');
  const [wa,wb]=c.whole,at=instantsOf(wa)?words('compare_at',{a_at:instantText(wa,c.instant[0]),b_at:instantText(wb,c.instant[1])}):'';
  html+=`<div class="p2d-compare" data-p2d-compare-panel><p data-p2d-compare-head><strong>${esc(words('compare_head',{a:c.names[0],b:c.names[1],at}))}</strong></p>`;
  if(c.stale.length)html+=`<p class="p2d-stale" role="status" data-p2d-compare-stale>${esc(words('compare_stale',{runs:c.stale.join(', ')}))}</p>`;
  const none=showDifference?differenceShown(whole)?.fields.find(f=>f.name===field&&f.absent):null;      // the words follow what the map shows
  if(c.mesh.same)html+=`<label><input type="checkbox" data-p2d-compare-show${showDifference?' checked':''}> ${esc(W.compare_show)}</label>`+(showDifference?` <span class="note" data-p2d-compare-shown>${esc(none?words('compare_shown_none',{why:none.absent_note}):words('compare_shown',{a:c.names[0],b:c.names[1]}))}</span>`:'')+(c.fieldsLeft.length?`<p class="note" data-p2d-compare-left>${esc(words('compare_fields_left',{fields:c.fieldsLeft.map(f=>`${f.title} (${f.why})`).join('; ')}))}</p>`:'');
  else html+=`<p class="note" data-p2d-compare-mesh>${esc(words('compare_no_field',{why:c.mesh.why}))}</p>`;
  const note=r=>r.note==='only_a'?words('compare_only_a',{a:c.names[0]}):r.note==='only_b'?words('compare_only_b',{b:c.names[1]}):r.note==='units'?words('compare_units',{ua:r.unit,ub:r.unitB}):'';
  if(c.values.length)html+=`<h4>${esc(W.compare_values)}</h4><div class="p2d-table"><table class="mag-values" data-p2d-compare-values>${head('')}<tbody>${c.values.map(r=>`<tr data-p2d-compare-row="${esc(r.label)}"><th scope="row">${esc(r.label)}${r.unit?` (${esc(r.unit)})`:''}</th>${differenceCells(r).map(v=>`<td>${esc(v)}</td>`).join('')}${note(r)?`<td class="note">${esc(note(r))}</td>`:''}</tr>`).join('')}</tbody></table></div>`;
  html+=bands;
  const bt=c.boundaries;
  if(bt?.columns.length)html+=`<h4>${esc(W.compare_boundaries)}</h4>`+bt.columns.map(col=>`<div class="p2d-table"><table class="mag-values" data-p2d-compare-boundary="${esc(col.key)}">${head(`${col.title}${col.unit?` (${col.unit})`:''}`)}<tbody>${bt.rows.map(r=>`<tr data-p2d-compare-name="${esc(r.name)}"><th scope="row">${esc(r.name)}</th>${differenceCells(r.cells[col.key]).map(v=>`<td>${esc(v)}</td>`).join('')}${note(r)?`<td class="note">${esc(note(r))}</td>`:''}</tr>`).join('')}</tbody></table></div>`).join('')+
   (bt.notCompared.length?`<p class="note" data-p2d-compare-not>${esc(words('compare_not_compared',{keys:bt.notCompared.join(', ')}))}</p>`:'');
  html+=`<p class="note">${esc(words('compare_percent_note',{a:c.names[0]}))}</p>`;
  if(cutEnds){try{const pair=cutPair(c.records[0],c.records[1],cutEnds[0],cutEnds[1]),f=pair.a.fields.find(x=>x.name===field),left=c.fieldsLeft.find(x=>x.name===field);
   if(!f||!pair.b.fields.some(x=>x.name===f.name)||(left&&f.unit!==pair.b.fields.find(x=>x.name===f.name).unit))html+=`<p class="note" role="status" data-p2d-compare-cut-none>${esc(words('compare_cut_none',{field:left?.title??field,why:left?.why??''}))}</p>`;
   else html+=`<p class="note" data-p2d-compare-cut>${esc(words('compare_cut',{field:f.title,a:c.names[0],b:c.names[1]}))}</p>`+cutPairSvg(pair,f.name);}catch(e){html+=`<p class="m3-refused" role="alert">${esc(e.message)}</p>`;}}
  return html+'</div>';
 }
 /** Two cut lines of one field on one chart: run a solid, run b dashed, one range over both. */
 function cutPairSvg(pair,name){
  const one=cutSvg(pair.a,name),two=cutSvg(pair.b,name);
  // the two charts share an axis: drawn from both cuts' values, each its own polyline
  const vals=[pair.a,pair.b].flatMap(c=>c.rows.map(r=>r.values[name]).filter(v=>v!==null&&v===v));if(!vals.length)return one;
  let lo=Math.min(...vals),hi=Math.max(...vals);if(hi===lo){hi=lo+1;}
  const width=420,height=200,left=64,length=Math.max(pair.a.length,pair.b.length),x=s=>left+(width-left-12)*s/length,y=v=>height-30-(height-45)*(v-lo)/(hi-lo);
  const poly=(c,dash)=>{const out=[];let cur=[];for(const r of c.rows){const v=r.values[name];if(v===null||v!==v){if(cur.length)out.push(cur);cur=[];continue;}cur.push(`${x(r.s).toFixed(1)},${y(v).toFixed(1)}`);}if(cur.length)out.push(cur);
   return out.map(l=>`<polyline fill="none" stroke="${dash?'#b5452b':'#0969da'}" stroke-width="1.5"${dash?' stroke-dasharray="5 3"':''} points="${l.join(' ')}"/>`).join('');};
  void two;
  return `<svg class="p2d-history p2d-cutline" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(name)} along the cut line, two runs" data-p2d-compare-chart="${esc(name)}">`+poly(pair.a,false)+poly(pair.b,true)+
   `<text x="${left-4}" y="20" font-size="10" text-anchor="end">${sig(hi,3)}</text><text x="${left-4}" y="${height-30}" font-size="10" text-anchor="end">${sig(lo,3)}</text></svg>`;
 }
 function results(whole){
  const rec=shownAt(whole),n=numbers[viewed],ok=matches(rec,written()),count=instantsOf(whole),owner=ownerOf(rec);
  let html=`<p class="p2d-run-label${ok?owner?.resultsOf?' p2d-plain':'':' p2d-stale'}" role="status" data-p2d-stale="${ok?'false':'true'}">${esc(staleLabel(rec,written(),n))}</p>`;
  if(!field||!rec.fields.some(f=>f.name===field))field=rec.default_field;
  const spec=fieldSpec(rec,field);if(spec.group!==undefined)group=spec.group;
  html+=owner?.resultsOf?.(rec)??'';
  if(rec.curve)html+=curveHtml(rec,owner);
  html+=owner?.tablesOf?.(rec)??'';
  html+=`<div class="mag-menus p2d-menus">${rec.groups?.some(g=>g.available)?`<label>${esc(W.group)} <select data-p2d-group>${rec.groups.map((g,i)=>`<option value="${i}"${i===group?' selected':''}${g.available?'':' disabled'}>${esc(owner?.groupTitle?.(g)??g.title)}</option>`).join('')}</select></label>`:''}`+
   `<label>${esc(W.field)} <select data-p2d-field>${fieldsOf(rec,group).map(f=>`<option value="${esc(f.name)}"${f.name===field?' selected':''}>${esc(f.title)}${f.unit?` (${esc(f.unit)})`:''}</option>`).join('')}</select></label>`+
   (rec.vector?`<label><input type="checkbox" data-p2d-arrows${showArrows?' checked':''}> ${esc(W.arrows)}</label>`:'')+
   `<fieldset class="p2d-click"><legend>${esc(W.click_mode)}</legend><label><input type="radio" name="p2d-click" value="probe" data-p2d-click${clickMode==='probe'?' checked':''}> ${esc(W.click_probe)}</label>`+
    (rec.vector?` <label><input type="radio" name="p2d-click" value="seed" data-p2d-click${clickMode==='seed'?' checked':''}> ${esc(streamlineWords(adapter(),doc).seed)}</label>`:'')+
    ` <label><input type="radio" name="p2d-click" value="cut" data-p2d-click${clickMode==='cut'?' checked':''}> ${esc(W.cut_click)}</label></fieldset>`+
   (rec.vector?`<button type="button" data-p2d-clear${lines.length?'':' disabled'}>${esc(streamlineWords(adapter(),doc).clear)}</button>`:'')+
   (count?`<label class="p2d-time">${esc({sweep:W.sweep,path:W.load_step,frequency:W.frequency}[axisOf(whole)]??W.time)} <input type="range" min="0" max="${count-1}" step="1" value="${instant}" data-p2d-time aria-valuetext="${esc(instantText(whole,instant))}"></label> <span data-p2d-time-label aria-live="polite">${esc(instantText(whole,instant))}</span>`+(keptText(whole)?` <span class="note" data-p2d-kept>${esc(keptText(whole))}</span>`:'')+` <label>${esc(W.colour_range)} <select data-p2d-range><option value="all"${colourRange==='all'?' selected':''}>${esc(words({sweep:'range_all_points',path:'range_all_steps',frequency:'range_all_frequencies'}[axisOf(whole)]??'range_all',{n:count}))}</option><option value="instant"${colourRange==='instant'?' selected':''}>${esc({sweep:W.range_point,path:W.range_step,frequency:W.range_frequency}[axisOf(whole)]??W.range_instant)}</option></select></label>`:'')+
   (rec.deformation?`<label>${esc(W.deformation_scale)} <input type="number" min="0" step="any" value="${sig(scaleOf(whole),3)}" data-p2d-deform></label> <span data-p2d-deformed>${esc(words('deformed',{s:sig(scaleOf(whole),3)}))}</span>`:'')+
   (meshed(rec)?`<label><input type="checkbox" data-p2d-mesh${meshOn(rec)?' checked':''}> ${esc(W.mesh_lines)}</label>`:'')+
   `<button type="button" data-p2d-zoom="in" aria-label="${esc(W.zoom_in)}">+</button><button type="button" data-p2d-zoom="out" aria-label="${esc(W.zoom_out)}">−</button><button type="button" data-p2d-zoom="fit">${esc(W.zoom_reset)}</button></div>`+
   (spec.note?`<p class="note">${esc(spec.note)}</p>`:'')+(spec.interpolation==='p2'?`<p class="note" data-p2d-p2-note>${esc(W.p2_note)}</p>`:'')+
   `<div class="shell-stage p2d-stage"><canvas class="shell-canvas p2d-canvas" data-p2d-canvas tabindex="0" aria-describedby="p2d-view-help"></canvas><div class="shell-bar" data-p2d-bar></div></div>`+
   `<p class="note" data-p2d-flat hidden></p><p class="note" data-p2d-range-note hidden></p><p class="note" data-p2d-log-note hidden></p><p class="note" data-p2d-mask-note hidden></p><p class="note" data-p2d-absent-note hidden></p>`+
   isolinesOf(showDifference&&differenceShown(whole)?null:rec).map((s,i)=>`<p class="note" data-p2d-isoline="${esc(s.title)}"><label><input type="checkbox" data-p2d-isoline-show="${i}"${hiddenIsolines.has(s.title)?'':' checked'}> ${esc(isolineText(rec,s))}</label></p>`).join('')+   // S21
   `<p class="note" id="p2d-view-help">${esc(rec.vector?W.view_help:W.view_help_scalar)}</p><p class="note" data-p2d-probe aria-live="polite">${esc(probe||W.probe)}</p>`+cutSection(rec);
  for(const t of tablesOf(rec))html+=`<h3>${esc(t.title)}</h3><div class="p2d-table"><table class="mag-values" data-p2d-tensor><thead><tr>${t.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${t.rows.map(r=>`<tr>${r.map((v,i)=>i?`<td>${esc(v)}</td>`:`<th scope="row">${esc(v)}</th>`).join('')}</tr>`).join('')}</tbody></table></div><p class="note">${esc(t.note)}</p>`;
  const table=boundaryTable(rec);
  if(table)html+=`<h3>${esc(W.boundaries)}</h3><div class="p2d-table"><table class="mag-values" data-p2d-boundaries><thead><tr>${table.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${table.rows.map((r,k)=>`<tr data-p2d-row="${esc(r[0])}"${table.marks?.[k]?.length?` class="p2d-warned" data-p2d-row-warned="${esc(table.marks[k].join('; '))}"`:''}>${r.map((v,i)=>i?`<td>${esc(v)}</td>`:`<th scope="row">${esc(v)}</th>`).join('')}</tr>`).join('')}</tbody></table></div>`+(table.note?`<p class="note" data-p2d-force-note>${esc(table.note)}</p>`:'');
  const warnings=warningsOf(rec);
  if(warnings.length)html+=`<h3>${esc(W.warnings)}</h3><ul class="p2d-warnings" data-p2d-warnings>${warnings.map(w=>`<li data-p2d-warning="${esc(w.code)}"><strong>${esc(w.code)}</strong> ${esc(warningSentence(w))}${w.path===null?'':` <button type="button" class="link-button" data-p2d-warning-row="${esc(adapter().rowOfPath(doc,w.path))}">${esc(words('warning_at',{path:w.path}))}</button>`}</li>`).join('')}</ul>`;
  for(const p of rec.contact?.pairs??[]){const pr=profileOf(rec,p.name);
   html+=`<h3>${esc(words('contact_profile',{pair:p.name}))}</h3><p class="note">${esc(W.profile_note)}</p>${profileSvg(pr,{units:rec.contact.units})}<p class="note" data-p2d-marks="${esc(p.name)}">${esc(marksLegend(rec,p.name))}</p>`;}
  const balance=balanceText(rec);if(balance)html+=`<p data-p2d-balance><strong>${esc(W.balance)}:</strong> ${esc(balance)}</p>`;
  const h=historyOf(rec);if(h?.form==='spectrum')html+=`<h3>${esc(W.over_frequency)}</h3><p class="note">${esc(h.title)}</p>${spectrumSvg(h,{at:whole.frequency?.values[instant]??null})}${bandTables(h)}`;
  else if(h?.form==='iv')html+=`<h3>${esc(W.over_sweep)}</h3><p class="note">${esc(h.title)}</p>${ivSvg(h,{at:h.x.values[whole.sweep.points[instant].index]})}`;
  else if(h?.series){   // S20: every history against time, one under the other, from all instants or the shown one
   const from=historyFrom!==null&&count>1?axisAt(whole,historyFrom)?.value??null:null,at=axisAt(whole,instant)?.value??null;
   html+=`<h3>${esc(W.over_time)}</h3>`+(count>1?`<label>${esc(W.history_range)} <select data-p2d-history-range>`+
    `<option value="all"${from===null?' selected':''}>${esc(W.history_all)}</option><option value="from"${from!==null?' selected':''}>${esc(W.history_from)}</option></select></label>`+
    (from!==null?` <span class="note" data-p2d-history-from>${esc(words('history_from_note',{at:instantText(whole,historyFrom)}))}</span>`:''):'');
   for(const one of historiesOf(rec))html+=historyBlock(one,seriesSvg(one,one.x.at?{at:historyMarkAt(one,whole,instant),from:from===null?null:historyMarkAt(one,whole,historyFrom)}:{at,from}),adapter(),openHistories);
  }
  else if(h)html+=`<h3>${esc(W.history)}</h3><p class="note">${esc(h.title)}</p>${historySvg(h)}`;
  html+=`<h3>${esc(W.values)}</h3><table class="mag-values" data-p2d-values>${valueRows(rec).map(([a,b])=>`<tr><th>${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</table>`+(rec.values_note?`<p class="note" data-p2d-values-note>${esc(rec.values_note)}</p>`:'');
  return html+compareSection(whole);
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
  paintField(image,rec,name,tr,{range:colourRange});g.putImageData(image,0,0);
  if(meshed(rec)&&meshOn(rec)){
   g.strokeStyle='rgba(31,41,55,0.35)';g.lineWidth=0.5*dpr;g.beginPath();
   for(let t=0;t<mesh.nt;t++){for(let k=0;k<4;k++){const i=mesh.tri[3*t+k%3],p=tr.toScreen([mesh.xy[2*i],mesh.xy[2*i+1]]);if(k)g.lineTo(p[0],p[1]);else g.moveTo(p[0],p[1]);}}
   g.stroke();
  }
  const outline=outlineOf(rec,rec.deformation?scaleOf(record()):0);
  // S10: with a deformation the undeformed outline stays drawn, thin, under the outline at x + s·u
  g.strokeStyle=outline.deformed?'#9ca3af':'#1f2937';g.lineWidth=(outline.deformed?1:1.5)*dpr;g.beginPath();
  for(const [a0,b0] of outline.undeformed){const a=tr.toScreen(a0),b=tr.toScreen(b0);g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1]);}
  g.stroke();
  if(outline.deformed){g.strokeStyle='#1f2937';g.lineWidth=1.75*dpr;g.beginPath();
   for(const [a0,b0] of outline.deformed){const a=tr.toScreen(a0),b=tr.toScreen(b0);g.moveTo(a[0],a[1]);g.lineTo(b[0],b[1]);}
   g.stroke();g.fillStyle='#1f2937';g.font=`${12*dpr}px sans-serif`;g.fillText(words('deformed',{s:sig(scaleOf(record()),3)}),8*dpr,16*dpr);}
  if(rec.contact){const s=rec.deformation?scaleOf(record()):0,r=3.5*dpr,c='#111827';   // S12: each slave node's mark
   for(const m of marksOf(rec,s)){const [px,py]=tr.toScreen(m.at);g.beginPath();g.lineWidth=1*dpr;
    if(m.mark==='open'){g.arc(px,py,r,0,2*Math.PI);g.fillStyle='#ffffff';g.fill();g.strokeStyle=c;g.stroke();}
    else if(m.mark==='contact'){g.arc(px,py,r,0,2*Math.PI);g.fillStyle=c;g.fill();}
    else if(m.mark==='stick'){g.fillStyle=c;g.fillRect(px-r,py-r,2*r,2*r);}
    else if(m.mark==='slip'){g.moveTo(px,py-r);g.lineTo(px+r,py+r);g.lineTo(px-r,py+r);g.closePath();g.fillStyle=c;g.fill();}
    else{g.strokeStyle='#b5452b';g.lineWidth=1.5*dpr;g.moveTo(px-r,py-r);g.lineTo(px+r,py+r);g.moveTo(px-r,py+r);g.lineTo(px+r,py-r);g.stroke();}}}
  for(const spec of isolinesOf(rec)){if(hiddenIsolines.has(spec.title))continue;const {segments}=isolineSegments(rec,spec.field,spec.value);   // S21: white under black, over the field
   for(const [colour,width] of [['#fefefe',3.5],['#111827',1.5]]){g.strokeStyle=colour;g.lineWidth=width*dpr;g.beginPath();
    for(const [a,b] of segments){const p=tr.toScreen(a),q=tr.toScreen(b);g.moveTo(p[0],p[1]);g.lineTo(q[0],q[1]);}
    g.stroke();}}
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
  if(cutEnds||cutStart){const ends=cutEnds??[cutStart];   // the cut line: white under purple, its ends marked
   for(const [colour,width] of [['#fefefe',4],['#8250df',2]]){g.strokeStyle=colour;g.lineWidth=width*dpr;g.setLineDash(colour==='#8250df'?[6*dpr,4*dpr]:[]);g.beginPath();
    ends.forEach((e,k)=>{const p=tr.toScreen(e);if(k)g.lineTo(p[0],p[1]);else g.moveTo(p[0],p[1]);});g.stroke();}
   g.setLineDash([]);for(const e of ends){const p=tr.toScreen(e);g.fillStyle='#8250df';g.beginPath();g.arc(p[0],p[1],3.5*dpr,0,2*Math.PI);g.fill();}}
  return {tr,dpr};
 }
 function seed(rec,p){
  try{
   const line=streamline(rec,p);seeds.push(p);lines.push(line);
   probe=words('seed_stopped',{x:sig(p[0],4),y:sig(p[1],4),steps:line.steps,why:W[`why_${line.stopped}`]??line.stopped});
  }catch(e){say(e.message,'error');}
  render();
 }
 /** Another type of the same adapter changes the document; a type whose documents differ opens its first example (asked
  * first when it would replace an edited model or its runs: false when the reader keeps it). */
 function chooseType(type){
  if(doc&&adapter().types.includes(type)&&adapter().newType&&!adapter().opensExampleForType)return edit(x=>adapterFor(x).newType(x,type));
  // another adapter's type, or a type its adapter opens from an example: the first shipped example of that type
  // (an adapter's setters do not turn one problem into another)
  const a=adapters().find(x=>x.types.includes(type)),typeOf=x=>Object.values(x.document?.physics||{})[0]?.type;
  let i=(examples||[]).findIndex(x=>x.adapter===a?.id&&typeOf(x)===type);if(i<0)i=(examples||[]).findIndex(x=>x.adapter===a?.id);
  if(i<0){say(`No shipped example of ${type}.`,'error');render();return;}
  if(!mayReplace())return false;
  open(examples[i].document,{asTitle:examples[i].title});
 }
 function graphics(host){
  const rec=record();
  let html=toolbar();
  if(running)html+=`<p role="status" data-p2d-running>${esc(W.running)}</p>`;
  if(asking&&!running)html+=`<div class="p2d-confirm" role="alertdialog" aria-labelledby="p2d-confirm-text" data-p2d-confirm><p id="p2d-confirm-text">${esc(words('confirm_run',{seconds:sig(checked?.estimated_seconds??0,2)}))}</p>`+
   `<button type="button" data-p2d-confirm-run>${esc(W.confirm_yes)}</button> <button type="button" data-p2d-confirm-no>${esc(W.confirm_no)}</button></div>`;
  if(replaced&&doc)html+=`<p class="note" role="status" data-replace-note>${esc(words('replaced_note',{title:replaced.title}))} <button type="button" data-replace-back>${esc(words('replace_back',{title:replaced.title}))}</button></p>`;
  if(doc)html+=`<p class="note" data-p2d-scope>${esc(words('page_scope',{types:typesOf().join(', ')}))}</p>`;
  if(rec)html+=results(rec);else if(doc)html+=`<p class="note">${esc(W.no_run)}</p>`;
  host.innerHTML=html;
  host.querySelector('[data-p2d-type]')?.addEventListener('change',ev=>{if(chooseType(ev.target.value)===false)ev.target.value=entryOf(doc).e.type;});
  host.querySelector('[data-p2d-example]')?.addEventListener('change',ev=>{const i=ev.target.value;if(i==='')return;if(!mayReplace()){ev.target.value='';return;}open(examples[Number(i)].document,{asTitle:examples[Number(i)].title});});
  host.querySelector('[data-p2d-file]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,false);});
  host.querySelector('[data-p2d-session]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,true);});
  host.querySelector('[data-p2d-run]')?.addEventListener('click',()=>run());
  const decline=()=>{asking=false;say(W.confirm_declined);render();requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-run]')?.focus());};
  host.querySelector('[data-p2d-confirm-run]')?.addEventListener('click',()=>run({confirmed:true}));
  host.querySelector('[data-p2d-confirm-no]')?.addEventListener('click',decline);
  host.querySelector('[data-p2d-confirm]')?.addEventListener('keydown',ev=>{if(ev.key==='Escape'){ev.preventDefault();decline();}});
  if(asking)requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-confirm-run]')?.focus());
  host.querySelector('[data-p2d-cancel]')?.addEventListener('click',()=>cancel());
  host.querySelector('[data-replace-back]')?.addEventListener('click',()=>bringBack());
  host.querySelector('[data-p2d-save]')?.addEventListener('click',()=>saveSession());
  if(!rec)return;
  host.querySelector('[data-p2d-time]')?.addEventListener('input',ev=>{showInstant(Number(ev.target.value));
   requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-time]')?.focus());});
  host.querySelector('[data-p2d-field]')?.addEventListener('change',ev=>{field=ev.target.value;probe='';render();});
  host.querySelector('[data-p2d-compare]')?.addEventListener('change',ev=>{compareNumber=ev.target.value===''?null:Number(ev.target.value);if(compareNumber===null)showDifference=false;probe='';seeds=[];lines=[];render();
   requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-compare]')?.focus());});
  host.querySelector('[data-p2d-compare-show]')?.addEventListener('change',ev=>{showDifference=ev.target.checked;probe='';seeds=[];lines=[];render();   // the streamlines drawn were the other record's
   requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-compare-show]')?.focus());});
  host.querySelector('[data-p2d-deform]')?.addEventListener('change',ev=>{const s=Number(ev.target.value);
   if(Number.isFinite(s)&&s>=0){deform={whole:rec,s};render();}else{ev.target.value=String(sig(scaleOf(rec),3));}});
  host.querySelector('[data-p2d-range]')?.addEventListener('change',ev=>{colourRange=ev.target.value==='instant'?'instant':'all';render();});
  host.querySelector('[data-p2d-history-range]')?.addEventListener('change',ev=>{const whole=record(),k=instant??instantsOf(whole)-1;
   historyFrom=ev.target.value==='from'&&axisAt(whole,k)?k:null;render();});
  host.querySelector('[data-p2d-group]')?.addEventListener('change',ev=>{group=Number(ev.target.value);field=fieldInGroup(rec,field,group);probe='';render();});
  bindCurve(host,rec);
  host.querySelector('[data-p2d-arrows]')?.addEventListener('change',ev=>{showArrows=ev.target.checked;render();});
  host.querySelector('[data-p2d-mesh]')?.addEventListener('change',ev=>{showMesh=ev.target.checked;render();});
  host.querySelectorAll('[data-p2d-click]').forEach(r=>r.onchange=()=>{clickMode=r.value;});
  host.querySelector('[data-p2d-clear]')?.addEventListener('click',()=>{seeds=[];lines=[];render();});
  host.querySelector('[data-p2d-cut]')?.addEventListener('submit',ev=>{ev.preventDefault();const d=new FormData(ev.target),n=k=>Number(String(d.get(k)).trim());
   const p=['x0','y0','x1','y1'].map(n);if(p.some(x=>!Number.isFinite(x))||String(d.get('x0')).trim()===''){say(W.cut_help,'error');return;}
   cutEnds=[[p[0],p[1]],[p[2],p[3]]];cutStart=null;render();requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-cut-summary],[data-p2d-cut-none],[data-p2d-cut-error]')?.scrollIntoView?.({block:'nearest'}));});
  host.querySelector('[data-p2d-cut-clear]')?.addEventListener('click',()=>{cutEnds=null;cutStart=null;render();});
  host.querySelector('[data-p2d-cut-csv]')?.addEventListener('click',()=>{const cut=cutOf(rec);if(!cut||cut.error)return;
   const whole=rec,text=cutCsv(cut,shownAt(whole),{instant:[instantsOf(whole)?instantText(whole,instant):'',differenceShown(whole)?.minus??''].filter(Boolean).join(', ')});
   const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'text/csv'}));a.download=`${String(title||'physics2d').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'physics2d'}-cut-line.csv`;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);});
  host.querySelectorAll('[data-p2d-history-details]').forEach(d=>d.addEventListener('toggle',()=>{if(d.open)openHistories.add(d.dataset.p2dHistoryDetails);else openHistories.delete(d.dataset.p2dHistoryDetails);}));
  host.querySelectorAll('[data-p2d-isoline-show]').forEach(box=>box.addEventListener('change',()=>{const t=isolinesOf(rec)[Number(box.dataset.p2dIsolineShow)]?.title;
   if(t===undefined)return;if(box.checked)hiddenIsolines.delete(t);else hiddenIsolines.add(t);render();}));
  host.querySelectorAll('[data-p2d-warning-row]').forEach(b=>b.onclick=()=>{selection=b.dataset.p2dWarningRow;message='';render();
   requestAnimationFrame(()=>$('tree').querySelector(`[data-p2d-select="${CSS.escape(selection)}"]`)?.focus());});
  // b − a on the map when asked and the meshes are the same (the probe and the cut line read it too)
  const at=differenceShown(rec)??shownAt(rec),canvas=host.querySelector('[data-p2d-canvas]'),model=fieldModel(at,field,{range:colourRange});
  const unit=model.unit?` ${model.unit}`:'';   // a dimensionless field (a Peclet number) has no unit
  const end=v=>model.zero?`0${unit}`:Number.isFinite(v)?`${sig(v)}${unit}`:'—',top=end(model.max),bottom=end(model.min);   // a uniform field reads its value
  host.querySelector('[data-p2d-bar]').innerHTML=`<span data-p2d-bar-max>${esc(top)}</span><span class="shell-gradient${model.flat?' p2d-flat':''}" aria-hidden="true"></span><span data-p2d-bar-min>${esc(bottom)}</span>`;
  const rangeLine=host.querySelector('[data-p2d-range-note]');if(rangeLine){rangeLine.hidden=!model.rangeNote;rangeLine.textContent=model.rangeNote??'';}
  if(model.ramp==='density')host.querySelector('.shell-gradient').classList.add('p2d-density');
  if(model.labels){
   host.querySelector('[data-p2d-bar]').innerHTML=`<ul class="p2d-legend">${model.labels.map(l=>`<li><span aria-hidden="true"></span>${esc(l)}</li>`).join('')}</ul>`;
   host.querySelectorAll('.p2d-legend span').forEach((s,i)=>{s.style.background=`rgb(${colourOf(i,model.min,model.max).join(',')})`;});
  }
  const flatLine=host.querySelector('[data-p2d-flat]');if(flatLine){flatLine.hidden=!model.flat;flatLine.textContent=model.flatNote;}
  for(const [sel,text] of [['[data-p2d-log-note]',model.logNote],['[data-p2d-mask-note]',model.maskNote||model.noValueNote?`${model.maskNote||model.noValueNote} (grey)`:''],['[data-p2d-absent-note]',model.absentNote]]){const line=host.querySelector(sel);if(line){line.hidden=!text;line.textContent=text??'';}}
  canvas.setAttribute('aria-label',model.absent?model.absentNote:model.labels?`${model.title}: ${model.labels.join(', ')}`:model.flat?model.flatNote:`${model.title}${model.unit?` (${model.unit})`:''} from ${sig(model.min)} to ${sig(model.max)}${unit}`);
  const shown=field,redraw=()=>draw(canvas,at,shown);          // of the record on the page, whatever is opened next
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
   if(clickMode==='cut'){if(!cutStart){cutStart=p;cutEnds=null;probe=words('cut_first',{x:sig(p[0],4),y:sig(p[1],4)});}else{cutEnds=[cutStart,p];cutStart=null;probe='';}render();return;}
   if(clickMode==='seed'&&at.vector)seed(at,p);else{probe=probeText(at,shown,p);const line=host.querySelector('[data-p2d-probe]');if(line)line.textContent=probe;}});
  canvas.addEventListener('wheel',ev=>{ev.preventDefault();zoomBy(ev.deltaY>0?1/1.25:1.25,worldAt(ev));},{passive:false});
  canvas.addEventListener('keydown',ev=>{const k=ev.key,c=view.tr.center,step=0.1*Math.min(canvas.width,canvas.height)/view.tr.scale;
   if(k==='ArrowLeft')center=[c[0]-step,c[1]];else if(k==='ArrowRight')center=[c[0]+step,c[1]];else if(k==='ArrowUp')center=[c[0],c[1]+step];else if(k==='ArrowDown')center=[c[0],c[1]-step];
   else if(k==='+'||k==='='){ev.preventDefault();zoomBy(2);return;}else if(k==='-'){ev.preventDefault();zoomBy(0.5);return;}
   else if(k==='0'){zoom=1;center=null;}
   else if(k==='Enter'){ev.preventDefault();if(at.vector)seed(at,c);else{probe=probeText(at,shown,c);render();}return;}else return;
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
  const inspector=$('inspector');drawPanel(inspector,title,`${page}/${selection}`,()=>keepTyped(inspector,()=>{inspector.innerHTML=settings();if(doc){adapter().bindSettingsOf(inspector,edit);bindChoices(inspector);}},typedRows,selection),()=>render());
  markRows($('tree'),typedRows,'data-p2d-select');   // the rows left with text typed and not applied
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
  renderPage,run,cancel,mayReplace,
  selection:()=>selection,status:()=>message,edit,asking:()=>asking,instant:()=>instant,showInstant,
  /** whether the page holds what no file does (a reload asks), and the question before another document is opened;
   * documentSaved(file): a file with the document alone was written: what to say of a refusal in it, or null */
  unsaved:()=>work.any(),documentSaved:file=>{work.saved({runs:false});openedText=canonicalJson(doc);return savedRefused(file,refusal);},
  saveSession,beforeWriting,document:()=>doc&&written(),records:()=>records.slice(),runNumbers:()=>numbers.slice(),refusal:()=>refusal,checked:()=>checked,
  sessionText:()=>writePhysics2dSession(written(),records),
  title:()=>title,stamp:()=>JSON.stringify([written(),numbers]),
  keeps:()=>work.keeps(),recoveryText:limit=>newestThatFit(runs=>writePhysics2dSession(written(),runs),records,limit),
  streamlines:()=>lines.slice(),progress:()=>running?.progress??"",
  isolines:()=>{const rec=record();if(!rec)return [];const at=shownAt(rec);
   return isolinesOf(at).map(s=>{const {segments,length}=isolineSegments(at,s.field,s.value);return {title:s.title,shown:!hiddenIsolines.has(s.title),segments:segments.length,length,text:isolineText(at,s)};});},
 };
}
