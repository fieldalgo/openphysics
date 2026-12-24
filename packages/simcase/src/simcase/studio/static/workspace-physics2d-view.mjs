// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: its page in the workspace (the Model library's "2D physics" card). The page is a shell over the
// registered adapters (workspace-physics2d.mjs; the flow adapter first, then conjugate heat, porous media, semiconductors, electrochemistry and 2D contact): it opens a shipped example, a document or a
// session; edits values through the adapter's setters (refused in named words before the document changes; the
// check's refusal shown at the row its path names); runs (POST /api/physics2d/run, a child process that Cancel
// ends), then the run's record; draws the field map on its own canvas (zoom and pan, by pointer and keyboard), the
// arrows and streamlines of the record's vector field, the probe, the boundary table, the balance and the
// convergence history and the record's warnings (each names the tree row of its path, which the tree marks; a warning
// that names an instant is also listed at that instant); for a
// transient run, a time slider (the last instant first) shows the fields, arrows, rows and values at an instant and
// the history draws each boundary's series against time; labels every result out of date after an edit; saves and
// opens sessions.
import {W,words,sig,registerAdapter,adapters,typesOf,adapterFor,entryOf,matches,staleLabel,meshOf,fieldSpec,fieldModel,
 makeTransform,paintField,arrowsOf,streamline,probeText,boundaryTable,balanceText,valueRows,historyOf,historiesOf,colourOf,warningsOf,warningsAt,heldModel,
 instantsOf,atInstant,instantText,axisAt,progressText,historyMarkAt,streamlineWords,keptText,stoppedLines,axisOf,deformationScale,outlineOf,profileOf,marksLegend,marksOf,isolinesOf,isolineSegments,isolineText,
 ARROW_SPACING_PX} from './workspace-physics2d.mjs';
import {FLOW_ADAPTER} from './workspace-physics2d-flow.mjs';
import {CONJUGATE_ADAPTER} from './workspace-physics2d-conjugate.mjs';
import {POROUS_ADAPTER} from './workspace-physics2d-porous.mjs';
import {SEMICONDUCTOR_ADAPTER} from './workspace-physics2d-semiconductor.mjs';
import {ELECTROCHEM_ADAPTER} from './workspace-physics2d-electrochem.mjs';
import {CONTACT_ADAPTER} from './workspace-physics2d-contact.mjs';
import {ACOUSTICS_ADAPTER} from './workspace-physics2d-acoustics.mjs';
import {SPECIES_ADAPTER} from './workspace-physics2d-species.mjs';
import {FRACTURE_ADAPTER} from './workspace-physics2d-fracture.mjs';
import {PHASE_CHANGE_ADAPTER} from './workspace-physics2d-phase-change.mjs';
import {writePhysics2dSession,readPhysics2dSession,sessionFileName} from './workspace-physics2d-session.mjs';

registerAdapter(FLOW_ADAPTER);
registerAdapter(CONJUGATE_ADAPTER);
registerAdapter(POROUS_ADAPTER);
registerAdapter(SEMICONDUCTOR_ADAPTER);
registerAdapter(ELECTROCHEM_ADAPTER);
registerAdapter(CONTACT_ADAPTER);
registerAdapter(ACOUSTICS_ADAPTER);
registerAdapter(SPECIES_ADAPTER);
registerAdapter(FRACTURE_ADAPTER);
registerAdapter(PHASE_CHANGE_ADAPTER);
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const POLL_MS=200,DEADLINE_MS=15*60*1000,MAX_RECORDS=4;

const SERIES_COLOURS=['#2f5f9e','#b5452b','#3c7d3a','#7a4ea0','#a1761b','#2b7f86'];
/** A transient history: each series against time, a shared axis, a legend; the shown instant marked. `from` (S20, a
 * time): only the points at or after it; a logarithmic history (`log`) draws log10 of its values. Its text alternative
 * (aria-label) gives each series' first and last value, and, with a mark, each series' value at the mark and where the
 * mark is. */
/** One history under the map: its title and plot, or, when the adapter's collapsedHistory(history) says so (a
 * residual), a closed <details> with the title as its summary, kept open once the reader opens it (open: a Set of
 * titles). */
/** A plot's values as a table (its text equivalent), in a closed <details> under it: a caption, the header row and the
 * rows, every number to four significant digits as the plot's own labels write them; and a "CSV of this graph" button
 * holding the same rows exactly (graphCsv). A header is a name, or {name, unit} (withUnit). */
export function plotTable(caption,head,rows){
 if(!rows.length)return '';
 const cell=v=>typeof v==='number'?sig(v,4):v===null||v===undefined?'—':String(v);
 const label=h=>typeof h==='string'?h:h.unit&&h.unit!=='1'?`${h.name} (${h.unit})`:h.name;
 return `<details class="p2d-plot-table" data-p2d-plot-table><summary>${esc(words('plot_table',{title:caption}))}</summary><div class="p2d-table">`+
  `<table class="mag-values"><caption>${esc(caption)}</caption><thead><tr>${head.map(x=>`<th scope="col">${esc(label(x))}</th>`).join('')}</tr></thead>`+
  `<tbody>${rows.map(row=>`<tr>${row.map((v,i)=>i?`<td>${esc(cell(v))}</td>`:`<th scope="row">${esc(cell(v))}</th>`).join('')}</tr>`).join('')}</tbody></table></div></details>`+
  `<p class="p2d-graph-csv"><button type="button" data-p2d-graph-csv="${esc(graphCsv(head,rows))}" data-p2d-graph-name="${esc(csvName(caption))}">${esc(W.csv_graph)}</button></p>`;
}
const withUnit=(name,unit)=>({name,unit});
/** A graph's rows as CSV (RFC 4180, LF): headers "name [unit]", each number as JavaScript's shortest round-trip text
 * (Python's float() reads it back to the same double; -0 stays -0, NaN and Infinity as such), an empty cell for none. */
export function graphCsv(head,rows){
 const quote=s=>/[",\n\r]/.test(s)?`"${s.replace(/"/g,'""')}"`:s;
 const title=h=>typeof h==='string'?h:h.unit&&h.unit!=='1'?`${h.name} [${h.unit}]`:h.name;
 const cell=v=>typeof v==='number'?(Object.is(v,-0)?'-0':String(v)):v===null||v===undefined?'':String(v);
 return [head.map(h=>quote(title(h))),...rows.map(r=>r.map(v=>quote(cell(v))))].map(r=>r.join(',')).join('\n')+'\n';
}
/** A file name for a graph's CSV: its title in lower case, letters and digits joined by dashes. */
export const csvName=title=>`${String(title).toLowerCase().normalize('NFKD').replace(/[^a-z0-9]+/g,'-').replace(/^-+|-+$/g,'').slice(0,60)||'graph'}.csv`;
export function historyBlock(h,svg,adapter,open=new Set()){
 if(!adapter?.collapsedHistory?.(h))return `<p class="note" data-p2d-history-title>${esc(h.title)}</p>${svg}`;
 return `<details data-p2d-history-details="${esc(h.title)}"${open.has(h.title)?' open':''}><summary class="note" data-p2d-history-title>${esc(h.title)}</summary>${svg}</details>`;
}
export function seriesSvg(h,{width=360,height=170,at=null,from=null}={}){
 if(!h||!h.series?.length)return '';
 if(from!==null){const kept=h.series.map(s=>({...s,points:s.points.filter(p=>p[0]>=from)})).filter(s=>s.points.length);
  if(!kept.length)return '';h={...h,series:kept};}
 const xs0=[...new Set(h.series.flatMap(s=>s.points.map(p=>p[0])))].sort((a,b)=>a-b);
 const table=plotTable(h.title,[withUnit(h.x.title??'t',h.x.unit),...h.series.map(s=>withUnit(s.name,h.unit))],
  xs0.map(x=>[x,...h.series.map(s=>s.points.find(p=>p[0]===x)?.[1]??null)]));
 if(h.log)h={...h,series:h.series.map(s=>({...s,points:s.points.map(([t,v])=>[t,Math.log10(Math.max(Math.abs(v),1e-300))])})),unit:`log10 ${h.unit||'1'}`};
 const all=h.series.flatMap(s=>s.points),xs=all.map(p=>p[0]),ys=all.map(p=>p[1]);
 const x0=Math.min(...xs),x1=Math.max(...xs),lo=h.log?Math.min(...ys):Math.min(...ys,0),hi=h.log?Math.max(...ys):Math.max(...ys,0);
 const x=t=>40+(width-50)*(x1>x0?(t-x0)/(x1-x0):0.5),y=v=>10+(height-46)*(hi>lo?(hi-v)/(hi-lo):0.5);
 const nearest=s=>s.points.reduce((a,p)=>Math.abs(p[0]-at)<Math.abs(a[0]-at)?p:a);
 const label=`${h.title}: `+h.series.map(s=>`${s.name} from ${sig(s.points[0][1],3)} to ${sig(s.points.at(-1)[1],3)} ${h.unit}`+
  (at!==null?`, ${words('history_at_mark',{value:sig(nearest(s)[1],3),unit:h.unit})}`:'')).join('; ')+
  (at!==null?`; ${words('history_mark',{x:h.x.title??'t',value:sig(at,4),unit:h.x.unit??''}).trim()}`:'');
 return `<svg class="p2d-history" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(label)}">`+
  (h.log?'':`<line x1="40" x2="${width-10}" y1="${y(0).toFixed(1)}" y2="${y(0).toFixed(1)}" stroke="#c8ccd2"/>`)+
  h.series.map((s,i)=>`<polyline fill="none" stroke="${SERIES_COLOURS[i%SERIES_COLOURS.length]}" stroke-width="1.5" points="${s.points.map(([t,v])=>`${x(t).toFixed(1)},${y(v).toFixed(1)}`).join(' ')}"/>`).join('')+
  (at!==null?`<line data-p2d-history-at x1="${x(at).toFixed(1)}" x2="${x(at).toFixed(1)}" y1="10" y2="${height-36}" stroke="#111827" stroke-dasharray="3 2"/>`:'')+
  [hi,lo].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">${sig(v,3)}</text>`).join('')+
  `<text x="${width/2}" y="${height-22}" font-size="12" text-anchor="middle">${esc(`${h.x.title??'t'} (${h.x.unit}), ${sig(x0,3)} to ${sig(x1,3)}; ${h.unit}`)}</text>`+
  h.series.map((s,i)=>`<text x="${40+i*Math.floor((width-50)/Math.max(1,h.series.length))}" y="${height-5}" font-size="12" fill="${SERIES_COLOURS[i%SERIES_COLOURS.length]}">${esc(s.name)}</text>`).join('')+`</svg>`+table;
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
  `<text x="44" y="${height-6}" font-size="10" data-p2d-profile-max>${esc(words('profile_max',{value:sig(pr.maxPressure),unit:units.pressure}))}</text></svg>`+
  plotTable(pr.name,[W.table_chain,withUnit('s',units.gap),withUnit(W.profile_pressure,units.pressure),...(pr.friction?[withUnit(W.profile_traction,units.pressure)]:[]),withUnit(W.profile_gap,units.gap),W.table_mark],
   pr.chains.flatMap((c,k)=>c.points.map(p=>[k+1,p.s,p.pressure,...(pr.friction?[p.traction??null]:[]),p.gap,W[`mark_${p.mark}`]??p.mark])));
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
  `<p class="note" data-p2d-iv-legend>${esc([W.iv_negative,W.iv_below,...h.zeros].join(' · '))}</p>`+
  plotTable(h.title,[withUnit(h.x.label,h.x.unit),...drawn.map(s=>withUnit(s.name,h.unit))],
   xs.map((xv,k)=>[xv,...drawn.map(s=>{const p=s.points[k];return !p?null:p.below||!(Math.abs(p.current)>p.scale)?W.below_rounding_short:p.current;})]));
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
   s.points.map(([f,v],i)=>v===null?`<circle cx="${x(f).toFixed(1)}" cy="${bottom}" r="3" fill="#9ca3af" data-p2d-spectrum-gap="${i}"><title>${esc(words('spectrum_gap',{x:sig(f,4),unit:h.x.unit}))}</title></circle>`:
    `<circle cx="${x(f).toFixed(1)}" cy="${y(v).toFixed(1)}" r="2.5" fill="${colour}" data-p2d-spectrum-point="${i}"><title>${esc(`${sig(f,4)} ${h.x.unit}: ${sig(v)}${unit}`)}</title></circle>`).join('')+
   (at!==null?`<line data-p2d-history-at x1="${x(at).toFixed(1)}" x2="${x(at).toFixed(1)}" y1="10" y2="${bottom}" stroke="#111827" stroke-dasharray="3 2"/>`:'')+
   [y1,y0].map(v=>`<text x="2" y="${(y(v)+4).toFixed(1)}" font-size="10">${sig(v,3)}</text>`).join('')+
   `<text x="${width/2}" y="${height-16}" font-size="10" text-anchor="middle">${esc(words('spectrum_axis',{label:h.x.label,unit:h.x.unit,lo:sig(lo,4),hi:sig(hi,4),log:h.x.log?W.spectrum_log:''}))}</text>`+
   `<text x="44" y="${height-3}" font-size="10" fill="${colour}">${esc(`${s.name}${s.unit?` (${s.unit})`:''}`)}</text>`+
   (gaps.length?`<text x="${width-10}" y="${height-3}" font-size="10" text-anchor="end" fill="#6b7280">${esc(gaps.map(([f])=>words('spectrum_gap',{x:sig(f,4),unit:h.x.unit})).join('; '))}</text>`:'')+`</svg>`;
 }).join('')+plotTable(h.title,[withUnit(h.x.label,h.x.unit),...h.series.map(s=>withUnit(s.name,s.unit))],xs.map((f,k)=>[f,...h.series.map(s=>s.points[k]?.[1]??null)]));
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
  `<text x="${width/2}" y="${height-4}" font-size="10" text-anchor="middle">step (1…${n})</text></svg>`+
  plotTable(h.title,[W.step,h.title],h.points.map(([i,v])=>[i,v]));
}

export const choiceHolds=(needs,now)=>Object.entries(needs).every(([name,values])=>values.includes(now[name]??''));
/** Every form's `when` fields follow its selects. */
export function bindChoices(host){
 host.querySelectorAll('form').forEach(form=>{const groups=[...form.querySelectorAll('[data-p2d-when]')];if(!groups.length)return;
  const follow=()=>{const now=Object.fromEntries([...form.querySelectorAll('select')].map(s=>[s.name,s.value]));
   for(const g of groups){const on=choiceHolds(JSON.parse(g.dataset.p2dWhen),now);g.hidden=!on;g.disabled=!on;}};
  form.addEventListener('change',follow);follow();});
}
/** The helpers an adapter's settingsOf writes its forms with ({esc, input, select, form, more, when, refusedAt, layout, refusal}); ``refusal(row)``
 * gives the refusal's words shown at a row, or null. Exported so that a test drives each adapter's real forms. */
/** Where focus is on the page, as {root, selector} that finds the same control once the page is drawn again (every
 * change redraws it), or null when focus is elsewhere. A control is found by its own data-* attribute (a radio by its
 * value too); one without, inside a form, by the form's data-* attribute and its name (Apply: the submit button). */
export function focusKey(el,roots=['canvas','inspector','tree']){
 const root=el?.closest?.(roots.map(id=>`#${id}`).join(','));if(!root)return null;
 const q=v=>JSON.stringify(String(v));
 const own=e=>{const a=[...e.attributes].find(x=>x.name.startsWith('data-'));return a?(a.value===''?`[${a.name}]`:`[${a.name}=${q(a.value)}]`):null;};
 const tag=el.tagName.toLowerCase(),mine=own(el);
 if(mine)return {root:root.id,selector:tag+mine+(el.type==='radio'?`[value=${q(el.value)}]`:'')};
 const form=el.closest('form'),formKey=form?own(form):null;if(!formKey)return null;
 if(tag==='button'&&el.type==='submit')return {root:root.id,selector:`form${formKey} button[type="submit"]`};
 return el.name?{root:root.id,selector:`form${formKey} [name=${q(el.name)}]`}:null;
}
//: while a run starts or ends Run and Cancel trade places: focus on the one that is gone moves to the other; the
//: confirmation's Run moves it to Cancel (the run has started), its Not now back to Run
const FOCUS_INSTEAD={'button[data-p2d-run]':'button[data-p2d-cancel]','button[data-p2d-cancel]':'button[data-p2d-run]',
 'button[data-p2d-confirm-run]':'button[data-p2d-cancel]','button[data-p2d-confirm-no]':'button[data-p2d-run]'};
/** Focus the control `key` names after a redraw (or its stand-in), when focus fell to the page. */
export function restoreFocus(key,doc=globalThis.document){
 if(!key)return;const active=doc.activeElement;if(active&&active!==doc.body&&active.isConnected)return;
 const root=doc.getElementById(key.root);if(!root)return;
 const usable=e=>e&&!e.disabled&&!e.hidden;
 let el=root.querySelector(key.selector);if(!usable(el)&&FOCUS_INSTEAD[key.selector])el=root.querySelector(FOCUS_INSTEAD[key.selector]);
 if(usable(el))el.focus({preventScroll:true});
}
// a refused edit of a settings form: the form is drawn again as the reader left it, the refused fields marked invalid
// and described by the refusal's words beside them (refusedEditOf when the setter throws, showRefusedEdit after each redraw)
export const EDIT_REFUSAL_ID='p2d-edit-refusal';
const namedControls=form=>[...form.querySelectorAll('input,select,textarea')].filter(c=>c.name&&!['submit','button','reset','file'].includes(c.type));
const isCheck=c=>c.type==='checkbox'||c.type==='radio';
/** What a form held when its edit was refused: {key, detail, values, focus, announced}; null for a form focusKey cannot find again. */
export function refusedEditOf(form,detail,active=null){
 const key=focusKey(form);if(!key)return null;
 const controls=namedControls(form);
 return {key,detail:String(detail),values:controls.map(c=>({name:c.name,value:c.value,checked:!!c.checked})),focus:controls.indexOf(active),announced:false};
}
/** Put a refused edit back into its redrawn form under `root`: the typed values, aria-invalid on the fields that differ
 * from the document (else the field that had focus), and the refusal at the first of them, which aria-describedby names.
 * The words are role=alert on the first drawing only (a later redraw does not announce them again). Returns
 * {form, invalid, message}, or null when that form is not drawn (another row is selected). */
export function showRefusedEdit(root,refused,doc=globalThis.document){
 if(!refused)return null;
 const form=root.querySelector(refused.key.selector);if(!form)return null;
 const controls=namedControls(form);
 if(controls.length!==refused.values.length||controls.some((c,i)=>c.name!==refused.values[i].name))return null;
 const changed=controls.filter((c,i)=>{const was=refused.values[i];
  if(isCheck(c)?c.checked===was.checked:c.value===was.value)return false;
  if(isCheck(c))c.checked=was.checked;else c.value=was.value;return true;});
 const invalid=changed.length?changed:[controls[refused.focus]??controls.find(c=>c.tagName==='INPUT'&&!isCheck(c))??controls[0]].filter(Boolean);
 if(!invalid.length)return null;
 const message=doc.createElement('p');
 message.className='m3-refused p2d-refused';message.id=EDIT_REFUSAL_ID;
 message.setAttribute('data-p2d-edit-refused','');message.setAttribute('data-p2d-status','');
 if(!refused.announced){message.setAttribute('role','alert');refused.announced=true;}
 message.textContent=refused.detail;
 (invalid[0].closest('label')??invalid[0]).after(message);
 for(const c of invalid){c.setAttribute('aria-invalid','true');
  const by=(c.getAttribute('aria-describedby')??'').split(/\s+/).filter(t=>t&&t!==EDIT_REFUSAL_ID);
  c.setAttribute('aria-describedby',[...by,EDIT_REFUSAL_ID].join(' '));}
 return {form,invalid,message};
}
/** The map's name for a screen reader (its aria-label), from its colour model (fieldModel, heldModel): the field and
 * its range with the unit once; with a colour range choice (a run with instants) the range note, which says over which
 * instants (or at this one, or held from which) and gives the range; then what is drawn grey (a mask, no value, the
 * solver's start) and a log scale. No range (no value at this instant) reads as the range note alone, after the field. */
export function mapLabel(m){
 const unit=m.unit&&m.unit!=='1'?` ${m.unit}`:'',parts=[];
 if(m.absent)parts.push(`${words('map_label',{title:m.title})}: ${m.absentNote}`);
 else if(m.flat&&m.flatNote)parts.push(`${words('map_label',{title:m.title})}: ${m.flatNote}`);
 else if(m.rangeNote&&m.range!=='fixed')parts.push(`${words('map_label',{title:m.title})}: ${m.rangeNote}`);
 else if(m.none)parts.push(words('map_label',{title:m.title}));
 else parts.push(words('map_range',{title:m.title,min:sig(m.min),max:sig(m.max),unit}));
 const grey=m.maskNote||m.noValueNote;if(grey)parts.push(`${grey} ${W.grey}`);
 if(m.logNote)parts.push(m.logNote);
 return parts.join('; ');
}
/** A redraw of `host` keeps its live regions (role=status, aria-live; text only): each new one takes the place of the
 * old one with the same data-* attribute, so new words are a change of that region (not a new region), and a region
 * whose words are the same does not change. `quiet(node)`: a new node that stands as it is (a reading cleared
 * back to its hint is not announced). */
export function keepLive(old,host,quiet=()=>false){
 const keyOf=e=>[...e.attributes].find(a=>a.name.startsWith('data-'))?.name??null;
 const before=new Map(old.filter(e=>!e.children.length).map(e=>[keyOf(e),e]).filter(([k])=>k));
 for(const n of host.querySelectorAll('[role=status],[aria-live]')){
  const o=before.get(keyOf(n));if(!o||n.children.length||o.tagName!==n.tagName||(o.textContent!==n.textContent&&quiet(n)))continue;
  for(const a of [...o.attributes])if(!n.hasAttribute(a.name))o.removeAttribute(a.name);
  for(const a of [...n.attributes])if(o.getAttribute(a.name)!==a.value)o.setAttribute(a.name,a.value);
  if(o.textContent!==n.textContent)o.textContent=n.textContent;
  n.replaceWith(o);
 }
}
/** The words comparing a run's result with the opened run's: equal when every array's SHA-256 is. */
export function sameResult(opened,now){
 const names=[...new Set([...Object.keys(opened||{}),...Object.keys(now||{})])],n=names.filter(k=>opened?.[k]!==now?.[k]).length;
 return n?words('export_differs',{n,m:names.length}):W.export_same;
}
/** A field's label as its name and its unit list: "Element size (pm, nm, …, mil)" with LONG_UNIT_LIST units or more
 * is the name "Element size" and the units "pm, nm, …, mil"; a shorter list ("Value (mV, V)") stays in the name. */
export const LONG_UNIT_LIST=4;
export function labelParts(label){
 const m=/^(.*\S)\s*\(([^()]*)\)$/.exec(String(label));
 if(!m||m[2].split(',').length<LONG_UNIT_LIST)return {name:String(label),units:''};
 return {name:m[1],units:m[2]};
}
let fieldIds=0;
/** A field's label markup, named once: the visible name (aria-labelledby), a long unit list and the hint beside it
 * as its description (aria-describedby). */
function labelled(label,control,hint=''){
 const id=`p2d-field-${++fieldIds}`,{name,units}=labelParts(label);
 const by=[...(units?[`${id}-units`]:[]),...(hint?[`${id}-hint`]:[])].join(' ');
 return `<label><span id="${id}">${esc(name)}</span>${units?` <span id="${id}-units">(${esc(units)})</span>`:''} `+
  control(` aria-labelledby="${id}"${by?` aria-describedby="${by}"`:''}`)+(hint?` <small class="p2d-hint" id="${id}-hint">${esc(hint)}</small>`:'')+`</label>`;
}
export function settingsHelpers(refusal=()=>null){
 return {esc,
  // `hint`: a line beside the field (the values it can have)
  input:(name,label,value,extra='',hint='')=>labelled(label,names=>`<input name="${esc(name)}" value="${esc(value??'')}" spellcheck="false"${names}${extra}>`,hint),
  select:(name,label,options,value)=>labelled(label,names=>`<select name="${esc(name)}"${names}>${options.map(([v,t])=>`<option value="${esc(v)}"${v===value?' selected':''}>${esc(t)}</option>`).join('')}</select>`),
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
 // numbers: each kept record's run number, counted from the document's opening (the page keeps the last MAX_RECORDS)
 let numbers=[],runCount=0;
 // the field export: the runs this page ran (their arrays are on the server), the last opened run's digests (Run again
 // says whether its result is the same), the export's scope and CSV table, its status words
 const live=new Set();let openedSha=null,exportScope='instant',exportTable='nodes',exportNote='';
 let visible=false,doc=null,title='',examples=null,records=[],viewed=null,field=null,running=null,message='',refusal=null,checked=null,
  selection='type',probe='',showArrows=true,clickMode='probe',seeds=[],lines=[],zoom=1,center=null,resize=null,instant=null,colourRange='all',shownMap=null,historyFrom=null,hiddenIsolines=new Set(),openHistories=new Set(),
  drawing=0,   // each drawing of the graphics counts on (a map of an earlier drawing does not draw again)
  asking=false,askFocus=false,keptFocus=null,   // S9: the cost confirmation is showing; it is new (focus goes to Not now); the focus a redraw keeps
  shownExample=null,chosen={type:null,example:null},   // the example open (its index), and a choice made in a list but not yet opened
  submitting=null,refusedEdit=null,   // the settings form whose submit is being applied; a refused edit shown at its form
  opened=0,   // the open document's token (S0): open() moves it on; a run or check answer for an earlier token is dropped
  dropping=null,   // the cancel of a run left behind by open(), which a new run waits for (one run at a time)
  deform={whole:null,s:null};   // S10: the deformation scale the reader set, for the record it was set on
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
 async function check(){
  const asked=doc,token=opened;refusal=null;
  try{const answer=await ctx.request('/api/physics2d/check',{doc:asked});if(asked!==doc||token!==opened)return;checked=answer;
   if(!answer.ok)refusal={detail:answer.detail,path:answer.path,code:answer.code};}
  catch(e){if(asked===doc&&token===opened)refusal={detail:e.message};}
  render();
 }
 /** A run of the document open() leaves is cancelled and forgotten, so Run works on the new document at once. */
 function dropRun(){
  const left=running;if(!left)return;
  running=null;left.dropped=true;
  if(left.id)dropping=ctx.request(`/api/physics2d/runs/${encodeURIComponent(left.id)}/cancel`,{}).catch(()=>null);
 }
 function open(next,{asTitle=null,runs=[],example=null}={}){
  // the same text again (its session saved and opened here) keeps the time or sweep index; another model does not
  const same=doc!==null&&JSON.stringify(next)===JSON.stringify(doc);
  adapterFor(next);dropRun();resize?.disconnect();resize=null;opened++;asking=false;doc=JSON.parse(JSON.stringify(next));title=asTitle||doc.name||W.app;records=runs.slice();viewed=records.length?records.length-1:null;
  numbers=records.map((_,i)=>i+1);runCount=records.length;
  openedSha=records.length?records[records.length-1].result_sha256??null:null;exportNote='';
  // nothing of another document stays: its status text (a failure's words) and its time or sweep index
  field=null;probe='';seeds=[];lines=[];zoom=1;center=null;shownMap=null;visible=true;selection='type';checked=null;message='';historyFrom=null;hiddenIsolines=new Set();openHistories=new Set();refusedEdit=null;
  shownExample=example;chosen={type:null,example:null};
  if(!same)instant=null;
  ctx.ui.page='Model';check();render();
 }
 /** The field export of the shown run: VTU and CSV of this instant or of all instants (a run with instants), the
  * CSV table; only for a run this page ran (a session file holds no full-precision arrays). */
 function exportControls(whole,count){
  const ran=live.has(whole.run),off=running||!ran?' disabled':'';
  const opt=(v,text,now)=>`<option value="${v}"${v===now?' selected':''}>${esc(text)}</option>`;
  return `<div class="p2d-export" data-p2d-export>`+
   (count>1?`<label>${esc(W.export)} <select data-p2d-export-scope>${opt('instant',W.export_instant,exportScope)}${opt('all',W.export_all,exportScope)}</select></label> `:'')+
   `<button type="button" data-p2d-export-vtu${off}>${esc(W.export_vtu)}</button>`+
   ` <label>${esc(W.export_table)} <select data-p2d-export-table>${opt('nodes',W.table_nodes,exportTable)}${opt('triangles',W.table_triangles,exportTable)}${opt('domain',W.table_domain,exportTable)}</select></label>`+
   ` <button type="button" data-p2d-export-csv${off}>${esc(W.export_csv)}</button>`+
   ` <span class="note" role="status" data-p2d-export-note>${esc(ran?exportNote:W.export_needs_run)}</span></div>`;
 }
 /** GET a file of the server: {blob, name}, or {refusal} (the server's {detail, code, reason, path}). */
 const getFile=ctx.getFile??(async url=>{
  const reply=await fetch(url);
  if(!reply.ok){let body={};try{body=await reply.json();}catch{body={detail:`HTTP ${reply.status}`};}return {refusal:body};}
  const name=/filename="([^"]+)"/.exec(reply.headers.get('content-disposition')??'')?.[1]??'export';
  return {blob:await reply.blob(),name};
 });
 async function exportFile(kind){
  const whole=record();if(!whole||!live.has(whole.run))return;
  const count=instantsOf(whole),k=instant??count-1;
  const query=new URLSearchParams();
  if(kind==='csv')query.set('table',exportTable);
  if(count>1&&exportScope==='instant')query.set('time_index',String(k));
  const url=`/api/physics2d/runs/${encodeURIComponent(whole.run)}/export/${kind}${query.size?`?${query}`:''}`;
  const note=()=>{const line=globalThis.document?.querySelector?.('[data-p2d-export-note]');if(line)line.textContent=exportNote;};
  exportNote=W.export_writing;note();
  try{
   const got=await getFile(url);
   if(got.refusal){exportNote=got.refusal.detail??String(got.refusal);note();return;}
   if(globalThis.document?.createElement){const a=document.createElement('a');a.href=URL.createObjectURL(got.blob);a.download=got.name;
    document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),1000);}
   exportNote=words('export_saved',{file:got.name});note();
  }catch(e){exportNote=e.message;note();}
 }
 function edit(fn,announce=''){
  const form=submitting;submitting=null;
  try{const next=fn(doc);adapterFor(next);doc=next;refusedEdit=null;
   // a form's Apply says what it applied, in the inspector's status line and the page's message line (role=status)
   const legend=form?.querySelector?.('legend')?.textContent?.trim();
   if(!announce&&legend)say(words('applied',{what:legend}));else message=announce;
   check();}
  catch(e){
   // a form's refusal is shown at its fields, with what was typed kept; one without a form (a button) in the status line
   refusedEdit=form?refusedEditOf(form,e.message,globalThis.document?.activeElement??null):null;
   if(refusedEdit)message=e.message;else say(e.message,'error');
   render();}
 }
 const record=()=>viewed===null?null:records[viewed];
 /** The time or sweep slider: show instant k of the shown record. */
 function showInstant(k){instant=k;probe='';seeds=[];lines=[];render();}
 /** S10: the deformation scale of the shown run: the reader's, else the starting scale (5% of the domain's size). */
 const scaleOf=whole=>deform.whole===whole&&Number.isFinite(deform.s)?deform.s:deformationScale(whole);
 /** The shown record at the slider's instant (the last instant first); a record without time is itself. */
 const shownAt=rec=>{const n=instantsOf(rec);if(!n)return rec;if(instant===null||instant>=n)instant=n-1;return atInstant(rec,instant);};
 /** The colour model of the shown map: at an instant without fields (steps.fields_at) the last shown map's colour
  * range of the same run, field and range choice (heldModel), so the bar does not move; the zoom, the pan and the
  * field are the view's own and stay as they were. */
 function mapModel(whole){
  const m=fieldModel(shownAt(whole),field,{range:colourRange});
  // the last shown map of each range choice: switching the choice at such an instant holds that choice's own (with
  // none shown at it, fieldModel holds the range of the last instant with fields before this one)
  if(!m.absent){shownMap={...(shownMap?.whole===whole?shownMap:{whole}),[colourRange]:m};return m;}
  return heldModel(m,shownMap?.whole===whole?shownMap[colourRange]??null:null);
 }
 /** The tree rows the shown record's warnings name ({row: codes}), when that record was run on this document. */
 function warnedRows(){
  const rec=record(),out=new Map();
  if(!rec||!doc||!matches(rec,doc))return out;
  for(const w of warningsOf(rec)){if(w.path===null)continue;const row=adapter().rowOfPath(doc,w.path);out.set(row,out.has(row)?`${out.get(row)}, ${w.code}`:w.code);}
  return out;
 }
 /** S9: an adapter that sets confirmAboveSeconds asks before a run whose check estimates more; the others run as before. */
 const needsConfirm=()=>{const limit=adapter().confirmAboveSeconds;return Number.isFinite(limit)&&Number.isFinite(checked?.estimated_seconds)&&checked.estimated_seconds>limit;};
 async function run({confirmed=false}={}){
  if(running)return say(W.running);
  if(!doc)return;
  if(refusal)return say(refusal.detail,'error');
  if(!confirmed&&needsConfirm()){asking=true;askFocus=true;render();return;}
  asking=false;
  const mine=running={started:Date.now(),id:null},asked=doc;render();
  // S0: the answer of a run belongs to the document it ran. Another document opened: nothing of it is kept.
  // The same document edited since: its record is kept (labelled out of date), its refusal is not this text's.
  const token=opened,elsewhere=()=>token!==opened,lateSay=()=>{if(!running)say(W.run_elsewhere);};
  try{
   if(dropping){const wait=dropping;dropping=null;await wait;}
   const start=await ctx.request('/api/physics2d/run',{doc:asked});
   mine.id=start.run;
   if(mine.dropped){await ctx.request(`/api/physics2d/runs/${encodeURIComponent(start.run)}/cancel`,{}).catch(()=>null);lateSay();return;}
   let status;
   for(;;){
    status=await ctx.get(`/api/physics2d/runs/${encodeURIComponent(start.run)}`);
    if(status.status!=='running')break;
    if(running===mine&&!mine.dropped&&!elsewhere()){mine.progress=progressText(status);   // beside Cancel, without a redraw
     const line=globalThis.document?.querySelector?.('[data-p2d-progress]');if(line)line.textContent=mine.progress;}
    if(Date.now()-mine.started>DEADLINE_MS)throw new Error('The run did not finish within 15 minutes.');
    await new Promise(r=>setTimeout(r,POLL_MS));
   }
   if(elsewhere()){lateSay();return;}
   if(status.status==='cancelled'){say(W.cancelled);return;}
   if(status.status!=='done'){
    const e=status.error||{};
    if(doc!==asked)return say(words('run_refused_edited',{detail:e.detail||'The run failed.'}),'error');
    if(e.path!==undefined&&e.path!==null){refusal={detail:e.detail,path:e.path,code:e.code,...(e.stopped?{stopped:e.stopped}:{}),...(e.unsettled?{unsettled:e.unsettled}:{})};
     selection=adapter().rowOfPath(doc,e.stopped?.contact?`${e.path}.${e.stopped.contact}`:e.path);}
    throw new Error(e.detail||'The run failed.');
   }
   const rec=await ctx.get(`/api/physics2d/runs/${encodeURIComponent(start.run)}/record`);
   if(elsewhere()){lateSay();return;}
   records.push(rec);numbers.push(++runCount);if(records.length>MAX_RECORDS){records.shift();numbers.shift();}viewed=records.length-1;field=rec.default_field;probe='';seeds=[];lines=[];instant=null;historyFrom=null;
   live.add(rec.run);
   say(words('run_done',{n:runCount,seconds:sig(status.seconds,3)})+(openedSha&&rec.result_sha256?` ${sameResult(openedSha,rec.result_sha256)}`:''));
  }catch(e){if(elsewhere())lateSay();else say(e.message,'error');}
  finally{if(running===mine)running=null;render();}
 }
 async function cancel(){
  if(!running?.id)return;
  try{await ctx.request(`/api/physics2d/runs/${encodeURIComponent(running.id)}/cancel`,{});}
  catch(e){say(e.message,'error');}
 }
 const download=(text,name)=>{const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'application/json'}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);};
 function saveSession(){
  try{const text=writePhysics2dSession(doc,records),name=sessionFileName(title);download(text,name);say(words('saved',{file:name}));}
  catch(e){say(e.message,'error');}
 }
 async function openFile(file,asSession){
  try{
   const tree=JSON.parse(await file.text());
   if(asSession){const s=readPhysics2dSession(tree);open(s.document,{asTitle:file.name,runs:s.runs});}
   else open(tree,{asTitle:file.name});
   say(words('opened',{file:file.name}));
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
  if(checked?.ok&&checked.estimated_triangles)parts.push(`<p class="note" data-p2d-estimate>${esc(words(checked.estimate_basis==='fast_end'?'estimate_floor':'estimate',{triangles:checked.estimated_triangles,seconds:sig(checked.estimated_seconds,2)}))}</p>`);
  if(message&&message!==refusedEdit?.detail)parts.push(`<p role="status" data-p2d-status>${esc(message)}</p>`);   // a refused edit's words are at its fields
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
  const choose=el=>{selection=el.dataset.p2dSelect;message='';refusedEdit=null;render();requestAnimationFrame(()=>$('tree').querySelector(`[data-p2d-select="${CSS.escape(selection)}"]`)?.focus());};
  items.forEach((el,i)=>{el.onclick=()=>choose(el);el.onkeydown=ev=>{const k=ev.key;let next=null;
   if(k==='ArrowDown')next=items[Math.min(items.length-1,i+1)];else if(k==='ArrowUp')next=items[Math.max(0,i-1)];else if(k==='Home')next=items[0];else if(k==='End')next=items.at(-1);
   else if(k==='Enter'||k===' '){ev.preventDefault();choose(el);return;}else return;
   ev.preventDefault();items.forEach(x=>x.tabIndex=-1);next.tabIndex=0;next.focus();};});
 }

 // -- graphics
 function toolbar(){
  // a list only chooses (the arrow keys step through it); its Open button opens the choice (WCAG 3.2.2)
  const types=typesOf(),current=chosen.type??(doc?entryOf(doc).e.type:null),example=chosen.example??(shownExample===null?'':String(shownExample));
  const openButton=(attr,name)=>`<button type="button" ${attr} aria-label="${esc(name)}">${esc(W.open_chosen)}</button>`;
  return `<div class="mag-toolbar p2d-toolbar"><span class="p2d-choose"><label>${esc(W.problem_types)} <select data-p2d-type>${types.map(t=>`<option value="${esc(t)}"${t===current?' selected':''}>${esc(adapters().find(a=>a.types.includes(t)).kindWords(t))}</option>`).join('')}</select></label>`+
   `${openButton('data-p2d-type-open',W.open_chosen_type)}</span>`+
   `<span class="p2d-choose"><label>${esc(W.open_example)} <select data-p2d-example><option value=""${example===''?' selected':''}>—</option>${(examples||[]).map((x,i)=>`<option value="${i}"${String(i)===example?' selected':''}>${esc(x.title)}</option>`).join('')}</select></label>`+
   `${openButton('data-p2d-example-open',W.open_chosen_example)}</span>`+
   `<label>${esc(W.open_file)} <input type="file" accept=".json,application/json" data-p2d-file></label>`+
   `<label>${esc(W.open_session)} <input type="file" accept=".json,application/json" data-p2d-session></label>`+
   `<button type="button" data-p2d-run${running||!doc?' disabled':''}>${esc(running?W.running:W.run)}</button>`+
   `<button type="button" data-p2d-cancel${running?'':' hidden'}>${esc(W.cancel)}</button>`+
   (running?`<span class="note" data-p2d-progress aria-live="polite">${esc(running.progress??'')}</span>`:'')+
   `<button type="button" data-p2d-save${doc?'':' disabled'}>${esc(W.save_session)}</button></div>`;
 }
 function results(whole){
  const rec=shownAt(whole),n=numbers[viewed],ok=matches(rec,doc),count=instantsOf(whole);
  let html=`<p class="p2d-run-label${ok?'':' p2d-stale'}" role="status" data-p2d-stale="${ok?'false':'true'}">${esc(staleLabel(rec,doc,n))}</p>`;
  html+=exportControls(whole,count);
  if(!field||!rec.fields.some(f=>f.name===field))field=rec.default_field;
  const spec=fieldSpec(rec,field);
  html+=`<div class="mag-menus p2d-menus"><label>${esc(W.field)} <select data-p2d-field>${rec.fields.map(f=>`<option value="${esc(f.name)}"${f.name===field?' selected':''}>${esc(f.title)}${f.unit?` (${esc(f.unit)})`:''}</option>`).join('')}</select></label>`+
   (rec.vector?`<label><input type="checkbox" data-p2d-arrows${showArrows?' checked':''}> ${esc(W.arrows)}</label>`+
    `<fieldset class="p2d-click"><legend>${esc(W.click_mode)}</legend><label><input type="radio" name="p2d-click" value="probe" data-p2d-click${clickMode==='probe'?' checked':''}> ${esc(W.click_probe)}</label> <label><input type="radio" name="p2d-click" value="seed" data-p2d-click${clickMode==='seed'?' checked':''}> ${esc(streamlineWords(adapter(),doc).seed)}</label></fieldset>`+
    `<button type="button" data-p2d-clear${lines.length?'':' disabled'}>${esc(streamlineWords(adapter(),doc).clear)}</button>`:'')+
   (count?`<label class="p2d-time">${esc({sweep:W.sweep,path:W.load_step,frequency:W.frequency}[axisOf(whole)]??W.time)} <input type="range" min="0" max="${count-1}" step="1" value="${instant}" data-p2d-time aria-valuetext="${esc(instantText(whole,instant))}"></label> <span data-p2d-time-label aria-hidden="true">${esc(instantText(whole,instant))}</span>`+(keptText(whole)?` <span class="note" data-p2d-kept>${esc(keptText(whole))}</span>`:'')+` <label>${esc(W.colour_range)} <select data-p2d-range><option value="all"${colourRange==='all'?' selected':''}>${esc(Array.isArray(whole.steps?.fields_at)?words({sweep:'range_kept_points',path:'range_kept_steps',frequency:'range_kept_frequencies'}[axisOf(whole)]??'range_kept',{n:whole.steps.fields_at.length}):words({sweep:'range_all_points',path:'range_all_steps',frequency:'range_all_frequencies'}[axisOf(whole)]??'range_all',{n:count}))}</option><option value="instant"${colourRange==='instant'?' selected':''}>${esc({sweep:W.range_point,path:W.range_step,frequency:W.range_frequency}[axisOf(whole)]??W.range_instant)}</option></select></label>`:'')+
   (rec.deformation?`<label>${esc(W.deformation_scale)} <input type="number" min="0" step="any" value="${sig(scaleOf(whole),3)}" data-p2d-deform></label> <span data-p2d-deformed>${esc(words('deformed',{s:sig(scaleOf(whole),3)}))}</span>`:'')+
   `<button type="button" data-p2d-zoom="in" aria-label="${esc(W.zoom_in)}">+</button><button type="button" data-p2d-zoom="out" aria-label="${esc(W.zoom_out)}">−</button><button type="button" data-p2d-zoom="fit">${esc(W.zoom_reset)}</button></div>`+
   (spec.note?`<p class="note">${esc(spec.note)}</p>`:'')+(spec.interpolation==='p2'?`<p class="note" data-p2d-p2-note>${esc(W.p2_note)}</p>`:'')+
   `<div class="shell-stage p2d-stage"><canvas class="shell-canvas p2d-canvas" data-p2d-canvas tabindex="0" aria-describedby="p2d-view-help"></canvas><div class="shell-bar" data-p2d-bar></div></div>`+
   `<p class="note" data-p2d-flat hidden></p><p class="note" data-p2d-range-note hidden></p><p class="note" data-p2d-log-note hidden></p><p class="note" data-p2d-mask-note hidden></p><p class="note" data-p2d-absent-note hidden></p>`+
   isolinesOf(rec).map((s,i)=>`<p class="note" data-p2d-isoline="${esc(s.title)}"><label><input type="checkbox" data-p2d-isoline-show="${i}"${hiddenIsolines.has(s.title)?'':' checked'}> ${esc(isolineText(rec,s))}</label></p>`).join('')+   // S21
   `<p class="note" id="p2d-view-help">${esc(rec.vector?W.view_help:W.view_help_scalar)}</p><p class="note" data-p2d-probe aria-live="polite">${esc(probe||W.probe)}</p>`;
  const table=boundaryTable(rec);
  // the table's scroller is a named region and one tab stop (it scrolls sideways at phone width)
  if(table)html+=`<h3>${esc(W.boundaries)}</h3><div class="p2d-table" role="region" aria-label="${esc(W.boundaries)}" tabindex="0" data-p2d-boundaries-scroll><table class="mag-values" data-p2d-boundaries><thead><tr>${table.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${table.rows.map((r,k)=>`<tr data-p2d-row="${esc(r[0])}"${table.marks?.[k]?.length?` class="p2d-warned" data-p2d-row-warned="${esc(table.marks[k].join('; '))}"`:''}>${r.map((v,i)=>i?`<td>${esc(v)}</td>`:`<th scope="row">${esc(v)}</th>`).join('')}</tr>`).join('')}</tbody></table></div>`+(table.note?`<p class="note" data-p2d-force-note>${esc(table.note)}</p>`:'');
  const warnings=warningsOf(rec),item=w=>`<li data-p2d-warning="${esc(w.code)}"><strong>${esc(w.code)}</strong> ${esc(w.message)}${w.path===null?'':` <button type="button" class="link-button" data-p2d-warning-row="${esc(adapter().rowOfPath(doc,w.path))}">${esc(words('warning_at',{path:w.path}))}</button>`}</li>`;
  const here=warningsAt(rec);
  if(here.length)html+=`<h3>${esc(W[`warnings_at_${axisOf(whole)}`]??W.warnings)}</h3><ul class="p2d-warnings" data-p2d-instant-warnings>${here.map(item).join('')}</ul>`;
  if(warnings.length)html+=`<h3>${esc(W.warnings)}</h3><ul class="p2d-warnings" data-p2d-warnings>${warnings.map(item).join('')}</ul>`;
  for(const p of rec.contact?.pairs??[]){const pr=profileOf(rec,p.name);
   html+=`<h3>${esc(words('contact_profile',{pair:p.name}))}</h3><p class="note">${esc(W.profile_note)}</p>${profileSvg(pr,{units:rec.contact.units})}<p class="note" data-p2d-marks="${esc(p.name)}">${esc(marksLegend(rec,p.name))}</p>`;}
  const balance=balanceText(rec);if(balance)html+=`<p data-p2d-balance><strong>${esc(W.balance)}:</strong> ${esc(balance)}</p>`;
  const h=historyOf(rec);if(h?.form==='spectrum')html+=`<h3>${esc(W.over_frequency)}</h3><p class="note">${esc(h.title)}</p>${spectrumSvg(h,{at:whole.frequency?.values[instant]??null})}`;
  else if(h?.form==='iv')html+=`<h3>${esc(W.over_sweep)}</h3><p class="note">${esc(h.title)}</p>${ivSvg(h,{at:h.x.values[whole.sweep.points[instant].index]})}`;
  else if(h?.series){   // S20: every history against time, one under the other, from all instants or the shown one
   const from=historyFrom!==null&&count>1?axisAt(whole,historyFrom)?.value??null:null,at=axisAt(whole,instant)?.value??null;
   html+=`<h3>${esc(W.over_time)}</h3>`+(count>1?`<label>${esc(W.history_range)} <select data-p2d-history-range>`+
    `<option value="all"${from===null?' selected':''}>${esc(W.history_all)}</option><option value="from"${from!==null?' selected':''}>${esc(W.history_from)}</option></select></label>`+
    (from!==null?` <span class="note" data-p2d-history-from>${esc(words('history_from_note',{at:instantText(whole,historyFrom)}))}</span>`:''):'');
   for(const one of historiesOf(rec))html+=historyBlock(one,seriesSvg(one,one.x.at?{at:historyMarkAt(one,whole,instant),from:from===null?null:historyMarkAt(one,whole,historyFrom)}:{at,from}),adapter(),openHistories);
  }
  else if(h)html+=`<h3>${esc(W.history)}</h3><p class="note">${esc(h.title)}</p>${historySvg(h)}`;
  html+=`<h3 id="p2d-values-title">${esc(W.values)}</h3><table class="mag-values" aria-labelledby="p2d-values-title" data-p2d-values>${valueRows(rec).map(([a,b])=>`<tr><th scope="row">${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</table>`;
  return html;
 }
 function draw(canvas,rec){
  const r=canvas.getBoundingClientRect(),dpr=globalThis.devicePixelRatio||1,w=Math.max(1,Math.round(r.width)),h=Math.max(1,Math.round(r.height));
  canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr);
  const g=canvas.getContext('2d');if(!g)return null;
  const mesh=meshOf(rec),tr=makeTransform(mesh.domain,canvas.width,canvas.height,{zoom,center,margin:12*dpr});
  const image=g.createImageData(canvas.width,canvas.height);
  for(let i=0;i<image.data.length;i+=4){image.data[i]=0xfb;image.data[i+1]=0xfc;image.data[i+2]=0xfd;image.data[i+3]=255;}
  paintField(image,rec,field,tr,{range:colourRange});g.putImageData(image,0,0);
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
  // the keyboard's place while the map has focus: arrows move the map under it, Enter reads (or seeds) there
  if(canvas.ownerDocument?.activeElement===canvas){const [cx,cy]=tr.toScreen(tr.center),r=7*dpr;
   for(const [colour,width] of [['#fefefe',3.5],['#111827',1.5]]){g.strokeStyle=colour;g.lineWidth=width*dpr;g.beginPath();
    g.moveTo(cx-r,cy);g.lineTo(cx+r,cy);g.moveTo(cx,cy-r);g.lineTo(cx,cy+r);g.stroke();}}
  canvas.dataset.p2dCentre=canvas.ownerDocument?.activeElement===canvas?'shown':'';
  return {tr,dpr};
 }
 function seed(rec,p){
  try{
   const line=streamline(rec,p);seeds.push(p);lines.push(line);
   probe=words('seed_stopped',{x:sig(p[0],4),y:sig(p[1],4),steps:line.steps,why:W[`why_${line.stopped}`]??line.stopped});
  }catch(e){say(e.message,'error');}
  render();
 }
 const openExample=i=>open(examples[i].document,{asTitle:examples[i].title,example:i});
 function openType(type){
  if(!type)return;
  if(doc&&adapter().types.includes(type)&&!adapter().opensExampleForType){chosen.type=null;edit(x=>adapterFor(x).newType(x,type));return;}
  // another adapter's type, or a type its adapter opens from an example: the first shipped example of that type
  // (an adapter's setters do not turn one problem into another)
  const a=adapters().find(x=>x.types.includes(type)),typeOf=x=>Object.values(x.document?.physics||{})[0]?.type;
  let i=(examples||[]).findIndex(x=>x.adapter===a?.id&&typeOf(x)===type);if(i<0)i=(examples||[]).findIndex(x=>x.adapter===a?.id);
  if(i>=0)openExample(i);else{say(`No shipped example of ${type}.`,'error');render();}
 }
 function graphics(host){
  const rec=record();
  let html=toolbar();
  if(running)html+=`<p role="status" data-p2d-running>${esc(W.running)}</p>`;
  // S9's confirmation is a modal dialog (showModal: the rest of the page is inert); Not now, the safe choice, has focus
  if(asking&&!running)html+=`<dialog class="p2d-confirm" role="alertdialog" aria-modal="true" aria-label="${esc(W.confirm_title)}" aria-describedby="p2d-confirm-text" data-p2d-confirm><p id="p2d-confirm-text">${esc(words('confirm_run',{seconds:sig(checked?.estimated_seconds??0,2)}))}</p>`+
   `<button type="button" data-p2d-confirm-run>${esc(W.confirm_yes)}</button> <button type="button" data-p2d-confirm-no>${esc(W.confirm_no)}</button></dialog>`;
  if(doc)html+=`<p class="note" data-p2d-scope>${esc(words('page_scope',{types:typesOf().join(', ')}))}</p>`;
  if(rec)html+=results(rec);else if(doc)html+=`<p class="note">${esc(W.no_run)}</p>`;
  const live=[...host.querySelectorAll('[role=status],[aria-live]')],drawn=++drawing;
  host.innerHTML=html;
  keepLive(live,host,n=>n.matches('[data-p2d-probe]')&&!probe);
  // the two lists keep their choice through a redraw; only Open acts on it
  host.querySelector('[data-p2d-type]')?.addEventListener('change',ev=>{chosen.type=ev.target.value;});
  host.querySelector('[data-p2d-example]')?.addEventListener('change',ev=>{chosen.example=ev.target.value;});
  host.querySelector('[data-p2d-type-open]')?.addEventListener('click',()=>openType(host.querySelector('[data-p2d-type]')?.value));
  host.querySelector('[data-p2d-example-open]')?.addEventListener('click',()=>{const i=host.querySelector('[data-p2d-example]')?.value??'';
   if(i!==''&&examples?.[Number(i)])openExample(Number(i));else{say(W.choose_example,'error');render();}});
  host.querySelector('[data-p2d-file]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,false);});
  host.querySelector('[data-p2d-session]')?.addEventListener('change',ev=>{const f=ev.target.files?.[0];if(f)openFile(f,true);});
  host.querySelector('[data-p2d-run]')?.addEventListener('click',()=>run());
  // declining (Not now, Escape) gives focus back to Run, which opened the dialog
  const decline=()=>{if(!asking)return;asking=false;say(W.confirm_declined);render();requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-run]')?.focus());};
  host.querySelector('[data-p2d-confirm-run]')?.addEventListener('click',()=>run({confirmed:true}));
  host.querySelector('[data-p2d-confirm-no]')?.addEventListener('click',decline);
  const dialog=host.querySelector('[data-p2d-confirm]');
  if(dialog){
   dialog.addEventListener('keydown',ev=>{if(ev.key==='Escape'){ev.preventDefault();decline();}});
   dialog.addEventListener('cancel',ev=>{ev.preventDefault();decline();});   // the browser's close request (Escape, a back gesture)
   if(!dialog.open)dialog.showModal?.();
   // a fresh dialog puts focus on Not now; a redraw while it shows keeps focus where it was in it
   const was=askFocus?null:keptFocus&&host.querySelector(keptFocus.selector);askFocus=false;
   (was&&dialog.contains(was)?was:dialog.querySelector('[data-p2d-confirm-no]'))?.focus();
  }
  host.querySelector('[data-p2d-cancel]')?.addEventListener('click',()=>cancel());
  host.querySelector('[data-p2d-save]')?.addEventListener('click',()=>saveSession());
  // no record shown (another document opened): the last map's resize observer stops, or it would redraw that map
  // with the new document's (unset) field
  if(!rec){resize?.disconnect();resize=null;return;}
  host.querySelector('[data-p2d-export-scope]')?.addEventListener('change',ev=>{exportScope=ev.target.value==='all'?'all':'instant';});
  host.querySelector('[data-p2d-export-table]')?.addEventListener('change',ev=>{exportTable=ev.target.value;});
  host.querySelector('[data-p2d-export-vtu]')?.addEventListener('click',()=>exportFile('vtu'));
  host.querySelector('[data-p2d-export-csv]')?.addEventListener('click',()=>exportFile('csv'));
  host.querySelectorAll('[data-p2d-graph-csv]').forEach(b=>b.addEventListener('click',()=>{
   const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([b.dataset.p2dGraphCsv],{type:'text/csv'}));a.download=b.dataset.p2dGraphName;
   document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),1000);}));
  host.querySelector('[data-p2d-time]')?.addEventListener('input',ev=>{showInstant(Number(ev.target.value));
   requestAnimationFrame(()=>$('canvas').querySelector('[data-p2d-time]')?.focus());});
  host.querySelector('[data-p2d-field]')?.addEventListener('change',ev=>{field=ev.target.value;probe='';render();});
  host.querySelector('[data-p2d-deform]')?.addEventListener('change',ev=>{const s=Number(ev.target.value);
   if(Number.isFinite(s)&&s>=0){deform={whole:rec,s};render();}else{ev.target.value=String(sig(scaleOf(rec),3));}});
  host.querySelector('[data-p2d-range]')?.addEventListener('change',ev=>{colourRange=ev.target.value==='instant'?'instant':'all';render();});
  host.querySelector('[data-p2d-history-range]')?.addEventListener('change',ev=>{const whole=record(),k=instant??instantsOf(whole)-1;
   historyFrom=ev.target.value==='from'&&axisAt(whole,k)?k:null;render();});
  host.querySelector('[data-p2d-arrows]')?.addEventListener('change',ev=>{showArrows=ev.target.checked;render();});
  host.querySelectorAll('[data-p2d-click]').forEach(r=>r.onchange=()=>{clickMode=r.value;});
  host.querySelector('[data-p2d-clear]')?.addEventListener('click',()=>{seeds=[];lines=[];render();});
  host.querySelectorAll('[data-p2d-history-details]').forEach(d=>d.addEventListener('toggle',()=>{if(d.open)openHistories.add(d.dataset.p2dHistoryDetails);else openHistories.delete(d.dataset.p2dHistoryDetails);}));
  host.querySelectorAll('[data-p2d-isoline-show]').forEach(box=>box.addEventListener('change',()=>{const t=isolinesOf(rec)[Number(box.dataset.p2dIsolineShow)]?.title;
   if(t===undefined)return;if(box.checked)hiddenIsolines.delete(t);else hiddenIsolines.add(t);render();}));
  host.querySelectorAll('[data-p2d-warning-row]').forEach(b=>b.onclick=()=>{selection=b.dataset.p2dWarningRow;message='';refusedEdit=null;render();
   requestAnimationFrame(()=>$('tree').querySelector(`[data-p2d-select="${CSS.escape(selection)}"]`)?.focus());});
  const at=shownAt(rec),canvas=host.querySelector('[data-p2d-canvas]'),model=mapModel(rec);
  const unit=model.unit?` ${model.unit}`:'';   // a dimensionless field (a Peclet number) has no unit
  const top=model.zero?`0${unit}`:model.none?'—':`${sig(model.max)}${unit}`,bottom=model.zero?`0${unit}`:model.none?'—':`${sig(model.min)}${unit}`;   // a uniform field reads its value; no value: —
  host.querySelector('[data-p2d-bar]').innerHTML=`<span data-p2d-bar-max>${esc(top)}</span><span class="shell-gradient${model.flat?' p2d-flat':''}" aria-hidden="true"></span><span data-p2d-bar-min>${esc(bottom)}</span>`;
  const rangeLine=host.querySelector('[data-p2d-range-note]');if(rangeLine){rangeLine.hidden=!model.rangeNote;rangeLine.textContent=model.rangeNote??'';}
  const flatLine=host.querySelector('[data-p2d-flat]');if(flatLine){flatLine.hidden=!model.flat||!model.flatNote;flatLine.textContent=model.flatNote;}
  for(const [sel,text] of [['[data-p2d-log-note]',model.logNote],['[data-p2d-mask-note]',model.maskNote||model.noValueNote?`${model.maskNote||model.noValueNote} ${W.grey}`:''],['[data-p2d-absent-note]',model.absentNote]]){const line=host.querySelector(sel);if(line){line.hidden=!text;line.textContent=text??'';}}
  canvas.setAttribute('aria-label',mapLabel(model));
  let view=draw(canvas,at);
  resize?.disconnect();resize=new ResizeObserver(()=>{view=draw(canvas,at);});resize.observe(canvas);
  const worldAt=ev=>{const r=canvas.getBoundingClientRect();return view.tr.toWorld([(ev.clientX-r.left)*view.dpr,(ev.clientY-r.top)*view.dpr]);};
  const zoomBy=(f,about=null)=>{const c=view.tr.center;const a=about??c;center=[a[0]+(c[0]-a[0])/f,a[1]+(c[1]-a[1])/f];zoom=Math.min(256,Math.max(0.25,zoom*f));view=draw(canvas,at);};
  host.querySelectorAll('[data-p2d-zoom]').forEach(b=>b.onclick=()=>{const k=b.dataset.p2dZoom;if(k==='fit'){zoom=1;center=null;view=draw(canvas,at);}else zoomBy(k==='in'?2:0.5);});
  let drag=null;
  canvas.addEventListener('pointerdown',ev=>{drag={x:ev.clientX,y:ev.clientY,moved:false,c:view.tr.center};canvas.setPointerCapture?.(ev.pointerId);});
  canvas.addEventListener('pointermove',ev=>{if(!drag)return;const dx=ev.clientX-drag.x,dy=ev.clientY-drag.y;if(Math.abs(dx)+Math.abs(dy)>3)drag.moved=true;
   if(drag.moved){const s=view.tr.scale/view.dpr;center=[drag.c[0]-dx/s,drag.c[1]+dy/s];view=draw(canvas,at);}});
  canvas.addEventListener('pointerup',ev=>{const was=drag;drag=null;if(!was||was.moved)return;const p=worldAt(ev);
   if(clickMode==='seed'&&at.vector)seed(at,p);else{probe=probeText(at,field,p);const line=host.querySelector('[data-p2d-probe]');if(line)line.textContent=probe;}});
  canvas.addEventListener('wheel',ev=>{ev.preventDefault();zoomBy(ev.deltaY>0?1/1.25:1.25,worldAt(ev));},{passive:false});
  // a redraw removes the focused map: its blur draws nothing (the next document's field is not this record's)
  canvas.addEventListener('focus',()=>{view=draw(canvas,at);});canvas.addEventListener('blur',()=>{if(drawn===drawing)view=draw(canvas,at);});
  canvas.addEventListener('keydown',ev=>{const k=ev.key,c=view.tr.center,step=0.1*Math.min(canvas.width,canvas.height)/view.tr.scale;
   if(k==='ArrowLeft')center=[c[0]-step,c[1]];else if(k==='ArrowRight')center=[c[0]+step,c[1]];else if(k==='ArrowUp')center=[c[0],c[1]+step];else if(k==='ArrowDown')center=[c[0],c[1]-step];
   else if(k==='+'||k==='='){ev.preventDefault();zoomBy(2);return;}else if(k==='-'){ev.preventDefault();zoomBy(0.5);return;}
   else if(k==='0'){zoom=1;center=null;}
   else if(k==='Enter'){ev.preventDefault();if(at.vector&&clickMode==='seed')seed(at,c);else{probe=probeText(at,field,c);render();}return;}else return;
   ev.preventDefault();view=draw(canvas,at);});
 }
 function render(){if(visible)ctx.render();}
 function renderPage(){
  const kept=focusKey(document.activeElement);   // every change redraws the page: focus comes back to its control
  keptFocus=kept?.root==='canvas'?kept:null;
  drawPage();restoreFocus(kept);
 }
 function drawPage(){
  const page=ctx.ui.page,main=document.querySelector('main');
  main.dataset.page=page;main.classList.toggle('connecting',false);main.classList.toggle('choosing',page==='Applications');
  $('view-title').textContent=page==='Applications'?'Model library':W.app;
  $('view-detail').textContent=page==='Applications'?'Choose a model':(doc?`${adapter().kindWords(entryOf(doc).e.type)} · ${title}`:W.card_status);
  document.querySelectorAll('[data-view]').forEach(b=>b.hidden=true);
  for(const id of ['run-optical','run-heat','run-joule','run-model3d','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
  $('breadcrumb').textContent=`${W.app} / ${selection}`;
  const note=document.querySelector('.workspace > .note');if(note)note.textContent=words('page_scope',{types:typesOf().join(', ')});
  drawTree();
  const inspector=$('inspector');inspector.innerHTML=settings();
  if(doc){adapter().bindSettingsOf(inspector,edit);
   // edit() learns which form was submitted (a refusal is shown at it)
   inspector.querySelectorAll('form').forEach(f=>{const own=f.onsubmit;if(own)f.onsubmit=ev=>{submitting=f;try{return own.call(f,ev);}finally{submitting=null;}};});
   if(refusedEdit&&!showRefusedEdit(inspector,refusedEdit)){refusedEdit=null;if(message)inspector.insertAdjacentHTML('beforeend',`<p role="status" data-p2d-status>${esc(message)}</p>`);}
   bindChoices(inspector);}
  const host=$('canvas');
  if(page==='Applications'){resize?.disconnect();ctx.applications(host);return;}
  if(!examples)loadExamples().then(()=>render(),e=>say(e.message,'error'));
  graphics(host);
 }
 return {
  kind:'physics2d',active:()=>visible,
  async openExample(index=0){const list=await loadExamples();open(list[index].document,{asTitle:list[index].title,example:index});},
  openType,
  open,
  show(){visible=true;ctx.ui.page='Model';ctx.render();},
  leave(){visible=false;resize?.disconnect();resize=null;},
  renderPage,run,cancel,
  exportFile,exportNote:()=>exportNote,canExport:()=>{const w=record();return !!w&&live.has(w.run)&&!running;},
  setExport({scope,table}={}){if(scope)exportScope=scope;if(table)exportTable=table;},
  document:()=>doc,records:()=>records.slice(),runNumbers:()=>numbers.slice(),refusal:()=>refusal,checked:()=>checked,
  selection:()=>selection,status:()=>message,edit,asking:()=>asking,instant:()=>instant,showInstant,
  // the map as it is drawn: its field, colour range choice, zoom and pan, and its bar (the browser script and tests)
  map(){const rec=record();if(!rec)return null;if(!field||!shownAt(rec).fields.some(f=>f.name===field))field=rec.default_field;
   const m=mapModel(rec);return {field,range:colourRange,zoom,center:center?center.slice():null,min:m.min,max:m.max,absent:!!m.absent,held:!!m.held,rangeNote:m.rangeNote??null};},
  showField(name){field=name;probe='';render();},
  showRange(r){colourRange=r==='instant'?'instant':'all';render();},
  showView(z,c){zoom=z;center=c?c.slice():null;render();},
  sessionText:()=>writePhysics2dSession(doc,records),
  streamlines:()=>lines.slice(),progress:()=>running?.progress??"",
  isolines:()=>{const rec=record();if(!rec)return [];const at=shownAt(rec);
   return isolinesOf(at).map(s=>{const {segments,length}=isolineSegments(at,s.field,s.value);return {title:s.title,shown:!hiddenIsolines.has(s.title),segments:segments.length,length,text:isolineText(at,s)};});},
 };
}
