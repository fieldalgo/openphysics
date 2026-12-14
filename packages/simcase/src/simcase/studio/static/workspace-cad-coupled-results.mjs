// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The results of a coupled run (cad_document_v14.md section 10): the iteration history of a coupled
// solve (`coupling`: steady, one entry per iteration; transient, one entry per interval with that
// interval's count and last changes), the thermoelastic heat of each body per interval, and the extremes
// of the thermal strain. A cad-joule-v3 record holds its history in values.coupling; a
// cad-structural-v3 record holds the loop of its coupled thermo-elasticity in values.coupling and, under a
// coupled Joule heat study, the electric loop's in values.heat.coupling. Records without these keys (every
// record of version 13 and earlier) show nothing here.
import {cadText} from './workspace-cad-ko.mjs';

const g=x=>Number.isFinite(x)?String(Number(Number(x).toPrecision(4))):'—';
const list=x=>Array.isArray(x)?x:[];

/**
 * The rows of one coupling history: {transient, rows, iterations, last}. Steady: one row per iteration
 * [k, temperature change K, conductivity change, displacement change] and `iterations` the count;
 * transient: one row per interval [interval, iterations, ...changes] and `iterations` the largest count.
 * Null when `coupling` is not a history.
 */
export function couplingRows(coupling){
  if(!coupling||typeof coupling!=='object')return null;
  const t=list(coupling.temperature_change_k),s=list(coupling.conductivity_change_rel),d=list(coupling.displacement_change_rel);
  const has={conductivity:s.length>0,displacement:d.length>0};
  if(Array.isArray(coupling.iterations)){
    const rows=coupling.iterations.map((n,i)=>({interval:i+1,iterations:n,temperature_change_k:t[i]??null,conductivity_change_rel:s[i]??null,displacement_change_rel:d[i]??null}));
    return {transient:true,rows,has,iterations:rows.length?Math.max(...rows.map(r=>r.iterations).filter(Number.isFinite)):null,last:rows.at(-1)??null};
  }
  if(!Number.isInteger(coupling.iterations))return null;
  const rows=t.map((x,i)=>({iteration:i+1,temperature_change_k:x,conductivity_change_rel:s[i]??null,displacement_change_rel:d[i]??null}));
  return {transient:false,rows,has,iterations:coupling.iterations,last:rows.at(-1)??null};
}

/** The coupling histories of a record: [{loop: 'electric' | 'thermoelastic', history}], the electric loop first. */
export function recordCouplings(record){
  const v=record?.values??{},out=[];
  const name=record?.result??'';
  // a coupled Joule run's history is its own; a structural run carries the electric loop in its heat part
  if(/^cad-joule-/.test(name)){const h=couplingRows(v.coupling);if(h)out.push({loop:'electric',history:h});}
  if(/^cad-structural-/.test(name)){
    const e=couplingRows(v.heat?.coupling);if(e)out.push({loop:'electric',history:e});
    const t=couplingRows(v.coupling);if(t)out.push({loop:'thermoelastic',history:t});
  }
  return out;
}

/** The summary line of a history, {en, ko}: converged in n iterations (largest per interval) with the last changes. */
export function couplingSummary(history,loop){
  if(!history)return null;
  const [len,lko]=loop==='thermoelastic'?['Thermo-elastic coupling','열탄성 연성']:['Electro-thermal coupling','전기-열 연성'];
  const l=history.last,parts=[];
  if(l){
    if(Number.isFinite(l.temperature_change_k))parts.push([`temperature change ${g(l.temperature_change_k)} K`,`온도 변화 ${g(l.temperature_change_k)} K`]);
    if(Number.isFinite(l.conductivity_change_rel))parts.push([`conductivity change ${g(l.conductivity_change_rel)}`,`전도율 변화 ${g(l.conductivity_change_rel)}`]);
    if(Number.isFinite(l.displacement_change_rel))parts.push([`displacement change ${g(l.displacement_change_rel)}`,`변위 변화 ${g(l.displacement_change_rel)}`]);
  }
  const last=parts.length?[` (last: ${parts.map(p=>p[0]).join(', ')})`,`(마지막: ${parts.map(p=>p[1]).join(', ')})`]:['',''];
  const n=history.iterations;
  if(history.transient)return {en:`${len}: at most ${n} iterations in a time step, over ${history.rows.length} steps${last[0]}.`,
    ko:`${lko}: 시간 단계 ${history.rows.length}개에서 단계마다 많아야 반복 ${n}회${last[1]}.`};
  return {en:`${len}: converged in ${n} ${n===1?'iteration':'iterations'}${last[0]}.`,ko:`${lko}: 반복 ${n}회에 수렴${last[1]}.`};
}

/** The thermoelastic heat of each body per interval: [{body, series, last}] (values.heat.bodies.<body>.thermoelastic_w). */
export function thermoelasticRows(record){
  const bodies=record?.values?.heat?.bodies??{};
  return Object.entries(bodies).filter(([,b])=>Array.isArray(b?.thermoelastic_w)).map(([body,b])=>({body,series:b.thermoelastic_w,last:b.thermoelastic_w.at(-1)??null}));
}

/** The extremes of the thermal strain over the tetrahedra, {min, max}, or null (values.structure.thermal_strain_min/max). */
export function thermalStrain(record){
  const s=record?.values?.structure;
  return s&&Number.isFinite(s.thermal_strain_min)&&Number.isFinite(s.thermal_strain_max)?{min:s.thermal_strain_min,max:s.thermal_strain_max}:null;
}

/** Mount the coupled results of `record` in `host` (nothing for a record without them). */
export function mountCoupledResults(host,record,{word}){
  const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
  const couplings=recordCouplings(record),te=thermoelasticRows(record),strain=thermalStrain(record);
  if(!couplings.length&&!te.length&&!strain)return null;
  const box=el('div',{className:'cad-coupled-results',dataset:{run:record.run??''}});
  for(const {loop,history} of couplings){
    const p=el('p',{className:'cad-coupling-summary',dataset:{loop}});cadText(p,couplingSummary(history,loop));box.append(p);
    const head=history.transient?[word('Time step','시간 단계'),word('Iterations','반복')]:[word('Iteration','반복')];
    head.push(word('Temperature change (K)','온도 변화 (K)'));
    if(history.has.conductivity)head.push(word('Conductivity change','전도율 변화'));
    if(history.has.displacement)head.push(word('Displacement change','변위 변화'));
    const t=el('table',{className:'cad-coupling-history',dataset:{loop}},el('caption',{},word(history.transient?'Iterations per time step':'Iteration history','반복 이력')));
    t.append(el('tr',{},...head.map(h=>el('th',{},h))));
    for(const r of history.rows){
      const cells=history.transient?[String(r.interval),String(r.iterations)]:[String(r.iteration)];
      cells.push(g(r.temperature_change_k));
      if(history.has.conductivity)cells.push(g(r.conductivity_change_rel));
      if(history.has.displacement)cells.push(g(r.displacement_change_rel));
      t.append(el('tr',{},...cells.map(c=>el('td',{translate:false},c))));
    }
    // a disclosure button, not a nested <details>: every <details> of the results is one run
    t.hidden=true;
    const show=el('button',{type:'button',className:'cad-coupling-toggle','aria-expanded':'false',dataset:{loop}},word('Show the iterations','반복 보기'));
    show.onclick=()=>{t.hidden=!t.hidden;show.setAttribute('aria-expanded',String(!t.hidden));show.textContent=t.hidden?word('Show the iterations','반복 보기'):word('Hide the iterations','반복 숨기기');};
    box.append(el('p',{},show),t);
  }
  if(te.length){
    const t=el('table',{className:'cad-thermoelastic'},el('caption',{},word('Thermoelastic heat by body (W, per time step)','바디별 열탄성 발열 (W, 시간 단계마다)')));
    t.append(el('tr',{},el('th',{},word('Body','바디')),el('th',{},word('Last step','마지막 단계')),el('th',{},word('Smallest','최소')),el('th',{},word('Largest','최대'))));
    for(const r of te){const f=r.series.filter(Number.isFinite);t.append(el('tr',{dataset:{body:r.body}},...[r.body,g(r.last),g(Math.min(...f)),g(Math.max(...f))].map(c=>el('td',{translate:false},c))));}
    box.append(t);
  }
  if(strain){const p=el('p',{className:'cad-thermal-strain'});cadText(p,{en:`Thermal strain from ${g(strain.min)} to ${g(strain.max)} over the tetrahedra.`,ko:`사면체의 열변형률 ${g(strain.min)}~${g(strain.max)}.`});box.append(p);}
  host.append(box);
  return box;
}
