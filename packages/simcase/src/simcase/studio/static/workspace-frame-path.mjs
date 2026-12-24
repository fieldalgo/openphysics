// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 3D frames: the large-displacement path (mechanics.frame_large_displacement3d) of a studio-frame-run-v1 record,
// written by frame_large.py: every state's load factor, stability, signed largest fibre stress and displacement; the
// other per-state arrays for the kept states; the critical points with their displacement. The slider runs over the
// states and shows each state's own number; λ is shown and never used as a key. Every number the page shows is a
// record value written with toPrecision(DIGITS). Each galerkin part is drawn straight between its displaced nodes.
import {fromB64,shown,words as frameWords,language} from './workspace-frame.mjs';

export const LARGE='mechanics.frame_large_displacement3d';
export const COMPONENT_NAMES=Object.freeze(['ux','uy','uz']);

export const PATH_STRINGS=Object.freeze({
 en:Object.freeze({kind_large:'Large displacement',state:'State',states:'States',load_factor:'Load factor λ',stability:'Stability',
  stable:'stable',unstable:'unstable ({count} negative eigenvalue(s))',not_determined:'not determined',
  stability_note:'Stability at each state: 0 negative eigenvalues of the symmetric tangent is stable, more is unstable; "not determined" when the count was not computed or could not be verified.',
  state_line:'State {k} of {last} · λ = {lam} · {stability}',
  sigma:'Signed σ at the place of the largest |σ|',sigma_at:'{value} Pa at {member}, node {node}, section point {point}',
  sigma_none:'not available',
  complete:'The path is complete: {count} states, last λ = {lam} ({reason}).',
  stopped:'The path stopped at λ = {lam} (state {k}) on its way to {target}: {reason}. The {count} states so far are shown; it is not complete.',
  stopped_first:'The path stopped before its first step: only the undeformed state (state 0) is shown. {reason}',
  reason_load_factors:'every load factor solved',reason_stop_load_factor:'its stop load factor reached',reason_stop_displacement:'its stop displacement reached',reason_max_steps:'max_steps reached',
  critical_points:'Critical points',critical_search_placed:'placed',critical_search_not_searched:'not searched',critical_search_load:'not placed under load control',
  critical_none:'none on the path',critical_row:'{kind} at λ = {lam}, between states {a} and {b}',limit:'limit point',bifurcation:'bifurcation',
  curve:'Load factor against displacement',curve_node:'Node',curve_component:'Component',
  curve_note:'Every state is a point of the curve; unstable stretches are drawn red and dashed; critical points are diamonds at their own displacement.',
  curve_label:'λ against {component} of node {node}: {count} states',
  parts_straight:'Parts drawn straight between their displaced nodes; split a member to see its bending.',
  kept_note:'All per-member values are kept for {kept} of {count} states (always the first and last, both ends of every critical point\'s bracket, every state a warning names, the largest |σ| and the largest λ); the displacement and λ of every state are kept.',
  not_kept:'State {k}\'s end forces and reactions are not kept in the record (the nearest kept states are {before} and {after}); its displacement and λ are.',
  part_ends:'End forces and moments of each galerkin part, in its own corotational axes',
  part_row_axes:'axes x̂ [{x}], ŷ [{y}], ẑ [{z}]',part:'part {part} of {parts}',
  reactions:'Reactions at state {k}',reactions_zero:'{count} held node(s) with every reaction component 0 at this state are not listed.',why_kept:'Kept because: {why}',warned:'Warnings at this state: {codes}',
  progress:'Solving: state {k}, λ = {lam}',progress_wait:'Solving: waiting for the first state',
  estimate_load:'{states} states of {members} galerkin members: about {seconds} s (from {lo} to {hi} s; estimated from runs on one machine). Studio runs a path for up to {bound} s.',
  estimate_arc:'About {per} s a state with {members} galerkin members (from {lo} to {hi} s; estimated from runs on one machine); the number of arc-length states is not known before the run. Studio stops the path after {bound} s and keeps the states so far.',
  end_state:'End state: {stability}',last_state:'last',
  probe_hint:'Point at a node to read its displacement at the state shown.',probe_node:'{node}, state {k}: u = [{u}] m'}),
 ko:Object.freeze({kind_large:'대변위',state:'상태',states:'상태',load_factor:'하중 계수 λ',stability:'안정성',
  stable:'안정',unstable:'불안정(음의 고유값 {count}개)',not_determined:'정해지지 않음',
  stability_note:'상태마다의 안정성: 대칭 접선의 음의 고유값이 0개면 안정, 그보다 많으면 불안정입니다. 그 수를 계산하지 않았거나 확인하지 못하면 "정해지지 않음"입니다.',
  state_line:'상태 {k}/{last} · λ = {lam} · {stability}',
  sigma:'|σ|가 가장 큰 곳의 부호 있는 σ',sigma_at:'{value} Pa, {member}, 절점 {node}, 단면점 {point}',
  sigma_none:'없음',
  complete:'경로가 끝까지 풀렸습니다: 상태 {count}개, 마지막 λ = {lam}({reason}).',
  stopped:'경로가 {target}(으)로 가던 중 λ = {lam}(상태 {k})에서 멈췄습니다: {reason}. 지금까지의 상태 {count}개를 보여 줍니다. 끝까지 풀린 경로가 아닙니다.',
  stopped_first:'경로가 첫 걸음 전에 멈췄습니다. 변형 전 상태(상태 0)만 보여 줍니다. {reason}',
  reason_load_factors:'모든 하중 계수를 풂',reason_stop_load_factor:'멈춤 하중 계수에 이름',reason_stop_displacement:'멈춤 변위에 이름',reason_max_steps:'max_steps에 이름',
  critical_points:'임계점',critical_search_placed:'위치를 정함',critical_search_not_searched:'찾지 않음',critical_search_load:'하중 제어에서는 위치를 정하지 않음',
  critical_none:'경로에 없음',critical_row:'λ = {lam}의 {kind}, 상태 {a}와 {b} 사이',limit:'극한점',bifurcation:'분기점',
  curve:'하중 계수-변위 곡선',curve_node:'절점',curve_component:'성분',
  curve_note:'모든 상태가 곡선의 점입니다. 불안정한 구간은 빨간 점선으로, 임계점은 그 변위 위의 마름모로 그립니다.',
  curve_label:'절점 {node}의 {component}에 대한 λ: 상태 {count}개',
  parts_straight:'조각은 변위한 절점 사이를 곧게 그립니다. 휨을 보려면 부재를 나누세요.',
  kept_note:'부재별 값은 상태 {count}개 중 {kept}개에 남깁니다(처음과 마지막, 모든 임계점 괄호의 두 끝, 경고가 가리키는 상태, |σ|와 λ가 가장 큰 상태는 늘 남김). 변위와 λ는 모든 상태에 남깁니다.',
  not_kept:'상태 {k}의 끝단력과 반력은 기록에 남기지 않았습니다(가장 가까운 남긴 상태는 {before}와 {after}). 변위와 λ는 남겼습니다.',
  part_ends:'각 조각의 끝단 힘과 모멘트(그 조각의 공회전 축 기준)',
  part_row_axes:'축 x̂ [{x}], ŷ [{y}], ẑ [{z}]',part:'{parts}조각 중 {part}번째',
  reactions:'상태 {k}의 반력',reactions_zero:'이 상태에서 반력 성분이 모두 0인 지지 절점 {count}개는 적지 않았습니다.',why_kept:'남긴 이유: {why}',warned:'이 상태의 경고: {codes}',
  progress:'푸는 중: 상태 {k}, λ = {lam}',progress_wait:'푸는 중: 첫 상태를 기다림',
  estimate_load:'나눈 조각 {members}개의 상태 {states}개: 약 {seconds}초({lo}~{hi}초, 한 기계에서 잰 실행으로 어림). Studio는 경로를 {bound}초까지 실행합니다.',
  estimate_arc:'나눈 조각 {members}개에서 상태 하나에 약 {per}초({lo}~{hi}초, 한 기계에서 잰 실행으로 어림). 호장법의 상태 수는 실행 전에 알 수 없습니다. Studio는 {bound}초 뒤에 경로를 멈추고 그때까지의 상태를 남깁니다.',
  end_state:'끝 상태: {stability}',last_state:'마지막',
  probe_hint:'절점을 가리키면 보이는 상태에서의 변위를 읽습니다.',probe_node:'{node}, 상태 {k}: u = [{u}] m'}),
});
export const words=(key,vars={})=>key in PATH_STRINGS.en?String(PATH_STRINGS[language()]?.[key]??PATH_STRINGS.en[key]).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??'')):frameWords(key,vars);

const decoded=new WeakMap();
/** The path of a large-displacement record as typed arrays (decoded once per record). */
export function decodePath(record){
 if(decoded.has(record))return decoded.get(record);
 const p=record.path,s=record.states,S=p.state_count,N=record.model.node_count;
 const out={count:S,nodes:N,loadFactor:fromB64(p.load_factor,Float64Array),negative:fromB64(p.negative_eigenvalue_count,Int32Array),
  stress:p.maximum_normal_stress===null?null:fromB64(p.maximum_normal_stress,Float64Array),place:fromB64(p.stress_place,Int32Array),
  displacement:fromB64(p.displacement,Float64Array),points:p.critical_points,pointDisplacement:fromB64(p.critical_point_displacement,Float64Array),
  stopReason:p.stop_reason,kept:s.kept,always:s.always,state:{}};
 for(const k of ['rotation','reaction_force','reaction_moment','end_force','end_moment','frame_transform'])out.state[k]=fromB64(s[k],Float64Array);
 decoded.set(record,out);return out;
}
/** A state's stability from its negative-eigenvalue count: 0 stable, > 0 unstable, -1 (or below) not determined. */
export function stabilityOf(count){
 if(!(count>=0))return {key:'not_determined',text:words('not_determined')};
 return count===0?{key:'stable',text:words('stable')}:{key:'unstable',count,text:words('unstable',{count})};
}
/** The runs of consecutive unstable states, [[first, last]], for the curve. */
export function unstableStretches(path){
 const out=[];let start=null;
 for(let k=0;k<path.count;k++){const u=path.negative[k]>0;if(u&&start===null)start=k;if(!u&&start!==null){out.push([start,k-1]);start=null;}}
 if(start!==null)out.push([start,path.count-1]);return out;
}
/** The curve of one node and component: [{state, u, lam, stability}] for every state, and the critical points
 * [{index, u, lam, kind}] at their own displacement. */
export function curve(path,node,component){
 const N=path.nodes,c=COMPONENT_NAMES.indexOf(component);
 const states=[];for(let k=0;k<path.count;k++)states.push({state:k,u:path.displacement[3*(k*N+node)+c],lam:path.loadFactor[k],stability:stabilityOf(path.negative[k]).key});
 const points=path.points.map((p,j)=>({index:j,u:path.pointDisplacement[3*(j*N+node)+c],lam:p.load_factor,kind:p.kind}));
 return {states,points};
}
/** The node the curve starts on: the node of the largest displacement at the last state, and its largest component. */
export function defaultCurve(path){
 const N=path.nodes,k=path.count-1;let best=0,node=0,comp=0;
 for(let a=0;a<N;a++)for(let c=0;c<3;c++){const v=Math.abs(path.displacement[3*(k*N+a)+c]);if(v>best){best=v;node=a;comp=c;}}
 return {node,component:COMPONENT_NAMES[comp]};
}
/** SVG polylines of the curve in a w × h box (y up): stable and not-determined stretches solid, unstable ones dashed. */
export function curveSvg(cv,{w=480,h=280,pad=40,marked=null}={}){
 const us=cv.states.map(s=>s.u).concat(cv.points.map(p=>p.u)),ls=cv.states.map(s=>s.lam).concat(cv.points.map(p=>p.lam));
 const lo=[Math.min(...us),Math.min(...ls,0)],hi=[Math.max(...us),Math.max(...ls)];
 const sx=v=>pad+(hi[0]>lo[0]?(v-lo[0])/(hi[0]-lo[0]):0.5)*(w-2*pad),sy=v=>h-pad-(hi[1]>lo[1]?(v-lo[1])/(hi[1]-lo[1]):0.5)*(h-2*pad);
 const segs=[];for(let k=0;k+1<cv.states.length;k++){const a=cv.states[k],b=cv.states[k+1],bad=a.stability==='unstable'&&b.stability==='unstable';
  segs.push(`<line x1="${sx(a.u).toFixed(2)}" y1="${sy(a.lam).toFixed(2)}" x2="${sx(b.u).toFixed(2)}" y2="${sy(b.lam).toFixed(2)}" ${bad?'stroke="#d1242f" stroke-dasharray="5 3" data-unstable':'stroke="#0969da"'} stroke-width="2"/>`);}
 const dots=cv.states.map(s=>`<circle cx="${sx(s.u).toFixed(2)}" cy="${sy(s.lam).toFixed(2)}" r="${s.state===marked?5:2}" fill="${s.stability==='unstable'?'#d1242f':s.stability==='stable'?'#0969da':'#6b7280'}" data-state="${s.state}"/>`);
 const diamonds=cv.points.map(p=>{const x=sx(p.u),y=sy(p.lam);return `<path d="M${(x-6).toFixed(2)} ${y.toFixed(2)}L${x.toFixed(2)} ${(y-6).toFixed(2)}L${(x+6).toFixed(2)} ${y.toFixed(2)}L${x.toFixed(2)} ${(y+6).toFixed(2)}Z" fill="none" stroke="#8250df" stroke-width="2" data-critical="${p.index}"/>`;});
 const axes=`<line x1="${pad}" y1="${h-pad}" x2="${w-pad}" y2="${h-pad}" stroke="#57606a"/><line x1="${pad}" y1="${pad}" x2="${pad}" y2="${h-pad}" stroke="#57606a"/>`+
  `<text x="${pad}" y="${h-pad+16}" font-size="11">${shown(lo[0])} m</text><text x="${w-pad}" y="${h-pad+16}" font-size="11" text-anchor="end">${shown(hi[0])} m</text>`+
  `<text x="${pad-4}" y="${h-pad}" font-size="11" text-anchor="end">${shown(lo[1])}</text><text x="${pad-4}" y="${pad+4}" font-size="11" text-anchor="end">${shown(hi[1])}</text>`;
 return `<svg viewBox="0 0 ${w} ${h}" width="100%" role="img" data-frame-curve>${axes}${segs.join('')}${dots.join('')}${diamonds.join('')}</svg>`;
}
/** The path's status line: complete, or stopped (never "complete" then), from the summary's values. */
export function statusLine(record,path){
 const v=record.values,last=path.count-1,lam=shown(path.loadFactor[last]);
 if(v.complete&&record.status!=='stopped')return words('complete',{count:path.count,lam,reason:words(`reason_${path.stopReason}`)});
 const s=v.stopped??{},target=s.target?.condition==='load_factor'||s.target?.condition==='stop_load_factor'?`λ = ${shown(s.target.value)}`:
  s.target?.condition==='stop_displacement'?`${s.target.component} = ${shown(s.target.value)} m (${s.target.node})`:s.target?.condition==='max_steps'?`max_steps ${s.target.value}`:'';
 if(path.count===1)return words('stopped_first',{reason:s.reason??''});
 return words('stopped',{lam,k:last,target,reason:s.reason??'',count:path.count});
}
/** The rows of one state: its number (of the last), λ, stability, signed σ at its place, why it is kept, warnings. */
export function stateRows(record,path,k){
 const m=record.model,st=stabilityOf(path.negative[k]),rows=[];
 rows.push({key:'state',label:words('state'),text:`${k} / ${path.count-1}`,value:k});
 rows.push({key:'load_factor',label:words('load_factor'),text:shown(path.loadFactor[k]),value:path.loadFactor[k],at:['path','load_factor',k]});
 rows.push({key:'stability',label:words('stability'),text:st.text,value:path.negative[k],at:['path','negative_eigenvalue_count',k]});
 if(path.stress===null)rows.push({key:'sigma',label:words('sigma'),text:words('sigma_none'),value:null});
 else{const [i,end,point]=[path.place[3*k],path.place[3*k+1],path.place[3*k+2]];
  rows.push({key:'sigma',label:words('sigma'),text:i<0?words('sigma_none'):words('sigma_at',{value:shown(path.stress[k]),member:partName(record,i),node:endNode(record,i,end),point}),value:path.stress[k],at:['path','maximum_normal_stress',k]});}
 const why=path.always[String(k)];
 if(why){const codes=why.filter(x=>/^[WIE]-/.test(x)),reasons=why.filter(x=>!/^[WIE]-/.test(x));
  if(reasons.length)rows.push({key:'why',label:'',text:words('why_kept',{why:reasons.join(', ')})});
  if(codes.length)rows.push({key:'warned',label:'',text:words('warned',{codes:codes.join(', ')}),codes});}
 return rows;
}
const memberDecoded=new WeakMap();
function elements(record){
 if(memberDecoded.has(record))return memberDecoded.get(record);
 const m=record.model,out={conn:fromB64(m.connectivity,Int32Array),of:fromB64(m.member_of_element,Int32Array),part:fromB64(m.element_part,Int32Array)};
 memberDecoded.set(record,out);return out;
}
/** "member, part k of n" of galerkin member i */
export function partName(record,i){const e=elements(record),k=e.of[i];return `${record.model.member_names[k]}, ${words('part',{part:e.part[2*i],parts:e.part[2*i+1]})}`;}
export function nodeName(record,a){const m=record.model;return (m.node_names_all??m.node_names)[a]??`#${a}`;}
function endNode(record,i,end){const e=elements(record);return nodeName(record,e.conn[2*i+end]);}
/** The end forces and moments of every galerkin part at kept state k, each with its corotational axes; null when the
 * state is not kept (then ``nearest`` names the kept states around it). */
export function partRows(record,path,k){
 const j=path.kept.indexOf(k);
 if(j<0){const before=[...path.kept].reverse().find(x=>x<k),after=path.kept.find(x=>x>k);return {kept:false,before,after};}
 const M=record.model.galerkin_members,f=path.state.end_force,mo=path.state.end_moment,fr=path.state.frame_transform,rows=[];
 for(let i=0;i<M;i++){const ax=r=>[0,1,2].map(c=>shown(fr[9*(j*M+i)+3*r+c])).join(', ');
  for(const end of [0,1]){const o=3*((j*M+i)*2+end);rows.push({element:i,part:partName(record,i),end:end?'end':'start',node:endNode(record,i,end),
   force:[0,1,2].map(c=>f[o+c]),moment:[0,1,2].map(c=>mo[o+c]),texts:[0,1,2].map(c=>shown(f[o+c])).concat([0,1,2].map(c=>shown(mo[o+c]))),
   axes:words('part_row_axes',{x:ax(0),y:ax(1),z:ax(2)})});}}
 return {kept:true,rows};
}
/** The reactions at kept state k at the held nodes of the summary: {rows: [{node, force[3], moment[3]}], zero: the
 * held nodes left out because every component is 0 there}, or null when the state is not kept. */
export function reactionRows(record,path,k){
 const j=path.kept.indexOf(k);if(j<0)return null;const N=path.nodes,held=Object.keys(record.values?.reactions?.nodes??{}),names=record.model.node_names;
 const all=held.map(name=>{const a=names.indexOf(name);return {node:name,force:[0,1,2].map(c=>path.state.reaction_force[3*(j*N+a)+c]),moment:[0,1,2].map(c=>path.state.reaction_moment[3*(j*N+a)+c])};});
 const rows=all.filter(r=>r.force.some(x=>x!==0)||r.moment.some(x=>x!==0));
 return {rows,zero:all.length-rows.length};
}
/** The displaced nodes of state k (x + scale u), and the parts as straight segments between them. */
export function deformedState(record,path,k,scale){
 const x=fromB64(record.model.nodes,Float64Array),N=path.nodes,p=new Float64Array(3*N);
 for(let a=0;a<3*N;a++)p[a]=x[a]+scale*path.displacement[3*k*N+a];
 const e=elements(record),M=record.model.galerkin_members,seg=new Float32Array(6*M);
 for(let i=0;i<M;i++){const a=3*e.conn[2*i],b=3*e.conn[2*i+1];seg.set([p[a],p[a+1],p[a+2],p[b],p[b+1],p[b+2]],6*i);}
 return {nodes:p,segments:seg};
}
/** The critical points' rows, and the search words ("not searched" when critical_points is false). */
export function criticalRows(record,path){
 const search=record.values.critical_point_search,key={placed:'critical_search_placed','not searched':'critical_search_not_searched','not placed under load control':'critical_search_load'}[search]??null;
 const rows=path.points.map((p,j)=>({index:j,text:words('critical_row',{kind:words(p.kind),lam:shown(p.load_factor),a:p.after_step,b:p.after_step+1})}));
 return {search:key?words(key):String(search),rows,none:search==='placed'&&!rows.length?words('critical_none'):null};
}
/** The page's estimate words with the range (half to twice the estimate). */
export function estimateText(e,members){
 if(!e)return '';
 const range=t=>({lo:shown(t/2),hi:shown(2*t)});
 if(e.control==='load')return words('estimate_load',{states:e.states,members,seconds:shown(e.seconds),...range(e.seconds),bound:shown(e.bound)});
 return words('estimate_arc',{per:shown(e.per_state),members,...range(e.per_state),bound:shown(e.bound)});
}
/** The probe's words at node a of state k: its name and its displacement. */
export const probeText=(record,path,k,a)=>words('probe_node',{node:nodeName(record,a),k,u:[0,1,2].map(c=>shown(path.displacement[3*(k*path.nodes+a)+c])).join(', ')});
export const progressText=p=>p?words('progress',{k:p.state,lam:shown(p.load_factor)}):words('progress_wait');
