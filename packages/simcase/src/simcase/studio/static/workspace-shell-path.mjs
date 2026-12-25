// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Shells with large deflection: the load path of a studio-shell-run-v1 record (shell_path.py writes it). Every state has its load
// factor, stability, displacement and support forces; the forces and moments per width are there for the kept states only, and a
// state without them says so and never shows another state's. Every number on the page is a record value written with DIGITS
// digits. A path that did not reach its end is called so, with who ended it, wherever it is shown: `ending`.
import {PATH,SIDES,entryOf,extentOf,f32,f64,heldOf,roundingOf,shown,siOf,supportRows,u32} from './workspace-shell.mjs';
import {chosenLanguage} from './workspace-warnings.mjs';

export const PATH_STRINGS=Object.freeze({
 en:Object.freeze({
  complete:'The path is complete: {count} states, the last one at λ = {lam}.',
  too_late:'Your stop came too late: the last state was already being solved.',
  stopped_user:'Stopped by you at state {k}, λ = {lam}, on the way to {target}. This is not a complete path: everything below is about states 0 to {k} only.',
  stopped_time:'Stopped by Studio after its time limit at state {k}, λ = {lam}, on the way to {target}. This is not a complete path: everything below is about states 0 to {k} only.',
  stopped_max_steps:'All allowed steps are used: the path ended at state {k}, λ = {lam}, on the way to {target}. This is not a complete path. Allow more steps in the row Path.',
  stopped_failed:'The step after state {k}, λ = {lam}, found no equilibrium, so the path ended on the way to {target}. This is not a complete path. The program says: {reason}',
  past_limit:'Given load factors cannot pass a limit point, and one may lie just beyond: the shell may snap there. Follow the path by arc length to see.',
  curve_peak:'The driving force peaks where it is largest in size, also when it is drawn below zero.',
  stopped_first_user:'Stopped by you before the first step. Only state 0 is here, the shell without its load; nothing is known about the load.',
  stopped_first_time:'Stopped by Studio after its time limit, before the first step. Only state 0 is here, the shell without its load; nothing is known about the load.',
  stopped_first_max_steps:'The path ended before the first step. Only state 0 is here, the shell without its load.',
  stopped_first_failed:'The first step found no equilibrium. Only state 0 is here, the shell without its load. The program says: {reason}',
  label_complete:'complete path',label_user:'not complete: stopped by you at state {k}',label_time:'not complete: stopped by Studio after its time limit at state {k}',
  label_max_steps:'not complete: all steps used at state {k}',label_failed:'not complete: no equilibrium after state {k}',
  run_done:'Run {n} complete: {count} states in {time} s.',run_stopped:'Run {n} stopped, {count} states kept: {label}.',
  state:'State',state_of:'{k} of {last}',load_factor:'Load factor λ',stability:'Stability',
  stable:'stable while {while_}',unstable:'unstable: {count} negative eigenvalue(s)',not_determined:'not determined',
  while_loads:'the loads act',while_held:'the values are held',
  doubt:'The step to this state is not certain: the path may have changed to another branch, or come back to an earlier state.',
  largest:'Largest displacement',energy:'Strain energy',warned:'Warnings that name this state',
  line:'State {k} of {last}, λ = {lam}, {stability}',
  curve:'Path curve',curve_x:'{component} of vertex {vertex} at ({place}) m, in m',curve_component:'Displacement',curve_axis:'Upright',
  axis_loads:'part of the given loads, λ',axis_held:'part of the given values, λ',axis_force:'force of the support on side {side}, {c} (N)',
  curve_note:'Each point is a solved state; the lines only join them. Click a point to go to its state.',
  curve_vertex_stop:'This vertex is the one that stops the path.',curve_vertex_force:'This vertex carries the first point force.',curve_vertex_most:'This vertex moves the most.',curve_vertex_picked:'You chose this vertex.',
  curve_pick:'Use the clicked vertex',legend_stable:'stable',legend_unstable:'unstable',legend_doubt:'not certain',legend_critical:'a limit point or a bifurcation lies within this step',legend_peak:'the driving force peaks within this step',legend_shown:'the state shown',
  limit:'limit point',bifurcation:'bifurcation',both:'limit point and bifurcation at once','limit or bifurcation':'limit point or bifurcation, not told apart at given load factors',
  between:'{kind} between state {a} (λ = {la}) and state {b} (λ = {lb}); negative eigenvalues {n0} → {n1}',
  between_heat:'{kind} between {la} and {lb} of the temperatures; negative eigenvalues {n0} → {n1}',
  highest:'Largest load factor of a stable state, before the first unstable state and the first step that is not certain',none:'none',
  highest_reached:'the path met no unstable state, so this is how far it went and not a strength',highest_held:'it holds only while the values are held',highest_peak:'pushed by a force, the shell jumps at the peak of the driving force',highest_doubt:'counted only up to state {k}: the step to state {next} is not certain, the shell may have jumped there',highest_none:'the temperatures alone make the shell unstable, before any load',
  critical:'Critical points',critical_none:'none found between the solved states',heat:'While the temperatures came up',peak:'Peak of the driving force',
  peak_text:'between λ = {la} and λ = {lb}: pushed by a force, the shell jumps there',end:'End state',ended:'How the path ended',states:'States, triangles',
  imperfection:'Imperfection at rest',imperfection_text:'{value}, half-waves x {x}, y {y}',
  true_scale:'The surface is drawn at its true deflection (scale 1).',bent:'Displacements count from the bent shape at rest, which state 0 shows.',
  not_kept:'State {k}: its forces and moments per width are not kept in the record, so the surface has no colours. The nearest kept states are {near}. Its displacement is kept.',
  range_path:'Colours: one range for all states',range_state:'Colours: the range of this state only',fix_range:'One colour range for all states',
  largest_principal:'largest principal value',smallest_principal:'smallest principal value',along:'along the material axis',across:'across the material axis',shear:'shear, material axes',
  magnitude:'magnitude',principal_note:'Principal values do not depend on an axis. Of an isotropic shell no components are shown, because the axis would be the program\'s own choice.',
  axis_note:'Components along and across the material axis [{axis}] of the document, laid onto each triangle and turned with it.',
  at_full:' at λ = 1',supports:'Supports at state {k}',summary:'The path',notes:'Notes',
  estimate:'About {per} s a state and {memory} GB (estimated from runs on one machine; it can take twice as long): in {minutes} minutes about {states} states. How many the path needs is not known before the run. Studio stops it after {seconds} s and keeps the states so far.',
  estimate_list:'You gave {given} load factors, more than fit in that time.',
  estimate_session:'A session with this run may pass the limit of {limit} MB and then cannot be saved. Use fewer cells or steps, or save the document.',
  progress_first:'Solving the first state · {t} of {seconds} s',progress:'State {k} solved, λ = {lam} · {t} of {seconds} s',
  progress_time:'Time limit reached: stopping after this state',progress_stopping:'Stopping after this state; the states so far are kept',
  other:'Studio is still solving a path that this page did not start or no longer knows: “{name}”, {t} s so far. No other run can start until it ends.',cancel_other:'Cancel that path',other_ended:'That path had already ended; nothing was cancelled.',
  left_dropped:'The path of the document opened before has ended; its result was not kept.',
  stable_note:'Stable means: among the shapes that the grid and the held sides allow. A model of a half or a quarter of a shell cannot tip to one side, so the whole shell may give way at a smaller load.',
  stop:'Stop and keep',cancel:'Cancel',cancelled:'The run was cancelled; nothing of it is kept.',
  probe:'Click the surface to read a value',probe_u:'u = [{u}] m at vertex {i}, state {k}',probe_value:'{title} ({component}) = {value} at {where}, state {k}',vertex:'vertex {i}',triangle:'triangle {i}'}),
 ko:Object.freeze({
  complete:'경로를 끝까지 풀었습니다: 상태 {count}개, 마지막 상태는 λ = {lam}.',
  too_late:'멈춤이 늦었습니다. 이미 마지막 상태를 풀고 있었습니다.',
  stopped_user:'{target}(으)로 가던 중 상태 {k}, λ = {lam}에서 사용자가 멈췄습니다. 끝까지 푼 경로가 아닙니다. 아래 내용은 모두 상태 0~{k}에만 해당합니다.',
  stopped_time:'{target}(으)로 가던 중 상태 {k}, λ = {lam}에서 Studio가 시간 제한으로 멈췄습니다. 끝까지 푼 경로가 아닙니다. 아래 내용은 모두 상태 0~{k}에만 해당합니다.',
  stopped_max_steps:'허용한 걸음을 모두 써서 {target}(으)로 가던 중 상태 {k}, λ = {lam}에서 경로가 끝났습니다. 끝까지 푼 경로가 아닙니다. 경로 줄에서 걸음 수를 늘리세요.',
  stopped_failed:'상태 {k}, λ = {lam} 다음 걸음에서 평형을 찾지 못해 {target}(으)로 가던 경로가 끝났습니다. 끝까지 푼 경로가 아닙니다. 프로그램의 말: {reason}',
  past_limit:'정한 하중 계수로는 극한점을 지나갈 수 없고, 바로 뒤에 극한점이 있을 수 있습니다. 그렇다면 셸은 그곳에서 뛰어넘습니다. 호장법으로 따라가 확인하세요.',
  curve_peak:'미는 힘의 봉우리는 힘의 크기가 가장 큰 곳입니다. 0 아래로 그려질 때도 같습니다.',
  stopped_first_user:'첫 걸음 전에 사용자가 멈췄습니다. 하중을 받기 전의 셸인 상태 0만 있으며, 하중에 대해서는 알 수 있는 것이 없습니다.',
  stopped_first_time:'첫 걸음 전에 Studio가 시간 제한으로 멈췄습니다. 하중을 받기 전의 셸인 상태 0만 있으며, 하중에 대해서는 알 수 있는 것이 없습니다.',
  stopped_first_max_steps:'첫 걸음 전에 경로가 끝났습니다. 하중을 받기 전의 셸인 상태 0만 있습니다.',
  stopped_first_failed:'첫 걸음에서 평형을 찾지 못했습니다. 하중을 받기 전의 셸인 상태 0만 있습니다. 프로그램의 말: {reason}',
  label_complete:'끝까지 푼 경로',label_user:'미완성: 상태 {k}에서 사용자가 멈춤',label_time:'미완성: 상태 {k}에서 Studio가 시간 제한으로 멈춤',
  label_max_steps:'미완성: 상태 {k}에서 걸음을 모두 씀',label_failed:'미완성: 상태 {k} 다음에 평형을 찾지 못함',
  run_done:'Run {n} 완료: 상태 {count}개, {time}초.',run_stopped:'Run {n} 멈춤, 상태 {count}개를 남김. {label}.',
  state:'상태',state_of:'0~{last} 가운데 {k}',load_factor:'하중 계수 λ',stability:'안정성',
  stable:'안정({while_} 동안)',unstable:'불안정: 음의 고유값 {count}개',not_determined:'정해지지 않음',
  while_loads:'하중이 작용하는',while_held:'값을 붙들고 있는',
  doubt:'이 상태로 온 걸음은 확실하지 않습니다. 경로가 다른 가지로 옮겨 갔거나 앞의 상태로 되돌아왔을 수 있습니다.',
  largest:'가장 큰 변위',energy:'변형 에너지',warned:'이 상태를 가리키는 경고',
  line:'상태 {k} / {last}, λ = {lam}, {stability}',
  curve:'경로 곡선',curve_x:'절점 {vertex}의 {component}, 위치 ({place}) m, 단위 m',curve_component:'변위',curve_axis:'세로축',
  axis_loads:'주어진 하중에 대한 비율 λ',axis_held:'주어진 값에 대한 비율 λ',axis_force:'변 {side}의 지지가 주는 힘, {c} (N)',
  curve_note:'점은 푼 상태이고, 선은 점을 이었을 뿐입니다. 점을 누르면 그 상태로 갑니다.',
  curve_vertex_stop:'경로를 멈추는 기준 절점입니다.',curve_vertex_force:'첫 집중력을 받는 절점입니다.',curve_vertex_most:'가장 많이 움직인 절점입니다.',curve_vertex_picked:'직접 고른 절점입니다.',
  curve_pick:'누른 절점 쓰기',legend_stable:'안정',legend_unstable:'불안정',legend_doubt:'확실하지 않음',legend_critical:'이 걸음 안에 극한점이나 분기점이 있음',legend_peak:'이 걸음 안에서 미는 힘이 가장 커짐',legend_shown:'보이는 상태',
  limit:'극한점',bifurcation:'분기점',both:'극한점이자 분기점','limit or bifurcation':'극한점 또는 분기점(정한 하중 계수에서는 구별하지 못함)',
  between:'{kind}: 상태 {a}(λ = {la})와 상태 {b}(λ = {lb}) 사이, 음의 고유값 {n0} → {n1}',
  between_heat:'{kind}: 온도의 {la}배와 {lb}배 사이, 음의 고유값 {n0} → {n1}',
  highest:'처음 불안정한 상태와 처음 확실하지 않은 걸음보다 앞선, 안정한 상태의 가장 큰 하중 계수',none:'없음',
  highest_reached:'경로가 불안정한 상태를 만나지 않았으므로 경로가 간 데까지이며 강도가 아님',highest_held:'값을 붙들고 있는 동안에만 맞음',highest_peak:'힘으로 밀면 셸이 미는 힘의 봉우리에서 뛰어넘음',highest_doubt:'상태 {k}까지만 셈. 상태 {next}(으)로 간 걸음이 확실하지 않아 셸이 그곳에서 뛰어넘었을 수 있음',highest_none:'하중을 받기 전에 온도만으로 이미 불안정함',
  critical:'임계점',critical_none:'푼 상태들 사이에서 찾지 못함',heat:'온도가 오르는 동안',peak:'미는 힘의 봉우리',
  peak_text:'λ = {la}와 λ = {lb} 사이: 힘으로 밀면 셸이 그곳에서 뛰어넘음',end:'끝 상태',ended:'경로가 끝난 까닭',states:'상태, 삼각형',
  imperfection:'하중이 없을 때의 결함',imperfection_text:'{value}, 반파 수 x {x}, y {y}',
  true_scale:'면은 실제 처짐 그대로(배율 1) 그립니다.',bent:'변위는 하중이 없을 때의 굽은 모양에서 잽니다. 그 모양이 상태 0입니다.',
  not_kept:'상태 {k}: 폭당 힘과 모멘트를 기록에 남기지 않아 면에 색이 없습니다. 가장 가까운 남긴 상태는 {near}입니다. 변위는 남겼습니다.',
  range_path:'색: 모든 상태에 같은 범위',range_state:'색: 이 상태만의 범위',fix_range:'모든 상태에 같은 색 범위',
  largest_principal:'가장 큰 주값',smallest_principal:'가장 작은 주값',along:'재료 축 방향',across:'재료 축에 직각',shear:'전단(재료 축)',
  magnitude:'크기',principal_note:'주값은 축과 관계없습니다. 등방성 셸의 성분은 보이지 않습니다. 축이 프로그램이 고른 것이기 때문입니다.',
  axis_note:'문서의 재료 축 [{axis}]을 삼각형마다 눕혀 함께 돌린 방향과 그 직각 방향의 성분입니다.',
  at_full:', λ = 1에서',supports:'상태 {k}의 지지',summary:'경로',notes:'참고',
  estimate:'상태 하나에 약 {per}초, 메모리 약 {memory} GB(한 기계에서 잰 실행으로 어림, 두 배까지 걸릴 수 있음): {minutes}분에 약 {states}개. 경로에 상태가 몇 개 필요한지는 실행 전에 알 수 없습니다. Studio는 {seconds}초 뒤에 멈추고 그때까지의 상태를 남깁니다.',
  estimate_list:'하중 계수를 {given}개 주셔서 그 시간 안에 다 풀지 못할 것입니다.',
  estimate_session:'이 실행이 든 세션은 한도 {limit} MB를 넘어 저장하지 못할 수 있습니다. 칸이나 걸음을 줄이거나 문서를 저장하세요.',
  progress_first:'첫 상태를 푸는 중 · {t} / {seconds}초',progress:'상태 {k} 풀었음, λ = {lam} · {t} / {seconds}초',
  progress_time:'시간 제한에 이르러 이 상태까지만 풀고 멈춥니다',progress_stopping:'이 상태까지만 풀고 멈춥니다. 지금까지의 상태는 남습니다',
  other:'이 화면이 시작하지 않았거나 더는 모르는 경로를 Studio가 아직 풀고 있습니다: “{name}”, {t}초째. 끝날 때까지 다른 실행을 시작할 수 없습니다.',cancel_other:'그 경로 취소',other_ended:'그 경로는 이미 끝나 있었습니다. 취소한 것이 없습니다.',
  left_dropped:'앞에 열었던 문서의 경로가 끝났습니다. 그 결과는 남기지 않았습니다.',
  stable_note:'안정은 격자와 고정한 변이 허용하는 모양 가운데서 안정하다는 뜻입니다. 셸의 절반이나 4분의 1만 푼 모형은 한쪽으로 기울 수 없으므로, 전체 셸은 더 작은 하중에서 무너질 수 있습니다.',
  stop:'멈추고 남기기',cancel:'취소',cancelled:'실행을 취소했습니다. 남긴 것이 없습니다.',
  probe:'면을 눌러 값을 읽으세요',probe_u:'절점 {i}, 상태 {k}: u = [{u}] m',probe_value:'{where}, 상태 {k}: {title} ({component}) = {value}',vertex:'절점 {i}',triangle:'삼각형 {i}'}),
});
export const pathWords=(key,vars={})=>String(PATH_STRINGS[chosenLanguage()][key]??PATH_STRINGS.en[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const P=pathWords,XYZ=['x','y','z'];
export const isPath=record=>record?.kind===PATH;
export const COMPONENTS_U=Object.freeze(['ux','uy','uz']);

// -- the record's arrays, decoded once
const i32=b64=>new Int32Array(u32(b64).buffer),decoded=new WeakMap();
const TRIANGLE={membrane_force_per_width:3,moment_per_width:3,shear_force_per_width:2};
export function decodePath(record){
 if(decoded.has(record))return decoded.get(record);
 const p=record.path,m=record.mesh,S=p.state_count,N=m.node_count,T=m.triangle_count,K=p.support_names.length,kept=record.states.kept;
 const out={count:S,last:S-1,nodes:N,triangleCount:T,x:f64(m.nodes),triangles:u32(m.triangles),lam:f64(p.load_factor),negative:i32(p.negative_eigenvalue_count),
  u:f64(p.displacement),largest:f64(p.maximum_displacement),energy:f64(p.strain_energy),names:p.support_names,force:f64(p.support_force),moment:f64(p.support_moment),
  kept,always:record.states.always,fields:{},axis:record.laminate_axis?f64(record.laminate_axis):null,held:record.values.load_factor_scales==='held values'};
 for(const k of Object.keys(TRIANGLE))out.fields[k]=f32(record.states[k]);
 const want=[[out.x,3*N],[out.triangles,3*T],[out.lam,S],[out.negative,S],[out.u,3*S*N],[out.largest,S],[out.energy,S],[out.force,3*S*K],[out.moment,3*S*K],
  ...Object.entries(TRIANGLE).map(([k,c])=>[out.fields[k],c*T*kept.length]),...(out.axis?[[out.axis,2*T]]:[])];
 if(!(S>0)||want.some(([a,n])=>a.length!==n)||kept.some((k,j)=>!Number.isInteger(k)||k<0||k>=S||(j&&k<=kept[j-1])))throw new Error('This path\'s record does not hold together: an array has another length than its states and triangles need.');
 const v=record.values,step=k=>k>=1&&k<S;
 out.doubt=new Set([...(v.unsure_steps??[]),...(v.came_back?[v.came_back[0]]:[])].filter(step));
 out.marks=(v.critical_points??[]).map((c,index)=>({kind:'critical',index,a:c.after_step,b:c.after_step+1,what:c.kind}));
 const peak=v.force_past_peak?.bracket.load_factor.values;
 if(peak)for(let k=0;k+1<S;k++)if(out.lam[k]===peak[0]&&out.lam[k+1]===peak[1])out.marks.push({kind:'peak',index:0,a:k,b:k+1,what:'peak'});
 out.size=extentOf(record);const most=a=>a.reduce((s,x)=>Math.max(s,Math.abs(x)),0);
 out.least=roundingOf(most(out.force),most(out.moment),out.size);
 decoded.set(record,out);return out;
}

// -- how it ended
const targetText=t=>!t?'':t.condition==='stop_displacement'?`${t.component} = ${shown(t.value)} m`:`λ = ${shown(t.value)}`;
/** {by, complete, label, text}: a path is complete only when its record says so in every place; `by` is who ended the others:
 * user, time, max_steps or failed. `label` goes beside the curve, the view and the tables. */
export function ending(record){
 const p=decodePath(record),v=record.values,k=p.last,lam=shown(p.lam[k]);
 if(record.status==='done'&&v.complete===true&&record.path.stopped_by===null)
  return {by:null,complete:true,label:P('label_complete'),text:P('complete',{count:p.count,lam})+(record.stop_came_too_late?` ${P('too_late')}`:'')};
 const by=['user','time','max_steps'].includes(record.path.stopped_by)?record.path.stopped_by:'failed';
 return {by,complete:false,label:P(`label_${by}`,{k}),text:P(k?`stopped_${by}`:`stopped_first_${by}`,{k,lam,target:targetText(v.stopped?.target),reason:(v.stopped?.reason??'').replace(/([^.!?])$/,'$1.')})+(by==='failed'&&v.control==='load'?` ${P('past_limit')}`:'')};
}
/** Whether a path's record says the same of its end everywhere; a session with another one is refused. */
export function endAgrees(record){
 const by=record.path.stopped_by,c=record.values.complete;
 return record.status==='done'?c===true&&by===null:record.status==='stopped'&&c===false&&['user','time','max_steps','failed'].includes(by);
}

// -- one state
export function stabilityText(p,k){const n=p.negative[k];return n<0?P('not_determined'):n===0?P('stable',{while_:P(p.held?'while_held':'while_loads')}):P('unstable',{count:n});}
export const stateLine=(record,k)=>{const p=decodePath(record);return P('line',{k,last:p.last,lam:shown(p.lam[k]),stability:stabilityText(p,k)});};
export function stateRows(record,k){
 const p=decodePath(record),rows=[[P('state'),P('state_of',{k,last:p.last})],[P('load_factor'),shown(p.lam[k])],[P('stability'),stabilityText(p,k)],
  [P('largest'),`${shown(p.largest[k])} m`],[P('energy'),`${shown(p.energy[k])} J`]];
 const codes=(p.always[String(k)]??[]).filter(w=>/^[WE]-/.test(w));if(codes.length)rows.push([P('warned'),codes.join(', ')]);
 if(p.doubt.has(k))rows.push(['⚠',P('doubt')]);
 return rows;
}
/** The force and moment of each side's support at state k; what is rounding is judged by the largest of the whole path. */
export function stateSupports(record,k){
 const p=decodePath(record),K=p.names.length,at=(a,j)=>Array.from(a.subarray(3*(k*K+j),3*(k*K+j)+3));
 const sides=Object.fromEntries(p.names.map((s,j)=>[s,{support_force:{values:at(p.force,j),unit:'N'},support_moment:{values:at(p.moment,j),unit:'N m'}}]));
 return supportRows(record.document,sides,p.least,p.held?P('at_full'):'');
}

// -- the curve
/** The vertex at a position of the document: the nearest one, as an imperfection moves them a little. */
function vertexNear(p,at){
 let best=0,least=Infinity;for(let i=0;i<p.nodes;i++){const d=Math.hypot(p.x[3*i]-at[0],p.x[3*i+1]-at[1],p.x[3*i+2]-at[2]);if(d<least){least=d;best=i;}}
 return best;
}
/** Where the curve starts, fixed when the run ends: the vertex that stops the path, else the one of the first point force, else the
 * one that moved most in any state; with the component given or the largest there. When held values grow, upright is the force of
 * the support on the side that they move, because λ against a moved side is a straight line. {vertex, component, axis, why} */
export function startCurve(record){
 const p=decodePath(record),{e}=entryOf(record.document),stop=e.path?.arc_length?.stop_displacement,metres=q=>q.map(t=>siOf(t,'length'));
 const most=v=>{let c=0,m=-1;for(let k=0;k<p.count;k++)for(let q=0;q<3;q++){const x=Math.abs(p.u[3*(k*p.nodes+v)+q]);if(x>m){m=x;c=q;}}return COMPONENTS_U[c];};
 const axis=!p.held?'lambda':SIDES.flatMap(s=>Object.entries(heldOf(record.document,s).values).filter(([c,t])=>COMPONENTS_U.includes(c)&&siOf(t,'held_displacement')!==0).map(([c])=>`${s}.${c[1]}`))[0]??'lambda';
 if(stop)return {vertex:vertexNear(p,metres(stop.position)),component:stop.component,axis,why:'stop'};
 const force=e.point_forces?.[0];
 if(force){const vertex=vertexNear(p,metres(force.position));return {vertex,component:most(vertex),axis,why:'force'};}
 let vertex=0,best=-1;for(let i=0;i<p.count*p.nodes;i++){const m=Math.hypot(p.u[3*i],p.u[3*i+1],p.u[3*i+2]);if(m>best){best=m;vertex=i%p.nodes;}}
 return {vertex,component:most(vertex),axis,why:'most'};
}
/** What the upright axis can show: λ, and with held values that grow the force of each side's support. [[key, words]] */
export function curveAxes(record){
 const p=decodePath(record),out=[['lambda',P(p.held?'axis_held':'axis_loads')]];
 if(p.held)for(const side of SIDES.filter(s=>p.names.includes(s)))for(const c of XYZ)out.push([`${side}.${c}`,P('axis_force',{side,c})]);
 return out;
}
export const placeText=(p,v)=>[0,1,2].map(c=>shown(p.x[3*v+c])).join(', ');
/** The points and steps of the curve: every state a point; a step is stable, unstable or in doubt, and marked where a critical point
 * or the force's peak lies within it, because the engine gives no load factor of its own for those. A step between a stable and an unstable state is neither. */
export function curveOf(record,{vertex,component,axis}){
 const p=decodePath(record),c=COMPONENTS_U.indexOf(component),K=p.names.length;
 let y=k=>p.lam[k];
 if(axis!=='lambda'){const [side,q]=axis.split('.'),j=p.names.indexOf(side),r=XYZ.indexOf(q);y=k=>p.force[3*(k*K+j)+r];}
 const points=Array.from({length:p.count},(_,k)=>({state:k,x:p.u[3*(k*p.nodes+vertex)+c],y:y(k),negative:p.negative[k]}));
 const steps=points.slice(1).map((b,k)=>({a:k,b:k+1,kind:p.doubt.has(k+1)||points[k].negative<0||b.negative<0?'doubt':points[k].negative>0!==b.negative>0?'change':b.negative>0?'unstable':'stable'}));
 return {points,steps,marks:p.marks,xLabel:P('curve_x',{component,vertex,place:placeText(p,vertex)}),yLabel:curveAxes(record).find(([k])=>k===axis)[1]};
}
/** Round tick values within [lo, hi]. */
export function ticks(lo,hi,want=5){
 if(!(hi>lo))return [lo];const raw=(hi-lo)/want,p=10**Math.floor(Math.log10(raw)),step=[1,2,5,10].map(m=>m*p).find(s=>s>=raw*0.999);
 const out=[];for(let i=Math.ceil(lo/step-1e-9);i*step<=hi+1e-9*step;i++)out.push(Number((i*step).toPrecision(12)));return out;
}
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
const BOX={w:430,h:300,left:62,right:14,top:14,bottom:44};
/** Where a value lies in the drawing: {x(v), y(v)} of a curve. */
export function curveScale(cv){
 const span=vs=>{let lo=Math.min(0,...vs),hi=Math.max(0,...vs);if(hi===lo)hi=lo+1;const m=0.04*(hi-lo);return [lo-m,hi+m];};
 const [x0,x1]=span(cv.points.map(p=>p.x)),[y0,y1]=span(cv.points.map(p=>p.y)),b=BOX;
 return {x0,x1,y0,y1,x:v=>b.left+(v-x0)/(x1-x0)*(b.w-b.left-b.right),y:v=>b.h-b.bottom-(v-y0)/(y1-y0)*(b.h-b.top-b.bottom)};
}
const STEP={change:'stroke="#8c959f" stroke-width="2"',stable:'stroke="#0969da" stroke-width="2"',unstable:'stroke="#c62828" stroke-width="2" stroke-dasharray="7 4"',doubt:'stroke="#57606a" stroke-width="2.5" stroke-dasharray="1.5 6" stroke-linecap="round"'};
const MARK={critical:'#8250df',peak:'#bf6a02'};
export function curveSvg(cv,label){
 const s=curveScale(cv),b=BOX,f=v=>v.toFixed(2),line=(a,q,extra)=>`<line x1="${f(s.x(a.x))}" y1="${f(s.y(a.y))}" x2="${f(s.x(q.x))}" y2="${f(s.y(q.y))}" ${extra}/>`;
 let g='';
 for(const v of ticks(s.x0,s.x1))g+=`<line x1="${f(s.x(v))}" y1="${b.top}" x2="${f(s.x(v))}" y2="${b.h-b.bottom}" stroke="${v===0?'#8c959f':'#e5eaf0'}"/><text x="${f(s.x(v))}" y="${b.h-b.bottom+14}" font-size="11" text-anchor="middle">${v}</text>`;
 for(const v of ticks(s.y0,s.y1))g+=`<line x1="${b.left}" y1="${f(s.y(v))}" x2="${b.w-b.right}" y2="${f(s.y(v))}" stroke="${v===0?'#8c959f':'#e5eaf0'}"/><text x="${b.left-5}" y="${f(s.y(v)+4)}" font-size="11" text-anchor="end">${v}</text>`;
 for(const m of cv.marks)g+=line(cv.points[m.a],cv.points[m.b],`stroke="${MARK[m.kind]}" stroke-width="11" stroke-opacity="0.35" stroke-linecap="round" data-mark="${m.kind}" data-from="${m.a}"`);
 for(const t of cv.steps)g+=line(cv.points[t.a],cv.points[t.b],`${STEP[t.kind]} data-step="${t.b}" data-kind="${t.kind}"`);
 for(const p of cv.points)g+=`<circle cx="${f(s.x(p.x))}" cy="${f(s.y(p.y))}" r="3" fill="${p.negative>0?'#c62828':p.negative<0?'#57606a':'#0969da'}" data-state="${p.state}"><title>${esc(P('state'))} ${p.state}</title></circle>`;
 g+=`<circle r="7" fill="none" stroke="#1f2328" stroke-width="2.5" data-shell-marker/>`;
 return `<svg class="shell-curve" viewBox="0 0 ${b.w} ${b.h}" role="img" aria-label="${esc(label)}" data-shell-curve>${g}<text x="${(b.left+b.w-b.right)/2}" y="${b.h-10}" font-size="11.5" text-anchor="middle">${esc(cv.xLabel)}</text>`+
  `<text transform="translate(13 ${(b.top+b.h-b.bottom)/2}) rotate(-90)" font-size="11.5" text-anchor="middle">${esc(cv.yLabel)}</text></svg>`;
}
/** The curve's legend: only what the curve shows. [[style key, words]] */
export function legendOf(cv){
 const has=k=>cv.steps.some(s=>s.kind===k),out=['stable','unstable','doubt'].filter(has).map(k=>[k,P(`legend_${k}`)]);
 for(const k of ['critical','peak'])if(cv.marks.some(m=>m.kind===k))out.push([k,P(`legend_${k}`)]);
 return [...out,['shown',P('legend_shown')]];
}

// -- the fields on the surface
/** [{name, where, unit, components}]: displacement of every state; forces and moments per width by their principal values, and for
 * a laminate also along the document's material axis. */
export function pathFieldsOf(record){
 const p=decodePath(record),unit=record.units,two=p.axis?['along','across']:[];
 return [{name:'displacement',where:'nodes',unit:unit.displacement??'m',components:['magnitude',...XYZ]},
  ...['membrane_force_per_width','moment_per_width'].map(name=>({name,where:'triangles',unit:unit[name],components:['largest_principal','smallest_principal',...two,...(p.axis?['shear']:[])]})),
  {name:'shear_force_per_width',where:'triangles',unit:unit.shear_force_per_width,components:['magnitude',...two]}];
}
/** Values of a field at state k, per vertex or triangle; null when the record does not keep that state's. */
export function pathValues(record,k,name,component){
 const p=decodePath(record);
 if(name==='displacement'){
  const out=new Float64Array(p.nodes),o=3*k*p.nodes,c=XYZ.indexOf(component);
  for(let i=0;i<p.nodes;i++)out[i]=c<0?Math.hypot(p.u[o+3*i],p.u[o+3*i+1],p.u[o+3*i+2]):p.u[o+3*i+c];
  return out;
 }
 const j=p.kept.indexOf(k);if(j<0)return null;
 const T=p.triangleCount,size=TRIANGLE[name],a=p.fields[name],o=size*j*T,out=new Float64Array(T);
 for(let t=0;t<T;t++){
  const q=o+size*t,n1=a[q],n2=a[q+1],n12=size===3?a[q+2]:0,c=p.axis?p.axis[2*t]:1,s=p.axis?p.axis[2*t+1]:0;
  if(component==='magnitude')out[t]=Math.hypot(n1,n2);
  else if(component==='largest_principal')out[t]=(n1+n2)/2+Math.hypot((n1-n2)/2,n12);
  else if(component==='smallest_principal')out[t]=(n1+n2)/2-Math.hypot((n1-n2)/2,n12);
  else if(size===2)out[t]=component==='along'?c*n1+s*n2:-s*n1+c*n2;
  else out[t]=component==='along'?c*c*n1+s*s*n2+2*c*s*n12:component==='across'?s*s*n1+c*c*n2-2*c*s*n12:c*s*(n2-n1)+(c*c-s*s)*n12;
 }
 return out;
}
const rangeOf=values=>{let lo=Infinity,hi=-Infinity;for(const v of values){if(v<lo)lo=v;if(v>hi)hi=v;}return [lo,hi];},ranges=new WeakMap();
/** [least, largest] of a field over every state that has it. */
export function pathRange(record,name,component){
 if(!ranges.has(record))ranges.set(record,new Map());const known=ranges.get(record),key=`${name}|${component}`;
 if(!known.has(key)){let lo=Infinity,hi=-Infinity;const p=decodePath(record);
  for(const k of name==='displacement'?Array.from({length:p.count},(_,i)=>i):p.kept){const [a,b]=rangeOf(pathValues(record,k,name,component));lo=Math.min(lo,a);hi=Math.max(hi,b);}
  known.set(key,[lo,hi]);}
 return known.get(key);
}
const geometry=new WeakMap();
/** What the view needs once per path: the triangles' distinct edges and the box that holds every state. */
export function pathGeometry(record){
 if(geometry.has(record))return geometry.get(record);
 const p=decodePath(record),seen=new Set(),lines=[],lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let t=0;t<p.triangleCount;t++)for(let q=0;q<3;q++){const a=p.triangles[3*t+q],b=p.triangles[3*t+(q+1)%3],key=a<b?a*p.nodes+b:b*p.nodes+a;if(!seen.has(key)){seen.add(key);lines.push(a,b);}}
 for(let k=0;k<p.count;k++)for(let i=0;i<p.nodes;i++)for(let c=0;c<3;c++){const v=p.x[3*i+c]+p.u[3*(k*p.nodes+i)+c];if(v<lo[c])lo[c]=v;if(v>hi[c])hi[c]=v;}
 const out={lines:Uint32Array.from(lines),box:{lo,hi}};geometry.set(record,out);return out;
}
/** The drawing model of state k, at its true deflection. `values` is null when the state's values are not kept. */
export function pathModel(record,k,name,component,fixed=true){
 const p=decodePath(record),spec=pathFieldsOf(record).find(f=>f.name===name),values=pathValues(record,k,name,component),o=3*k*p.nodes,positions=new Float64Array(3*p.nodes);
 for(let i=0;i<3*p.nodes;i++)positions[i]=p.x[i]+p.u[o+i];
 const range=values===null?null:fixed?pathRange(record,name,component):rangeOf(values);
 return {state:k,positions,triangles:p.triangles,values,where:spec.where,unit:spec.unit,min:range?.[0]??0,max:range?.[1]??0,...pathGeometry(record),
  bar:range?{min:`${shown(range[0])} ${spec.unit}`,max:`${shown(range[1])} ${spec.unit}`}:null};
}
export function notKeptText(record,k){
 const p=decodePath(record),before=p.kept.filter(x=>x<k).at(-1),after=p.kept.find(x=>x>k);
 return P('not_kept',{k,near:[before,after].filter(x=>x!==undefined).join(', ')});
}
/** The words of a click: the vertex's displacement and the field's value there, both at the state shown. */
export function pathProbe(record,k,name,component,hit,title){
 const p=decodePath(record),o=3*(k*p.nodes+hit.vertex),out=[P('probe_u',{u:[0,1,2].map(c=>shown(p.u[o+c])).join(', '),i:hit.vertex,k})];
 const spec=pathFieldsOf(record).find(f=>f.name===name),values=pathValues(record,k,name,component),nodes=spec.where==='nodes',i=nodes?hit.vertex:hit.triangle;
 if(values!==null)out.push(P('probe_value',{title,component:componentWords(component),value:`${shown(values[i])} ${spec.unit}`,where:P(nodes?'vertex':'triangle',{i}),k}));
 return out.join(' · ');
}
export const componentWords=c=>XYZ.includes(c)?c:P(c);

// -- the tables
/** The rows about the whole path, or about its states so far. */
export function pathRows(record){
 const p=decodePath(record),v=record.values,lam=q=>shown(q);
 const kind=c=>P(c.kind),ends=c=>c.bracket.load_factor.values.map(lam),n=c=>({n0:c.negative_eigenvalue_counts[0],n1:c.negative_eigenvalue_counts[1]});
 const end=ending(record),rows=[[P('ended'),end.text],[P('states'),`${p.count}, ${p.triangleCount}`]];
 const highest=v.highest_stable_load_factor,unstable=p.negative.findIndex(n=>n>0),first=v.unsure_steps?.length?Math.min(...v.unsure_steps):null,why=[];
 // as the engine counts: the states before the first unstable one and before the first step in doubt
 if(!highest)why.push(P('highest_none'));
 else{
  if(first!==null&&(unstable<0||first<=unstable))why.push(P('highest_doubt',{k:first-1,next:first}));
  else if(unstable<0)why.push(P('highest_reached'));
  if(p.held)why.push(P('highest_held'));
  if(v.force_past_peak)why.push(P('highest_peak'));
 }
 rows.push([P('highest'),(highest?lam(highest.value):P('none'))+(why.length?` (${why.join('; ')})`:'')]);
 if(v.temperature_critical_points?.length)for(const c of v.temperature_critical_points){const [la,lb]=ends(c);rows.push([P('heat'),P('between_heat',{kind:kind(c),la,lb,...n(c)})]);}
 if(v.critical_points?.length)for(const c of v.critical_points){const [la,lb]=ends(c);rows.push([P('critical'),P('between',{kind:kind(c),a:c.after_step,b:c.after_step+1,la,lb,...n(c)})]);}
 else rows.push([P('critical'),P('critical_none')]);
 if(v.force_past_peak){const [la,lb]=v.force_past_peak.bracket.load_factor.values.map(lam);rows.push([P('peak'),P('peak_text',{la,lb})]);}
 rows.push([P('end'),stateLine(record,p.last)]);
 const im=v.imperfection;if(im)rows.push([P('imperfection'),P('imperfection_text',{value:`${shown(im.amplitude.value)} ${im.amplitude.unit}`,x:im.half_waves.x??0,y:im.half_waves.y??0})]);
 return rows;
}
/** The run's notes, without those that the rows above say already. */
const SAID=['no_instability','step_not_certain','end_stable','end_unstable','unstable_before_load','force_past_peak'];
export const pathNotes=record=>(record.values.notes??[]).filter(n=>!SAID.includes(n.topic)).map(n=>n[chosenLanguage()]??n.en);
export const materialAxis=record=>(entryOf(record.document).e.material_axis??[]).join(', ');

// -- before and during a run
/** The estimate's words: a state's time and memory, how many states the time holds, and what may not fit. */
export function pathEstimateText(e,doc,{kept=0,limit=Infinity}={}){
 if(!e)return '';
 const f=entryOf(doc).e.path?.load_factors,given=(Array.isArray(f)?f:f?.values)?.length??0,out=[P('estimate',{per:Number(e.per_state.toPrecision(2)),memory:Number((e.memory/1e9).toPrecision(2)),states:Number(e.states_in_time.toPrecision(2)),minutes:Math.round(e.seconds/60),seconds:e.seconds})];
 if(given+1>e.states_in_time)out.push(P('estimate_list',{given}));
 if(kept+e.record_bytes>limit)out.push(P('estimate_session',{limit:Math.floor(limit/1024/1024)}));
 return out.join(' ');
}
export function progressText({progress,stopping,started,now,seconds}){
 const t=Math.floor((now-started)/1000);
 if(stopping)return P('progress_stopping');
 if(t>=seconds)return P('progress_time');
 return progress?P('progress',{k:progress.state,lam:shown(progress.load_factor),t,seconds}):P('progress_first',{t,seconds});
}
