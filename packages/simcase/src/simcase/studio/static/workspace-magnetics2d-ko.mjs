// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D magnetics in Korean: the texts its page composes, taught to the language switch (workspace-cad-ko.mjs, addWords) as
// [English, Korean] templates; a {name} stands for any text,
// so those are read on this page only. The page itself is written in English. What stays English: the
// reader's and the server's refusals, keys and names of the document, graph titles and the colour bar of the canvas.
import {addWords} from './workspace-cad-ko.mjs';
import {STRINGS} from './workspace-magnetics2d.mjs';

const {en:E,ko:K}=STRINGS,out=[],put=(en,ko)=>out.push([en,ko]);
const both=(key,f)=>put(f(E[key],E),f(K[key],K));
put('Apply','적용');put('Outside the mesh.','메시 밖입니다.');
put('One way: the temperature does not change the electrical conductivity or any other property.','한 방향: 온도가 전기 전도도나 다른 물성을 바꾸지 않습니다.');
put('0 Hz is the limit of a slow sine of that amplitude: a constant current of the same value has twice the loss and energy','0 Hz는 그 진폭의 느린 사인의 극한입니다. 값이 같은 직류의 손실과 에너지는 두 배입니다');
put(`${E.one_map} ${E.core_note}`,`${K.one_map} ${K.core_note}`);
put(`${E.core_loss}: period`,`${K.core_loss}: 주기`);put(`${E.angles} (deg)`,`${K.angles} (deg)`);
for(const [en,ko] of [['law','법칙'],['reference core loss density','기준 철손 밀도'],['reference hysteresis loss density','기준 히스테리시스 손실 밀도'],['reference excess loss density','기준 이상 손실 밀도'],
 ['reference frequency','기준 주파수'],['reference magnetic flux density','기준 자속 밀도(최댓값)'],['frequency exponent','주파수 지수'],['flux density exponent','자속 밀도 지수'],['electrical conductivity','전기 전도도'],['thickness','두께']])put(en,ko);
// the shipped examples (magnetics2d-examples.json)
for(const [en,ko] of [['Two copper bars, sine currents (eddy currents)','구리 막대 둘, 사인 전류(와전류)'],['A 20-turn coil over a copper plate (axisymmetric)','구리 판 위의 20턴 코일(축대칭)'],
 ['A slotless 4-pole machine turning (back-EMF)','돌고 있는 무슬롯 4극 기계(역기전력)'],['12 slots, 8 poles: cogging torque by angle','12슬롯 8극: 각도에 따른 코깅 토크'],['Two copper bars at 50 Hz and 2 kHz (impedance)','50 Hz와 2 kHz의 구리 막대 둘(임피던스)'],
 ['Busbars under a laminated core at 400 Hz (core loss)','400 Hz, 적층 철심 아래의 모선(철손)'],['A copper rod heated in a long solenoid (induction heating)','긴 솔레노이드 속에서 가열되는 구리 막대(유도 가열)']])put(en,ko);
// the fields: their menu, the canvas and the probe
for(const [en,ko] of [['|B|, largest in a period','|B|, 한 주기의 최댓값'],['Core loss density','철손 밀도'],['Joule loss density','줄 손실 밀도'],['Temperature','온도']]){
 put(`${en} ({unit}) from {low} to {high}`,`${ko} ({unit}), {low} ~ {high}`);put(`${en} ({unit})`,`${ko} ({unit})`);put(`${en} = {value} at ({point}) m`,`${ko} = {value}, 위치 ({point}) m`);put(en,ko);}
put('{field} = {value} at ({point}) m','{field} = {value}, 위치 ({point}) m');
put(`{k}: t = {t} s (${E.index_zero})`,`{k}: t = {t} s (${K.index_zero})`);
// the end of a run
for(const note of ['kept_note','kept_frequencies','all_kept','all_frequencies'])put(`Run {run} complete: {kind}, ${E[note]}.`,`Run {run} 완료: {kind}. ${K[note]}.`);
put('Run {run} complete: {kind}.','Run {run} 완료: {kind}.');
// the values
put('{value} at the end, largest {largest}','끝에서 {value}, 최대 {largest}');put('{value} at the end','끝에서 {value}');
put(`{depth}; ${E.per_skin_depth}`,`{depth}; ${K.per_skin_depth}`);
for(const rest of [['core_moved','core_change'],['core_moved'],['core_unchecked','core_change'],['core_unchecked']])
 put(['{from} – {to}',E.core_gap,...rest.map(k=>E[k])].join('; '),['{from} – {to}',K.core_gap,...rest.map(k=>K[k])].join('; '));
// the tree: what a row is about, then its detail
for(const key of ['materials','drives','windings','magnets','flux_walls','core_loss','applied_field','prescribed_temperature','inward_heat_flux','convection'])both(key,w=>`${w}: {name}`);
for(const key of ['current','electric_field','electric_potential','joule_power','torque','flux_linkage','induced_voltage','resistance_per_length','inductance_per_length','skin_depth'])both(key,w=>`{name}: ${w}`);
for(const key of ['current','electric_potential','electric_field']){
 const en=E[key].toLowerCase(),ko=K[key];
 put(`${E.sine} ${en} {amplitude}, {frequency} (region {region})`,`${K.sine} ${ko} {amplitude}, {frequency} (영역 {region})`);put(`${E.sine} ${en} {amplitude}, {frequency}`,`${K.sine} ${ko} {amplitude}, {frequency}`);
 put(`${E.table} ${en} (region {region})`,`${K.table} ${ko} (영역 {region})`);put(`${E.table} ${en}`,`${K.table} ${ko}`);
 put(`${en} {value}, {turns} turns (region {region})`,`${ko} {value}, {turns}턴 (영역 {region})`);put(`${en} {value} (region {region})`,`${ko} {value} (영역 {region})`);put(`${en} {value}`,`${ko} {value}`);
}
for(const key of ['return_conductor','no_current'])both(key,(w,o)=>`${w} (${o===E?'region':'영역'} {region})`);
both('return_conductor',w=>`${w}: {name}`);
put('{value} (region {region})','{value} (영역 {region})');
export const TEMPLATES=Object.freeze(out);
// the page's own words last: some hold a {name} that would take a longer text before the templates above do
const table=column=>Object.fromEntries(out.map((pair,i)=>[`t${i}`,pair[column]]));
addWords(table(0),table(1),'magnetics2d');addWords(E,K,'magnetics2d');
