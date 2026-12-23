// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D magnetics: the documents it edits, the records it draws (studio-magnetics2d-run-v1, written by
// magnetics2d_runs.py), its words. Five types: em.transient_eddy2d (planar or axisymmetric eddy currents in
// time), em.eddy_current2d (planar, at frequencies), em.induction_heating_axisymmetric (one frequency, then the steady
// temperature), em.rotating_machine2d (a machine turning, in time) and em.rotating_machine_static2d (an angle sweep).
// A record keeps the series at every instant and the field maps at the kept instants (amendment A3.1); a
// machine's rotor nodes are in the rotor's frame and are drawn turned by rotor_angle (S4). The setters change
// values only: shapes are edited in the document.

import {writtenNumber} from './workspace-number.mjs';
import {unitsOf} from './workspace-units.mjs';
import {writtenNumber} from './workspace-number.mjs';
export const RECORD='studio-magnetics2d-run-v1';
export const EDDY='em.transient_eddy2d',MACHINE='em.rotating_machine2d',STATIC='em.rotating_machine_static2d',HARMONIC='em.eddy_current2d',HEATING='em.induction_heating_axisymmetric';
export const TYPES=Object.freeze([EDDY,MACHINE,STATIC,HARMONIC,HEATING]);
export const isMachine=kind=>kind===MACHINE||kind===STATIC,isHarmonic=kind=>kind===HARMONIC||kind===HEATING;
export const MAX_TIMES=20001,MAX_ANGLES=401,MAX_FREQUENCIES=200,ON_PITCH=1e-8;
export const EXAMPLES_URL='/static/magnetics2d-examples.json';

export const STRINGS=Object.freeze({
 en:Object.freeze({app:'2D magnetics',card_status:'Eddy currents, induction heating and rotating machines · 2D',
  card_description:'Open an eddy-current, induction heating or machine example or document, edit its values, run it, and step through its fields in time, by frequency or by rotor angle.',
  card_scope:'2D planar or axisymmetric · eddy currents in time or at frequencies · core loss · machines turning or swept by angle · shapes edited in the document',
  open_example:'Open example',open_file:'Open document',save_session:'Save session',open_session:'Open session',run:'Run',
  running:'Running…',kind_eddy:'Eddy currents in time',kind_machine:'Rotating machine in time',kind_static:'Rotating machine, angle sweep',kind_harmonic:'Eddy currents at frequencies',kind_heating:'Induction heating, axisymmetric',
  return_path:'Return path',return_conductor:'Return conductor',no_current:'no net current',applied_field:'Applied field',core_loss:'Core loss',thermal:'Heat',
  prescribed_temperature:'Temperature',inward_heat_flux:'Inward heat flux',convection:'Convection',thermal_conductivity:'Thermal conductivity k',
  read_only:'Read only here: edit it in the document.',peak_note:'Peak values, not rms.',frequencies_hint:'One value, or several separated by commas',
  all_frequencies:'every frequency keeps its field maps',kept_frequencies:'{kept} of {count} frequencies keep field maps (every {every})',
  against_frequency:'Against frequency',resistance_per_length:'Resistance per length R′',inductance_per_length:'Inductance per length L′',core_loss_per_depth:'Core loss per depth',
  core_window:'Core loss window',core_gap:'its ends differ by {gap} of the range of B',core_moved:'B differs by {moved} from the period before',core_change:'the loss changed by {change} from the period before',core_unchecked:'settling was not checked',
  one_map:'One map for the run: the loss over the last period.',core_note:'Not part of the Joule loss.',
  skin_depth:'Skin depth',per_skin_depth:'{n} elements per skin depth at the surface, at {f}',heat_out:'Heat out',temperature_range:'Temperature',
  materials:'Materials',drives:'Drives',windings:'Windings',magnets:'Magnets',flux_walls:'Flux walls',times:'Times',angles:'Rotor angles',
  speed:'Rotor speed',field:'Colour by',instant:'Instant',angle:'Angle',kept_note:'{kept} of {count} instants keep field maps (every {every})',
  all_kept:'every instant keeps its field maps',index_zero:'index 0: the state at the first time',series:'Time series',
  values:'Values',probe:'Click the field to read a value',torque_note:'Arkkio band torque; its peak changes with the mesh: repeat it with twice the angular and twice the radial divisions, or compare the difference of a sweep\'s co-energy',
  torque_note_odd:'Arkkio band torque; a sector or gap spans an odd number of cells, so even a symmetric machine gets a false torque: double angular_divisions, or use the difference of a sweep\'s co-energy, which is almost free of it',
  torque_note_one_direction:'Arkkio band torque; with the cell diagonals in one direction it carries a mesh-orientation offset (falls with refinement); a sweep\'s co-energy has none',
  j_machine:'J of the windings (turns · I / area); a solid conductor\'s eddy current density is not shown',
  shapes_note:'Shapes are edited in the document; the screen edits values.',
  relative_permeability:'Relative permeability μr',electrical_conductivity:'Conductivity σ',remanent_flux_density:'Remanence B_r',
  current:'Current',electric_potential:'Voltage',electric_field:'Longitudinal field',resistance:'Resistance',amplitude:'Amplitude',
  frequency:'Frequency',phase:'Phase',waveform:'Waveform',constant:'Constant',sine:'Sine',table:'Table',stop_time:'Stop time',steps:'Steps',
  flux_linkage:'Flux linkage λ',induced_voltage:'Induced voltage dλ/dt',torque:'Torque',joule_power:'Joule loss',
  magnetic_energy:'Magnetic energy',magnetic_coenergy:'Magnetic co-energy',joule_power_per_depth:'Joule loss per depth',
  magnetic_energy_per_depth:'Magnetic energy per depth',saved:'Saved {file}',opened:'Opened {file}',
  stale:'The document has changed since Run {n}. This result is of the values before the change.',
  run_left:'The run of the document opened before is still going. Its result will not be kept; Run is off until it ends.',
  older_session:'This magnetics2d session holds a {kind} record, which this Studio does not run; it runs {kinds}.'}),
 ko:Object.freeze({app:'2D 자기',card_status:'와전류, 유도 가열, 회전기 · 2D',
  card_description:'와전류, 유도 가열, 회전기 예제 또는 문서를 열고 값을 고쳐 실행한 뒤, 시각, 주파수, 회전자 각도마다 장을 넘겨 봅니다.',
  card_scope:'2D 평면 또는 축대칭 · 시간 영역이나 주파수의 와전류 · 철손 · 회전하거나 각도로 훑는 회전기 · 모양은 문서에서 고침',
  open_example:'예제 열기',open_file:'문서 열기',save_session:'세션 저장',open_session:'세션 열기',run:'실행',
  running:'실행 중…',kind_eddy:'시간 영역 와전류',kind_machine:'시간 영역 회전기',kind_static:'회전기, 각도 훑기',kind_harmonic:'주파수에서의 와전류',kind_heating:'유도 가열, 축대칭',
  return_path:'귀환 경로',return_conductor:'귀환 도체',no_current:'알짜 전류 없음',applied_field:'외부장',core_loss:'철손',thermal:'열',
  prescribed_temperature:'온도',inward_heat_flux:'들어오는 열유속',convection:'대류',thermal_conductivity:'열전도도 k',
  read_only:'여기서는 읽기만 합니다. 문서에서 고치십시오.',peak_note:'최댓값(peak)이며 실효값(rms)이 아닙니다.',frequencies_hint:'값 하나 또는 쉼표로 나눈 여러 값',
  all_frequencies:'모든 주파수가 장을 남깁니다',kept_frequencies:'주파수 {count}개 중 {kept}개가 장을 남깁니다({every}개마다)',
  against_frequency:'주파수에 따른 값',resistance_per_length:'길이당 저항 R′',inductance_per_length:'길이당 인덕턴스 L′',core_loss_per_depth:'깊이당 철손',
  core_window:'철손을 구한 구간',core_gap:'양 끝의 차이가 B 범위의 {gap}',core_moved:'앞 주기와 B의 차이 {moved}',core_change:'앞 주기에서 손실이 바뀐 정도 {change}',core_unchecked:'정착을 확인하지 못함',
  one_map:'실행에 그림 하나: 마지막 주기의 손실입니다.',core_note:'줄 손실에 들어 있지 않습니다.',
  skin_depth:'표피 깊이',per_skin_depth:'{f}에서 표면의 표피 깊이당 요소 {n}개',heat_out:'나가는 열',temperature_range:'온도',
  materials:'재료',drives:'구동',windings:'권선',magnets:'자석',flux_walls:'자속 벽',times:'시각',angles:'회전자 각도',
  speed:'회전자 속도',field:'색칠 기준',instant:'시각',angle:'각도',kept_note:'시각 {count}개 중 {kept}개가 장을 남깁니다({every}개마다)',
  all_kept:'모든 시각이 장을 남깁니다',index_zero:'0번: 첫 시각의 상태',series:'시계열',
  values:'값',probe:'장을 눌러 값을 읽으세요',torque_note:'Arkkio 띠 토크; 최댓값은 메시에 따라 달라지니 각도와 반지름 분할을 모두 두 배로 해 다시 확인하거나, 훑기의 공에너지 차분과 비교하세요',
  torque_note_odd:'Arkkio 띠 토크; 섹터나 틈이 홀수 칸에 걸쳐 대칭인 기계에도 가짜 토크가 생깁니다. angular_divisions를 두 배로 하거나, 가짜 토크가 거의 없는 훑기의 공에너지 차분을 쓰세요',
  torque_note_one_direction:'Arkkio 띠 토크; 대각선이 한 방향이라 메시 방향 오프셋이 있습니다(세분하면 줄어듦). 훑기의 공에너지에는 없습니다',
  j_machine:'권선의 J(턴 · I / 면적); 고체 도체의 와전류 밀도는 보여 주지 않습니다',
  shapes_note:'모양은 문서에서 고치고, 화면은 값을 고칩니다.',
  relative_permeability:'비투자율 μr',electrical_conductivity:'전도도 σ',remanent_flux_density:'잔류 자속 밀도 B_r',
  current:'전류',electric_potential:'전압',electric_field:'길이 방향 전기장',resistance:'저항',amplitude:'진폭',
  frequency:'주파수',phase:'위상',waveform:'파형',constant:'상수',sine:'사인',table:'표',stop_time:'끝 시각',steps:'단계 수',
  flux_linkage:'쇄교 자속 λ',induced_voltage:'유도 전압 dλ/dt',torque:'토크',joule_power:'줄 손실',
  magnetic_energy:'자기 에너지',magnetic_coenergy:'자기 공에너지',joule_power_per_depth:'깊이당 줄 손실',
  magnetic_energy_per_depth:'깊이당 자기 에너지',saved:'{file} 저장함',opened:'{file} 열었음',
  stale:'Run {n} 뒤에 문서가 바뀌었습니다. 이 결과는 바뀌기 전 값의 것입니다.',
  run_left:'앞에 열었던 문서의 실행이 아직 돌고 있습니다. 그 결과는 남기지 않으며, 끝날 때까지 실행할 수 없습니다.',
  older_session:'이 magnetics2d 세션에는 {kind} 기록이 있는데, 이 Studio는 그 종류를 실행하지 않습니다. 실행하는 종류: {kinds}.'}),
});
export const W=STRINGS.en;
export const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));

// -- documents
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A 2D magnetics document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`2D magnetics runs ${TYPES.join(', ')}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindOf=doc=>{try{return entryOf(doc).e.type;}catch{return null;}};
export const kindWords=kind=>({[EDDY]:W.kind_eddy,[MACHINE]:W.kind_machine,[STATIC]:W.kind_static,[HARMONIC]:W.kind_harmonic,[HEATING]:W.kind_heating})[kind]??kind;

const UNITS=Object.freeze({
 current:unitsOf(['current'],['A','mA','kA']),electric_potential:unitsOf(['electric_potential'],['V','mV','kV']),electric_field:unitsOf(['electric_field'],['V/m','V/mm']),
 frequency:unitsOf(['frequency'],['Hz','kHz','MHz']),phase:unitsOf(['rotation'],['deg','rad']),resistance:unitsOf(['resistance'],['Ohm','mOhm','kOhm']),
 conductivity:unitsOf(['electrical_conductivity'],['S/m','MS/m']),remanence:unitsOf(['remanent_flux_density'],['T','mT']),speed:unitsOf(['angular_velocity'],['rad/s','deg/s','rpm']),
 time:unitsOf(['time'],['s','ms','us','min','h']),potential:unitsOf(['prescribed_magnetic_vector_potential'],['Wb/m']),thermal_conductivity:unitsOf(['thermal_conductivity'],['W/(m K)'])});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind: {text, si}; refused in named words. */
export function quantity(raw,kind,what,{sign='any',unit=null}={}){
 const m=QNUM.exec(String(raw??''));const units=UNITS[kind],first=unit??Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??first).trim();
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 if(sign==='positive'&&!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be positive.`);
 if(sign==='nonnegative'&&v<0)fail(`${what[0].toUpperCase()+what.slice(1)} must not be negative.`);
 return {text:`${writtenNumber(m[1])} ${u}`,si:v*units[u]};
}
const plainNumber=(raw,what,{positive=false}={})=>{
 const v=typeof raw==='number'?raw:Number(String(raw??'').trim());
 if(!Number.isFinite(v))fail(`Enter ${what} as a number.`);
 if(positive&&!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be positive.`);
 return v;};
const siOf=(text,kind)=>{const m=QNUM.exec(String(text));return m?Number(m[1])*(UNITS[kind][(m[2]??Object.keys(UNITS[kind])[0]).trim()]??NaN):Number(text);};

/** The sources a drive or a current can be set on: eddy conductors or coils, machine windings. */
export function sourcesOf(doc){
 const {e}=entryOf(doc);
 return !isMachine(e.type)?(e.coils?{key:'coils',names:Object.keys(e.coils)}:{key:'conductors',names:Object.keys(e.conductors||{})})
  :{key:'windings',names:Object.keys(e.windings||{})};
}
const DRIVES={conductors:['current','electric_field'],coils:['current','electric_potential'],windings:['current','electric_potential']};
const DRIVE_KIND={current:'current',electric_field:'electric_field',electric_potential:'electric_potential'};
/** A drive of a source: {waveform: 'constant', value} | {waveform: 'sine', amplitude, frequency, phase} |
 * {waveform: 'table', time: [s...], values: [...]}; replaces the source's other drive. */
export function setDrive(doc,source,key,spec){
 const out=copy(doc),{e}=entryOf(out),{key:group}=sourcesOf(out),s=e[group]?.[source];
 if(!isObject(s))fail(`No ${group.slice(0,-1)} named ${source}.`);
 if(isHarmonic(e.type))fail('A time-harmonic source has a peak current and a phase.');
 if(!DRIVES[group].includes(key))fail(`A ${group.slice(0,-1)} is driven by ${DRIVES[group].join(' or ')}.`);
 if(e.type===STATIC&&key!=='current')fail('A static sweep drives its windings with a constant current.');
 const what=W[key].toLowerCase(),kind=DRIVE_KIND[key];
 let value;
 if(spec.waveform==='constant')value=quantity(spec.value,kind,what).text;
 else if(spec.waveform==='sine'){
  if(e.type===STATIC)fail('A static sweep drives its windings with a constant current.');
  if(spec.amplitude===undefined||spec.amplitude==='')fail('A sine drive gives its amplitude.');
  if(spec.frequency===undefined||spec.frequency==='')fail('A sine drive gives its frequency.');
  value={waveform:'sine',amplitude:quantity(spec.amplitude,kind,'the amplitude').text,
   frequency:quantity(spec.frequency,'frequency','the frequency',{sign:'positive'}).text,
   phase:quantity(spec.phase??'0 deg','phase','the phase').text};
 }else if(spec.waveform==='table'){
  if(e.type===STATIC)fail('A static sweep drives its windings with a constant current.');
  const t=(spec.time??[]).map(v=>plainNumber(v,'a table time')),v=(spec.values??[]).map(x=>plainNumber(x,'a table value'));
  if(t.length<2||t.length!==v.length)fail('A table gives at least two points and one value per time.');
  if(t.some((x,i)=>i&&!(x>t[i-1])))fail('The table\'s times increase strictly.');
  value={waveform:'table',time:{unit:'s',values:t},values:{unit:Object.keys(UNITS[kind])[0],values:v}};
 }else fail('A drive is constant, sine or table.');
 for(const k of DRIVES[group])delete s[k];
 s[key]=value;
 if(key==='electric_potential'&&group==='windings'&&!('resistance' in s))
  fail('A voltage-driven winding needs its resistance (above 0 Ohm); set it first.');
 return out;
}
/** The peak current and phase of a conductor or coil of a time-harmonic document; no current: no net current. */
export function setPhasor(doc,source,amplitude,phase){
 const out=copy(doc),{e}=entryOf(out),{key:group}=sourcesOf(out),s=e[group]?.[source];
 if(!isHarmonic(e.type))fail('Only a time-harmonic source has a peak current and a phase.');
 if(!isObject(s))fail(`No ${group.slice(0,-1)} named ${source}.`);
 if(e.return_conductor===source)fail(`${source} is the return conductor: it carries minus the sum of the other currents.`);
 if(String(amplitude??'').trim()===''){
  if(group==='coils')fail('A coil has a current.');
  delete s.current;return out;}
 const a=quantity(amplitude,'current','the peak current'),p=quantity(phase||'0 deg','phase','the phase');
 s.current=p.si===0?a.text:{amplitude:a.text,phase:p.text};
 return out;
}
/** A current of a time-harmonic document as {amplitude, phase} texts. */
export const phasorOf=v=>v===undefined?{amplitude:'',phase:'0 deg'}:isObject(v)&&'amplitude' in v?{amplitude:String(v.amplitude),phase:String(v.phase??'0 deg')}:{amplitude:shownValue(v),phase:'0 deg'};
/** The frequencies: one value, or for em.eddy_current2d several separated by commas. */
export function setFrequencies(doc,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(!isHarmonic(e.type))fail('Only a time-harmonic document has a frequency.');
 const list=String(raw??'').split(',').map(x=>x.trim()).filter(Boolean).map(x=>quantity(x,'frequency','the frequency',{sign:e.type===HEATING?'positive':'nonnegative'}));
 if(!list.length)fail('Enter the frequency as a number and a unit such as 50 Hz.');
 if(e.type===HEATING&&list.length>1)fail('Induction heating has one frequency.');
 if(list.length>MAX_FREQUENCIES)fail(`At most ${MAX_FREQUENCIES} frequencies.`);
 if(new Set(list.map(q=>q.si)).size<list.length)fail('Each frequency is listed once.');
 e.frequency=list.length===1?list[0].text:{unit:'Hz',values:list.map(q=>sig(q.si,15))};
 return out;
}
/** The frequencies of a document as the text the form shows. */
export function frequenciesText(doc){
 const f=entryOf(doc).e.frequency;
 return isObject(f)&&Array.isArray(f.values)?f.values.map(v=>`${v} ${f.unit}`).join(', '):shownValue(f);
}
/** A document value as text: a quantity string, a number, {value, unit}, or an annotated {value, accept}. */
export const shownValue=v=>isObject(v)?('value' in v?`${shownValue(v.value)}${v.unit?` ${v.unit}`:''}`:JSON.stringify(v)):String(v??'');
export function setResistance(doc,source,raw){
 const out=copy(doc),{e}=entryOf(out),{key:group}=sourcesOf(out),s=e[group]?.[source];
 if(!isObject(s))fail(`No ${group.slice(0,-1)} named ${source}.`);
 if(raw===''||raw===null){if('electric_potential' in s)fail('A voltage-driven source keeps its resistance.');delete s.resistance;return out;}
 s.resistance=quantity(raw,'resistance','the resistance',{sign:'positive'}).text;
 return out;
}
/** A material value: relative_permeability (a number > 0) or electrical_conductivity (>= 0, S/m). */
export function setMaterialValue(doc,material,key,raw){
 const out=copy(doc),m=out.materials?.[material];
 if(!isObject(m))fail(`No material named ${material}.`);
 if(key==='relative_permeability'){
  const v=plainNumber(raw,'the relative permeability');if(!(v>0))fail('The relative permeability must be above 0.');m[key]=v;
 }else if(key==='electrical_conductivity')m[key]=quantity(raw,'conductivity','the conductivity',{sign:'nonnegative'}).text;
 else if(key==='thermal_conductivity'&&entryOf(out).e.type===HEATING)m[key]=quantity(raw,'thermal_conductivity','the thermal conductivity',{sign:'positive'}).text;
 else fail('The screen edits relative_permeability and electrical_conductivity of a material.');
 return out;
}
export function setRemanence(doc,magnet,raw){
 const out=copy(doc),{e}=entryOf(out),mg=e.permanent_magnets?.[magnet];
 if(!isObject(mg))fail(`No magnet named ${magnet}.`);
 mg.remanent_flux_density=quantity(raw,'remanence','the remanence',{sign:'nonnegative'}).text;
 return out;
}
export function setFluxWall(doc,boundary,raw){
 const out=copy(doc),{e}=entryOf(out),key='prescribed_magnetic_vector_potential';
 if(isHarmonic(e.type))fail('The flux walls of this type are edited in the document.');
 if(raw===''||raw===null){
  if(e.type!==EDDY)fail('A machine keeps its flux wall on the stator\'s outside.');
  if(!e[key]?.[boundary])fail(`No flux wall on ${boundary}.`);delete e[key][boundary];if(!Object.keys(e[key]).length)delete e[key];return out;}
 if(e.type!==EDDY&&boundary!=='outer')fail('A machine\'s flux wall is the stator\'s outside, "outer".');
 (e[key]??={})[boundary]=quantity(raw,'potential','the potential').text;
 return out;
}
const uniform=(stop,steps,start=0)=>Array.from({length:steps+1},(_,i)=>start+(stop-start)*i/steps);
/** The end of the study times as the form shows it, in the document's own unit. */
export const stopText=doc=>{const t=doc.study?.time;return `${t?.values?.at(-1)??''} ${t?.unit??'s'}`;};
/** The study times: steps uniform steps from 0 to stop (a time quantity), in the document's unit when stop is given in it, else in
 * s. The stop and steps the document already has leave its times as they are. */
export function setTimes(doc,stopRaw,stepsRaw){
 const out=copy(doc),{e}=entryOf(out);
 if(e.type===STATIC)fail('A static sweep has rotor angles, not times.');
 if(isHarmonic(e.type))fail('A time-harmonic document has frequencies, not times.');
 const given=quantity(stopRaw,'time','the stop time',{sign:'positive'}),[number,unit]=given.text.split(' '),now=out.study?.time,steps=plainNumber(stepsRaw,'the number of steps',{positive:true});
 if(!Number.isInteger(steps))fail('The number of steps is a whole number.');
 if(steps+1>MAX_TIMES)fail(`At most ${MAX_TIMES} instants (${MAX_TIMES-1} steps).`);
 if(now?.unit===unit&&now.values.at(-1)===Number(number)&&now.values.length===steps+1)return out;
 out.study={type:'transient',time:now?.unit===unit?{unit,values:uniform(Number(number),steps)}:{unit:'s',values:uniform(given.si,steps)}};
 if(e.type===MACHINE)pitchCheck(out);
 return out;
}
export const pitchOf=doc=>2*Math.PI/Number(doc.geometry.machine.angular_divisions);
function pitchCheck(doc){
 const {e}=entryOf(doc),t=doc.study.time.values,dt=(t[1]-t[0])*UNITS.time[doc.study.time.unit??'s'],p=pitchOf(doc);
 const omega=siOf(e.rotor_speed,'speed'),per=omega*dt/p;
 if(Math.abs(per-Math.round(per))>ON_PITCH*Math.max(1,Math.abs(per))){
  const near=Math.round(per)*p/dt;
  fail(`The rotor speed turns the rotor ${Number(per.toPrecision(9))} pitches per time step; the angle must be a whole pitch (360/${doc.geometry.machine.angular_divisions} deg) at every time. The nearest speed that is: ${Number(near.toPrecision(9))} rad/s (${Math.round(per)} pitches per step).`);
 }
}
export function setRotorSpeed(doc,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(e.type!==MACHINE)fail('Only a machine turning in time has a rotor speed.');
 e.rotor_speed=quantity(raw,'speed','the rotor speed').text;
 pitchCheck(out);
 return out;
}
/** The rotor angles of a static sweep: a list of angles in deg, each a whole pitch. */
export function setRotorAngles(doc,list){
 const out=copy(doc),{e}=entryOf(out);
 if(e.type!==STATIC)fail('Only an angle sweep has rotor angles.');
 const values=list.map(v=>plainNumber(v,'an angle'));
 if(!values.length)fail('A sweep has at least one angle.');
 if(values.length>MAX_ANGLES)fail(`Studio keeps at most ${MAX_ANGLES} rotor angles of a sweep.`);
 const p=pitchOf(out)*180/Math.PI;
 values.forEach((v,i)=>{const k=v/p;if(Math.abs(k-Math.round(k))>ON_PITCH)fail(`Angle ${i+1} (${v} deg) is not a whole pitch (360/${out.geometry.machine.angular_divisions} = ${Number(p.toPrecision(9))} deg); the nearest is ${Number((Math.round(k)*p).toPrecision(9))} deg.`);});
 e.rotor_angles={unit:'deg',values};
 return out;
}

const joined=o=>Object.entries(o).map(([k,v])=>`${k} ${isObject(v)&&!('value' in v)?`(${joined(v)})`:shownValue(v)}`).join(', ');
const phasorText=v=>{const p=phasorOf(v);return p.amplitude+(p.phase==='0 deg'?'':` ∠ ${p.phase}`);};
/** The rows of the loss laws, read only: a region with its law, and the period of a transient run. */
const coreRows=e=>e.core_loss?[...Object.entries(e.core_loss.regions||{}).map(([r,law])=>[`core.${r}`,`${W.core_loss}: ${r}`,String(law.law)]),
 ...(e.core_loss.period===undefined?[]:[['core_period',`${W.core_loss}: period`,shownValue(e.core_loss.period)]])]:[];
function harmonicRows(doc,mark){
 const {name,e}=entryOf(doc),{key,names}=sourcesOf(doc),rows=[];
 for(const n of names){const s=e[key][n],back=e.return_conductor===n;
  rows.push([`${key}.${n}`,`${W.drives}: ${n}`,(back?W.return_conductor:s.current===undefined?W.no_current:`${W.current.toLowerCase()} ${phasorText(s.current)}`)+(s.turn_count===undefined?'':`, ${s.turn_count} turns`)+` (region ${s.region})`+mark(`physics.${name}.${key}.${n}`)]);}
 if(e.return_conductor!==undefined)rows.push(['return',W.return_path,`${W.return_conductor}: ${e.return_conductor}`]);
 for(const [b,v] of Object.entries(e.prescribed_magnetic_vector_potential||{}))rows.push([`fixed_walls.${b}`,`${W.flux_walls}: ${b}`,shownValue(v)]);
 for(const [axis,v] of Object.entries(e.applied_magnetic_flux_density||{}))rows.push([`applied.${axis}`,`${W.applied_field}: B${axis}`,phasorText(v)]);
 for(const k of ['prescribed_temperature','inward_heat_flux','convection'])for(const [b,v] of Object.entries(e[k]||{}))rows.push([`${k}.${b}`,`${W[k]}: ${b}`,isObject(v)&&!('value' in v)?joined(v):shownValue(v)]);
 return [...rows,...coreRows(e)];
}
/** What a read-only row holds, as [label, text] pairs; null for a row the page edits. */
export function readOnlyRow(doc,selection){
 const [group,...rest]=String(selection).split('.'),name=rest.join('.'),{e}=entryOf(doc);
 if(group==='core'&&e.core_loss?.regions?.[name])return Object.entries(e.core_loss.regions[name]).map(([k,v])=>[k.replaceAll('_',' '),shownValue(v)]);
 if(['return',...(e.return_conductor===name?['conductors']:[]),'core_period','fixed_walls','applied','prescribed_temperature','inward_heat_flux','convection'].includes(group)){const row=treeRows(doc).find(r=>r[0]===selection);return row?[[row[1],row[2]]]:null;}
 return null;
}
/** The tree rows of a document: [path, label, text] (K2). */
export function treeRows(doc,refused=null){
 const {e}=entryOf(doc),rows=[['kind',W.app,kindWords(e.type)]];
 const mark=path=>refused&&refused.path&&String(refused.path).startsWith(path)?' ⚠':'';
 for(const [m,v] of Object.entries(doc.materials||{}))rows.push([`materials.${m}`,`${W.materials}: ${m}`,
  `μr ${shownValue(v.relative_permeability??1)}${v.electrical_conductivity!==undefined?`, σ ${shownValue(v.electrical_conductivity)}`:''}${e.type===HEATING&&v.thermal_conductivity!==undefined?`, k ${shownValue(v.thermal_conductivity)}`:''}`+mark(`materials.${m}`)]);
 const {key,names}=sourcesOf(doc);
 if(isHarmonic(e.type))return [...rows.slice(0,1),['frequency',W.frequency,frequenciesText(doc)+mark(`physics.${entryOf(doc).name}.frequency`)],...rows.slice(1),...harmonicRows(doc,mark)];
 for(const n of names){const s=e[key][n],d=['current','electric_field','electric_potential'].find(k=>k in s);
  const shown=d===undefined?'0 A':typeof s[d]==='object'?`${W[s[d].waveform]} ${W[d].toLowerCase()}${s[d].waveform==='sine'?` ${s[d].amplitude}, ${s[d].frequency}`:''}`:`${W[d].toLowerCase()} ${s[d]}`;
  rows.push([`${key}.${n}`,`${key==='windings'?W.windings:W.drives}: ${n}`,shown+(s.resistance?`, R ${s.resistance}`:'')+(s.region?` (region ${s.region})`:'')+mark(`physics.${entryOf(doc).name}.${key}.${n}`)]);}
 for(const [m,v] of Object.entries(e.permanent_magnets||{}))rows.push([`magnets.${m}`,`${W.magnets}: ${m}`,`${v.pattern}, B_r ${v.remanent_flux_density}`]);
 for(const [b,v] of Object.entries(e.prescribed_magnetic_vector_potential||{}))rows.push([`walls.${b}`,`${W.flux_walls}: ${b}`,String(v)]);
 if(e.type===STATIC){const a=e.rotor_angles?.values||[];rows.push(['angles',W.angles,`${a.length} (${a[0]}…${a.at(-1)} ${e.rotor_angles?.unit??''})`]);}
 else{const t=doc.study?.time?.values||[];rows.push(['times',W.times,`${t.length} (0…${t.at(-1)} ${doc.study?.time?.unit??''})`]);}
 if(e.type===MACHINE)rows.push(['speed',W.speed,String(e.rotor_speed)]);
 rows.push(...coreRows(e));
 return rows;
}

// -- records
function bytesOf(b64){
 if(typeof b64!=='string')fail('A record array is a base64 string.');
 const s=atob(b64),out=new Uint8Array(s.length);for(let i=0;i<s.length;i++)out[i]=s.charCodeAt(i);return out;
}
// each typed array gets its own buffer: a view never reads past its bytes
export const f64=b64=>{const b=bytesOf(b64);if(b.length%8)fail('A float64 array has a whole number of values.');return new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const f32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('A float32 array has a whole number of values.');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const u32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('An index array has a whole number of values.');return new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const isRecord=r=>isObject(r)&&r.result===RECORD&&TYPES.includes(r.kind)&&isObject(r.mesh)&&isObject(r.frames)&&Array.isArray(r.kept);
export const instantsOf=record=>Array.from(f64(record.instants));
/** The time menu: one entry per kept instant {k, value, label}; the note says how many are kept (S3). */
export function menuOf(record){
 const all=instantsOf(record),angle=record.axis==='angle',frequency=record.axis==='frequency';
 if(record.axis==='none')return {entries:[{k:0,value:all[0],label:`${sig(all[0])} Hz`}],note:'',axis:'none'};
 const entries=record.kept.map(k=>({k,value:all[k],label:frequency?`${sig(all[k])} Hz`:angle?`${k}: ${sig(all[k]*180/Math.PI)} deg`:`${k}: t = ${sig(all[k])} s${k===0?' ('+W.index_zero+')':''}`}));
 if(frequency&&all.length===1)return {entries,note:'',axis:record.axis};
 const every=record.kept.length>1?record.kept[1]-record.kept[0]:1;
 const note=record.kept.length===all.length?(frequency?W.all_frequencies:W.all_kept):words(frequency?'kept_frequencies':'kept_note',{kept:record.kept.length,count:all.length,every});
 return {entries,note,axis:record.axis};
}
export function keptPosition(record,k){
 const i=record.kept.indexOf(Number(k));
 if(!Number.isInteger(Number(k))||i<0){
  const all=instantsOf(record).length;
  fail(`${record.axis==='angle'?'angle':'instant'}: one of the kept ${record.axis==='angle'?'angles':'instants'} (${record.kept.length} of ${all}, indices ${record.kept[0]}…${record.kept.at(-1)})`);
 }
 return i;
}
export const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
/** The nodes drawn at kept instant k: a machine's rotor nodes turned by rotor_angle[k] (S4). */
export function drawnNodes(record,k){
 const xy=f64(record.mesh.nodes),n=xy.length/2,out=new Float64Array(xy);
 if(isMachine(record.kind)){
  const a=f64(record.rotor_angle)[k],c=Math.cos(a),s=Math.sin(a),nr=record.mesh.rotor_nodes;
  for(let i=0;i<nr;i++){const x=xy[2*i],y=xy[2*i+1];out[2*i]=c*x-s*y;out[2*i+1]=s*x+c*y;}
 }
 return out;
}
export function fieldValues(record,field,k){
 const spec=record.fields[field];if(!spec)fail(`field: ${Object.keys(record.fields).join(', ')}`);
 return f32(record.frames[field][spec.frames===1?0:keptPosition(record,k)]);
}
/** The drawing model of ThermalStudio.draw for kept instant k and a field. */
export function fieldModel(record,field,k){
 const nodes=drawnNodes(record,k),values=fieldValues(record,field,k),tri=u32(record.mesh.triangles),spec=record.fields[field];
 const pts=[];for(let i=0;i<nodes.length;i+=2)pts.push([nodes[i],nodes[i+1]]);
 const triangles=[];for(let i=0;i<tri.length;i+=3)triangles.push([tri[i],tri[i+1],tri[i+2]]);
 let min=Infinity,max=-Infinity;for(const v of values){if(v<min)min=v;if(v>max)max=v;}
 let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;for(const [x,y] of pts){xmin=Math.min(xmin,x);xmax=Math.max(xmax,x);ymin=Math.min(ymin,y);ymax=Math.max(ymax,y);}
 return {nodes:pts,triangles,values:Array.from(values),nodal:spec.where==='nodes',min,max,unit:spec.unit,field:spec.title,
  domain:{xmin,xmax,ymin,ymax},lengthLabel:'m',flux:[]};
}
/** The time-series panel: [{name, title, unit, lines: {label: [[x, y]...]}}] at every instant (S5). */
export function seriesOf(record){
 const x=instantsOf(record),angle=record.axis==='angle';
 return Object.entries(record.series).map(([name,s])=>{
  const v=f64(s.values),lines={};
  if(s.shape.length===1)lines[W[name]??name]=x.map((t,i)=>[angle?t*180/Math.PI:t,v[i]]);
  else{const w=s.shape[1];(s.labels||[]).forEach((label,j)=>{lines[label]=x.map((t,i)=>[angle?t*180/Math.PI:t,v[i*w+j]]);});}
  if(record.axis==='frequency')for(const points of Object.values(lines))points.sort((a,b)=>a[0]-b[0]);       // a document lists its frequencies in any order
  return {name,title:W[name]??name,unit:s.unit.replace('^2','²'),lines};
 });
}
const vo=v=>v&&typeof v==='object'&&'value' in v?`${sig(v.value)} ${v.unit}`:String(v);
/** The values table: [label, text] rows from the record's values, at frequency k of a time-harmonic run. */
export function valueRows(record,k=0){
 if(isHarmonic(record.kind))return harmonicValueRows(record,k);
 const v=record.values,rows=[];
 rows.push([W.app,kindWords(record.kind)]);
 if(v.steps!==undefined)rows.push([W.steps,`${v.steps} (${v.time_integration})`]);
 if(v.angles!==undefined)rows.push([W.angles,String(v.angles)]);
 if(v.torque_at_end)rows.push([W.torque,`${vo(v.torque_at_end)} at the end, largest ${vo(v.largest_torque)}`]);
 for(const k of ['joule_power_at_end','joule_power_per_depth_at_end','magnetic_energy_at_end','magnetic_energy_per_depth_at_end'])
  if(v[k])rows.push([W[k.replace('_at_end','')]??k,`${vo(v[k])} at the end`]);
 for(const group of ['windings','conductors','coils'])for(const [n,r] of Object.entries(v[group]||{})){
  for(const [key,val] of Object.entries(r))if(key.endsWith('_at_end'))rows.push([`${n}: ${W[key.replace('_at_end','')]??key.replace('_at_end','')}`,`${vo(val)} at the end`]);}
 // a record without mesh.cell_diagonals is from before 2026-12-23, when every machine mesh was cut in one direction
 if(v.torque_note)rows.push([W.torque,v.mesh?.cell_diagonals!=='alternating'?W.torque_note_one_direction:v.mesh.odd_sector_layers?W.torque_note_odd:W.torque_note]);
 rows.push(...coreValueRows(v.core_loss,0));
 return rows;
}
export const fieldNote=(record,field)=>field==='current_density'&&isMachine(record.kind)?W.j_machine
 :record.fields[field]?.frames===1?`${W.one_map} ${W.core_note}`:field==='core_loss_density'?W.core_note
 :field==='temperature'&&record.values.coupling?`${record.values.coupling[0].toUpperCase()+record.values.coupling.slice(1)}.`
 :isHarmonic(record.kind)&&field!=='joule_power_density'?W.peak_note:'';
const at=(q,k)=>Array.isArray(q?.values)?`${sig(q.values[k])} ${q.unit}`:vo(q);
/** A complex value at frequency k as amplitude and the phase of the document, cos(2 pi f t + phase). */
const phasorAt=(c,k)=>{const re=Array.isArray(c.re)?c.re[k]:c.re,im=Array.isArray(c.im)?c.im[k]:c.im;return `${sig(Math.hypot(re,im))} ${c.unit}`+(im===0&&re>=0?'':` ∠ ${im===0?180:sig(-Math.atan2(im,re)*180/Math.PI)} deg`);};
function coreValueRows(core,k){
 if(!core)return [];
 const total=o=>['core_loss','core_loss_per_depth'].filter(n=>o[n]).map(n=>at(o[n],k)).join(', '),rows=[[W.core_loss,`${total(core)} · ${W.core_note}`]];
 for(const [r,v] of Object.entries(core.regions||{}))rows.push([`${W.core_loss}: ${r}`,`${total(v)} (${v.law})`]);
 const w=core.window;
 if(w)rows.push([W.core_window,[`${vo(w.start)} – ${vo(w.end)}`,words('core_gap',{gap:sig(w.largest_periodicity_gap,3)}),
  w.largest_difference_from_previous_period===null?W.core_unchecked:words('core_moved',{moved:sig(w.largest_difference_from_previous_period,3)}),
  ...(w.change_from_previous_period===null?[]:[words('core_change',{change:sig(w.change_from_previous_period,3)})])].join('; ')]);
 return rows;
}
function harmonicValueRows(record,k){
 const v=record.values,f=instantsOf(record)[k],rows=[[W.app,kindWords(record.kind)],[W.frequency,`${sig(f)} Hz`]];
 for(const n of ['joule_power_per_depth','joule_power','magnetic_energy_per_depth','magnetic_energy'])if(v[n])rows.push([W[n],at(v[n],k)]);
 if(f===0)rows.push(['0 Hz',v.averages.split('; ').find(t=>t.startsWith('0 Hz'))??'']);
 for(const [n,r] of Object.entries(v.regions||{}))rows.push([`${n}: ${W.joule_power}`,vo(r.joule_power)]);
 if(v.outward_heat_rate)rows.push([W.heat_out,vo(v.outward_heat_rate)]);
 if(v.minimum_temperature)rows.push([W.temperature_range,`${vo(v.minimum_temperature)} – ${vo(v.maximum_temperature)}`]);
 for(const group of ['conductors','coils'])for(const [n,s] of Object.entries(v[group]||{}))for(const q of ['current','electric_field'])if(s[q])rows.push([`${n}: ${W[q]}`,`${phasorAt(s[q],k)} · ${W.peak_note}`]);
 const z=v.impedance_matrix;
 if(z)z.conductors.forEach((n,i)=>{for(const q of ['resistance_per_length','inductance_per_length'])rows.push([`${n}: ${W[q]}`,`${sig(z[q].values[k][i][i])} ${z[q].unit}`]);});
 rows.push(...coreValueRows(v.core_loss,k));
 for(const [r,s] of Object.entries(v.skin_depth?.regions||{}))if(s.skin_depth&&s.skin_depth.value!==null)rows.push([`${r}: ${W.skin_depth}`,`${vo(s.skin_depth)}; ${words('per_skin_depth',{n:sig(s.elements_per_skin_depth,3),f:vo(v.skin_depth.frequency)})}`]);
 return rows;
}
