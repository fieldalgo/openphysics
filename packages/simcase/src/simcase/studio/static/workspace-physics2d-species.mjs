// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the species transport adapter (server side physics2d_species.py): species.transport2d, diluted species
// with mass-action reactions, steady or in time (TR-BDF2 at the study times). Its setters change values only and
// refuse in named words before the document changes: each species' diffusion coefficient, each reaction's forward and
// reverse rate-constant text (the reader checks its unit against the reaction's order, and the check's refusal is
// shown at the reaction's row), the constant advection velocity and the temperature, one condition per boundary and
// species (a prescribed concentration, an inward flux, a mass transfer k_m and c_b, or none), the stabilization and
// the element size; in time, each species' initial concentration, the study times (an end and a number of intervals)
// and the time stepping. The species list and stoichiometry, the orders, Arrhenius records, surface reactions,
// elements, per-region diffusion coefficients, the flow block, the tolerances, uneven times and the geometry are
// shown and kept as written. The unit spellings accepted are the reader's own (each is checked against
// Document.validate by the tests).
import {writtenNumber,listedTimes} from './workspace-number.mjs';
import {OFFSETS} from './workspace-unit-menus.mjs';

export const ID='species2d';
export const KIND='species.transport2d';
export const TYPES=Object.freeze([KIND]);
export const EXAMPLES_URL='/static/physics2d-species-examples.json';
/** S9: Run asks first when the check's estimate (in time its fast end) is above this many seconds. */
export const CONFIRM_ABOVE_SECONDS=120;
export const MAX_INTERVALS=20000;
/** A new study in time: from 0 s to the end in this many intervals, every species starting at 0 mol/m^3. */
export const DEFAULT_TIMES=Object.freeze({end:'10 s',count:10});
export const TRANSIENT_KEYS=Object.freeze(['initial_concentration','time_stepping','relative_tolerance','concentration_tolerance']);
export const BOUNDARY_MAPS=Object.freeze(['prescribed_concentration','inward_species_flux','mass_transfer']);
export const STABILIZATIONS=Object.freeze(['none','supg']);
export const STEPPINGS=Object.freeze(['adaptive','fixed']);
export const SEP=' · ';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Species transport (diluted species, mass action)',kind:'Species transport',study:'Study',
  steady:'steady',transient:'in time (TR-BDF2)',species:'Species',diffusion:'Diffusion coefficient D',
  per_region:'one value per region, kept as written; edit it in the document',elements:'elements {elements}, kept as written',
  reaction:'Reaction',forward:'Forward rate constant',reverse:'Reverse rate constant',reverse_none:'blank: no reverse reaction',
  arrhenius:'Arrhenius (A {a}, Ea {ea}), kept as written; edit it in the document',orders:'orders {orders}, kept as written',
  rate_rule:'The reader checks the unit against the reaction\'s order n (the sum of its orders): 1/s for n = 1, m^3/(mol s) for n = 2.',
  surface:'Surface reactions',surface_kept:'{n} surface reaction(s), kept as written; edit them in the document',
  velocity:'Advection velocity',velocity_none:'none (no advection)',flow_kept:'the flow block ({model}) solved before the species, kept as written; edit it in the document',
  temperature:'Temperature',temperature_none:'not given',boundaries:'Boundaries',condition:'Condition',
  concentration:'Prescribed concentration',flux:'Inward species flux',mass_transfer:'Mass transfer',none:'none (zero diffusive flux)',
  k_m:'Mass transfer coefficient k_m',c_b:'Bulk concentration c_b',value:'Value',stabilization:'Stabilization',
  stab_none:'none (Galerkin)',stab_supg:'SUPG',element_size:'Element size',initial:'Initial concentration',
  times:'Study times',end_time:'End time',intervals:'Study intervals',times_text:'{n} intervals from 0 to {end}',
  uneven:'uneven times ({n}), kept as written; edit them in the document',stepping:'Time stepping',
  adaptive:'adaptive (error-controlled)',fixed:'fixed (one step per study interval)',tolerances:'tolerances: relative {rtol}, concentration {atol}, kept as written',
  fast_end:'In time the adaptive steps decide the run\'s time, which no estimate bounds before the run: the estimate is its fast end, the engine\'s least {steps} steps ({per} for each of the {n} study intervals).',
  fixed_estimate:'Fixed steps: one step for each of the {n} study intervals.',
  table_all:'The table lists every boundary with every species.'}),
 ko:Object.freeze({title:'화학종 수송(묽은 화학종, 질량 작용)',kind:'화학종 수송',study:'해석',
  steady:'정상',transient:'시간에 따라(TR-BDF2)',species:'화학종',diffusion:'확산 계수 D',
  per_region:'영역마다 값 하나, 적힌 그대로 둡니다. 문서에서 고치세요',elements:'원소 {elements}, 적힌 그대로 둡니다',
  reaction:'반응',forward:'정반응 속도 상수',reverse:'역반응 속도 상수',reverse_none:'비우면 역반응 없음',
  arrhenius:'아레니우스(A {a}, Ea {ea}), 적힌 그대로 둡니다. 문서에서 고치세요',orders:'차수 {orders}, 적힌 그대로 둡니다',
  rate_rule:'판독기는 단위를 반응 차수 n(차수의 합)과 맞춰 봅니다: n = 1이면 1/s, n = 2이면 m^3/(mol s).',
  surface:'표면 반응',surface_kept:'표면 반응 {n}개, 적힌 그대로 둡니다. 문서에서 고치세요',
  velocity:'이류 속도',velocity_none:'없음(이류 없음)',flow_kept:'화학종보다 먼저 푸는 유동 블록({model}), 적힌 그대로 둡니다. 문서에서 고치세요',
  temperature:'온도',temperature_none:'주지 않음',boundaries:'경계',condition:'조건',
  concentration:'지정 농도',flux:'들어오는 화학종 유속',mass_transfer:'물질 전달',none:'없음(확산 유속 0)',
  k_m:'물질 전달 계수 k_m',c_b:'벌크 농도 c_b',value:'값',stabilization:'안정화',
  stab_none:'없음(갤러킨)',stab_supg:'SUPG',element_size:'요소 크기',initial:'초기 농도',
  times:'해석 시각',end_time:'끝 시각',intervals:'시각 간격 수',times_text:'0부터 {end}까지 간격 {n}개',
  uneven:'고르지 않은 시각({n}개), 적힌 그대로 둡니다. 문서에서 고치세요',stepping:'시간 걸음',
  adaptive:'적응(오차 제어)',fixed:'고정(시각 간격마다 한 걸음)',tolerances:'허용 오차: 상대 {rtol}, 농도 {atol}, 적힌 그대로 둡니다',
  fast_end:'시간에 따른 해석은 적응 걸음이 실행 시간을 정하며, 실행 전에는 어떤 추정도 그 시간을 묶지 못합니다. 이 추정은 가장 빠른 경우로, 엔진이 적어도 밟는 {steps}걸음(시각 간격 {n}개마다 {per}걸음)입니다.',
  fixed_estimate:'고정 걸음: 시각 간격 {n}개마다 한 걸음.',
  table_all:'표에는 모든 경계와 모든 화학종의 쌍이 있습니다.'}),
});
export const W=STRINGS.en;
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
const say=(text,vars={})=>String(text).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const blank=v=>v===null||v===undefined||String(v).trim()==='';
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A species transport document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`The species transport adapter runs ${KIND}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>kind===KIND?W.kind:kind;
export const isTransient=doc=>doc?.study?.type==='transient';
export const speciesNames=doc=>Object.keys(entryOf(doc).e.species||{});
const componentOf=doc=>{const c=Object.values(doc?.geometry?.components||{});if(c.length!==1)fail('A species transport document has one geometry component.');return c[0];};

// the reader's spellings, the first the default
export const UNITS=Object.freeze({
 diffusion:{'m^2/s':1,'cm^2/s':1e-4},velocity:{'m/s':1,'mm/s':1e-3},concentration:{'mol/m^3':1,'mmol/cm^3':1e3},
 flux:{'mol/(m^2 s)':1,'mol/(cm^2 s)':1e4},transfer:{'m/s':1,'mm/s':1e-3,'cm/s':1e-2},temperature:{K:1,degC:1},
 length:{m:1,mm:1e-3,cm:1e-2},time:{s:1}});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind: {text, value, si}; refused in named words. The sign is judged on the SI value, a
 * temperature's absolute one (25 degC is 298.15 K), as the reader judges it. */
export function quantity(raw,kind,what,{sign='any'}={}){
 const m=QNUM.exec(String(raw??'')),units=UNITS[kind],first=Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit (${Object.keys(units).join(', ')}).`);
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 const What=what[0].toUpperCase()+what.slice(1),si=v*units[u]+(kind==='temperature'?OFFSETS[u]??0:0);
 if(kind==='temperature'&&sign==='positive'&&!(si>0))
  fail(`${What} must be above 0 K${u==='K'?'':`: ${writtenNumber(m[1])} ${u} is ${Number(si.toPrecision(6))} K`}.`);
 if(sign==='positive'&&!(si>0))fail(`${What} must be above 0.`);
 if(sign==='nonnegative'&&!(si>=0))fail(`${What} must be 0 or above.`);
 return {text:`${writtenNumber(m[1])} ${u}`,value:v,si};
}
const speciesOf=(e,nm)=>isObject(e.species?.[nm])?e.species[nm]:fail(`No species named ${nm}.`);

/** A species' single diffusion coefficient (above 0); a per-region form is kept as written. */
export function setDiffusion(doc,nm,raw){
 const out=copy(doc),s=speciesOf(entryOf(out).e,nm);
 if(s.diffusion_coefficient_per_region!==undefined)fail(`${nm}: ${W.per_region}.`);
 s.diffusion_coefficient=quantity(raw,'diffusion','the diffusion coefficient',{sign:'positive'}).text;return out;
}
const reactionOf=(e,i)=>{const r=e.reactions?.[Number(i)];if(!Number.isInteger(Number(i))||!isObject(r))fail(`No reaction ${i}.`);return r;};
/** A reaction's forward or reverse rate-constant text: a number above 0 and a unit, which the reader checks against
 * the reaction's order. A blank reverse constant removes the reverse reaction; an Arrhenius direction is kept. */
export function setRate(doc,i,direction,raw){
 if(direction!=='forward'&&direction!=='reverse')fail('A rate constant is forward or reverse.');
 const out=copy(doc),r=reactionOf(entryOf(out).e,i),key=`${direction}_rate_constant`;
 if(r[`${direction}_arrhenius`]!==undefined)fail(`reactions[${i}]: the ${direction} rate is an Arrhenius record, kept as written; edit it in the document.`);
 if(blank(raw)){
  if(direction==='forward')fail('A reaction has a forward rate constant.');
  if(r.reverse_orders)fail(`reactions[${i}]: its reverse orders need a reverse rate constant (they are kept as written).`);
  delete r[key];return out;}
 const m=QNUM.exec(String(raw));
 if(!m||!(m[2]??'').trim())fail(`Enter the ${direction} rate constant as a number and a unit such as 1 1/s.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 if(!(v>0))fail(`A rate constant must be above 0; leave the reverse one blank to switch it off.`);
 r[key]=`${writtenNumber(m[1])} ${m[2].trim()}`;return out;
}
/** The constant advection velocity [x, y]; blank removes it. A flow block is kept: it gives the velocity instead. */
export function setVelocity(doc,value){
 const out=copy(doc),{e}=entryOf(out);
 if(e.flow!==undefined)fail(say(W.flow_kept,{model:e.flow.model??'flow.navier_stokes2d'})+'.');
 if(value===null||value===undefined||(Array.isArray(value)&&value.every(blank))){delete e.advection_velocity;return out;}
 if(!Array.isArray(value)||value.length!==2)fail('The advection velocity has two components.');
 e.advection_velocity=value.map((c,i)=>quantity(c,'velocity',`the advection velocity's ${i?'second':'first'} component`).text);return out;
}
/** The temperature (for Arrhenius rates); blank removes it. */
export function setTemperature(doc,raw){
 const out=copy(doc),{e}=entryOf(out);
 if(blank(raw)){delete e.temperature;return out;}
 e.temperature=quantity(raw,'temperature','the temperature',{sign:'positive'}).text;return out;
}
/** The condition of one (boundary, species) pair: {} (none: zero diffusive flux), {concentration}, {flux} or
 * {mass_transfer: {k_m, c_b}}, one of them. The pair leaves the other maps; a pair that keeps its map keeps its place. */
export function setCondition(doc,boundary,nm,spec={}){
 if(typeof boundary!=='string'||!boundary)fail('Name the boundary.');
 const out=copy(doc),{e}=entryOf(out);speciesOf(e,nm);
 const given=['concentration','flux','mass_transfer'].filter(k=>spec?.[k]!==undefined&&spec[k]!==null);
 if(given.length>1)fail(`Species ${nm} on ${boundary} takes one condition: a prescribed concentration, an inward flux or a mass transfer, not ${given.length}.`);
 const key={concentration:'prescribed_concentration',flux:'inward_species_flux',mass_transfer:'mass_transfer'}[given[0]]??null;
 let value=null;
 if(key==='prescribed_concentration')value=quantity(spec.concentration,'concentration','the prescribed concentration',{sign:'nonnegative'}).text;
 else if(key==='inward_species_flux')value=quantity(spec.flux,'flux','the inward species flux').text;
 else if(key==='mass_transfer'){const m=spec.mass_transfer;if(!isObject(m))fail('A mass transfer gives k_m and c_b.');
  value={mass_transfer_coefficient:quantity(m.k_m,'transfer','the mass transfer coefficient',{sign:'nonnegative'}).text,
   bulk_concentration:quantity(m.c_b,'concentration','the bulk concentration',{sign:'nonnegative'}).text};}
 for(const k of BOUNDARY_MAPS){if(k===key)continue;const per=e[k]?.[boundary];
  if(isObject(per)&&nm in per){delete per[nm];if(!Object.keys(per).length)delete e[k][boundary];if(!Object.keys(e[k]).length)delete e[k];}}
 if(key)((e[key]??={})[boundary]??={})[nm]=value;
 return out;
}
/** The condition of a pair as the page shows it: {condition: 'concentration'|'flux'|'mass_transfer'|'none', value}. */
export function conditionOf(doc,boundary,nm){
 const {e}=entryOf(doc);
 if(e.prescribed_concentration?.[boundary]?.[nm]!==undefined)return {condition:'concentration',value:e.prescribed_concentration[boundary][nm]};
 if(e.inward_species_flux?.[boundary]?.[nm]!==undefined)return {condition:'flux',value:e.inward_species_flux[boundary][nm]};
 if(e.mass_transfer?.[boundary]?.[nm]!==undefined)return {condition:'mass_transfer',value:e.mass_transfer[boundary][nm]};
 return {condition:'none',value:null};
}
export function setStabilization(doc,value){
 if(!STABILIZATIONS.includes(value))fail('The stabilization is none or supg.');
 const out=copy(doc),{e}=entryOf(out);
 if(value==='none')delete e.stabilization;else e.stabilization=value;return out;
}
export function setElementSize(doc,raw){
 const out=copy(doc);(out.mesh??={}).element_size=quantity(raw,'length','the element size',{sign:'positive'}).text;return out;
}
const timesOf=(end,count)=>{const T=quantity(end,'time','the end time',{sign:'positive'}).value,k=Number(count);
 if(!Number.isInteger(k)||k<1||k>MAX_INTERVALS)fail(`The study intervals are a whole number from 1 to ${MAX_INTERVALS}.`);
 return Array.from({length:k+1},(_,i)=>Number((T*i/k).toPrecision(15)));};
/** The study: steady ('single') or in time ('transient'). In time every species gets an initial concentration (0
 * mol/m^3 where none is given) and the default times; steady drops the keys of a study in time. */
export function setStudy(doc,type){
 if(type!=='single'&&type!=='transient')fail('The study is steady (single) or in time (transient).');
 const out=copy(doc),{e}=entryOf(out);
 if(type==='single'){out.study={type:'single'};for(const k of TRANSIENT_KEYS)delete e[k];return out;}
 if(isTransient(out))return out;
 const given=isObject(e.initial_concentration)?e.initial_concentration:{};
 e.initial_concentration=Object.fromEntries(speciesNames(out).map(nm=>[nm,given[nm]??'0 mol/m^3']));
 out.study={type:'transient',time:{unit:'s',values:timesOf(DEFAULT_TIMES.end,DEFAULT_TIMES.count)}};
 return out;
}
const requireTransient=(doc,what)=>{if(!isTransient(doc))fail(`A steady study has no ${what}.`);};
/** A species' initial concentration (every species has one in time). */
export function setInitial(doc,nm,raw){
 const out=copy(doc),{e}=entryOf(out);requireTransient(out,'initial concentration');speciesOf(e,nm);
 (e.initial_concentration??={})[nm]=quantity(raw,'concentration','the initial concentration',{sign:'nonnegative'}).text;return out;
}
/** Even study times from 0 to the end time in a number of intervals. */
export function setStudyTimes(doc,end,count){
 requireTransient(doc,'study times');
 const out=copy(doc);out.study={type:'transient',time:{unit:'s',values:timesOf(end,count)}};return out;
}
/** The study's times when they are even from 0: {end, count}; otherwise null. */
export function evenTimes(doc){
 const t=doc?.study?.time,listed=listedTimes(t);if(listed.length<2)return null;   // a list, or start, stop and steps
 const v=listed.map(Number),dt=(v.at(-1)-v[0])/(v.length-1);
 if(v[0]!==0||!v.every((x,i)=>Math.abs(x-i*dt)<=1e-9*Math.abs(v.at(-1))))return null;
 return {end:`${listed.at(-1)} ${t.unit??'s'}`,count:v.length-1};
}
export function setTimeStepping(doc,value){
 if(!STEPPINGS.includes(value))fail('The time stepping is adaptive or fixed.');
 const out=copy(doc),{e}=entryOf(out);requireTransient(out,'time stepping');e.time_stepping=value;return out;
}
export const setType=(doc,type)=>{if(type!==KIND)fail(`The species transport type is ${KIND}.`);entryOf(doc);return copy(doc);};

/** The boundary names the page offers: those of the document's maps and tags, a run's mesh, or the domain's sides. */
export function boundaryNames(doc,record=null){
 const {e}=entryOf(doc),names=new Set();
 for(const n of Object.keys(record?.mesh?.boundary||{}))names.add(n);
 if(!record)for(const n of ['bottom','left','right','top'])names.add(n);
 for(const k of BOUNDARY_MAPS)for(const n of Object.keys(e[k]||{}))names.add(n);
 for(const t of componentOf(doc).boundary_tags||[])if(t?.tag)names.add(t.tag);
 return [...names].sort();
}
const shown=v=>Array.isArray(v)?`(${v.join(', ')})`:isObject(v)?JSON.stringify(v):String(v??'—');
/** "A + B -> C" of a reaction's stoichiometry ("<=>" with a reverse rate). */
export function equation(r){
 const nu=r.stoichiometry||{},side=sign=>Object.entries(nu).filter(([,v])=>Number(v)*sign>0).map(([n,v])=>`${Math.abs(Number(v))===1?'':`${Math.abs(Number(v))} `}${n}`).join(' + ')||'0';
 return `${side(-1)} ${r.reverse_rate_constant!==undefined||r.reverse_arrhenius!==undefined?'<=>':'->'} ${side(1)}`;
}
const rateText=(r,direction)=>{const a=r[`${direction}_arrhenius`];
 if(a!==undefined)return say(W.arrhenius,{a:a.pre_exponential_factor,ea:a.activation_energy});
 return r[`${direction}_rate_constant`]??'—';};
const conditionText=s=>s.condition==='concentration'?`${W.concentration} ${s.value}`:s.condition==='flux'?`${W.flux} ${s.value}`:
 s.condition==='mass_transfer'?`${W.mass_transfer} (k_m ${s.value.mass_transfer_coefficient}, c_b ${s.value.bulk_concentration})`:W.none;

/** The tree rows: [path, label, text]; a refused path is marked. */
export function treeRows(doc,refusal=null,record=null){
 const {name,e}=entryOf(doc),transient=isTransient(doc),species=speciesNames(doc),p=`physics.${name}`;
 const mark=path=>refusal?.path&&String(refusal.path).startsWith(path)?' ⚠':'';
 const rows=[['type',W.study,(transient?W.transient:W.steady)+mark('study')]];
 for(const nm of species){const s=e.species[nm];
  rows.push([`species.${nm}`,`${W.species}: ${nm}`,(s.diffusion_coefficient_per_region!==undefined?`D ${W.per_region}`:`D ${s.diffusion_coefficient??'—'}`)+
   (s.elements?`; ${say(W.elements,{elements:shown(s.elements)})}`:'')+mark(`${p}.species.${nm}`)]);}
 (e.reactions||[]).forEach((r,i)=>rows.push([`reactions.${i}`,`${W.reaction} ${i}: ${equation(r)}`,
  `kf ${rateText(r,'forward')}`+(r.reverse_rate_constant!==undefined||r.reverse_arrhenius!==undefined?`; kr ${rateText(r,'reverse')}`:'')+
  (r.forward_orders||r.reverse_orders?`; ${say(W.orders,{orders:shown({...(r.forward_orders||{}),...(r.reverse_orders?{reverse:r.reverse_orders}:{})})})}`:'')+mark(`${p}.reactions[${i}]`)]));
 for(const [tag,list] of Object.entries(e.surface_reactions||{}))rows.push([`surface.${tag}`,`${W.surface}: ${tag}`,say(W.surface_kept,{n:list.length})+mark(`${p}.surface_reactions.${tag}`)]);
 rows.push(['velocity',W.velocity,(e.flow!==undefined?say(W.flow_kept,{model:e.flow.model??'flow.navier_stokes2d'}):e.advection_velocity?shown(e.advection_velocity):W.velocity_none)+mark(`${p}.advection_velocity`)+mark(`${p}.flow`)]);
 rows.push(['temperature',W.temperature,String(e.temperature??W.temperature_none)+mark(`${p}.temperature`)]);
 for(const b of boundaryNames(doc,record))for(const nm of species)
  rows.push([`boundaries.${b}.${nm}`,`${W.boundaries}: ${b}${SEP}${nm}`,conditionText(conditionOf(doc,b,nm))+BOUNDARY_MAPS.map(k=>mark(`${p}.${k}.${b}.${nm}`)).join('')]);
 rows.push(['stabilization',W.stabilization,(e.stabilization==='supg'?W.stab_supg:W.stab_none)+mark(`${p}.stabilization`)]);
 rows.push(['element_size',W.element_size,String(doc.mesh?.element_size??'—')+mark('mesh')]);
 if(transient){
  rows.push(['initial',W.initial,species.map(nm=>`${nm} ${e.initial_concentration?.[nm]??'—'}`).join(', ')+mark(`${p}.initial_concentration`)]);
  const t=listedTimes(doc.study?.time),even=evenTimes(doc);
  rows.push(['times',W.times,(even?say(W.times_text,{n:even.count,end:even.end}):t.length?say(W.uneven,{n:t.length}):'—')+mark('study.time')]);
  rows.push(['stepping',W.stepping,(W[e.time_stepping??'adaptive']??String(e.time_stepping))+
   (e.relative_tolerance!==undefined||e.concentration_tolerance!==undefined?`; ${say(W.tolerances,{rtol:e.relative_tolerance??'1e-6',atol:e.concentration_tolerance??'1e-12 mol/m^3'})}`:'')+
   mark(`${p}.time_stepping`)+mark(`${p}.relative_tolerance`)+mark(`${p}.concentration_tolerance`)]);
 }
 return rows;
}

/** The tree row a refusal's or a warning's path names. */
export function rowOfPath(doc,path){
 const raw=String(path??''),parts=raw.split('.');
 if(parts[0]==='mesh')return 'element_size';
 if(parts[0]==='study')return isTransient(doc)&&parts[1]==='time'?'times':'type';
 if(parts[0]!=='physics')return 'type';
 const key=parts[2]??'',bare=key.replace(/\[.*$/,''),species=speciesNames(doc);
 if(bare==='species'&&parts[3]&&species.includes(parts[3]))return `species.${parts[3]}`;
 if(bare==='reactions'){const m=/\[(\d+)\]/.exec(key);if(m&&entryOf(doc).e.reactions?.[Number(m[1])])return `reactions.${m[1]}`;}
 if(bare==='surface_reactions'&&parts[3])return `surface.${parts[3].replace(/\[.*$/,'')}`;
 if(bare==='advection_velocity'||bare==='flow')return 'velocity';
 if(bare==='temperature')return 'temperature';
 if(BOUNDARY_MAPS.includes(bare)&&parts[3]){const nm=parts[4]&&species.includes(parts[4])?parts[4]:species[0];return `boundaries.${parts[3]}.${nm}`;}
 if(bare==='stabilization')return 'stabilization';
 if(bare==='initial_concentration')return isTransient(doc)?'initial':'type';
 if(['time_stepping','relative_tolerance','concentration_tolerance'].includes(bare))return isTransient(doc)?'stepping':'type';
 return 'type';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),out=[];
 if(group==='type')out.push(h.form('data-sp-study',W.study,h.select('study',W.study,[['single',W.steady],['transient',W.transient]],isTransient(doc)?'transient':'single'))+h.refusedAt('type'));
 else if(group==='species'){const s=e.species?.[key]??{};
  if(s.diffusion_coefficient_per_region!==undefined)out.push(`<p class="note" data-sp-kept="species">${h.esc(`${key}: ${W.per_region}`)}</p>`+h.refusedAt(`species.${key}`));
  else out.push(h.form(`data-sp-species="${h.esc(key)}"`,`${W.species}: ${key}`,h.input('diffusion',W.diffusion,s.diffusion_coefficient??''))+h.refusedAt(`species.${key}`));}
 else if(group==='reactions'){const r=e.reactions?.[Number(key)]??{};
  const field=d=>r[`${d}_arrhenius`]!==undefined?`<p class="note" data-sp-kept="arrhenius">${h.esc(`${d==='forward'?W.forward:W.reverse}: ${rateText(r,d)}`)}</p>`:
   h.input(d,d==='forward'?W.forward:`${W.reverse} (${W.reverse_none})`,r[`${d}_rate_constant`]??'');
  out.push(h.form(`data-sp-reaction="${h.esc(key)}"`,`${W.reaction} ${key}: ${equation(r)}`,field('forward')+field('reverse'))+
   `<p class="note">${h.esc(W.rate_rule)}</p>`+h.refusedAt(`reactions.${key}`));}
 else if(group==='surface')out.push(`<p class="note" data-sp-kept="surface">${h.esc(`${W.surface}: ${key}: ${say(W.surface_kept,{n:(e.surface_reactions?.[key]??[]).length})}`)}</p>`+h.refusedAt(`surface.${key}`));
 else if(group==='velocity'){
  if(e.flow!==undefined)out.push(`<p class="note" data-sp-kept="flow">${h.esc(say(W.flow_kept,{model:e.flow.model??'flow.navier_stokes2d'}))}</p>`+h.refusedAt('velocity'));
  else{const v=e.advection_velocity??['',''];out.push(h.form('data-sp-velocity',W.velocity,h.input('c0','x',v[0])+h.input('c1','y',v[1]))+h.refusedAt('velocity'));}}
 else if(group==='temperature')out.push(h.form('data-sp-temperature',W.temperature,h.input('temperature',W.temperature,e.temperature??''))+h.refusedAt('temperature'));
 else if(group==='boundaries'){const nm=rest.at(-1),b=rest.slice(0,-1).join('.'),s=conditionOf(doc,b,nm),m=s.condition==='mass_transfer'?s.value:{};
  out.push(h.form(`data-sp-boundary="${h.esc(b)}" data-sp-species="${h.esc(nm)}"`,`${W.boundaries}: ${b}${SEP}${nm}`,
   h.select('condition',W.condition,[['concentration',W.concentration],['flux',W.flux],['mass_transfer',W.mass_transfer],['none',W.none]],s.condition)+
   h.input('value',`${W.value} (${W.concentration}, ${W.flux})`,s.condition==='concentration'||s.condition==='flux'?s.value:'')+
   h.input('k_m',W.k_m,m.mass_transfer_coefficient??'')+h.input('c_b',W.c_b,m.bulk_concentration??''))+
   `<p class="note">${h.esc(W.table_all)}</p>`+h.refusedAt(`boundaries.${b}.${nm}`));}
 else if(group==='stabilization')out.push(h.form('data-sp-stabilization',W.stabilization,h.select('stabilization',W.stabilization,[['none',W.stab_none],['supg',W.stab_supg]],e.stabilization??'none'))+h.refusedAt('stabilization'));
 else if(group==='element_size')out.push(h.form('data-sp-size',W.element_size,h.input('element_size',W.element_size,doc.mesh?.element_size??''))+h.refusedAt('element_size'));
 else if(group==='initial')out.push(h.form('data-sp-initial',W.initial,speciesNames(doc).map(nm=>h.input(`c_${nm}`,`${W.initial} ${nm}`,e.initial_concentration?.[nm]??'')).join(''))+h.refusedAt('initial'));
 else if(group==='times'){const even=evenTimes(doc);
  out.push((even?'':`<p class="note">${h.esc(say(W.uneven,{n:listedTimes(doc.study?.time).length}))}</p>`)+
   h.form('data-sp-times',W.times,h.input('end',W.end_time,even?.end??'')+h.input('count',W.intervals,even?.count??''))+h.refusedAt('times'));}
 else if(group==='stepping')out.push(h.form('data-sp-stepping',W.stepping,h.select('stepping',W.stepping,STEPPINGS.map(s=>[s,W[s]]),e.time_stepping??'adaptive'))+h.refusedAt('stepping'));
 return out.join('');
}
/** Bind the settings forms: edit(fn) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();fn(f,new FormData(f));});
 on('[data-sp-study]',(f,d)=>edit(x=>setStudy(x,d.get('study'))));
 on('form[data-sp-species]:not([data-sp-boundary])',(f,d)=>edit(x=>setDiffusion(x,f.dataset.spSpecies,d.get('diffusion'))));
 on('[data-sp-reaction]',(f,d)=>{const i=f.dataset.spReaction;edit(x=>{let y=x;
  if(d.has('forward'))y=setRate(y,i,'forward',d.get('forward'));if(d.has('reverse'))y=setRate(y,i,'reverse',d.get('reverse'));return y;});});
 on('[data-sp-velocity]',(f,d)=>edit(x=>setVelocity(x,[d.get('c0'),d.get('c1')])));
 on('[data-sp-temperature]',(f,d)=>edit(x=>setTemperature(x,d.get('temperature'))));
 on('[data-sp-boundary]',(f,d)=>{const c=d.get('condition'),spec=c==='concentration'?{concentration:d.get('value')}:c==='flux'?{flux:d.get('value')}:
  c==='mass_transfer'?{mass_transfer:{k_m:d.get('k_m'),c_b:d.get('c_b')}}:{};
  edit(x=>setCondition(x,f.dataset.spBoundary,f.dataset.spSpecies,spec));});
 on('[data-sp-stabilization]',(f,d)=>edit(x=>setStabilization(x,d.get('stabilization'))));
 on('[data-sp-size]',(f,d)=>edit(x=>setElementSize(x,d.get('element_size'))));
 on('[data-sp-initial]',(f,d)=>edit(x=>{let y=x;for(const nm of speciesNames(x))y=setInitial(y,nm,d.get(`c_${nm}`));return y;}));
 on('[data-sp-times]',(f,d)=>edit(x=>setStudyTimes(x,d.get('end'),String(d.get('count')).trim())));
 on('[data-sp-stepping]',(f,d)=>edit(x=>setTimeStepping(x,d.get('stepping'))));
}
/** The check's extra lines: in time, what the estimate is (its fast end; the adaptive steps decide the time). */
export function checkLines(checked){
 if(checked?.estimate_basis!=='fast_end')return [];
 const n=checked.study_intervals,steps=checked.least_steps??n;
 return [say(checked.time_stepping==='fixed'?W.fixed_estimate:W.fast_end,{n,steps,per:steps/n})];
}

/** The adapter as the shell registers it. */
export const SPECIES_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,confirmAboveSeconds:CONFIRM_ABOVE_SECONDS});
