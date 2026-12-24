// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the variably saturated flow adapter (server side physics2d_richards.py): flow.richards2d, the Richards
// equation in pressure head, per metre of depth, transient or steady, in the rectangle form (subdivision_count, the
// soil in the physics entry) or the region form (materials, features, voids, selections). Its setters change values
// only (shapes are edited in the document) and refuse in named words before the document changes; the reader decides
// the rest (the check route's refusal is shown at the row its path names), so the page refuses nothing the reader
// accepts and offers only the reader's units (GET /api/quantities). A field left as it is keeps the document's own
// text: Apply without an edit changes nothing. Each soil row draws θ(h) and K(h) from the law's closed forms, the same
// as galerkin.richards. Runs estimated over 30 s ask first (S9). No soil is named here: a soil row edits the law's
// parameters, and the shipped example gives a working starting soil.

export const ID='richards2d';
export const TYPE='flow.richards2d';
export const TYPES=Object.freeze([TYPE]);
export const EXAMPLES_URL='/static/physics2d-richards-examples.json';
export const CONFIRM_ABOVE_SECONDS=30;
/** The boundary conditions, in one table: a condition type added later is one entry here (and its words). A 'map'
 * condition takes a value per name (a constant or a time table), a 'list' condition only membership. */
export const CONDITIONS=Object.freeze([
 Object.freeze({key:'rainfall_rate',form:'map',quantity:'rainfall_rate'}),
 Object.freeze({key:'inward_volumetric_flux',form:'map',quantity:'inward_volumetric_flux'}),
 Object.freeze({key:'prescribed_pressure_head',form:'map',quantity:'prescribed_pressure_head'}),
 Object.freeze({key:'seepage_face',form:'list'}),
 Object.freeze({key:'free_drainage',form:'list'}),
]);
export const NO_FLOW='no_flow';
/** The kind's conditions the page does not show yet (server side NOT_SHOWN_KEYS): the reader refuses a document with
 * either key at the type row in the words not_shown, before meshing. */
export const NOT_SHOWN_KEYS=Object.freeze(['atmospheric_boundary','water_level_elevation']);
/** soil_model.type: the law's parameters under the kind's own keys (required, optional). */
export const LAWS=Object.freeze({
 van_genuchten_mualem:Object.freeze({required:['residual_water_content','saturated_water_content','van_genuchten_alpha','van_genuchten_exponent','saturated_hydraulic_conductivity'],optional:['pore_connectivity','air_entry_head']}),
 exponential_gardner:Object.freeze({required:['residual_water_content','saturated_water_content','gardner_alpha','saturated_hydraulic_conductivity'],optional:[]}),
});
const BARE=new Set(['residual_water_content','saturated_water_content','van_genuchten_exponent','pore_connectivity']);
/** The warnings that take an accept reason (the kind's). */
export const ACCEPTABLE=Object.freeze(['W-RICHARDS-PONDING','W-RICHARDS-HEAD-NOT-LEVEL','W-RICHARDS-RESOLUTION']);
export const SIDES=Object.freeze(['left','right','bottom','top']);
/** The heads of the soil curves: 40, evenly spaced in log10(−h) from −10⁴ to −10⁻³ m. */
export const CURVE_HEADS=Object.freeze(Array.from({length:40},(_,k)=>-(10**(4-7*k/39))));
/** SI factors of the units the reader's menus give the soil quantities (checked against the registry by test U); a unit
 * not here draws no curve and says so. */
export const SI_FACTORS=Object.freeze({'1/m':1,'1/cm':100,'m/s':1,'mm/day':1e-3/86400,'cm/day':1e-2/86400,'m/day':1/86400,'mm/h':1e-3/3600,'m':1,'cm':0.01,'mm':1e-3});

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Variably saturated flow (Richards)',kind:'Variably saturated flow (Richards)',transient:'transient',steady:'steady',
  soil:'Soil',soil_of:'Soil: {name}',law:'Law',van_genuchten_mualem:'van Genuchten–Mualem',exponential_gardner:'exponential Gardner',
  residual_water_content:'θr, residual water content',saturated_water_content:'θs, saturated water content',van_genuchten_alpha:'α, van Genuchten alpha',
  van_genuchten_exponent:'n, van Genuchten exponent',pore_connectivity:'l, pore connectivity (blank: 0.5)',saturated_hydraulic_conductivity:'Ks, saturated hydraulic conductivity',
  gardner_alpha:'α, Gardner alpha',air_entry_head:'h_s, air-entry head (blank: none)',specific_storage:'Specific storage (blank: 0)',
  curves:'θ(h) and K(h) from the law, on a log head axis from −10⁴ to −10⁻³ m; the saturated end (h ≥ 0: θs, Ks) is marked at the right.',
  curve_theta:'θ(h)',curve_k:'log10 K(h) (m/s)',curve_axis:'−h (m), 10⁴ to 10⁻³, log scale',saturated:'saturated: θs {ts}, Ks {ks} m/s',
  curve_none:'The curves need every parameter as a number with a unit the page converts ({missing}).',
  curve_gap:'{what} cannot be evaluated at heads from {from} m to {to} m with {parameters}: it underflows or loses every digit there, so it is drawn only where it can be.',
  curve_gap_all:'{what} cannot be evaluated at any of the drawn heads with {parameters}: it underflows or loses every digit, so it is not drawn.',
  air_entry_factor:'The air entry changes the soil: below h_s, K is {factor} times the law without it (the page\'s own value, from S_c^(−l) N(S_c)^(−2); the kind gives no number for it).',
  boundary:'Boundary: {name}',condition:'Condition',value:'Value',no_flow:'no flow',no_flow_row:'no flow (no condition)',
  rainfall_rate:'rain',inward_volumetric_flux:'inward flux',prescribed_pressure_head:'prescribed head',seepage_face:'seepage face',free_drainage:'free drainage',
  table:'time table',table_read_only:'A time table is shown here, not edited; Apply keeps it as written.',table_points:'{t} {tu}: {v} {vu}',
  rain_share:'Rain enters each edge at R times its horizontal extent: q = R max(0, −ĝ · n) per unit length (a flat top takes R, a slope R times its horizontal extent, an edge along gravity none). The summary does not report it edge by edge, so the page shows the rule and no number.',
  rain_sideways:'{message} Those edges take no rain.',
  add_condition:'A condition on a boundary',boundary_name:'Boundary name',
  gravity:'Gravity',gravity_x:'ĝ x (bare number)',gravity_y:'ĝ y (bare number)',gravity_text:'ĝ = [{x}, {y}]',
  initial:'Initial state',initial_pressure_head:'Initial pressure head',water_table:'Initial water table point',water_table_x:'x',water_table_y:'y',initial_none:'none (the steady guess is the engine\'s)',
  study:'Study',times:'{n} instants from {from} to {to} {unit}',study_steady:'steady (Newton with continuation)',
  resolution_check:'Resolution check (solve again on the mesh refined once, with the steps halved)',
  resolution_cost:'The resolution check solves the document a second time on the mesh refined once with the time steps halved: about {factor} times the run (the estimate counts it; about {single} s without it).',
  resolution_once:'The resolution check compares the inflow of prescribed-head names only; this document has none it can compare, so it solves once ({factor} times the run).',
  options:'Solver options as written: {text}',none:'none',
  accept:'Acknowledge {code}: reason (blank: none)',accepted:'acknowledged in the document: {codes}',
  front:'At the physics entry, in the kind\'s words: {note}',
  mesh:'Mesh',subdivision_x:'subdivision_count x',subdivision_y:'subdivision_count y',element_size:'Element size',
  not_shown:'This document has an atmospheric boundary (atmospheric_boundary) or a water level (water_level_elevation): these conditions run from the command line and Python (simcase.run); Studio\'s 2D page does not show them yet.'}),
 ko:Object.freeze({title:'변포화 유동(Richards)',kind:'변포화 유동(Richards)',transient:'과도',steady:'정상',
  soil:'흙',soil_of:'흙: {name}',law:'법칙',van_genuchten_mualem:'반 게누흐텐–무알렘',exponential_gardner:'지수 가드너',
  residual_water_content:'θr, 잔류 함수율',saturated_water_content:'θs, 포화 함수율',van_genuchten_alpha:'α, 반 게누흐텐 알파',
  van_genuchten_exponent:'n, 반 게누흐텐 지수',pore_connectivity:'l, 공극 연결도(비우면 0.5)',saturated_hydraulic_conductivity:'Ks, 포화 투수 계수',
  gardner_alpha:'α, 가드너 알파',air_entry_head:'h_s, 공기 유입 수두(비우면 없음)',specific_storage:'비저류 계수(비우면 0)',
  curves:'법칙에서 얻은 θ(h)와 K(h)를 −10⁴부터 −10⁻³ m까지 로그 수두 축에 그립니다. 포화 끝(h ≥ 0: θs, Ks)은 오른쪽에 표시합니다.',
  curve_theta:'함수율 θ(h)',curve_k:'투수 계수 log10 K(h) (m/s)',curve_axis:'−h (m), 10⁴부터 10⁻³까지, 로그 눈금',saturated:'포화: θs {ts}, Ks {ks} m/s',
  curve_none:'곡선에는 모든 매개변수가 이 화면이 환산하는 단위의 수로 필요합니다({missing}).',
  curve_gap:'{what}는 {parameters}에서 {from} m부터 {to} m까지의 수두에서 계산할 수 없습니다. 그곳에서 언더플로되거나 유효 숫자를 모두 잃으므로, 계산할 수 있는 곳만 그립니다.',
  curve_gap_all:'{what}는 {parameters}에서 그리는 수두 어디에서도 계산할 수 없습니다. 언더플로되거나 유효 숫자를 모두 잃으므로 그리지 않습니다.',
  air_entry_factor:'공기 유입은 흙을 바꿉니다: h_s 아래에서 K는 공기 유입이 없는 법칙의 {factor}배입니다(이 화면이 S_c^(−l) N(S_c)^(−2)로 구한 값이며, 종류는 이 수를 주지 않습니다).',
  boundary:'경계: {name}',condition:'조건',value:'값',no_flow:'흐름 없음',no_flow_row:'흐름 없음(조건 없음)',
  rainfall_rate:'비',inward_volumetric_flux:'안쪽 유속',prescribed_pressure_head:'지정 수두',seepage_face:'침출면',free_drainage:'자유 배수',
  table:'시간표',table_read_only:'시간표는 여기서 보이기만 하고 고치지 않습니다. 적용해도 쓴 그대로 남습니다.',table_points:'시각 {t} {tu}: 값 {v} {vu}',
  rain_share:'비는 각 변에 R × 그 변의 수평 길이만큼 들어갑니다: 단위 길이당 q = R max(0, −ĝ · n)(평평한 윗면은 R, 비탈은 R × 수평 길이, 중력을 따라 놓인 변은 0). 요약은 변마다 알려 주지 않으므로, 이 화면은 규칙만 보이고 수는 보이지 않습니다.',
  rain_sideways:'{message} 그 변들에는 비가 들어가지 않습니다.',
  add_condition:'경계의 조건',boundary_name:'경계 이름',
  gravity:'중력',gravity_x:'ĝ x(단위 없는 수)',gravity_y:'ĝ y(단위 없는 수)',gravity_text:'중력 방향 ĝ = [{x}, {y}]',
  initial:'초기 상태',initial_pressure_head:'초기 압력 수두',water_table:'초기 지하수면의 점',water_table_x:'x 좌표',water_table_y:'y 좌표',initial_none:'없음(정상 해석의 초기 추정은 엔진의 것)',
  study:'해석',times:'{from}부터 {to} {unit}까지 {n}개 순간',study_steady:'정상(이어 풀기가 있는 뉴턴)',
  resolution_check:'해상도 점검(메시를 한 번 세분하고 시간 간격을 반으로 하여 다시 풂)',
  resolution_cost:'해상도 점검은 메시를 한 번 세분하고 시간 간격을 반으로 하여 문서를 다시 풉니다: 실행의 약 {factor}배(추정에 넣었음; 점검이 없으면 약 {single}초).',
  resolution_once:'해상도 점검은 지정 수두 이름의 유입만 비교합니다. 이 문서에는 비교할 이름이 없어 한 번만 풉니다(실행의 {factor}배).',
  options:'쓴 그대로의 풀이 선택 사항: {text}',none:'없음',
  accept:'{code} 확인: 까닭(비우면 없음)',accepted:'문서에서 확인함: {codes}',
  front:'물리 항목에서, 종류의 말로: {note}',
  mesh:'메시',subdivision_x:'subdivision_count x 방향',subdivision_y:'subdivision_count y 방향',element_size:'요소 크기',
  not_shown:'이 문서에는 대기 경계(atmospheric_boundary)나 수위(water_level_elevation)가 있습니다. 이 조건은 명령줄과 Python(simcase.run)에서 실행되며, Studio의 2D 화면은 아직 이 조건을 보이지 않습니다.'}),
});
export const W=STRINGS.en;
export const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A Richards document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||e.type!==TYPE)fail(`The Richards adapter runs ${TYPE}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=()=>W.kind;
const component=doc=>Object.values(doc.geometry?.components??{})[0]??null;
/** The rectangle form: subdivision_count and the soil in the physics entry. */
export const isRectangle=doc=>Array.isArray(doc.mesh?.subdivision_count);
const isSteady=doc=>doc.study?.type==='single';
/** The materials whose soil a region document uses: the background's, then each feature's, once each. */
export function soilMaterials(doc){
 const c=component(doc);if(!c)return [];
 const out=[];const add=m=>{if(typeof m==='string'&&!out.includes(m))out.push(m);};
 add(c.background?.material);for(const f of c.features??[])add(f.material);
 return out;
}

// -- the reader's menus ({quantity: {unit, menu}}), from /api/quantities; the shell passes them (menusUrl)
let MENUS=null;
export function useMenus(table){MENUS=table&&typeof table==='object'?table:null;}
export const menuOf=quantity=>MENUS?.[quantity]?.menu??null;
export const MENUS_URL='/api/quantities';
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>", written as typed; only its form is checked here (the reader checks the unit). */
export function quantity(raw,name,what){
 const m=QNUM.exec(String(raw??'')),menu=menuOf(name);
 if(!m)fail(`Enter ${what} as a number and a unit${menu?` such as 1 ${menu[0]}`:''}.`);
 const u=(m[2]??'').trim();     // a number that is not finite goes to the reader, which refuses it in the kind's words
 if(!u)fail(`Give ${what} a unit${menu?` (${menu.join(', ')})`:''}.`);
 return `${m[1]} ${u}`;
}
function number(raw,what){
 const t=String(raw??'').trim(),v=Number(t);
 if(t===''||!Number.isFinite(v))fail(`Enter ${what} as a number.`);
 return v;
}
/** A quantity's text as written: a string, or the value of {value, accept}. */
const textOf=v=>isObject(v)&&'value' in v?v.value:v;
const isTable=v=>isObject(v)&&v.waveform==='table';
const shown=v=>v===undefined||v===null?'—':isTable(v)?W.table:Array.isArray(v)?v.join(', '):isObject(v)&&'value' in v?String(v.value):String(v);
const getAt=(o,path)=>path.reduce((x,k)=>x?.[k],o);
function setAt(o,path,v){let x=o;for(const k of path.slice(0,-1)){if(!isObject(x[k]))x[k]={};x=x[k];}if(v===undefined)delete x[path.at(-1)];else x[path.at(-1)]=v;}
function put(h,path,v){const old=getAt(h,path);if(isObject(old)&&'value' in old)setAt(h,path,{...old,value:v});else setAt(h,path,v);}
const same=(raw,current)=>current!==undefined&&current!==null&&String(raw??'').trim()===String(textOf(current)).trim();

// -- the soil laws: the same closed forms as galerkin.richards (θ, K; the air-entry form of van Genuchten–Mualem)
/** log(a^n / (1 + a^n)) without cancellation, as the engine evaluates it. */
const logRest=(a,n)=>a>1?-Math.log1p(a**(-n)):n*Math.log(a)-Math.log1p(a**n);
function vgSe(s,h){const m=1-1/s.n,a=s.alpha*Math.abs(Math.min(h,0));return h<0?(1+a**s.n)**(-m):1;}
function vgK(s,h){
 if(!(h<0))return s.ks;
 const n=s.n,m=1-1/n,a=s.alpha*(-h),se=(1+a**n)**(-m),bracket=-Math.expm1(m*logRest(a,n));
 return s.ks*se**s.l*bracket**2;
}
/** (S_c, the K factor S_c^(−l) N(S_c)^(−2)) of an air-entry soil. */
export function airEntry(s){
 const n=s.n,m=1-1/n,a=s.alpha*(-s.hs),sc=(1+a**n)**(-m),d=-Math.expm1(m*logRest(a,n));
 return {sc,factor:sc**(-s.l)/d**2};
}
/** θ(h) of a soil {law, tr, ts, alpha, n, l, ks, hs} in SI. */
export function thetaOf(s,h){
 if(s.law==='exponential_gardner')return s.tr+(s.ts-s.tr)*Math.exp(s.alpha*Math.min(h,0));
 if(s.hs===null||s.hs===undefined)return s.tr+(s.ts-s.tr)*vgSe(s,h);
 const {sc}=airEntry(s);return h<s.hs?s.tr+(s.ts-s.tr)*vgSe(s,h)/sc:s.ts;
}
/** K(h) in m/s. */
export function conductivityOf(s,h){
 if(s.law==='exponential_gardner')return s.ks*Math.exp(s.alpha*Math.min(h,0));
 if(s.hs===null||s.hs===undefined)return vgK(s,h);
 const {factor}=airEntry(s);return h<s.hs?factor*vgK(s,h):s.ks;
}
/** A quantity's SI value from its text, by the page's factors: null when the text or its unit is not one of them. */
export function siOf(v,{bare=false}={}){
 const t=textOf(v);
 if(typeof t==='number')return bare?t:null;
 const m=QNUM.exec(String(t??''));if(!m)return null;
 const u=(m[2]??'').trim();
 if(bare)return u?null:Number(m[1]);
 return u in SI_FACTORS?Number(m[1])*SI_FACTORS[u]:null;
}
/** The soil of a soil_model in SI ({law, tr, ts, alpha, n, l, ks, hs}), or {missing: [keys]} where the page cannot read
 * a value (the reader still decides it). */
export function soilOf(model){
 if(!isObject(model)||!LAWS[model.type])return {missing:['type']};
 const law=model.type,missing=[],read=(k,bare,fallback)=>{if(!(k in model))return fallback;const v=siOf(model[k],{bare});if(v===null)missing.push(k);return v;};
 const out={law,tr:read('residual_water_content',true),ts:read('saturated_water_content',true),
  ks:read('saturated_hydraulic_conductivity',false)};
 if(law==='exponential_gardner')out.alpha=read('gardner_alpha',false);
 else{out.alpha=read('van_genuchten_alpha',false);out.n=read('van_genuchten_exponent',true);out.l=read('pore_connectivity',true,0.5);
  out.hs=read('air_entry_head',false,null);if(out.hs===0)out.hs=null;}
 for(const k of LAWS[law].required)if(!(k in model))missing.push(k);
 return missing.length?{missing}:out;
}
/** The curves at CURVE_HEADS: {heads, theta, k}; values that cannot be evaluated (not finite, or K not above 0 on its
 * log axis) are null, and gaps lists [what, from, to] for each run of them. */
export function curvesOf(soil,heads=CURVE_HEADS){
 const theta=heads.map(h=>{const v=thetaOf(soil,h);return Number.isFinite(v)?v:null;});
 const k=heads.map(h=>{const v=conductivityOf(soil,h);return Number.isFinite(v)&&v>0?v:null;});
 const gaps=[];
 for(const [what,list] of [[W.curve_theta,theta],['K(h)',k]]){
  const bad=heads.filter((h,i)=>list[i]===null);
  if(bad.length)gaps.push({what,from:Math.min(...bad),to:Math.max(...bad),all:bad.length===heads.length});
 }
 return {heads:[...heads],theta,k,gaps};
}
const curveParameters=soil=>soil.law==='exponential_gardner'?`gardner_alpha ${sig(soil.alpha)} 1/m`:`van_genuchten_exponent ${sig(soil.n)}, van_genuchten_alpha ${sig(soil.alpha)} 1/m`;
/** The soil row's two curves as SVG (no path holds a value that cannot be evaluated), and its words. */
export function curvesSvg(soil,{width=330,height=130}={}){
 const c=curvesOf(soil),x=h=>40+(width-60)*(4-Math.log10(-h))/7,out=[];
 const panel=(list,label,map,id)=>{
  const ys=list.filter(v=>v!==null).map(map);if(!ys.length)return '';
  const lo=Math.min(...ys),hi=Math.max(...ys),y=v=>10+(height-40)*(hi>lo?(hi-map(v))/(hi-lo):0.5);
  const runs=[];let run=[];c.heads.forEach((h,i)=>{if(list[i]===null){if(run.length)runs.push(run);run=[];}else run.push([x(h),y(list[i])]);});if(run.length)runs.push(run);
  const end=map(id==='k'?soil.ks:soil.ts);
  return `<svg class="p2d-history r2d-curve" viewBox="0 0 ${width} ${height}" role="img" aria-label="${label}" data-r2d-curve="${id}">`+
   runs.map(r=>`<polyline fill="none" stroke="#2f5f9e" stroke-width="1.5" data-r2d-curve-path="${id}" points="${r.map(([a,b])=>`${a.toFixed(2)},${b.toFixed(2)}`).join(' ')}"/>`).join('')+
   `<circle data-r2d-saturated="${id}" cx="${(width-14).toFixed(1)}" cy="${(10+(height-40)*(hi>lo?(hi-end)/(hi-lo):0.5)).toFixed(1)}" r="3" fill="#b5452b"/>`+
   [hi,lo].map(v=>`<text x="2" y="${((10+(height-40)*(hi>lo?(hi-v)/(hi-lo):0.5))+4).toFixed(1)}" font-size="10">${sig(v,3)}</text>`).join('')+
   `<text x="${width/2}" y="${height-16}" font-size="10" text-anchor="middle">${W.curve_axis}</text>`+
   `<text x="40" y="${height-3}" font-size="10">${label}</text></svg>`;};
 out.push(panel(c.theta,W.curve_theta,v=>v,'theta'));
 out.push(panel(c.k,W.curve_k,v=>Math.log10(v),'k'));
 const notes=c.gaps.map(g=>words(g.all?'curve_gap_all':'curve_gap',{what:g.what,from:sig(g.from,3),to:sig(g.to,3),parameters:curveParameters(soil)}));
 return {svg:out.join(''),notes,curves:c};
}

// -- the rows
const conditionOf=(e,tag)=>CONDITIONS.find(c=>c.form==='list'?(e[c.key]??[]).includes(tag):isObject(e[c.key])&&tag in e[c.key])?.key??null;
/** Every boundary name with a condition, in the order of CONDITIONS, once each. */
export function namedBoundaries(e){
 const out=[];for(const c of CONDITIONS){const names=c.form==='list'?(e[c.key]??[]):Object.keys(e[c.key]??{});for(const t of names)if(typeof t==='string'&&!out.includes(t))out.push(t);}
 return out;
}
/** The names without a condition (no flow, the kind's I-DEFAULT-BOUNDARY): the sides of the domain, a void's outer,
 * and the paths of the run's I-DEFAULT-BOUNDARY notes. */
export function unnamedBoundaries(doc,record=null){
 const {name,e}=entryOf(doc),named=namedBoundaries(e),out=[];
 const add=t=>{if(typeof t==='string'&&t&&!named.includes(t)&&!out.includes(t))out.push(t);};
 for(const s of SIDES)add(s);
 const c=component(doc);if(c&&(c.features??[]).some(f=>f.material===null))add('outer');
 for(const t of c?.boundary_tags??[])add(t?.tag);
 for(const w of record?.warnings??[])if(w.code==='I-DEFAULT-BOUNDARY'&&typeof w.path==='string'&&w.path.startsWith(`physics.${name}.`))add(w.path.split('.')[2]);
 return out;
}
const soilRoot=(doc,key)=>key==='soil'?null:['materials',key.slice(5)];
function soilFields(doc,key){
 const {e}=entryOf(doc),root=soilRoot(doc,key),holder=root?getAt(doc,root)??{}:e,model=holder.soil_model??{},law=LAWS[model.type];
 const out=[];
 if(law)for(const k of [...law.required,...law.optional])out.push({path:['soil_model',k],root,label:W[k],quantity:k,...(BARE.has(k)?{kind:'number'}:{}),...(law.optional.includes(k)?{optional:true}:{})});
 out.push({path:['specific_storage'],root,label:W.specific_storage,quantity:'specific_storage',optional:true});
 return out;
}
/** The rows of the tree: [key, label, text, fields]; a field is {path, label, quantity, kind: 'number' | none (a
 * number and a unit), root (from the document instead of the entry), optional}. */
export function rows(doc,record=null){
 const {e}=entryOf(doc),out=[['type',W.kind,`${TYPE} · ${isSteady(doc)?W.steady:W.transient}`,[]]];
 const add=(key,label,text,fields=[])=>out.push([key,label,text,fields]);
 const soilText=m=>m?`${W[m.type]??m.type}${m.air_entry_head?`, h_s ${shown(m.air_entry_head)}`:''}`:'—';
 if(isRectangle(doc)||!component(doc))add('soil',W.soil,soilText(e.soil_model),soilFields(doc,'soil'));
 else for(const m of soilMaterials(doc))add(`soil.${m}`,words('soil_of',{name:m}),soilText(doc.materials?.[m]?.soil_model),soilFields(doc,`soil.${m}`));
 for(const tag of namedBoundaries(e)){const k=conditionOf(e,tag),c=CONDITIONS.find(x=>x.key===k);
  add(`boundary.${tag}`,words('boundary',{name:tag}),c.form==='list'?W[k]:`${W[k]} ${shown(e[k][tag])}`,
   c.form==='map'&&!isTable(e[k][tag])?[{path:[k,tag],label:W.value,quantity:c.quantity}]:[]);}
 for(const tag of unnamedBoundaries(doc,record))add(`boundary.${tag}`,words('boundary',{name:tag}),W.no_flow_row);
 add('add_condition',W.add_condition,'');
 add('gravity',W.gravity,Array.isArray(e.gravity_direction)?words('gravity_text',{x:e.gravity_direction[0],y:e.gravity_direction[1]}):'—');
 add('initial',W.initial,e.initial_pressure_head!==undefined?shown(e.initial_pressure_head):Array.isArray(e.initial_water_table)?`${W.water_table} (${e.initial_water_table.map(shown).join(', ')})`:W.initial_none,
  e.initial_pressure_head!==undefined?[{path:['initial_pressure_head'],label:W.initial_pressure_head,quantity:'initial_pressure_head'}]:[]);
 add('study',W.study,(isSteady(doc)?W.study_steady:timesText(doc))+(e.resolution_check===true?` · ${W.resolution_check.split(' (')[0]}`:''));
 add('mesh',W.mesh,isRectangle(doc)?`subdivision_count ${doc.mesh.subdivision_count.join(' × ')}`:shown(doc.mesh?.element_size),
  isRectangle(doc)?[]:[{path:['mesh','element_size'],root:[],label:W.element_size,quantity:'element_size'}]);
 return out;
}
function timesText(doc){
 const t=doc.study?.time,values=Array.isArray(t)?t:Array.isArray(t?.values)?t.values:null;
 if(!values||!values.length)return '—';
 const unit=isObject(t)?t.unit??'':'';
 return words('times',{n:values.length,from:shown(values[0]),to:shown(values.at(-1)),unit});
}
export const treeRows=(doc,refusal=null,record=null)=>rows(doc,record).map(([key,label,text])=>[key,label,text+(refusal?.path&&rowOfPath(doc,refusal.path)===key&&key!=='type'?' ⚠':'')]);
const rowFields=(doc,key)=>(rows(doc).find(r=>r[0]===key)??fail(`No row ${key}.`))[3];
const holder=(out,f)=>{const {e}=entryOf(out);if(!f.root)return e;let h=out;for(const k of f.root){if(!isObject(h[k]))h[k]={};h=h[k];}return h;};

// -- the setters (each returns a new document; a field whose text is the document's own keeps it)
export function setRow(doc,key,values){
 const out=copy(doc),fields=rowFields(out,key);
 for(const f of fields){
  if(!(f.label in values))continue;
  const raw=values[f.label],h=holder(out,f),current=getAt(h,f.path);
  if(same(raw,current)||(current===undefined&&String(raw??'').trim()===''))continue;
  if(String(raw??'').trim()===''&&f.optional){setAt(h,f.path,undefined);continue;}
  const what=`the ${String(f.label).split(',')[0].toLowerCase()}`;
  put(h,f.path,f.kind==='number'?number(raw,what):quantity(raw,f.quantity,what));
 }
 return out;
}
/** A soil's law: the other law's parameters leave; the new law's are entered on the row (the reader names the ones
 * missing). */
export function setLaw(doc,key,law){
 if(!LAWS[law])fail(`A soil law is ${Object.keys(LAWS).map(k=>W[k]).join(' or ')}.`);
 const out=copy(doc),root=soilRoot(out,key),{e}=entryOf(out),h=root?getAt(out,root):e;
 if(!isObject(h?.soil_model))fail(`No soil at ${key}.`);
 const m=h.soil_model;if(m.type===law)return out;
 const keep=new Set(['type',...LAWS[law].required,...LAWS[law].optional]);
 for(const k of Object.keys(m))if(!keep.has(k))delete m[k];
 m.type=law;return out;
}
function removeName(e,name){
 for(const c of CONDITIONS){
  if(c.form==='list'){if(Array.isArray(e[c.key])){e[c.key]=e[c.key].filter(t=>t!==name);if(!e[c.key].length)delete e[c.key];}}
  else if(isObject(e[c.key])&&name in e[c.key]){delete e[c.key][name];if(!Object.keys(e[c.key]).length)delete e[c.key];}
 }
}
function addName(e,name,key,raw){
 const c=CONDITIONS.find(x=>x.key===key);
 if(c.form==='list'){(e[key]??=([])).push(name);return;}
 (e[key]??=({}))[name]=quantity(raw,c.quantity,`the ${W[key]} of ${name}`);
}
/** One boundary's condition and value: the name leaves its other condition; 'no_flow' leaves every condition (the
 * kind's I-DEFAULT-BOUNDARY). A time table is kept as written (the form shows it, it does not edit it). */
export function setBoundary(doc,tag,key,raw){
 const name=String(tag??'').trim();if(!name)fail('Name the boundary.');
 if(key!==NO_FLOW&&!CONDITIONS.some(c=>c.key===key))fail(`A boundary's condition is ${[...CONDITIONS.map(c=>W[c.key]),W.no_flow].join(', ')}.`);
 const out=copy(doc),{e}=entryOf(out),now=conditionOf(e,name);
 if(key===NO_FLOW){if(now===null)return out;removeName(e,name);return out;}
 const c=CONDITIONS.find(x=>x.key===key);
 if(now===key){
  if(c.form==='list')return out;
  const current=e[key][name];
  if(isTable(current)||same(raw,current))return out;
  const value=quantity(raw,c.quantity,`the ${W[key]} of ${name}`);
  e[key][name]=isObject(current)&&'value' in current?{...current,value}:value;return out;
 }
 if(c.form==='map')quantity(raw,c.quantity,`the ${W[key]} of ${name}`);     // refused before the document changes
 removeName(e,name);addName(e,name,key,raw);return out;
}
/** A condition added on a boundary, whatever it has already (the reader refuses one name under two keys at the second
 * path): left empty, it changes nothing. */
export function addCondition(doc,tag,key,raw){
 const name=String(tag??'').trim();
 if(!name&&!String(raw??'').trim())return copy(doc);
 if(!name)fail('Name the boundary.');
 if(!CONDITIONS.some(c=>c.key===key))fail(`A boundary's condition is ${CONDITIONS.map(c=>W[c.key]).join(', ')}.`);
 const out=copy(doc),{e}=entryOf(out);addName(e,name,key,raw);return out;
}
export function setGravity(doc,x,y){
 const out=copy(doc),{e}=entryOf(out),g=e.gravity_direction;
 if(Array.isArray(g)&&String(x??'').trim()===String(g[0])&&String(y??'').trim()===String(g[1]))return out;
 e.gravity_direction=[number(x,'the gravity direction x'),number(y,'the gravity direction y')];return out;
}
export function setWaterTable(doc,x,y){
 const out=copy(doc),{e}=entryOf(out),p=e.initial_water_table;
 if(!Array.isArray(p))fail('This document has no initial water table.');
 if(same(x,p[0])&&same(y,p[1]))return out;
 e.initial_water_table=[quantity(x,'position','the water table point x'),quantity(y,'position','the water table point y')];return out;
}
/** resolution_check: ticked writes true; unticked removes a true the document holds, and leaves anything else as it
 * is (a document's own false stays). */
export function setResolutionCheck(doc,ticked){
 const out=copy(doc),{e}=entryOf(out);
 if(ticked){if(e.resolution_check===true)return out;e.resolution_check=true;return out;}
 if(e.resolution_check===true)delete e.resolution_check;
 return out;
}
export function setSubdivision(doc,nx,ny){
 const out=copy(doc);if(!isRectangle(out))fail('This document is meshed by element_size.');
 const s=out.mesh.subdivision_count;if(String(nx??'').trim()===String(s[0])&&String(ny??'').trim()===String(s[1]))return out;
 out.mesh.subdivision_count=[number(nx,'subdivision_count x'),number(ny,'subdivision_count y')];return out;
}
/** accept[code] = reason, written only when the user gives one; a blank reason removes the one the document holds. */
export function setAccept(doc,code,reason){
 if(!ACCEPTABLE.includes(code))fail(`${code} takes no accept reason; the kind takes one for ${ACCEPTABLE.join(', ')}.`);
 const out=copy(doc),{e}=entryOf(out),r=String(reason??'').trim(),now=e.accept?.[code];
 if(!r){if(now===undefined)return out;delete e.accept[code];if(!Object.keys(e.accept).length)delete e.accept;return out;}
 if(now===r)return out;(e.accept??=({}))[code]=r;return out;
}
export const setType=(doc,type)=>{if(type!==TYPE)fail(`The Richards type is ${TYPE}.`);return copy(doc);};

/** The tree row a document path names. */
export function rowOfPath(doc,path){
 const raw=String(path??''),parts=raw.split('.').map(x=>x.replace(/\[.*$/,''));
 const rs=rows(doc),have=k=>rs.some(r=>r[0]===k);
 if(parts[0]==='mesh'||parts[0]==='geometry')return 'mesh';
 if(parts[0]==='study')return 'study';
 if(parts[0]==='materials'&&parts[1])return have(`soil.${parts[1]}`)?`soil.${parts[1]}`:'type';
 if(parts[0]==='physics'){
  const {e}=entryOf(doc),key=parts[2]??'',tag=parts[3];
  if(key==='soil_model'||key==='specific_storage')return have('soil')?'soil':'type';
  if(key==='gravity_direction')return 'gravity';
  if(key==='initial_pressure_head'||key==='initial_water_table')return 'initial';
  if(['resolution_check','nonlinear_solver','head_tolerance','residual_tolerance','iteration_limit','step_halvings','seepage_passes','continuation_steps'].includes(key))return 'study';
  const c=CONDITIONS.find(x=>x.key===key);
  if(c){
   if(c.form==='list'){const i=/\[(\d+)\]/.exec(raw.split('.')[2]??'');const name=i?e[key]?.[Number(i[1])]:tag;return name&&have(`boundary.${name}`)?`boundary.${name}`:'add_condition';}
   if(tag===undefined)return key==='rainfall_rate'?'gravity':'type';    // rain without gravity: the path names the key alone
   return have(`boundary.${tag}`)?`boundary.${tag}`:'add_condition';
  }
  if(key&&have(`boundary.${key}`))return `boundary.${key}`;     // a side without a condition (I-DEFAULT-BOUNDARY)
 }
 return 'type';
}

// -- the settings
const labelOf=f=>`${f.label}${f.kind!=='number'&&menuOf(f.quantity)?` (${menuOf(f.quantity).join(', ')})`:''}`;
const warningsAt=(doc,record,row)=>(record?.warnings??[]).filter(w=>w.path!==null&&rowOfPath(doc,w.path)===row);
const matchesDoc=(record,doc)=>!!record&&JSON.stringify(sortKeys(record.document))===JSON.stringify(sortKeys(doc));
const sortKeys=v=>Array.isArray(v)?v.map(sortKeys):isObject(v)?Object.fromEntries(Object.keys(v).sort().map(k=>[k,sortKeys(v[k])])):v;
function acceptForms(doc,row,record,h){
 const {e}=entryOf(doc),codes=new Set();
 for(const w of matchesDoc(record,doc)?warningsAt(doc,record,row):[])if(ACCEPTABLE.includes(w.code))codes.add(w.code);
 for(const code of Object.keys(e.accept??{}))if(ACCEPTABLE.includes(code)&&row===acceptRow(doc,code))codes.add(code);
 return [...codes].map(code=>h.form(`data-r2d-accept="${h.esc(code)}"`,words('accept',{code}),h.input('reason',words('accept',{code}),e.accept?.[code]??''))).join('');
}
/** The row an accept reason belongs to when no run names it: the study row for the resolution warning, else the
 * physics entry. */
const acceptRow=(doc,code)=>code==='W-RICHARDS-RESOLUTION'?'study':'type';
const acceptedNote=(e,h)=>e.accept&&Object.keys(e.accept).length?`<p class="note" data-r2d-accepted>${h.esc(words('accepted',{codes:Object.entries(e.accept).map(([c,r])=>`${c} (${r})`).join('; ')}))}</p>`:'';
const tableHtml=(v,h)=>{
 const t=v.time??{},y=v.values??{},ts=Array.isArray(t.values)?t.values:[],ys=Array.isArray(y.values)?y.values:[];
 const pts=ts.map((x,i)=>[x,ys[i]]).filter(([a,b])=>Number.isFinite(a)&&Number.isFinite(b));
 let svg='';
 if(pts.length>1){const w=260,ht=80,x0=Math.min(...pts.map(p=>p[0])),x1=Math.max(...pts.map(p=>p[0])),lo=Math.min(0,...pts.map(p=>p[1])),hi=Math.max(...pts.map(p=>p[1]));
  const X=a=>10+(w-20)*(x1>x0?(a-x0)/(x1-x0):0.5),Y=b=>8+(ht-24)*(hi>lo?(hi-b)/(hi-lo):0.5);
  svg=`<svg class="p2d-history" viewBox="0 0 ${w} ${ht}" role="img" aria-label="${h.esc(W.table)}" data-r2d-table-graph><polyline fill="none" stroke="#2f5f9e" stroke-width="1.5" points="${pts.map(([a,b])=>`${X(a).toFixed(1)},${Y(b).toFixed(1)}`).join(' ')}"/><text x="10" y="${ht-4}" font-size="10">${h.esc(`${t.unit??''}: ${x0} to ${x1}; ${y.unit??''}: ${lo} to ${hi}`)}</text></svg>`;}
 return `<p class="note" data-r2d-table-read-only>${h.esc(W.table_read_only)}</p><ul class="note" data-r2d-table-points>${ts.map((x,i)=>`<li>${h.esc(words('table_points',{t:x,tu:t.unit??'',v:ys[i],vu:y.unit??''}))}</li>`).join('')}</ul>${svg}`;
};
function soilHtml(doc,key,h,record){
 const {e}=entryOf(doc),root=soilRoot(doc,key),hold=root?getAt(doc,root)??{}:e,model=hold.soil_model;
 let html='';
 if(isObject(model)){
  html+=h.form(`data-r2d-law="${h.esc(key)}"`,W.law,h.select('law',W.law,Object.keys(LAWS).map(k=>[k,W[k]]),model.type));
  const soil=soilOf(model);
  if(soil.missing)html+=`<p class="note" data-r2d-curve-none>${h.esc(words('curve_none',{missing:soil.missing.join(', ')}))}</p>`;
  else{const c=curvesSvg(soil);html+=`<p class="note">${h.esc(W.curves)}</p><div data-r2d-curves="${h.esc(key)}">${c.svg}</div>`+
   `<p class="note" data-r2d-saturated-note>${h.esc(words('saturated',{ts:sig(soil.ts),ks:sig(soil.ks)}))}</p>`+
   c.notes.map(n=>`<p class="note" data-r2d-curve-gap>${h.esc(n)}</p>`).join('');
   if(soil.law==='van_genuchten_mualem'&&soil.hs!==null&&soil.hs!==undefined){const {factor}=airEntry(soil);
    html+=`<p class="note" role="note" data-r2d-air-entry>${h.esc(words('air_entry_factor',{factor:sig(factor,3)}))}</p>`;}}
 }
 return html;
}
/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}); the shown
 * record (or null) gives the run's words at its rows. */
export function settingsOf(doc,selection,h,record=null){
 const {e}=entryOf(doc),row=rows(doc,record).find(r=>r[0]===selection);if(!row)return '';
 const fields=row[3];let html='';
 const fieldForm=()=>fields.length?h.form(`data-r2d-row="${h.esc(selection)}"`,row[1],fields.map(f=>h.input(f.label,labelOf(f),textOf(getAt(holder(copy(doc),f),f.path))??'')).join('')):'';
 const here=matchesDoc(record,doc)?warningsAt(doc,record,selection):[];
 if(selection==='type'){
  const note=matchesDoc(record,doc)?record.richards?.front_resolution_note:null;
  if(NOT_SHOWN_KEYS.some(k=>k in e)&&!h.refusedAt('type'))html+=`<p class="note" data-r2d-not-shown>${h.esc(W.not_shown)}</p>`;
  html+=`<p class="note">${h.esc(`${TYPE} · ${isSteady(doc)?W.steady:W.transient}`)}</p>`+(note?`<p class="note" data-r2d-front>${h.esc(words('front',{note}))}</p>`:'')+acceptForms(doc,'type',record,h)+acceptedNote(e,h);
 }else if(selection==='soil'||selection.startsWith('soil.')){
  html+=soilHtml(doc,selection,h,record)+fieldForm();
 }else if(selection.startsWith('boundary.')){
  const tag=selection.slice(9),k=conditionOf(e,tag),c=CONDITIONS.find(x=>x.key===k),v=c?.form==='map'?e[k][tag]:undefined;
  const options=[...CONDITIONS.map(x=>[x.key,W[x.key]]),[NO_FLOW,W.no_flow]];
  html+=h.form(`data-r2d-boundary="${h.esc(tag)}"`,words('boundary',{name:tag}),h.select('condition',W.condition,options,k??NO_FLOW)+
   (c?.form==='map'&&!isTable(v)?h.input('value',labelOf({label:W.value,quantity:c.quantity}),textOf(v)):c?.form==='map'?'':h.input('value',W.value,'')));
  if(isTable(v))html+=tableHtml(v,h);
  if(k==='rainfall_rate'){html+=`<p class="note" data-r2d-rain-share>${h.esc(W.rain_share)}</p>`;
   for(const w of here.filter(w=>w.code==='I-RICHARDS-RAIN-SIDEWAYS'))html+=`<p class="note" data-r2d-sideways>${h.esc(words('rain_sideways',{message:w.message}))}</p>`;}
  if(k===null){const w=here.find(w=>w.code==='I-DEFAULT-BOUNDARY');html+=`<p class="note" data-r2d-no-flow>${h.esc(w?w.message:W.no_flow_row)}</p>`;}
  const sp=matchesDoc(record,doc)?record.richards?.seepage?.[tag]:null;
  if(sp)html+=seepageHtml(sp,record,h);
  html+=acceptForms(doc,selection,record,h);
 }else if(selection==='add_condition'){
  html+=h.form('data-r2d-add-condition',W.add_condition,h.input('tag',W.boundary_name,'')+h.select('condition',W.condition,CONDITIONS.map(x=>[x.key,W[x.key]]),CONDITIONS[0].key)+h.input('value',W.value,''));
 }else if(selection==='gravity'){
  const g=Array.isArray(e.gravity_direction)?e.gravity_direction:['',''];
  html+=h.form('data-r2d-gravity',W.gravity,h.input('x',W.gravity_x,g[0])+h.input('y',W.gravity_y,g[1]));
 }else if(selection==='initial'){
  html+=fieldForm();
  if(Array.isArray(e.initial_water_table))html+=h.form('data-r2d-water-table',W.water_table,h.input('x',labelOf({label:W.water_table_x,quantity:'position'}),textOf(e.initial_water_table[0]))+h.input('y',labelOf({label:W.water_table_y,quantity:'position'}),textOf(e.initial_water_table[1])));
 }else if(selection==='study'){
  const opts=['nonlinear_solver','head_tolerance','residual_tolerance','iteration_limit','step_halvings','seepage_passes','continuation_steps'].filter(k=>k in e).map(k=>`${k} ${shown(e[k])}`);
  html+=`<p class="note">${h.esc(row[2])}</p><p class="note" data-r2d-options>${h.esc(words('options',{text:opts.length?opts.join(', '):W.none}))}</p>`;
  html+=h.form('data-r2d-study',W.study,`<label><input type="checkbox" name="resolution_check" value="on" aria-label="${h.esc(W.resolution_check)}"${e.resolution_check===true?' checked':''}> ${h.esc(W.resolution_check)}</label>`);
  html+=acceptForms(doc,'study',record,h);
 }else if(selection==='mesh'){
  if(isRectangle(doc))html+=h.form('data-r2d-subdivision',W.mesh,h.input('nx',W.subdivision_x,doc.mesh.subdivision_count[0])+h.input('ny',W.subdivision_y,doc.mesh.subdivision_count[1]));
  else html+=fieldForm();
 }
 return html+h.refusedAt(selection);
}
/** A seepage name's active node count against time and its first active time (from the shown record). */
function seepageHtml(sp,record,h){
 const t=record.time?.values??[0],counts=sp.active_nodes,w=300,ht=90,x0=t[0],x1=t.at(-1),hi=Math.max(1,sp.nodes_count);
 const X=a=>30+(w-40)*(x1>x0?(a-x0)/(x1-x0):0.5),Y=b=>8+(ht-30)*(hi-b)/hi;
 const first=sp.first_active_time===null||sp.first_active_time===undefined?'never':`${sig(sp.first_active_time)} s`;
 return `<p class="note" data-r2d-seepage>${h.esc(`seepage: ${counts.at(-1)} of ${sp.nodes_count} nodes active at the end; first active at ${first}`)}</p>`+
  (counts.length>1?`<svg class="p2d-history" viewBox="0 0 ${w} ${ht}" role="img" aria-label="${h.esc(`active seepage nodes against time: ${counts.join(', ')}`)}" data-r2d-seepage-graph><polyline fill="none" stroke="#2f5f9e" stroke-width="1.5" points="${counts.map((c,i)=>`${X(t[i]).toFixed(1)},${Y(c).toFixed(1)}`).join(' ')}"/><text x="30" y="${ht-6}" font-size="10">${h.esc(`t (s), ${sig(x0,3)} to ${sig(x1,3)}; active nodes, 0 to ${sp.nodes_count}`)}</text></svg>`:'');
}
/** Bind the settings forms: edit(fn) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();const d=new FormData(f);edit(x=>fn(x,f,d));});
 on('[data-r2d-row]',(x,f,d)=>setRow(x,f.dataset.r2dRow,Object.fromEntries([...d.entries()])));
 on('[data-r2d-law]',(x,f,d)=>setLaw(x,f.dataset.r2dLaw,d.get('law')));
 on('[data-r2d-boundary]',(x,f,d)=>setBoundary(x,f.dataset.r2dBoundary,d.get('condition'),d.get('value')));
 on('[data-r2d-add-condition]',(x,f,d)=>addCondition(x,d.get('tag'),d.get('condition'),d.get('value')));
 on('[data-r2d-gravity]',(x,f,d)=>setGravity(x,d.get('x'),d.get('y')));
 on('[data-r2d-water-table]',(x,f,d)=>setWaterTable(x,d.get('x'),d.get('y')));
 on('[data-r2d-study]',(x,f,d)=>setResolutionCheck(x,d.get('resolution_check')!==null));
 on('[data-r2d-subdivision]',(x,f,d)=>setSubdivision(x,d.get('nx'),d.get('ny')));
 on('[data-r2d-accept]',(x,f,d)=>setAccept(x,f.dataset.r2dAccept,d.get('reason')));
}
/** The check route's lines: the resolution check's cost, before the run. */
export function checkLines(checked){
 const r=checked?.resolution_check;if(!checked?.ok||!r)return [];
 return [r.applies?words('resolution_cost',{factor:sig(r.factor,2),single:sig(r.single_seconds,2)}):words('resolution_once',{factor:sig(r.factor,2)})];
}

/** The adapter as the shell registers it. */
export const RICHARDS_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true,confirmAboveSeconds:CONFIRM_ABOVE_SECONDS,
 menusUrl:MENUS_URL,useMenus});
