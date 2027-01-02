// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the semiconductor adapter (server side physics2d_semiconductor.py): semiconductor.steady2d, steady
// drift–diffusion with Boltzmann statistics and a bias sweep. Its setters change values only (regions and contact
// segments are edited in the document) and refuse in named words before the document changes:
//  - the temperature, the recombination mechanisms (SRH, Auger), the method and the bias step;
//  - each region's donor and acceptor concentration, in 1/cm^3 or 1/m^3, written as typed (never converted), or the
//    erf junction's five values;
//  - each contact's voltage (one value, or the sweep as a comma-separated list in V) and a gate's work function from midgap
//    difference; a contact's type and boundary are read-only;
//  - each material's values that the kind reads, and the element size.
// The unit spellings accepted are the reader's own (each is checked against Document.validate by the tests).
import {writtenNumber} from './workspace-number.mjs';
import {inSi,unitsOf} from './workspace-units.mjs';
import {addWords} from './workspace-cad-ko.mjs';

export const ID='semiconductor2d';
export const TYPE='semiconductor.steady2d';
export const TYPES=Object.freeze([TYPE]);
export const METHODS=Object.freeze(['newton','gummel']);
export const MECHANISMS=Object.freeze(['srh','auger']);
export const EXAMPLES_URL='/static/physics2d-semiconductor-examples.json';

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Semiconductor (drift–diffusion)',kind:'Semiconductor (drift–diffusion)',temperature:'Temperature',
  recombination:'Recombination',srh:'SRH (Shockley–Read–Hall)',auger:'Auger',none:'none',method:'Method',newton:'Newton',gummel:'Gummel',
  bias_step:'Bias step',doping:'Doping',donors:'Donor concentration',acceptors:'Acceptor concentration',unit:'Unit',
  profile:'Doping profile (erf junction)',peak:'Peak net concentration',junction:'Junction',transition:'Transition length',
  axis:'Axis',donor_side:'Donors',above:'above',below:'below',contacts:'Contacts',contact_type:'Type',boundary:'Boundary',
  voltage:'Voltage (one value, or the sweep: a comma-separated list in V)',work_function:'Gate work function from midgap',work_function_note:'The gate work function minus the semiconductor\'s intrinsic level (over q); 0 V is a midgap gate. The flat band is at V_g = this + ψ_bulk; from a textbook φ_ms (flat band at V_g = φ_ms), write φ_ms − ψ_bulk.',
  materials:'Materials',element_size:'Element size',insulator:'insulator',same_as:'= {value}',
  read_only:'the type and boundary are edited in the document',points:'{n} bias point(s)',
  mechanism_needs:'{mechanism} reads {keys} of every semiconductor material, and {material} gives no {missing}. Add {missing} to materials.{material} in the document first (this page edits only the values a material already gives).',
  mechanism_off:'Recombination without {mechanisms}: removed from the document, as no mechanism reads them: {removed}. To have them back, tick the mechanism and type them in the document again.'}),
 ko:Object.freeze({title:'반도체(드리프트–확산)',kind:'반도체(드리프트–확산)',temperature:'온도',
  recombination:'재결합',srh:'SRH(쇼클리–리드–홀)',auger:'오제',none:'없음',method:'방법',newton:'뉴턴',gummel:'거멜',
  bias_step:'바이어스 걸음',doping:'도핑',donors:'도너 농도',acceptors:'억셉터 농도',unit:'단위',
  profile:'도핑 분포(erf 접합)',peak:'최대 순 농도',junction:'접합 위치',transition:'전이 길이',
  axis:'축',donor_side:'도너 쪽',above:'위',below:'아래',contacts:'접점',contact_type:'종류',boundary:'경계',
  voltage:'전압(한 값, 또는 훑기: 쉼표로 나눈 V 목록)',work_function:'미드갭 기준 게이트 일함수',work_function_note:'게이트 일함수에서 반도체의 진성 준위를 뺀 값(q로 나눔); 0 V는 미드갭 게이트입니다. 평탄 대역은 V_g = 이 값 + ψ_bulk에 있습니다. 교과서의 φ_ms(평탄 대역이 V_g = φ_ms)에서는 φ_ms − ψ_bulk를 쓰십시오.',
  materials:'재료',element_size:'요소 크기',insulator:'절연체',same_as:'= {value}',
  read_only:'종류와 경계는 문서에서 고칩니다',points:'바이어스 점 {n}개',
  mechanism_needs:'{mechanism}은(는) 모든 반도체 재료의 {keys}을(를) 읽는데, {material}에는 {missing}이(가) 없습니다. 먼저 문서의 materials.{material}에 {missing}을(를) 넣으세요(이 화면은 재료가 이미 주는 값만 고칩니다).',
  mechanism_off:'{mechanisms} 없는 재결합: 읽는 메커니즘이 없어 문서에서 지웠습니다: {removed}. 되돌리려면 메커니즘을 켜고 문서에 다시 적으세요.'}),
});
export const W=STRINGS.en;
// the refusals and notices with a name in them: the language switch is taught their Korean on this page
const TAUGHT=['mechanism_needs','mechanism_off'];
const pick=(keys,o)=>Object.fromEntries(keys.map(k=>[k,o[k]]));
addWords(pick(TAUGHT,STRINGS.en),pick(TAUGHT,STRINGS.ko),'physics2d');
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A semiconductor document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||e.type!==TYPE)fail(`The semiconductor adapter runs ${TYPE}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=()=>W.kind;

// the reader's spellings, the first the default; the factor to SI
export const UNITS=Object.freeze({
 concentration:{...unitsOf(['intrinsic_carrier_concentration'],['1/cm^3','1/m^3']),'cm^-3':1e6,'m^-3':1},temperature:unitsOf(['temperature'],['K']),
 voltage:unitsOf(['electrode_potential','bias_step','gate_work_function_from_midgap'],['V','mV']),length:unitsOf(['element_size'],['um','nm','m']),mobility:unitsOf(['electron_mobility'],['cm^2/(V s)','m^2/(V s)']),
 lifetime:unitsOf(['electron_lifetime'],['s','us','ns']),auger:unitsOf(['electron_auger_coefficient'],['cm^6/s','m^6/s'])});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind: {text, si, value, unit}; refused in named words. */
export function quantity(raw,kind,what,{sign='any'}={}){
 const m=QNUM.exec(String(raw??'')),units=UNITS[kind],first=Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit (${Object.keys(units).join(', ')}).`);
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 const si=u==='degC'?inSi(v,u):v*units[u];
 if(sign==='positive'&&!(si>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be above 0.`);
 if(sign==='nonnegative'&&!(si>=0))fail(`${what[0].toUpperCase()+what.slice(1)} must be 0 or above.`);
 return {text:`${writtenNumber(m[1])} ${u}`,si,value:v,unit:u};
}
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
/** A concentration in the other unit: "1e16 1/cm^3" → "1e+22 m⁻³" (shown beside the row, never written). */
export function otherUnit(text){
 const e=v=>{const x=sig(v);return x!==0&&(Math.abs(x)>=1e5||Math.abs(x)<1e-3)?x.toExponential():String(x);};
 try{const q=quantity(text,'concentration','a concentration');
  return q.unit.includes('cm')?`${e(q.si)} m⁻³`:`${e(q.si/1e6)} cm⁻³`;}catch{return '';}
}
const shownValue=v=>Array.isArray(v)?`[${v.join(', ')}]`:isObject(v)&&Array.isArray(v.values)?`[${v.values.join(', ')}] ${v.unit??''}`.trim():String(v??'—');
const componentOf=doc=>{const c=Object.values(doc?.geometry?.components??{});if(c.length!==1)fail('A semiconductor document has one geometry component.');return c[0];};

/** The region names: the background and each named rect. */
export function regionNames(doc){
 const c=componentOf(doc);return ['background',...(c.features??[]).filter(f=>f.name).map(f=>f.name)];
}
export const insulatorsOf=doc=>entryOf(doc).e.insulator_regions??[];
export const semiconductorRegions=doc=>regionNames(doc).filter(r=>!insulatorsOf(doc).includes(r));

export function setTemperature(doc,raw){
 const out=copy(doc);entryOf(out).e.temperature=quantity(raw,'temperature','the temperature',{sign:'positive'}).text;return out;
}
/** The material values each mechanism reads (the reader's MECHANISM_KEYS). */
export const MECHANISM_KEYS=Object.freeze({srh:Object.freeze(['electron_lifetime','hole_lifetime']),auger:Object.freeze(['electron_auger_coefficient','hole_auger_coefficient'])});
/** The materials of the semiconductor regions (the background and each named rect, less the insulators). */
export function semiconductorMaterials(doc){
 const c=componentOf(doc),insulators=insulatorsOf(doc),of={background:c.background?.material};
 for(const f of c.features??[])if(f?.name&&f.type==='rect')of[f.name]=f.material;
 return [...new Set(Object.entries(of).filter(([r,m])=>!insulators.includes(r)&&typeof m==='string').map(([,m])=>m))];
}
/** The mechanisms on every semiconductor region (the list form); a per-region object is kept as written. A mechanism
 * whose values a semiconductor material does not give is refused, naming the material and the keys (the material
 * form edits only the values a material gives). A mechanism taken off takes the values only it reads from every
 * semiconductor material (the reader refuses values it would not read): {doc, removed: [{material, key, value}]}. */
export function recombinationEdit(doc,list){
 if(!Array.isArray(list)||list.some(m=>!MECHANISMS.includes(m)))fail(`The recombination mechanisms are ${MECHANISMS.join(' and ')}.`);
 const out=copy(doc),{e}=entryOf(out);
 if(isObject(e.recombination))fail('The recombination is given per region; it is edited in the document.');
 const next=MECHANISMS.filter(m=>list.includes(m));
 for(const mech of next)for(const name of semiconductorMaterials(out)){
  const m=out.materials?.[name];if(!isObject(m))continue;   // a material the document does not give: the reader says so
  const missing=MECHANISM_KEYS[mech].filter(k=>!(k in m));
  if(missing.length)fail(words('mechanism_needs',{mechanism:W[mech],keys:MECHANISM_KEYS[mech].join(' and '),material:name,missing:missing.join(' and ')}));
 }
 const removed=[],was=Array.isArray(e.recombination)?e.recombination:[];
 for(const mech of was.filter(m=>MECHANISM_KEYS[m]&&!next.includes(m)))for(const name of semiconductorMaterials(out)){
  const m=out.materials?.[name];if(!isObject(m))continue;
  for(const key of MECHANISM_KEYS[mech])if(key in m){removed.push({material:name,key,value:m[key]});delete m[key];}
 }
 e.recombination=next;return {doc:out,removed};
}
export const setRecombination=(doc,list)=>recombinationEdit(doc,list).doc;
/** The notice of the values a mechanism taken off removed, each with its value (the 2D page has no Undo); '' for none. */
export function removedNotice(doc,removed){
 if(!removed.length)return '';
 const off=MECHANISMS.filter(m=>(Array.isArray(entryOf(doc).e.recombination)?entryOf(doc).e.recombination:[]).includes(m)).filter(m=>removed.some(r=>MECHANISM_KEYS[m].includes(r.key)));
 return words('mechanism_off',{mechanisms:off.map(m=>W[m]).join(' and '),
  removed:removed.map(r=>`materials.${r.material}.${r.key} ${typeof r.value==='string'?r.value:JSON.stringify(r.value)}`).join(', ')});
}
export function setMethod(doc,method,step){
 if(!METHODS.includes(method))fail(`The method is ${METHODS.join(' or ')}.`);
 const was=entryOf(doc).e,text=String(step??'').trim();
 // the defaults the form showed (newton, 0.05 V) for keys the document leaves out: nothing written for them
 const keepMethod=was.method===undefined&&method==='newton',keepStep=was.bias_step===undefined&&text==='0.05 V';
 const out=copy(doc),{e}=entryOf(out);
 if(!keepMethod)e.method=method;
 if(!keepStep)e.bias_step=was.bias_step!==undefined&&text===String(was.bias_step).trim()?was.bias_step:quantity(step,'voltage','the bias step',{sign:'positive'}).text;
 return out;
}
/** A region's donor and acceptor concentrations, each a number in the chosen unit (written as typed). */
/** A concentration as typed (a number and its unit, in any of the reader's spellings); a value whose text is the
 * document's own is kept exactly as it is, so Apply without an edit changes nothing. */
function concentration(raw,current,what,sign){
 const text=String(raw??'').trim();
 if(current!==undefined&&text===String(current).trim())return current;
 return quantity(text,'concentration',what,{sign}).text;
}
/** A region's donor and acceptor concentrations, each a number and a unit (written as typed, never converted). */
export function setDoping(doc,region,{donors,acceptors}){
 const out=copy(doc),{e}=entryOf(out);
 if(!isObject(e.doping))fail('This document gives its doping as a profile; edit the profile.');
 if(!semiconductorRegions(out).includes(region))fail(`${region} is not a semiconductor region (${semiconductorRegions(out).join(', ')}).`);
 const d=e.doping[region]??{};
 e.doping[region]={...d,donor_concentration:concentration(donors,d.donor_concentration,`the donor concentration of ${region}`,'nonnegative'),
  acceptor_concentration:concentration(acceptors,d.acceptor_concentration,`the acceptor concentration of ${region}`,'nonnegative')};
 return out;
}
export function setProfile(doc,{peak,junction,transition,axis,donors}){
 const out=copy(doc),{e}=entryOf(out),p=e.doping_profile;
 if(!isObject(p))fail('This document gives its doping per region; edit each region.');
 if(!['x','y'].includes(axis))fail('The axis is x or y.');
 if(!['above','below'].includes(donors))fail('The donors are above or below the junction.');
 const kept=(raw,current,kind,what,sign)=>String(raw??'').trim()===String(current??'').trim()&&current!==undefined?current:quantity(raw,kind,what,{sign}).text;
 e.doping_profile={...p,type:'erf_junction',peak_net_concentration:concentration(peak,p.peak_net_concentration,'the peak net concentration','positive'),
  junction:kept(junction,p.junction,'length','the junction','any'),transition_length:kept(transition,p.transition_length,'length','the transition length','positive'),axis,donors};
 return out;
}
/** A contact's voltage: one value ("0.6 V" or "0.6") or the sweep, a comma-separated list in V. */
export function setVoltage(doc,contact,raw){
 const out=copy(doc),{e}=entryOf(out),c=e.contacts?.[contact];if(!isObject(c))fail(`No contact named ${contact}.`);
 const text=String(raw??'').trim();
 if(text.includes(',')){
  const values=text.split(',').map(x=>x.trim().replace(/\s*V$/,''));
  if(values.some(v=>v===''||!Number.isFinite(Number(v))))fail('Enter the sweep as numbers in V separated by commas, such as -0.5, 0, 0.6.');
  c.voltage={unit:'V',values:values.map(Number)};
 }else c.voltage=quantity(/^\s*[-+.\d]/.test(text)&&!/[a-zA-Z]/.test(text)?`${text} V`:text,'voltage',`the voltage of ${contact}`).text;
 return out;
}
export function setWorkFunction(doc,contact,raw){
 const out=copy(doc),{e}=entryOf(out),c=e.contacts?.[contact];if(!isObject(c))fail(`No contact named ${contact}.`);
 if(c.type!=='gate')fail(`${contact} is an ohmic contact; only a gate has a work function.`);
 c.gate_work_function_from_midgap=quantity(raw,'voltage','the gate work function from midgap').text;return out;
}
const MATERIAL_KINDS={intrinsic_carrier_concentration:'concentration',electron_mobility:'mobility',hole_mobility:'mobility',
 electron_lifetime:'lifetime',hole_lifetime:'lifetime',electron_auger_coefficient:'auger',hole_auger_coefficient:'auger'};
/** A material's values: the relative permittivity (a number) and each carrier property it already gives. */
export function setMaterial(doc,name,values){
 const out=copy(doc),m=out.materials?.[name];if(!isObject(m))fail(`No material named ${name}.`);
 for(const [key,raw] of Object.entries(values)){
  if(key==='relative_permittivity'){const v=Number(String(raw).trim());if(!(v>0))fail('The relative permittivity is a number above 0.');m[key]=v;continue;}
  if(!(key in MATERIAL_KINDS))fail(`${key} is not a material value of this kind.`);
  if(!(key in m))fail(`${name} gives no ${key}; add it in the document.`);
  m[key]=quantity(raw,MATERIAL_KINDS[key],key.replaceAll('_',' '),{sign:'positive'}).text;
 }
 return out;
}
export function setElementSize(doc,raw){
 const out=copy(doc);(out.mesh??={}).element_size=quantity(raw,'length','the element size',{sign:'positive'}).text;return out;
}
export const setType=(doc,type)=>{if(type!==TYPE)fail(`The semiconductor type is ${TYPE}.`);return copy(doc);};

const voltageText=v=>isObject(v)&&Array.isArray(v.values)?`${v.values.join(', ')} ${v.unit??'V'}`:String(v??'—');
const sweepLength=e=>Math.max(1,...Object.values(e.contacts??{}).map(c=>isObject(c.voltage)&&Array.isArray(c.voltage.values)?c.voltage.values.length:1));
/** The tree rows ([key, label, text]); a row whose path the refusal names is marked. */
export function treeRows(doc,refusal=null){
 const {name,e}=entryOf(doc),rows=[['type',W.kind,`${TYPE} · ${words('points',{n:sweepLength(e)})}`]];
 const mark=path=>refusal?.path&&String(refusal.path).startsWith(path)?' ⚠':'';
 rows.push(['temperature',W.temperature,`${e.temperature??'—'}${mark(`physics.${name}.temperature`)}`]);
 rows.push(['recombination',W.recombination,`${Array.isArray(e.recombination)?(e.recombination.join(', ')||W.none):JSON.stringify(e.recombination)}${mark(`physics.${name}.recombination`)}`]);
 rows.push(['method',W.method,`${e.method??'newton'}, ${W.bias_step} ${e.bias_step??'0.05 V'}${mark(`physics.${name}.bias_step`)}${mark(`physics.${name}.method`)}`]);
 if(isObject(e.doping_profile))rows.push(['profile',W.profile,`${e.doping_profile.peak_net_concentration}, ${e.doping_profile.axis} = ${e.doping_profile.junction}${mark(`physics.${name}.doping_profile`)}`]);
 else for(const r of semiconductorRegions(doc)){const d=e.doping?.[r]??{};
  rows.push([`doping.${r}`,`${W.doping}: ${r}`,`Nd ${d.donor_concentration??'—'}, Na ${d.acceptor_concentration??'—'}${mark(`physics.${name}.doping.${r}`)}${r===semiconductorRegions(doc)[0]&&refusal?.path===`physics.${name}.doping`?' ⚠':''}`]);}
 for(const [c,v] of Object.entries(e.contacts??{}))rows.push([`contacts.${c}`,`${W.contacts}: ${c}`,`${v.type} on ${v.boundary}, ${voltageText(v.voltage)}${mark(`physics.${name}.contacts.${c}`)}`]);
 for(const m of Object.keys(doc.materials??{}))rows.push([`materials.${m}`,`${W.materials}: ${m}`,`εr ${doc.materials[m].relative_permittivity??'—'}${mark(`materials.${m}`)}`]);
 rows.push(['mesh',W.element_size,`${doc.mesh?.element_size??'—'}${mark('mesh')}`]);
 return rows;
}
const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
/** The tree row a document path names. */
export function rowOfPath(doc,path){
 const parts=String(path??'').split('.').map(x=>x.replace(/\[.*$/,''));
 if(parts[0]==='materials'&&parts[1])return `materials.${parts[1]}`;
 if(parts[0]==='mesh'||parts[0]==='geometry')return 'mesh';
 if(parts[0]==='physics'){
  const key=parts[2]??'',{e}=entryOf(doc);
  if(key==='temperature'||key==='statistics')return 'temperature';
  if(key==='recombination')return 'recombination';
  if(key==='method'||key==='bias_step')return 'method';
  if(key==='doping_profile')return 'profile';
  if(key==='doping'){const r=parts[3]&&semiconductorRegions(doc).includes(parts[3])?parts[3]:semiconductorRegions(doc)[0];return isObject(e.doping_profile)?'profile':`doping.${r}`;}
  if(key==='contacts'){const c=parts[3]&&e.contacts?.[parts[3]]?parts[3]:Object.keys(e.contacts??{})[0];return c?`contacts.${c}`:'type';}
 }
 return 'type';
}

const sameAs=text=>{const v=otherUnit(text);return v?words('same_as',{value:v}):'';};
/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),out=[];
 if(group==='temperature')out.push(h.form('data-sc-temperature',W.temperature,h.input('temperature',W.temperature,e.temperature??''))+h.refusedAt('temperature'));
 else if(group==='recombination'){const list=Array.isArray(e.recombination)?e.recombination:[];
  out.push(h.form('data-sc-recombination',W.recombination,MECHANISMS.map(m=>`<label><input type="checkbox" name="${m}"${list.includes(m)?' checked':''}> ${h.esc(W[m])}</label>`).join(' '))+h.refusedAt('recombination'));}
 else if(group==='method')out.push(h.form('data-sc-method',W.method,h.select('method',W.method,METHODS.map(m=>[m,W[m]]),e.method??'newton')+h.input('bias_step',W.bias_step,e.bias_step??'0.05 V'))+h.refusedAt('method'));
 else if(group==='doping'){const d=e.doping?.[key]??{},units=Object.keys(UNITS.concentration).join(', ');
  out.push(h.form(`data-sc-doping="${h.esc(key)}"`,`${W.doping}: ${key}`,
   h.input('donors',`${W.donors} (${units})`,d.donor_concentration??'',' data-sc-concentration="donors"')+`<span class="note" data-sc-other="donors">${h.esc(sameAs(d.donor_concentration))}</span>`+
   h.input('acceptors',`${W.acceptors} (${units})`,d.acceptor_concentration??'',' data-sc-concentration="acceptors"')+`<span class="note" data-sc-other="acceptors">${h.esc(sameAs(d.acceptor_concentration))}</span>`)+h.refusedAt(`doping.${key}`));}
 else if(group==='profile'){const p=e.doping_profile??{};
  out.push(h.form('data-sc-profile',W.profile,
   h.input('peak',`${W.peak} (${Object.keys(UNITS.concentration).join(', ')})`,p.peak_net_concentration??'',' data-sc-concentration="peak"')+`<span class="note" data-sc-other="peak">${h.esc(sameAs(p.peak_net_concentration))}</span>`+
   h.input('junction',W.junction,p.junction??'')+h.input('transition',W.transition,p.transition_length??'')+
   h.select('axis',W.axis,[['x','x'],['y','y']],p.axis??'x')+h.select('donors',W.donor_side,[['above',W.above],['below',W.below]],p.donors??'above'))+h.refusedAt('profile'));}
 else if(group==='contacts'){const c=e.contacts?.[key]??{};
  out.push(h.form(`data-sc-contact="${h.esc(key)}"`,`${W.contacts}: ${key}`,`<p class="note">${h.esc(W.contact_type)}: ${h.esc(c.type)} · ${h.esc(W.boundary)}: ${h.esc(c.boundary)} (${h.esc(W.read_only)})</p>`+
   h.input('voltage',W.voltage,voltageText(c.voltage))+(c.type==='gate'?h.input('work_function',W.work_function,c.gate_work_function_from_midgap??'')+`<p class="note" data-sc-work-function-note>${h.esc(W.work_function_note)}</p>`:''))+h.refusedAt(`contacts.${key}`));}
 else if(group==='materials'){const m=doc.materials?.[key]??{};
  const keys=['relative_permittivity',...Object.keys(MATERIAL_KINDS).filter(k=>k in m)];
  out.push(h.form(`data-sc-material="${h.esc(key)}"`,`${W.materials}: ${key}`,keys.map(k=>h.input(k,k.replaceAll('_',' '),m[k]??'')).join(''))+h.refusedAt(`materials.${key}`));}
 else if(group==='mesh')out.push(h.form('data-sc-size',W.element_size,h.input('element_size',W.element_size,doc.mesh?.element_size??''))+h.refusedAt('mesh'));
 return out.join('');
}
/** Bind the settings forms: edit(fn, announce) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();fn(f,new FormData(f));});
 on('[data-sc-temperature]',(f,d)=>edit(x=>setTemperature(x,d.get('temperature'))));
 // a mechanism taken off removes the values only it reads; the page says which, with their values (announced once the edit is made)
 on('[data-sc-recombination]',(f,d)=>{let said='';edit(x=>{const r=recombinationEdit(x,MECHANISMS.filter(m=>d.get(m)));said=removedNotice(x,r.removed);return r.doc;},()=>said);});
 on('[data-sc-method]',(f,d)=>edit(x=>setMethod(x,d.get('method'),d.get('bias_step'))));
 on('[data-sc-doping]',(f,d)=>edit(x=>setDoping(x,f.dataset.scDoping,{donors:d.get('donors'),acceptors:d.get('acceptors')})));
 on('[data-sc-profile]',(f,d)=>edit(x=>setProfile(x,{peak:d.get('peak'),junction:d.get('junction'),transition:d.get('transition'),axis:d.get('axis'),donors:d.get('donors')})));
 // the other unit beside a concentration follows the field as it is typed
 host.querySelectorAll('[data-sc-concentration]').forEach(i=>i.oninput=()=>{const n=host.querySelector(`[data-sc-other="${i.dataset.scConcentration}"]`);if(n)n.textContent=sameAs(i.value);});
 on('[data-sc-contact]',(f,d)=>edit(x=>{let y=setVoltage(x,f.dataset.scContact,d.get('voltage'));if(d.has('work_function'))y=setWorkFunction(y,f.dataset.scContact,d.get('work_function'));return y;}));
 on('[data-sc-material]',(f,d)=>edit(x=>setMaterial(x,f.dataset.scMaterial,Object.fromEntries([...d.entries()]))));
 on('[data-sc-size]',(f,d)=>edit(x=>setElementSize(x,d.get('element_size'))));
}
/** The check's lines: the grid's nodes and node-steps (estimates before the run). */
export const checkLines=checked=>checked?.ok&&Number.isInteger(checked.nodes)?[`Grid: ${checked.nodes} nodes; about ${checked.node_steps} node-steps (Studio solves at most 20000 nodes and 400000 node-steps).`]:[];

/** The adapter as the shell registers it. */
export const SEMICONDUCTOR_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true});
