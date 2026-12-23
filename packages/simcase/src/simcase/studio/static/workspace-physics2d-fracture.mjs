// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics, the phase-field fracture adapter (server side physics2d_fracture.py): mechanics.phase_field_fracture2d,
// quasi-static brittle fracture of one 2d component along a path of load factors. Its setters change values only and
// refuse in named words before the document changes: the material's Young's modulus, Poisson's ratio and critical
// energy release rate Gc; the plane, the crack density (AT1, AT2), the split and the length scale; per boundary a
// prescribed displacement x and y (blank: free), a traction [tx, ty] or neither (traction-free); the load factors as a
// uniform ramp (an end and a count: end/count, 2 end/count, …, end); the staggered iteration limit, the damage and
// energy tolerances and the residual stiffness (blank: the engine's default); and the element size. The initial cracks,
// the mesh controls, the geometry's features and a list of load factors that is not a uniform ramp (uneven or
// unloading) are shown and kept as written; the page does not edit them. A key a setter adds goes where the shipped
// example has it, so the setters write the example from its geometry, cracks, factors and controls byte for byte. The
// unit spellings are the reader's own (each is checked against Document.validate by the tests).

export const ID='fracture2d';
export const FRACTURE='mechanics.phase_field_fracture2d';
export const TYPES=Object.freeze([FRACTURE]);
export const PLANES=Object.freeze(['strain','stress']);
export const MODELS=Object.freeze(['AT1','AT2']);
export const SPLITS=Object.freeze(['none','volumetric-deviatoric','spectral']);
export const MAX_FACTORS=500;
export const EXAMPLES_URL='/static/physics2d-fracture-examples.json';
// Run asks first above this many seconds (the slow end of the check's estimate)
export const CONFIRM_SECONDS=120;

export const STRINGS=Object.freeze({
 en:Object.freeze({title:'Phase-field fracture',kind:'Phase-field brittle fracture (load path)',material:'Material',
  youngs_modulus:'Young\'s modulus E',poisson_ratio:'Poisson\'s ratio ν',toughness:'Critical energy release rate Gc',
  plane:'Plane',strain:'plane strain',stress:'plane stress',crack_density:'Crack density',split:'Energy split',
  none:'none','volumetric-deviatoric':'volumetric–deviatoric',spectral:'spectral',length_scale:'Length scale ℓ',
  split_stress:'plane stress takes the split none only',
  boundaries:'Boundary',condition:'Condition',displacement:'Prescribed displacement',traction:'Traction [tx, ty]',
  free:'Traction-free',component_free:'blank: free',
  cracks:'Initial cracks',cracks_note:'initial cracks are edited in the document',crack_count:'{n} segment(s)',
  load_factors:'Load factors',end_factor:'End load factor',factor_count:'Load steps',
  ramp:'uniform ramp to {end} in {n} steps',uneven:'{n} factors, not a uniform ramp: edited in the document',
  solver:'Staggered solve',iteration_limit:'Staggered iteration limit',damage_tolerance:'Damage tolerance',
  energy_tolerance:'Energy tolerance',residual_stiffness:'Residual stiffness k',default_value:'blank: the engine\'s default',
  defaults:'defaults',element_size:'Element size',controls:'{n} mesh control(s), edited in the document',
  estimate_range:'Estimated {low} to {high} s with one thread (from runs on one machine; the iterations grow sharply at a critical load)',
  estimate_lower:'The triangle estimate is a lower bound: mesh.controls refine beyond the element size.',
  peak_length:'The peak load depends on the length scale ℓ.',
  stopped_at:'stopped at load factor {f} of {of}'}),
 ko:Object.freeze({title:'위상장 파괴',kind:'위상장 취성 파괴(하중 경로)',material:'재료',
  youngs_modulus:'영률 E',poisson_ratio:'푸아송 비 ν',toughness:'임계 에너지 해방률 Gc',
  plane:'평면',strain:'평면 변형',stress:'평면 응력',crack_density:'균열 밀도',split:'에너지 분할',
  none:'없음','volumetric-deviatoric':'체적–편차',spectral:'스펙트럼',length_scale:'길이 척도 ℓ',
  split_stress:'평면 응력은 분할 none만 받습니다',
  boundaries:'경계',condition:'조건',displacement:'지정 변위',traction:'견인력 [tx, ty]',
  free:'견인력 없음',component_free:'비우면 자유',
  cracks:'초기 균열',cracks_note:'초기 균열은 문서에서 고칩니다',crack_count:'선분 {n}개',
  load_factors:'하중 계수',end_factor:'끝 하중 계수',factor_count:'하중 걸음 수',
  ramp:'{n}걸음에 {end}까지 고른 증가',uneven:'하중 계수 {n}개, 고른 증가가 아님: 문서에서 고칩니다',
  solver:'엇갈림 풀이',iteration_limit:'엇갈림 반복 한도',damage_tolerance:'손상 허용 오차',
  energy_tolerance:'에너지 허용 오차',residual_stiffness:'잔류 강성 k',default_value:'비우면 엔진의 기본값',
  defaults:'기본값',element_size:'요소 크기',controls:'메시 제어 {n}개, 문서에서 고칩니다',
  estimate_range:'한 스레드로 {low}–{high}초로 추정(한 기계에서 잰 실행으로 얻음; 임계 하중에서 반복이 크게 늘어남)',
  estimate_lower:'삼각형 추정은 하한입니다: mesh.controls가 요소 크기보다 더 잘게 나눕니다.',
  peak_length:'최대 하중은 길이 척도 ℓ에 따라 달라집니다.',
  stopped_at:'하중 계수 {of} 중 {f}에서 멈춤'}),
});
export const W=STRINGS.en;
const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const copy=doc=>JSON.parse(JSON.stringify(doc));
const blank=v=>v===null||v===undefined||String(v).trim()==='';
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A phase-field fracture document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e)||!TYPES.includes(e.type))fail(`The phase-field fracture adapter runs ${FRACTURE}; this entry's type is ${JSON.stringify(e?.type)}.`);
 return {name,e};
}
export const kindWords=kind=>kind===FRACTURE?W.kind:kind;
const componentOf=doc=>{const c=Object.values(doc?.geometry?.components??{});if(c.length!==1)fail('A phase-field fracture document has one geometry component.');return c[0];};

// the reader's spellings, the first the default
export const UNITS=Object.freeze({
 modulus:{GPa:1e9,MPa:1e6,kPa:1e3,Pa:1},toughness:{'kJ/m^2':1e3,'N/m':1,'kN/m':1e3},length:{mm:1e-3,m:1,um:1e-6,cm:1e-2},
 displacement:{um:1e-6,mm:1e-3,m:1},traction:{MPa:1e6,kPa:1e3,Pa:1}});
const QNUM=/^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(\S.*)?$/;
/** "<number> <unit>" of a kind: {text, si}; refused in named words. */
export function quantity(raw,kind,what,{sign='any'}={}){
 const m=QNUM.exec(String(raw??'')),units=UNITS[kind],first=Object.keys(units)[0];
 if(!m)fail(`Enter ${what} as a number and a unit such as 1 ${first}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]??'').trim();
 if(!u)fail(`Give ${what} a unit (${Object.keys(units).join(', ')}).`);
 if(!(u in units))fail(`${u} is not a unit of ${what} (${Object.keys(units).join(', ')}).`);
 if(sign==='positive'&&!(v>0))fail(`${what[0].toUpperCase()+what.slice(1)} must be above 0.`);
 return {text:`${m[1]} ${u}`,si:v*units[u]};
}
const number=(raw,what)=>{const t=String(raw??'').trim(),v=Number(t);
 if(t===''||!Number.isFinite(v))fail(`Enter ${what} as a number.`);return v;};

// -- where a key goes: the shipped example's order. A key already there keeps its place; a new one goes before the
// first key that follows it in this order (after the others when none does).
const ORDER={top:['openphysics','name','geometry','materials','physics','mesh'],
 entry:['type','plane','crack_density','split','length_scale','prescribed_displacement','traction','initial_cracks','load_factors',
  'residual_stiffness','damage_tolerance','energy_tolerance','staggered_iteration_limit'],
 material:['youngs_modulus','poisson_ratio','critical_energy_release_rate'],mesh:['element_size','controls'],components:['x','y']};
function place(obj,key,value,order){
 if(key in obj){obj[key]=value;return obj;}
 const at=order.indexOf(key),keys=Object.keys(obj);
 const before=at<0?-1:keys.findIndex(k=>{const i=order.indexOf(k);return i>at;});
 if(before<0){obj[key]=value;return obj;}
 const saved=keys.slice(before).map(k=>[k,obj[k]]);for(const [k] of saved)delete obj[k];
 obj[key]=value;for(const [k,v] of saved)obj[k]=v;return obj;
}
/** Write the entry back in its document (the setters edit a copy). */
const entryIn=out=>entryOf(out).e;

// -- the material
/** The body's material: the background's (the kind takes one material for the whole body). */
export function materialName(doc){
 const m=componentOf(doc).background?.material;if(typeof m!=='string'||!m)fail('The component has no background material (the body).');return m;
}
/** The material's Young's modulus, Poisson's ratio (the reader's range: above -1, below 0.5) and Gc (above 0). */
export function setMaterial(doc,name,{youngs_modulus,poisson_ratio,critical_energy_release_rate}){
 if(name!==materialName(doc))fail(`The body's material is ${materialName(doc)}, not ${name}.`);
 const E=quantity(youngs_modulus,'modulus','Young\'s modulus',{sign:'positive'}).text;
 const nu=number(poisson_ratio,'Poisson\'s ratio');if(!(nu>-1&&nu<0.5))fail('Poisson\'s ratio is above -1 and below 0.5.');
 const gc=quantity(critical_energy_release_rate,'toughness','the critical energy release rate Gc');
 if(!(gc.si>0))fail('The critical energy release rate Gc must be above 0.');
 const out=copy(doc);if(!isObject(out.materials))place(out,'materials',{},ORDER.top);
 const m=isObject(out.materials[name])?out.materials[name]:(out.materials[name]={});
 place(m,'youngs_modulus',E,ORDER.material);place(m,'poisson_ratio',nu,ORDER.material);place(m,'critical_energy_release_rate',gc.text,ORDER.material);
 return out;
}
const choice=(key,list,what)=>(doc,value)=>{
 if(!list.includes(value))fail(`The ${what} is ${list.join(', ').replace(/, ([^,]*)$/,' or $1')}.`);
 const out=copy(doc);place(entryIn(out),key,value,ORDER.entry);return out;};
/** The plane (strain or stress); the reader refuses a split other than none in plane stress, at the split. */
export const setPlane=choice('plane',PLANES,'plane');
export const setCrackDensity=choice('crack_density',MODELS,'crack density');
export const setSplit=choice('split',SPLITS,'energy split');
export function setLengthScale(doc,raw){
 const out=copy(doc);place(entryIn(out),'length_scale',quantity(raw,'length','the length scale',{sign:'positive'}).text,ORDER.entry);return out;
}

// -- boundaries
const dropName=(e,key,name)=>{if(isObject(e[key])&&name in e[key]){delete e[key][name];if(!Object.keys(e[key]).length&&key!=='prescribed_displacement')delete e[key];}};
/** A boundary's condition: {condition: 'displacement', x, y} (blank: that component free; one at least),
 * {condition: 'traction', x, y} (blank: 0 Pa) or {condition: 'free'}. */
export function setBoundary(doc,name,{condition,x='',y=''}){
 if(typeof name!=='string'||!name)fail('Name the boundary.');
 const out=copy(doc),e=entryIn(out);
 if(condition==='free'){dropName(e,'prescribed_displacement',name);dropName(e,'traction',name);return out;}
 if(condition==='displacement'){
  const v={};for(const [c,raw] of [['x',x],['y',y]])if(!blank(raw))place(v,c,quantity(raw,'displacement',`the ${c} displacement`).text,ORDER.components);
  if(!Object.keys(v).length)fail('A prescribed displacement holds x, y or both; make the boundary traction-free otherwise.');
  dropName(e,'traction',name);
  if(!isObject(e.prescribed_displacement))place(e,'prescribed_displacement',{},ORDER.entry);
  e.prescribed_displacement[name]=v;return out;}
 if(condition==='traction'){
  const v=[quantity(blank(x)?'0 Pa':x,'traction','the x traction').text,quantity(blank(y)?'0 Pa':y,'traction','the y traction').text];
  dropName(e,'prescribed_displacement',name);
  if(!isObject(e.traction))place(e,'traction',{},ORDER.entry);
  e.traction[name]=v;return out;}
 fail('A boundary has a prescribed displacement, a traction or neither (traction-free).');
}
export function conditionOf(doc,name){
 const {e}=entryOf(doc);
 if(isObject(e.prescribed_displacement)&&name in e.prescribed_displacement)return {condition:'displacement',...e.prescribed_displacement[name]};
 if(isObject(e.traction)&&name in e.traction){const [x,y]=e.traction[name]??[];return {condition:'traction',x,y};}
 return {condition:'free'};
}
/** The boundary names the page offers: the document's, the component's tags, a run's mesh, the domain's sides. */
export function boundaryNames(doc,record=null){
 const {e}=entryOf(doc),names=new Set();
 for(const k of ['prescribed_displacement','traction'])for(const n of Object.keys(isObject(e[k])?e[k]:{}))names.add(n);
 for(const t of componentOf(doc).boundary_tags||[])if(t?.tag)names.add(t.tag);
 for(const n of Object.keys(record?.mesh?.boundary||{}))names.add(n);
 if(!record)for(const n of ['left','right','bottom','top'])names.add(n);
 return [...names];
}

// -- the load path
const factorsOf=e=>Array.isArray(e.load_factors)?e.load_factors:Array.isArray(e.load_factors?.values)?e.load_factors.values:null;
const round15=v=>Number(v.toPrecision(15));
/** A uniform ramp: end/count, 2 end/count, …, end (count 1 to 500), in the form the document writes its factors
 * ({values: […]} or a list). Both fields left empty (an uneven path, shown empty) keep the factors as written. */
export function setRamp(doc,end,count){
 if(String(end??'').trim()===''&&String(count??'').trim()==='')return copy(doc);
 const f=number(end,'the end load factor');if(f===0)fail('The end load factor is not 0 (the ramp would not load the body).');
 const t=String(count??'').trim(),n=Number(t);
 if(t===''||!Number.isInteger(n)||n<1||n>MAX_FACTORS)fail(`The load steps are a whole number from 1 to ${MAX_FACTORS}.`);
 const values=Array.from({length:n},(_,i)=>round15(f*(i+1)/n));
 const out=copy(doc),e=entryIn(out);
 place(e,'load_factors',Array.isArray(e.load_factors)?values:{...(isObject(e.load_factors)?e.load_factors:{}),values},ORDER.entry);
 return out;
}
/** The load factors when they are a uniform ramp: {end, count}; otherwise null (uneven or unloading: kept as written). */
export function rampOf(doc){
 const v=factorsOf(entryOf(doc).e);if(!v||!v.length||!v.every(Number.isFinite))return null;
 const n=v.length,end=v[n-1];
 return v.every((x,i)=>x===round15(end*(i+1)/n))?{end,count:n}:null;
}

// -- the staggered solve and the mesh
const SOLVER=[['staggered_iteration_limit','the staggered iteration limit'],['damage_tolerance','the damage tolerance'],
 ['energy_tolerance','the energy tolerance'],['residual_stiffness','the residual stiffness']];
/** The staggered solve's settings; a blank one is removed (the engine's default). */
export function setSolver(doc,settings){
 const out=copy(doc),e=entryIn(out);
 for(const [key,what] of SOLVER){
  if(!(key in settings))continue;const raw=settings[key];
  if(blank(raw)){delete e[key];continue;}
  const v=number(raw,what);
  if(key==='staggered_iteration_limit'&&!(Number.isInteger(v)&&v>=1))fail('The staggered iteration limit is a whole number of at least 1.');
  if((key==='damage_tolerance'||key==='energy_tolerance')&&!(v>0))fail(`${what[4].toUpperCase()+what.slice(5)} must be above 0.`);
  if(key==='residual_stiffness'&&!(v>=0&&v<=0.01))fail('The residual stiffness is from 0 to 0.01.');
  place(e,key,v,ORDER.entry);}
 return out;
}
export function setElementSize(doc,raw){
 const text=quantity(raw,'length','the element size',{sign:'positive'}).text,out=copy(doc);
 if(!isObject(out.mesh))place(out,'mesh',{},ORDER.top);
 place(out.mesh,'element_size',text,ORDER.mesh);return out;
}
export const setType=(doc,type)=>{if(type!==FRACTURE)fail(`The phase-field fracture type is ${FRACTURE}.`);return copy(doc);};

// -- the tree
const shown=v=>Array.isArray(v)?`[${v.join(', ')}]`:isObject(v)?JSON.stringify(v):String(v??'—');
const pointText=p=>Array.isArray(p)?`(${p.join(', ')})`:shown(p);
/** The tree rows: [path, label, text]; a refused path is marked. */
export function treeRows(doc,refusal=null,record=null){
 const {name,e}=entryOf(doc),rows=[['type',kindWords(e.type),e.type]],at=`physics.${name}`;
 const mark=(...paths)=>paths.some(p=>refusal?.path&&String(refusal.path).startsWith(p))?' ⚠':'';
 const m=materialName(doc),mat=isObject(doc.materials?.[m])?doc.materials[m]:{};
 rows.push([`material.${m}`,`${W.material}: ${m}`,`E ${shown(mat.youngs_modulus)}, ν ${shown(mat.poisson_ratio)}, Gc ${shown(mat.critical_energy_release_rate)}`+mark(`materials.${m}`,'materials')]);
 rows.push(['plane',W.plane,(W[e.plane]??shown(e.plane))+mark(`${at}.plane`)]);
 rows.push(['crack_density',W.crack_density,shown(e.crack_density)+mark(`${at}.crack_density`)]);
 rows.push(['split',W.split,(W[e.split]??shown(e.split))+(e.plane==='stress'&&e.split!=='none'&&e.split!==undefined?` (${W.split_stress})`:'')+mark(`${at}.split`)]);
 rows.push(['length_scale',W.length_scale,shown(e.length_scale)+mark(`${at}.length_scale`)]);
 for(const b of boundaryNames(doc,record)){const s=conditionOf(doc,b),comp=c=>s[c]===undefined?'free':shown(s[c]);
  rows.push([`boundaries.${b}`,`${W.boundaries}: ${b}`,(s.condition==='free'?W.free:s.condition==='displacement'?`${W.displacement} (x ${comp('x')}, y ${comp('y')})`:
   `${W.traction} ${shown([s.x,s.y])}`)+mark(`${at}.prescribed_displacement.${b}`,`${at}.traction.${b}`)]);}
 const cracks=Array.isArray(e.initial_cracks)?e.initial_cracks:[];
 rows.push(['initial_cracks',W.cracks,(cracks.length?`${words('crack_count',{n:cracks.length})}: ${cracks.map(c=>`${pointText(c.from)}–${pointText(c.to)}`).join('; ')}`:'—')+mark(`${at}.initial_cracks`)]);
 const f=factorsOf(e)??[],ramp=rampOf(doc);
 rows.push(['load_factors',W.load_factors,(ramp?words('ramp',{end:ramp.end,n:ramp.count}):f.length?`${f.join(', ')} (${words('uneven',{n:f.length})})`:'—')+mark(`${at}.load_factors`)]);
 const given=SOLVER.filter(([k])=>e[k]!==undefined).map(([k])=>`${k} ${e[k]}`);
 rows.push(['solver',W.solver,(given.length?given.join(', '):W.defaults)+mark(...SOLVER.map(([k])=>`${at}.${k}`))]);
 const controls=Array.isArray(doc.mesh?.controls)?doc.mesh.controls.length:0;
 rows.push(['mesh',W.element_size,shown(doc.mesh?.element_size)+(controls?`; ${words('controls',{n:controls})}`:'')+mark('mesh')]);
 return rows;
}

/** The tree row a refusal's or a warning's path names. */
export function rowOfPath(doc,path){
 const parts=String(path??'').split('.').map(x=>x.replace(/\[.*$/,''));
 if(parts[0]==='materials')return `material.${materialName(doc)}`;
 if(parts[0]==='mesh')return 'mesh';
 if(parts[0]==='physics'){
  const key=parts[2]??'';
  if(['plane','crack_density','split','length_scale','initial_cracks','load_factors'].includes(key))return key;
  if((key==='prescribed_displacement'||key==='traction')&&parts[3])return `boundaries.${parts[3]}`;
  if(key==='prescribed_displacement'){const first=Object.keys(entryOf(doc).e.prescribed_displacement??{})[0];return first?`boundaries.${first}`:'type';}
  if(SOLVER.some(([k])=>k===key))return 'solver';
 }
 return 'type';
}

/** The settings of a tree row: HTML from the shell's helpers ({esc, input, select, form, refusedAt}). */
export function settingsOf(doc,selection,h){
 const {e}=entryOf(doc),[group,...rest]=selection.split('.'),key=rest.join('.'),out=[];
 if(group==='material'){const m=isObject(doc.materials?.[key])?doc.materials[key]:{};
  out.push(h.form(`data-pf-material="${h.esc(key)}"`,`${W.material}: ${key}`,h.input('youngs_modulus',W.youngs_modulus,m.youngs_modulus??'')+
   h.input('poisson_ratio',W.poisson_ratio,m.poisson_ratio??'')+h.input('critical_energy_release_rate',W.toughness,m.critical_energy_release_rate??''))+h.refusedAt(`material.${key}`));}
 else if(group==='plane')out.push(h.form('data-pf-plane',W.plane,h.select('plane',W.plane,PLANES.map(p=>[p,W[p]]),e.plane))+h.refusedAt('plane'));
 else if(group==='crack_density')out.push(h.form('data-pf-density',W.crack_density,h.select('crack_density',W.crack_density,MODELS.map(p=>[p,p]),e.crack_density))+h.refusedAt('crack_density'));
 else if(group==='split')out.push(h.form('data-pf-split',W.split,h.select('split',W.split,SPLITS.map(p=>[p,W[p]]),e.split))+`<p class="note">${h.esc(W.split_stress)}</p>`+h.refusedAt('split'));
 else if(group==='length_scale')out.push(h.form('data-pf-length',W.length_scale,h.input('length_scale',W.length_scale,e.length_scale??''))+`<p class="note">${h.esc(W.peak_length)}</p>`+h.refusedAt('length_scale'));
 else if(group==='boundaries'){const s=conditionOf(doc,key);
  out.push(h.form(`data-pf-boundary="${h.esc(key)}"`,`${W.boundaries}: ${key}`,h.select('condition',W.condition,[['displacement',W.displacement],['traction',W.traction],['free',W.free]],s.condition)+
   h.input('x',`x (${W.component_free})`,s.x??'')+h.input('y',`y (${W.component_free})`,s.y??''))+h.refusedAt(`boundaries.${key}`));}
 else if(group==='initial_cracks')out.push(`<p class="note" data-pf-cracks>${h.esc(W.cracks_note)}</p>`+h.refusedAt('initial_cracks'));
 else if(group==='load_factors'){const ramp=rampOf(doc),f=factorsOf(e)??[];
  out.push(h.form('data-pf-ramp',W.load_factors,h.input('end',W.end_factor,ramp?.end??'')+h.input('count',W.factor_count,ramp?.count??''))+
   (ramp?'':`<p class="note" data-pf-uneven>${h.esc(words('uneven',{n:f.length}))}</p>`)+h.refusedAt('load_factors'));}
 else if(group==='solver')out.push(h.form('data-pf-solver',W.solver,h.input('staggered_iteration_limit',W.iteration_limit,e.staggered_iteration_limit??'')+
  h.input('damage_tolerance',W.damage_tolerance,e.damage_tolerance??'')+h.input('energy_tolerance',W.energy_tolerance,e.energy_tolerance??'')+
  h.input('residual_stiffness',W.residual_stiffness,e.residual_stiffness??''))+`<p class="note">${h.esc(W.default_value)}</p>`+h.refusedAt('solver'));
 else if(group==='mesh')out.push(h.form('data-pf-size',W.element_size,h.input('element_size',W.element_size,doc.mesh?.element_size??''))+h.refusedAt('mesh'));
 return out.join('');
}
/** Bind the settings forms: edit(fn) applies a setter (its refusal is shown, the document unchanged). */
export function bindSettingsOf(host,edit){
 const on=(sel,fn)=>host.querySelectorAll(sel).forEach(f=>f.onsubmit=ev=>{ev.preventDefault();fn(f,new FormData(f));});
 on('[data-pf-material]',(f,d)=>edit(x=>setMaterial(x,f.dataset.pfMaterial,{youngs_modulus:d.get('youngs_modulus'),poisson_ratio:d.get('poisson_ratio'),
  critical_energy_release_rate:d.get('critical_energy_release_rate')})));
 on('[data-pf-plane]',(f,d)=>edit(x=>setPlane(x,d.get('plane'))));
 on('[data-pf-density]',(f,d)=>edit(x=>setCrackDensity(x,d.get('crack_density'))));
 on('[data-pf-split]',(f,d)=>edit(x=>setSplit(x,d.get('split'))));
 on('[data-pf-length]',(f,d)=>edit(x=>setLengthScale(x,d.get('length_scale'))));
 on('[data-pf-boundary]',(f,d)=>edit(x=>setBoundary(x,f.dataset.pfBoundary,{condition:d.get('condition'),x:d.get('x'),y:d.get('y')})));
 on('[data-pf-ramp]',(f,d)=>edit(x=>setRamp(x,d.get('end'),d.get('count'))));
 on('[data-pf-solver]',(f,d)=>edit(x=>setSolver(x,Object.fromEntries(SOLVER.map(([k])=>[k,d.get(k)])))));
 on('[data-pf-size]',(f,d)=>edit(x=>setElementSize(x,d.get('element_size'))));
}
const sig2=v=>Number(Number(v).toPrecision(2));
/** The check's estimate in words: the range of seconds, and a lower bound when mesh controls refine. */
export const checkLines=checked=>checked?.ok&&Number.isFinite(checked.estimated_seconds_low)?
 [words('estimate_range',{low:sig2(checked.estimated_seconds_low),high:sig2(checked.estimated_seconds)}),...(checked.estimated_lower_bound?[W.estimate_lower]:[]),W.peak_length]:[];

/** The adapter as the shell registers it. */
export const FRACTURE_ADAPTER=Object.freeze({id:ID,title:W.title,types:TYPES,words:STRINGS,examplesUrl:EXAMPLES_URL,kindWords,treeRows,
 rowOfPath,settingsOf,bindSettingsOf,checkLines,entryOf,newType:setType,opensExampleForType:true,confirmAboveSeconds:CONFIRM_SECONDS});
