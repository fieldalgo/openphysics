// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D page's refusals of a physics switch that would leave a model the run reader refuses, before the document
// changes, in words that say what to change first (the material and the property):
//   - a region material that is a physmat library reference, for a kind whose reader takes no library properties
//     (libraryProblem);
//   - a solid material (one that gives youngs_modulus or poisson_ratio) for Acoustic pressure, which meshes fluids only
//     (fluidProblem).
// Pure functions of the document: the switch functions call refuseSwitch after their own checks, so a switch to the
// kind the model already has stays a no-op. KOREAN holds the Korean of each refusal (workspace-model3d-ko.mjs).

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const fail=m=>{throw new Error(m);};
const LIBRARY='physmat:';

/** The library policy of the readers of the kinds the page switches to (slot_table.json, the `materials.*` override
 * of each kind): thermal.steady3d reads thermal_conductivity from the library; em.driven3d reads "physmat:vacuum"
 * only; every other kind reads no library property ("none"). */
export const LIBRARY_POLICY=Object.freeze({'thermal.steady3d':'any','em.driven3d':'vacuum'});
export const libraryPolicy=type=>LIBRARY_POLICY[type]??'none';

/** The names of the kinds in the page's words, English and Korean. */
const KINDS=Object.freeze({
 'thermal.steady3d':['Heat transfer (3D)','열전달 (3D)'],
 'thermal.transient3d':['Time-dependent heat transfer (3D)','시간 의존 열전달 (3D)'],
 'joule.steady3d':['Electric currents (3D)','전류 (3D)'],
 'mechanics.thermoelastic3d':['Solid mechanics (3D)','고체역학 (3D)'],
 'mechanics.elasticity3d':['Structure (3D)','구조 (3D)'],
 'mechanics.modes3d':['Natural frequencies (3D)','고유진동수 (3D)'],
 'mechanics.prestressed_modes3d':['Natural frequencies under load (3D)','하중을 받는 고유진동수 (3D)'],
 'mechanics.contact3d':['Contact (3D)','접촉 (3D)'],
 'mechanics.plasticity3d':['Plasticity (3D)','소성 (3D)'],
 'mechanics.hyperelasticity3d':['Large deformation (3D)','대변형 (3D)'],
 'mechanics.finite_strain_plasticity3d':['Large-strain plasticity (3D)','대변형 소성 (3D)'],
 'mechanics.explicit_dynamics3d':['Explicit dynamics (3D)','양해법 동역학 (3D)'],
 'em.driven3d':['Driven guide (3D)','구동 도파관 (3D)'],
 'em.induction_heating3d':['Induction heating (3D)','유도 가열 (3D)'],
 'acoustics.pressure3d':['Acoustic pressure (3D)','음압 (3D)'],
 'acoustics.modes3d':['Acoustic modes (3D)','음향 모드 (3D)'],
 'em.magnetostatics3d':['Magnetostatics (3D)','정자기 (3D)'],
 'em.eddy_current3d':['Eddy currents (3D)','와전류 (3D)'],
 'piezoelectric.modes3d':['Piezoelectric modes (3D)','압전 모드 (3D)'],
 'piezoelectric.harmonic3d':['Piezoelectric response (3D)','압전 응답 (3D)'],
 'mechanics.topology3d':['Topology optimization (3D)','위상 최적화 (3D)'],
 'flow.stokes3d':['Stokes flow (3D)','스토크스 유동 (3D)'],
 'flow.navier_stokes3d':['Navier–Stokes flow (3D)','나비에–스토크스 유동 (3D)'],
 'moisture.transient3d':['Moisture diffusion (3D)','수분 확산 (3D)'],
 'mechanics.hygrothermal3d':['Swelling stress (3D)','팽윤 응력 (3D)']});
const kindName=type=>KINDS[type]?.[0]??type;
const KIND_KO=new Map(Object.values(KINDS));

const listed=a=>a.length<3?a.join(' and '):`${a.slice(0,-1).join(', ')} and ${a.at(-1)}`;

/** Every material a region of the geometry names: [{ref, where}], where in words ("layer plane of stack", "feature
 * ball", "the background"). */
export function regionMaterials(doc){
 const out=[];
 for(const comp of Object.values(doc?.geometry?.components||{})){
  if(!isObject(comp))continue;
  const bg=comp.background?.material;if(typeof bg==='string')out.push({ref:bg,where:'the background'});
  for(const f of Array.isArray(comp.features)?comp.features:[]){
   if(!isObject(f))continue;
   if(f.type==='layers'&&Array.isArray(f.layers)){for(const l of f.layers)if(typeof l?.material==='string')out.push({ref:l.material,where:`layer ${l.name} of ${f.name}`});}
   else if(typeof f.material==='string')out.push({ref:f.material,where:`feature ${f.name}`});
  }
 }
 return out;
}

/** The refusal of switching doc to `type` for its library references, or null: each region material written
 * "physmat:<name>" that the kind's reader does not take, named with where the geometry uses it. */
export function libraryProblem(doc,type){
 const policy=libraryPolicy(type);
 if(policy==='any')return null;
 const refs=regionMaterials(doc).filter(r=>r.ref.startsWith(LIBRARY)&&!(policy==='vacuum'&&r.ref===`${LIBRARY}vacuum`));
 if(!refs.length)return null;
 const byRef=new Map();for(const r of refs)byRef.set(r.ref,[...(byRef.get(r.ref)||[]),r.where]);
 const items=[...byRef].map(([ref,where])=>`"${ref}" (${where.join(', ')})`);
 const takes=policy==='vacuum'?'takes only local material properties and, of the library, "physmat:vacuum"':'takes only local material properties, not library ones';
 return `${kindName(type)} ${takes}: replace ${listed(items)} with a material of this model first.`;
}

// the acoustic reader (simcase.acoustics3d._check_materials): a material that gives a solid key is a solid, but for a
// porous absorber's frame (a record with a porous key)
const SOLID_KEYS=['youngs_modulus','poisson_ratio'];
const POROUS_KEYS=['porosity','airflow_resistivity','tortuosity','viscous_characteristic_length','thermal_characteristic_length',
 'static_thermal_permeability','frame_mass_density'];

/** The refusal of switching doc to Acoustic pressure for its solid materials, or null: each local material a region
 * names that gives youngs_modulus or poisson_ratio, with the first of them it gives. */
export function fluidProblem(doc,type){
 if(type!=='acoustics.pressure3d')return null;
 const materials=isObject(doc?.materials)?doc.materials:{},solids=[];
 for(const {ref} of regionMaterials(doc)){
  const record=materials[ref];
  if(!isObject(record)||solids.some(s=>s.name===ref))continue;
  if(POROUS_KEYS.some(k=>k in record))continue;
  const key=SOLID_KEYS.find(k=>k in record);if(key)solids.push({name:ref,key});
 }
 if(!solids.length)return null;
 const one=solids.length===1;
 return `${kindName(type)} meshes fluids only, and ${listed(solids.map(s=>`${s.name} gives ${s.key}`))}, ${one?'a solid':'solids'}: `+
  `give ${one?'its regions':'their regions'} a fluid material, with mass_density and speed_of_sound and without youngs_modulus or poisson_ratio, first.`;
}

/** The refusal of switching doc to `type`, or null. */
export const switchProblem=(doc,type)=>libraryProblem(doc,type)??fluidProblem(doc,type);
/** Throw the refusal of switching doc to `type`, if there is one (the switch functions call it before they edit). */
export function refuseSwitch(doc,type){const problem=switchProblem(doc,type);if(problem)fail(problem);}

// ---- Korean ----------------------------------------------------------------------------------------

const whereKo=w=>{let m;if(w==='the background')return '배경';if((m=/^layer (.+) of (.+)$/.exec(w)))return `${m[2]}의 층 ${m[1]}`;
 if((m=/^feature (.+)$/.exec(w)))return `형상 ${m[1]}`;return w;};
const itemsOf=text=>[...text.matchAll(/"([^"]+)" \(([^)]*)\)/g)].map(m=>`"${m[1]}"(${m[2].split(', ').map(whereKo).join(', ')})`);
const splitListed=text=>{const parts=text.split(', '),last=parts.pop();return [...parts,...last.split(' and ')];};
const kindKo=en=>KIND_KO.get(en)??en;

/** [pattern, Korean of the match] for each refusal of this module. */
export const KOREAN=Object.freeze([
 [/^(.+) takes only local material properties, not library ones: replace (.+) with a material of this model first\.$/,
  (_,kind,items)=>`${kindKo(kind)}은(는) 로컬 재료 물성만 받고 라이브러리 물성은 받지 않습니다. 먼저 ${itemsOf(items).join(', ')}을(를) 이 모델의 재료로 바꾸세요.`],
 [/^(.+) takes only local material properties and, of the library, "physmat:vacuum": replace (.+) with a material of this model first\.$/,
  (_,kind,items)=>`${kindKo(kind)}은(는) 로컬 재료 물성과 라이브러리의 "physmat:vacuum"만 받습니다. 먼저 ${itemsOf(items).join(', ')}을(를) 이 모델의 재료로 바꾸세요.`],
 [/^(.+) meshes fluids only, and (.+), (?:a solid|solids): give (?:its|their) regions a fluid material, with mass_density and speed_of_sound and without youngs_modulus or poisson_ratio, first\.$/,
  (_,kind,list)=>`${kindKo(kind)}은(는) 유체만 격자로 만드는데 ${splitListed(list).map(s=>s.replace(/^(.+) gives ([a-z_]+)$/,'$1($2)')).join(', ')}은(는) 고체입니다. `+
   '먼저 그 영역에 mass_density와 speed_of_sound를 주고 youngs_modulus와 poisson_ratio는 주지 않는 유체 재료를 지정하세요.']]);
