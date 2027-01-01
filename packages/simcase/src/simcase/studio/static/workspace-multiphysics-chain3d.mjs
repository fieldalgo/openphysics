// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// The 3D chain of a multiphysics model: electric conduction, heat and thermal stress on one 3D component.
// What the page shows and edits for the three types, and how it reads the reply of such a run. Pure functions:
// no DOM and no drawing, so that node tests them. The page draws with workspace-multiphysics-view3d.mjs.
//
// A reply carries the outer surface of the mesh and the engine's values on it (float32, for the drawing), with
// two ranges of each field in float64: the one on the surface and the extremes of the whole array. Nothing here
// computes a result: numbers are read from the reply, and the drawing takes the reply's values as they are.
import {normalizeEnvelope,newPhysicsName,isMultiphysics,unitText,physicsLabel} from './workspace-multiphysics.mjs';

export const CHAIN_TYPES=Object.freeze(['electric.steady3d','thermal.steady3d','mechanics.thermoelastic3d']);
export const isChainType=type=>CHAIN_TYPES.includes(type);
/** The fields the result of each type holds, with where each value lies: what a stored chain run may hold. */
export const CHAIN_FIELDS=Object.freeze({'electric.steady3d':Object.freeze({electric_potential:'node',current_density:'element',joule_power_density:'element'}),
 'thermal.steady3d':Object.freeze({temperature:'node',heat_flux:'element'}),'mechanics.thermoelastic3d':Object.freeze({displacement:'node',von_mises_stress:'element',stress:'element'})});
/** What a chain run without its maps still holds, in the words of the page. */
export const CHAIN_KEEPS='its numbers, the ranges of its fields and its coupling records';
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const clone=x=>JSON.parse(JSON.stringify(x));
const esc=text=>String(text??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);

// ---- the model ------------------------------------------------------------------------------------------
/** The model's 3D component as [name, block], or null: a version 1 geometry with one component of dimension 3d. */
export function component3d(doc){
 const g=doc?.geometry;if(!isObject(g)||g.version!==1||!isObject(g.components))return null;
 const names=Object.keys(g.components);if(names.length!==1)return null;
 const block=g.components[names[0]];return isObject(block)&&block.dimension==='3d'?[names[0],block]:null;
}
export const isModel3d=doc=>component3d(doc)!==null;
/** [index, feature] of the component's layers feature when it holds only that one (the route Studio edits), else null. */
export function layersFeature(doc){
 const c=component3d(doc);if(!c)return null;const f=Array.isArray(c[1].features)?c[1].features:[];
 return f.length===1&&isObject(f[0])&&f[0].type==='layers'&&Array.isArray(f[0].layers)?[0,f[0]]:null;
}
/** Whether the picture of the geometry is only the domain box: the component is not one stack of layers and has
 * features, whose shape is not drawn and may not reach every side of the box, or has none and no background
 * material, so that the box holds no body. A box with a background material and no feature is the body itself. */
export function drawsDomainBox(doc){
 const c=component3d(doc);if(!c||layersFeature(doc))return false;
 return (Array.isArray(c[1].features)&&c[1].features.length>0)||typeof c[1].background?.material!=='string';
}
/** Whether the domain box holds no body: no feature and no background material. */
export function hasNoBody(doc){const c=component3d(doc);return !!c&&drawsDomainBox(doc)&&!(Array.isArray(c[1].features)&&c[1].features.length>0);}
/** What the settings of a physics say above the boundaries of such a geometry. */
export const DOMAIN_BOX_BOUNDARIES='This geometry is not a stack of layers. The boundaries listed are the six sides of its domain box and the names written in the file; the shape may not have every side of the box. The check refuses a boundary the mesh does not have.';
export const EMPTY_BOX_BOUNDARIES='This geometry has no feature and no background material, so its domain box holds no body. The boundaries listed are the six sides of the box and the names written in the file. The check refuses a boundary the mesh does not have.';
const SLAB=Object.freeze(['left','right','bottom','top','z0','z1']),BOX=Object.freeze(['x0','x1','y0','y1','z0','z1']);
export const BOUNDARY_WORDS=Object.freeze({left:'Left · x min',right:'Right · x max',bottom:'Bottom · y min',top:'Top · y max',
 z0:'Underside · z min',z1:'Upper side · z max',x0:'x min',x1:'x max',y0:'y min',y1:'y max'});
export const boundaryWords=name=>Object.hasOwn(BOUNDARY_WORDS,name)?BOUNDARY_WORDS[name]:String(name);
const SIDE_KEYS=Object.freeze(['prescribed_electric_potential','prescribed_temperature','convection','radiation','natural_convection','enclosure_radiation','supports']);
/** The boundary names the entries can use: the six of a slab stack, or the six of a box, with the names already written. */
export function boundaryNames(doc){
 const base=layersFeature(doc)?SLAB:BOX,seen=new Set(base);
 for(const p of Object.values(isObject(doc?.physics)?doc.physics:{}))for(const key of SIDE_KEYS)if(isObject(p?.[key]))for(const name of Object.keys(p[key]))seen.add(name);
 return [...seen];
}
/** The label a physics type has in a 3D model ("Heat transfer"), from the capabilities. */
export const chainLabel=info=>info?.chain3d?.label||info?.label||info?.type||'';
/** A value per element is a value per tetrahedron here. */
export const locationWords3d=location=>location==='node'?'per node':location==='element'?'per tetrahedron':String(location);

// ---- one boundary in one entry ---------------------------------------------------------------------------
export const ELECTRIC_SIDES=Object.freeze({insulated:'Insulated',potential:'Fixed potential'});
export const HEAT_SIDES=Object.freeze({insulated:'Insulated',temperature:'Fixed temperature',convection:'Convection'});
export const SUPPORT_SIDES=Object.freeze({free:'Free',fixed:'Fixed',roller:'Roller (slides in its plane)'});
const AS_WRITTEN='As written in the file';
/** Keys of a heat entry that Studio shows as written and does not edit. thermal.steady3d has no heat-flux key. */
export const HEAT_KEPT=Object.freeze(['radiation','natural_convection','enclosure_radiation']);
export const electricSide=(entry,side)=>entry?.prescribed_electric_potential?.[side]!==undefined?'potential':'insulated';
export function heatSide(entry,side){
 if(entry?.prescribed_temperature?.[side]!==undefined)return 'temperature';
 if(entry?.convection?.[side]!==undefined)return 'convection';
 return HEAT_KEPT.some(key=>entry?.[key]?.[side]!==undefined)?'written':'insulated';
}
export function supportSide(entry,side){const s=entry?.supports?.[side];return s===undefined?'free':s==='fixed'||s==='roller'?s:'written';}
function without(entry,keys,side){for(const key of keys)if(isObject(entry[key])){delete entry[key][side];if(!Object.keys(entry[key]).length)delete entry[key];}}
/** {doc, words}: the document with one boundary of one entry set to a kind of condition, with a starting value.
 * `entry` is the kind of row the settings drew: electric, heat or support. */
export function setSide(doc,name,side,entry,kind){
 const next=clone(doc),p=next.physics[name],kinds=entry==='electric'?ELECTRIC_SIDES:entry==='heat'?HEAT_SIDES:SUPPORT_SIDES;
 if(!Object.hasOwn(kinds,kind))throw new Error(`${kind} is not a condition of this boundary.`);
 if(entry==='electric'){without(p,['prescribed_electric_potential'],side);if(kind==='potential')(p.prescribed_electric_potential??={})[side]='0 V';}
 // a heat boundary: only the two keys the page edits change; radiation and the like stay as written in the file
 else if(entry==='heat'){without(p,['prescribed_temperature','convection'],side);
  if(kind==='temperature')(p.prescribed_temperature??={})[side]='300 K';
  else if(kind==='convection')(p.convection??={})[side]={heat_transfer_coefficient:'10 W/(m^2 K)',ambient_temperature:'300 K'};}
 else{without(p,['supports'],side);if(kind==='fixed'||kind==='roller')(p.supports??={})[side]=kind;}
 const kept=entry==='heat'?HEAT_KEPT.filter(key=>p[key]?.[side]!==undefined):[];
 return {doc:next,words:`${physicsLabel(name)} ${boundaryWords(side)}: ${kinds[kind].toLowerCase()}`+(kept.length?`; ${kept.join(', ')} of this boundary ${kept.length===1?'stays':'stay'} as written in the file.`:'.')};
}

// ---- what the settings of an entry hold --------------------------------------------------------------------
// Rows for the view to draw with its own fields: {heading}, {note, coupling?}, {side, kind, kinds, entry, fields}
// (a boundary's condition, with the values of the kind it has), {quantity: path, label, unit}, {number: path, label}
// and {choice: path, label, options, current}.
const coupledInto=(doc,name,port)=>Object.entries(isObject(doc?.couplings)?doc.couplings:{}).find(([,c])=>c?.to===`${name}.${port}`)?.[0]||null;
export function physicsRows(doc,name){
 const p=doc.physics[name],base=['physics',name],rows=[],sides=boundaryNames(doc),box=drawsDomainBox(doc)?[{note:hasNoBody(doc)?EMPTY_BOX_BOUNDARIES:DOMAIN_BOX_BOUNDARIES,domainBox:true}]:[];
 if(p.type==='electric.steady3d'){
  rows.push({heading:'Boundaries'},...box);
  for(const side of sides){const kind=electricSide(p,side);
   rows.push({side,kind,kinds:ELECTRIC_SIDES,entry:'electric',fields:kind==='potential'?[{quantity:[...base,'prescribed_electric_potential',side],label:'Potential',unit:'V'}]:[]});}
  const warm=coupledInto(doc,name,'temperature');
  rows.push({note:'A boundary left insulated carries no current; two fixed potentials that differ drive it. Conductivity comes from each material (Materials): '+(warm?'its value at the temperature of a coupling.':'one constant value.')});
  if(warm)rows.push({heading:'Temperature'},{note:'Comes from a coupling: the conductivity of each tetrahedron is taken at the mean temperature of its four nodes. The first solve uses the initial temperature.',coupling:warm},
   {quantity:[...base,'initial_temperature'],label:'Initial temperature',unit:'K'});
 }else if(p.type==='thermal.steady3d'){
  rows.push({heading:'Boundaries'},...box);
  for(const side of sides){const kind=heatSide(p,side);
   rows.push({side,kind,kinds:kind==='written'?{...HEAT_SIDES,written:AS_WRITTEN}:HEAT_SIDES,entry:'heat',
    fields:kind==='temperature'?[{quantity:[...base,'prescribed_temperature',side],label:'Temperature',unit:'K'}]
     :kind==='convection'?[{quantity:[...base,'convection',side,'heat_transfer_coefficient'],label:'Heat transfer coefficient',unit:'W/(m^2 K)'},{quantity:[...base,'convection',side,'ambient_temperature'],label:'Ambient temperature',unit:'K'}]:[]});}
  const kept=HEAT_KEPT.filter(key=>p[key]!==undefined);
  if(kept.length)rows.push({note:`${kept.join(', ')}: kept as written in the file; Studio does not edit or remove ${kept.length===1?'it':'them'} here.`});
  rows.push({note:'This type takes a fixed temperature or convection on a boundary; it has no heat-flux condition. One fixed temperature or one convection sets the temperature level.'});
  rows.push({heading:'Heat source'});
  const link=coupledInto(doc,name,'heat_source_density');
  if(link)rows.push({note:'Comes from a coupling: the Joule power density of each tetrahedron is the heat source of the same tetrahedron.',coupling:link});
  else if(typeof p.heat_source_density==='string'||p.heat_source_density===undefined)rows.push({quantity:[...base,'heat_source_density'],label:'Heat source density (every region)',unit:'W/m^3'});
  else rows.push({note:'A heat source per region is kept as written in the file.'});
 }else if(p.type==='mechanics.thermoelastic3d'){
  rows.push({quantity:[...base,'stress_free_temperature'],label:'Stress-free temperature',unit:'K'});
  rows.push({heading:'Supports'},...box);
  for(const side of sides){const kind=supportSide(p,side);rows.push({side,kind,kinds:kind==='written'?{...SUPPORT_SIDES,written:AS_WRITTEN}:SUPPORT_SIDES,entry:'support',fields:[]});}
  rows.push({note:'The supports must hold the body against moving and turning. Stiffness and expansion come from each material (Materials).'});
  rows.push({heading:'Temperature'});
  const link=coupledInto(doc,name,'temperature');
  rows.push(link?{note:'Comes from a coupling: the temperature of each node is the temperature the stress is solved with.',coupling:link}
   :{note:'Not coupled: this entry then solves its own heat problem and needs the heat keys in the file. Add the coupling from a heat physics.'});
 }
 return rows;
}
/** The properties of a document material that the model's types read, as rows for the view. */
export function materialRows(doc,ref){
 const types=new Set(Object.values(isObject(doc?.physics)?doc.physics:{}).map(p=>p?.type)),base=['materials',ref],record=isObject(doc?.materials?.[ref])?doc.materials[ref]:{},rows=[];
 // one value in a field; a list of values or a model is kept as written, not shown as one text
 const add=(key,label,unit)=>{const v=record[key];
  if(v!==undefined&&typeof v!=='string'&&typeof v!=='number')rows.push({note:`${label}: ${Array.isArray(v)?'a list of values':'a model'}, kept as written in the file.`,kept:key});
  else rows.push(unit===null?{number:[...base,key],label}:{quantity:[...base,key],label,unit});};
 if(types.has('electric.steady3d'))add('electrical_conductivity','Electrical conductivity','S/m');
 if(types.has('thermal.steady3d')||types.has('mechanics.thermoelastic3d'))add('thermal_conductivity','Thermal conductivity','W/(m K)');
 if(types.has('mechanics.thermoelastic3d')){
  add('youngs_modulus','Young’s modulus','GPa');
  add('poisson_ratio','Poisson ratio',null);
  add('linear_expansion_coefficient','Linear expansion coefficient','1/K');
 }
 rows.push({note:'One constant value each. A coupled model does not read a conductivity that depends on temperature.'});
 return rows;
}
/** What the page says of a library material in a 3D model: the chain's types do not read library properties. */
export const LIBRARY_MATERIAL_3D='The types of the 3D chain do not read library properties: the check refuses a physmat: material here. Give the layer a material of the document (Geometry 1), or write a record under materials in the file.';
/** The geometry of a slab stack as rows; null when the component is made of other features (kept as written). */
export function geometryRows(doc){
 const c=component3d(doc),found=layersFeature(doc);if(!c||!found)return null;
 const [name,block]=c,[index,feature]=found,base=['geometry','components',name],unit=typeof block.length_unit==='string'?unitText(block.length_unit):'';
 const materials=Object.fromEntries([...new Set([...Object.keys(isObject(doc.materials)?doc.materials:{}),...feature.layers.map(l=>l?.material).filter(m=>typeof m==='string')])].map(m=>[m,m]));
 const rows=[{heading:`Domain [${unit}]`},...['xmin','xmax','ymin','ymax','zmin','zmax'].map(k=>({number:[...base,'domain',k],label:k})),
  {heading:`Layers, from z0 upward [${unit}]`},{number:[...base,'features',index,'z0'],label:'z0 · underside of the first layer'}];
 feature.layers.forEach((layer,i)=>{const title=layer?.name??`layer ${i+1}`;
  rows.push({number:[...base,'features',index,'layers',i,'thickness'],label:`${title} · thickness`});
  rows.push({choice:[...base,'features',index,'layers',i,'material'],label:`${title} · material`,options:materials,current:layer?.material});});
 rows.push({note:'Every layer spans the whole domain rectangle, and the layers fill the domain from zmin to zmax. Every physics solves on this one body and one mesh.'});
 return rows;
}
/** The unit the element size is written in, else the geometry's. */
export function meshUnit(doc){const m=/^\s*[-+0-9.eE]+\s*(\S+)\s*$/.exec(String(doc?.mesh?.element_size??''));return m?m[1]:component3d(doc)?.[1]?.length_unit||'mm';}
const METRES=Object.freeze({m:1,cm:1e-2,mm:1e-3,um:1e-6,'µm':1e-6,nm:1e-9});
/** {unit, metres}: the unit positions are shown in — the geometry's when Studio knows its size in metres, else m. */
export function lengthUnit(doc){const u=component3d(doc)?.[1]?.length_unit;return Object.hasOwn(METRES,u)?{unit:unitText(u),metres:METRES[u]}:{unit:'m',metres:1};}

// ---- the picture of the model ------------------------------------------------------------------------------
const FILLS=['#c9d8e6','#e6d3b3','#cfe3cf','#e3cfe0','#d9d9c3','#c7e0e3'];
/** The 3D component as a drawing: the domain box seen from the front, right and above, with the layers of a slab
 * stack and the names the boundaries have. `picked`: the material chosen in the tree. A geometry whose features
 * are not one stack of layers is not drawn: its domain box is, dashed and empty, and the picture says so; it
 * carries no boundary names, since the shape may not have the sides of the box. */
export function geometrySvg3d(doc,{picked=null,shared=''}={}){
 const c=component3d(doc);if(!c||!isObject(c[1].domain))return '<p>No geometry.</p>';
 const [,block]=c,D=block.domain,w=D.xmax-D.xmin,d=D.ymax-D.ymin,h=D.zmax-D.zmin;
 if(![w,d,h].every(v=>Number.isFinite(v)&&v>0))return '<p>The domain of the geometry is not a box of positive size.</p>';
 const s=Math.min(400/(w+0.5*d),220/(h+0.32*d)),ox=300-(w+0.5*d)*s/2,oy=190+(h+0.32*d)*s/2;
 const P=(x,y,z)=>[ox+((x-D.xmin)+0.5*(y-D.ymin))*s,oy-((z-D.zmin)+0.32*(y-D.ymin))*s],pts=q=>q.map(p=>p.map(v=>v.toFixed(1)).join(',')).join(' ');
 const found=layersFeature(doc),slabs=[],boxOnly=drawsDomainBox(doc);
 if(found){let z=Number(found[1].z0);for(const layer of found[1].layers){const t=Number(layer?.thickness);if(!Number.isFinite(z)||!Number.isFinite(t)||!(t>0))break;slabs.push({name:layer?.name,material:layer?.material,z0:z,z1:z+t});z+=t;}}
 if(!slabs.length)slabs.push({name:null,material:block.background?.material,z0:D.zmin,z1:D.zmax});
 const refs=[...new Set(slabs.map(l=>l.material))],fill=ref=>typeof ref!=='string'?'#ffffff':FILLS[refs.indexOf(ref)%FILLS.length];
 const body=slabs.map((l,i)=>{const sel=!boxOnly&&picked!==null&&picked===l.material,attrs=boxOnly?'fill="#ffffff" stroke="#5b6d82" stroke-width="1" stroke-dasharray="5 4" stroke-linejoin="round"':`fill="${fill(l.material)}" stroke="${sel?'#285db1':'#5b6d82'}" stroke-width="${sel?2:1}" stroke-linejoin="round"`,
   pick=!boxOnly&&typeof l.material==='string'?` data-mp-pick="${esc(l.material)}" role="button" tabindex="0" aria-label="${esc(l.name??'body')}: ${esc(l.material)}"`:'';
  const front=[P(D.xmin,D.ymin,l.z0),P(D.xmax,D.ymin,l.z0),P(D.xmax,D.ymin,l.z1),P(D.xmin,D.ymin,l.z1)],right=[P(D.xmax,D.ymin,l.z0),P(D.xmax,D.ymax,l.z0),P(D.xmax,D.ymax,l.z1),P(D.xmax,D.ymin,l.z1)];
  const top=i===slabs.length-1?`<polygon points="${pts([P(D.xmin,D.ymin,l.z1),P(D.xmax,D.ymin,l.z1),P(D.xmax,D.ymax,l.z1),P(D.xmin,D.ymax,l.z1)])}" ${attrs} fill-opacity="0.75"/>`:'';
  const [lx,ly]=P(D.xmax,D.ymax,(l.z0+l.z1)/2);
  return `<g${pick}><polygon points="${pts(front)}" ${attrs}/><polygon points="${pts(right)}" ${attrs} fill-opacity="0.85"/>${top}</g>`+(l.name?`<text x="${(lx+6).toFixed(1)}" y="${(ly+3).toFixed(1)}" font-size="10" fill="#34445b">${esc(l.name)}${typeof l.material==='string'?' · '+esc(l.material):''}</text>`:'');}).join('');
 const names=boundaryNames(doc),mid=(a,b)=>[(a[0]+b[0])/2,(a[1]+b[1])/2];
 const label=(name,p,text,anchor,dx,dy)=>!boxOnly&&names.includes(name)?`<text data-boundary="${esc(name)}" x="${(p[0]+dx).toFixed(1)}" y="${(p[1]+dy).toFixed(1)}" text-anchor="${anchor}" font-size="10" fill="#285db1">${esc(text)}</text>`:'';
 const [x0,x1,y0,y1]=found?['left','right','bottom','top']:['x0','x1','y0','y1'];
 const tags=label(x0,mid(P(D.xmin,D.ymin,D.zmin),P(D.xmin,D.ymin,D.zmax)),x0,'end',-6,3)+label(x1,mid(P(D.xmax,D.ymin,D.zmin),P(D.xmax,D.ymax,D.zmin)),x1,'start',6,12)
  +label(y0,mid(P(D.xmin,D.ymin,D.zmin),P(D.xmax,D.ymin,D.zmin)),`${y0} (front)`,'middle',0,14)+label(y1,mid(P(D.xmin,D.ymax,D.zmax),P(D.xmax,D.ymax,D.zmax)),`${y1} (back)`,'middle',0,-5)
  +label('z1',mid(P(D.xmin,D.ymin,D.zmax),P(D.xmax,D.ymax,D.zmax)),'z1 (upper side)','middle',0,3)+label('z0',P(D.xmin,D.ymin,D.zmin),'z0 (underside)','end',-6,14);
 const unit=typeof block.length_unit==='string'?unitText(block.length_unit):'',count=boxOnly&&Array.isArray(block.features)?block.features.length:0;
 const boxNote=!boxOnly?'':count?`The domain box, not the shape: the ${count===1?'feature':`${count} features`} of the file ${count===1?'is':'are'} kept as written and not drawn here.`
  :'The domain box only: the file gives it no feature and no background material, so there is no body in it.';
 return `<svg data-geometry-view="multiphysics" data-geometry-3d${boxOnly?' data-geometry-box-only':''} viewBox="0 0 600 350" role="group" aria-label="Geometry 1: ${esc(doc.name||'model')}, ${!boxOnly?'a 3D body':count?'the domain box of a 3D body; its shape is not drawn':'an empty domain box; the file gives it no body'}">${body}${tags}<text x="300" y="16" text-anchor="middle" font-size="11" fill="#34445b">${boxOnly?'Domain box ':''}${esc(w)} × ${esc(d)} × ${esc(h)} ${esc(unit)} (x × y × z)${shared?' · shared by '+esc(shared):''}</text>${boxNote?`<text data-geometry-box-note x="300" y="32" text-anchor="middle" font-size="11" fill="#8a6414">${esc(boxNote)}</text>`:''}</svg>`;
}

// ---- adding physics ---------------------------------------------------------------------------------------
/** The types a 3D model adds, from the capabilities, each with its label, prefix and starting entry. */
export function chainCatalog(catalog){return CHAIN_TYPES.map(t=>catalog?.types?.get(t)).filter(t=>t?.chain3d);}
/** {doc, name, becameMultiphysics}: the entry the type starts with on a 3D component, under the next free name.
 * The boundary names of the entry become the model's own (a box has x0 … z1, a stack of layers left … z1). */
export function addChainPhysics(doc,info){
 if(!info?.chain3d)throw new Error(`${info?.type||'This physics'} is not added to a model on a 3D component.`);
 const names=boundaryNames(doc),slab=!!layersFeature(doc),rename=side=>slab?side:({left:'x0',right:'x1',bottom:'y0',top:'y1'})[side]||side;
 const entry=clone(info.chain3d.entry);
 for(const key of SIDE_KEYS)if(isObject(entry[key]))entry[key]=Object.fromEntries(Object.entries(entry[key]).map(([side,v])=>[names.includes(rename(side))?rename(side):side,v]));
 const name=newPhysicsName(doc,info.chain3d.prefix),next=clone(doc);next.physics={...(next.physics||{}),[name]:entry};
 const out=normalizeEnvelope(next);return {doc:out,name,becameMultiphysics:!isMultiphysics(doc)&&isMultiphysics(out)};
}

// ---- the reply of a run ------------------------------------------------------------------------------------
export const isChainResult=result=>result?.mesh?.dimension===3||Object.values(isObject(result?.physics)?result.physics:{}).some(p=>Array.isArray(p?.fields));
const FIELD_WORDS=Object.freeze({electric_potential:'Electric potential',current_density:'Current density',joule_power_density:'Joule power density',
 temperature:'Temperature',heat_flux:'Heat flux',displacement:'Displacement',von_mises_stress:'von Mises stress',stress:'Stress'});
export const unitWords=unit=>unitText(unit);
/** "Current density · x", "Displacement · magnitude of the stored components", "Stress · xx". */
export function fieldTitle(field){
 const base=FIELD_WORDS[field.name]||String(field.name).replace(/_/g,' ');
 if(field.component===null||field.component===undefined)return base;
 if(field.component==='magnitude')return `${base} · magnitude of the stored components`;
 return `${base} · ${String(field.component).replace(/^.*_/,'')}`;
}
export const fieldId=field=>field.component===null||field.component===undefined?field.name:`${field.name}.${field.component}`;
const FIRST_FIELD=Object.freeze({'electric.steady3d':'electric_potential','thermal.steady3d':'temperature','mechanics.thermoelastic3d':'displacement.magnitude'});
/** The field of a physics a page shows: the one asked for when the result has it, else the type's first one. */
export function fieldOf(physics,id){const fields=physics?.fields||[];return fields.find(f=>fieldId(f)===id)||fields.find(f=>fieldId(f)===FIRST_FIELD[physics?.type])||fields[0]||null;}
/** Whether a field's values are in the result (a run whose maps were let go keeps the ranges only). */
export const hasValues=field=>typeof field?.values==='string';
/** The result pages of a chain: one per physics solved, then the couplings when there are records. */
export function chainResultPages(result,label=physicsLabel){
 return [...Object.keys(result.physics).map(n=>({id:'results:'+n,label:label(n)})),...(Object.keys(result.couplings||{}).length?[{id:'results:check',label:'Couplings'}]:[])];
}
/** Seven significant digits, as short as it reads: what a table and a legend show of a float64. */
export function shown(value){if(typeof value!=='number'||!Number.isFinite(value))return String(value);if(value===0)return '0';const a=Math.abs(value);return a>=1e-3&&a<1e6?String(Number(value.toPrecision(7))):value.toExponential(6).replace(/\.?0+e/,'e');}
const where=(p,metres,unit)=>`(${p.map(c=>shown(c/metres)).join(', ')}) ${unit}`;
/** The two extremes of the whole array, each with its place and whether the picture of the surface shows it. */
export function extremeRows(field,{metres=1,unit='m'}={}){
 return ['min','max'].map(end=>{const e=field.volume[end],node=field.location==='node';
  return {end,label:end==='min'?'Smallest':'Largest',value:`${shown(e.value)} ${unitWords(field.unit)}`,
   place:`${node?'node':'tetrahedron'} ${e.index} · ${node?'at':'centre at'} ${where(e.position,metres,unit)}`,
   inside:!e.on_surface,note:e.on_surface?'on the surface':'inside the body: the picture of the surface does not show it'};});
}
/** The range the picture shows: the values on the surface. Said to be the surface's, with the whole range beside it when it differs. */
export function legendWords(field){
 const s=field.surface,v=field.volume,u=unitWords(field.unit),same=s.min===v.min.value&&s.max===v.max.value;
 return {low:`${shown(s.min)} ${u}`,high:`${shown(s.max)} ${u}`,same,
  note:same?'Colours span the range on the surface, which holds both extremes of the whole body.'
   :`Colours span the range on the surface. The whole body goes from ${shown(v.min.value)} to ${shown(v.max.value)} ${u}; the table says where.`};
}
/** What a coupling handed over, each number with the physics and the keys of its summary it was read from. */
export function handedOverRows(result,label=physicsLabel){
 return Object.entries(result.couplings||{}).map(([name,record])=>{
  // every digit of the two numbers: they come from two summaries, and where they differ in the last place it shows
  const h=result.handed_over?.[name],value=v=>`${String(v.value)} ${unitWords(v.unit)}`;
  const side=s=>!isObject(s)||!Array.isArray(s.values)||s.values.length<(h.kind==='range'?2:1)||!Array.isArray(s.summary_keys)?'—':(h.kind==='range'?`${value(s.values[0])} to ${value(s.values[1])}`:value(s.values[0]))+` · ${label(s.physics)}: ${s.array?`the array ${s.array}`:s.summary_keys.join(', ')}`;
  const residual=record.conservation_residual,difference=record.max_abs_difference,passed=record.mesh_signature==='match'&&difference?.value===0;
  return {name,...(h?.received?.array?{array:true}:{}),from:record.from,to:record.to,quantity:record.quantity,unit:record.unit,location:locationWords3d(record.location),
   what:h?.kind==='range'?'Range handed over':'Total handed over',sent:side(h?.sent),received:side(h?.received),
   check:(passed?'Same mesh · largest difference ':'Largest difference ')+`${shown(difference?.value)} ${unitWords(difference?.unit||'')}`
    +(residual===null||residual===undefined?' · not a conserved quantity':` · conservation residual ${shown(residual)}`),passed};});
}
/** The line over a stopped run's pages: whether the model is still the one that ran. */
export const stoppedRunLine=same=>`Stopped run · ${same?'the current model':'the model changed since this run; this result is unchanged'}.`;
/** The words of a run that was stopped, or null for a whole run. */
export function stoppedNote(result,label=physicsLabel){
 const s=result?.stopped;if(!s)return null;const are=list=>list.length===1?'is':'are';
 return `Stopped after ${label(s.solved.at(-1))}: ${s.solved.map(label).join(', ')} ${are(s.solved)} solved, ${s.not_solved.map(label).join(', ')} ${are(s.not_solved)} not. This is not a complete run: it is not kept in the run list or in a file.`;
}
const isQuantity=v=>isObject(v)&&typeof v.value==='number'&&Number.isFinite(v.value);
const isVector=v=>isObject(v)&&Array.isArray(v.values)&&v.values.length>0&&v.values.every(x=>typeof x==='number');
// a number without a dimension is written without a unit (the engine's unit for it is "1")
const unitOf=v=>v.unit===undefined||v.unit===null||v.unit==='1'?'':unitWords(v.unit);
const quantity=v=>isQuantity(v)?`${shown(v.value)} ${unitOf(v)}`.trim():isVector(v)?`(${v.values.map(shown).join(', ')}) ${unitOf(v)}`.trim():null;
const KEY_WORDS=Object.freeze({inward_current:'Current into',current_imbalance:'Current imbalance',potential_difference:'Potential difference',resistance:'Resistance',conductance:'Conductance',
 joule_power:'Joule power',inward_electric_power:'Electric power in',power_imbalance:'Power imbalance',relative_power_residual:'Relative power residual',relative_current_residual:'Relative current residual',
 minimum_temperature:'Smallest temperature',maximum_temperature:'Largest temperature',generated_heat_rate:'Generated heat',reaction_heat_rate_by_boundary:'Heat rate at',
 outward_reaction_heat_rate:'Heat rate out through the fixed temperatures',heat_rate_imbalance:'Heat rate imbalance',relative_conservation_residual:'Relative conservation residual',
 maximum_displacement:'Largest displacement',maximum_von_mises_stress_by_region:'Largest von Mises stress in',reaction_force_by_support:'Reaction force at',force_imbalance:'Force imbalance',maximum_residual_force:'Largest residual force'});
const SUMMARY_KEYS=Object.freeze({'electric.steady3d':['balance'],
 'thermal.steady3d':['minimum_temperature','maximum_temperature','generated_heat_rate','reaction_heat_rate_by_boundary','outward_reaction_heat_rate','heat_rate_imbalance','relative_conservation_residual'],
 'mechanics.thermoelastic3d':['minimum_temperature','maximum_temperature','maximum_displacement','maximum_von_mises_stress_by_region','reaction_force_by_support','force_imbalance','maximum_residual_force']});
// the quantities of a summary the page shows: [label, the key it was read from, the quantity]
function summaryQuantities(type,summary){
 const rows=[],add=(key,value,path)=>{const plain=key.replace(/_/g,' '),words=KEY_WORDS[key]||plain[0].toUpperCase()+plain.slice(1);
  if(isQuantity(value)||isVector(value)){rows.push([words,path,value]);return;}
  if(isObject(value))for(const [k,v] of Object.entries(value))if(isQuantity(v)||isVector(v))rows.push([`${words} ${Object.hasOwn(BOUNDARY_WORDS,k)?boundaryWords(k):k}`,`${path}.${k}`,v]);};
 for(const key of SUMMARY_KEYS[type]||[]){const v=summary?.[key];if(v===undefined)continue;
  if(key==='balance'&&isObject(v))for(const [k,x] of Object.entries(v))add(k,x,`balance.${k}`);else add(key,v,key);}
 return rows;
}
/** The key numbers of a physics, read from the engine's summary: [label, text, the key it was read from]. */
export function summaryRows(type,summary){return summaryQuantities(type,summary).map(([label,key,q])=>[label,quantity(q),key]);}
/** The same numbers one by one, for a comparison: [label, key, number]; a vector gives one for each component. */
export function summaryValues(type,summary){
 return summaryQuantities(type,summary).flatMap(([label,key,q])=>isQuantity(q)?[[label,key,q.value]]:q.values.map((v,i)=>[`${label} component ${i+1}`,`${key}[${i}]`,v]));
}
/** The diagnostics of one physics of a run: warnings to show, and what the engine said it assumed. */
export function runDiagnostics(physics){
 const all=(Array.isArray(physics?.summary?.diagnostics)?physics.summary.diagnostics:[]).filter(isObject);
 const text=d=>({code:String(d.code||''),path:String(d.path||''),text:String(d.message||'')});
 return {warnings:all.filter(d=>d?.severity==='warning').map(text),notes:all.filter(d=>d?.severity!=='warning'&&d?.severity!=='error').map(text)};
}
/** The physics of a run that have warnings, in the order they were solved: [{physics, count}] ([] when none). */
export function runWarnings(result){
 const physics=isObject(result?.physics)?result.physics:{},order=(Array.isArray(result?.solve_order)?result.solve_order.flat():[]).filter(n=>Object.hasOwn(physics,n));
 return [...new Set([...order,...Object.keys(physics)])].map(name=>({physics:name,count:runDiagnostics(physics[name]).warnings.length})).filter(w=>w.count>0);
}
export const warningCount=n=>`${n} warning${n===1?'':'s'}`;
/** The warnings of a run, each once: [{code, path, text, physics: the names that carry it}], in solve order. The
 * engine writes a warning of the document, such as a value outside its usual range, into the summary of every
 * physics that reads the value: such a warning is one warning of the run, carried by several physics. */
export function runWarningList(result){
 const out=[],seen=new Map();
 for(const w of runWarnings(result))for(const d of runDiagnostics(result.physics[w.physics]).warnings){
  const key=`${d.code}\u0000${d.path}\u0000${d.text}`;
  if(seen.has(key))seen.get(key).physics.push(w.physics);else{const item={...d,physics:[w.physics]};seen.set(key,item);out.push(item);}
 }
 return out;
}
/** "2 warnings (by physics: heat · 2, structure · 1)" for a run that has warnings, "" for one that has none: how
 * many warnings the run has, each counted once, and how many the page of each physics lists. */
export function runWarningWords(result,label=physicsLabel){
 const found=runWarnings(result);
 return found.length?`${warningCount(runWarningList(result).length)} (by physics: ${found.map(w=>`${label(w.physics)} · ${w.count}`).join(', ')})`:'';
}
/** The warnings of a run as entries of Messages, each once with the physics that carry it and a Show button
 * (data-mp-warning-go: the first of those physics; data-stopped for a stopped run). `skip(warning)` leaves one out:
 * the view passes what the check already lists and what an entry before it has listed. */
export function runWarningMessagesHtml(result,{title='This run',stopped=false,label=physicsLabel,skip=()=>false}={}){
 return runWarningList(result).filter(w=>!skip(w)).map(w=>`<div class="mp-message warning" data-mp-run-warning="${esc(w.physics.join(' '))}"><p>${esc(w.physics.map(label).join(', '))}, ${esc(title)}: ${esc(w.text)}</p><div class="mp-message-actions"><button type="button" ${stopped?'data-stopped ':''}data-mp-warning-go="${esc(w.physics[0])}">Show</button></div></div>`).join('');
}
/** The line under the title of a run that has warnings ("" for one that has none): how many it has, and a button
 * per physics with the count of its page (data-mp-warning-go), which the view binds to open that physics at its
 * warnings. */
export function runWarningsHtml(result,{label=physicsLabel,title='This run'}={}){
 const found=runWarnings(result);if(!found.length)return '';
 return `<p class="validation-warning" data-mp-run-warnings>${esc(title)} has <span data-mp-run-warning-count>${esc(warningCount(runWarningList(result).length))}</span> · by physics: ${found.map(w=>`<button type="button" data-mp-warning-go="${esc(w.physics)}">${esc(label(w.physics))} · ${w.count}</button>`).join(' ')} <span class="muted">A button opens that physics at its warnings.</span></p>`;
}

// ---- the pages of a result, as HTML ------------------------------------------------------------------------
const pair=(a,b)=>`<div class="pair"><span>${esc(a)}</span><strong>${esc(b)}</strong></div>`;
export const CHAIN_VIEWS=Object.freeze([['iso','3D'],['+x','+x'],['-x','−x'],['+y','+y'],['-y','−y'],['+z','+z'],['-z','−z']]);
/** One physics of a chain result. state: {field: the field id shown, deformed, kept: whether the values are here,
 * noMaps: the words of a run whose maps are not kept, length: {unit, metres}, label, typeLabel}. The view binds the
 * controls (data-mp-chain-field, data-mp-chain-deformed, data-mp-chain-view) and draws on the canvas. */
export function physicsResultHtml(result,name,{field=null,deformed=false,kept=true,noMaps='',length={unit:'m',metres:1},label=physicsLabel,typeLabel=null}={}){
 const p=result.physics[name],f=fieldOf(p,field);if(!f)return `<h2>${esc(label(name))}</h2><p>This physics has no field to show.</p>`;
 const legend=legendWords(f),title=fieldTitle(f),counts=result.mesh?.counts,canDeform=p.type==='mechanics.thermoelastic3d'&&kept&&hasValues(f);
 const options=p.fields.map(x=>`<option value="${esc(fieldId(x))}" ${x===f?'selected':''}>${esc(fieldTitle(x))} [${esc(unitWords(x.unit))}]</option>`).join('');
 const extremes=extremeRows(f,length),diag=runDiagnostics(p);
 const picture=kept&&hasValues(f)
  ?`<div class="m3-colourbar" role="img" data-mp-chain-legend aria-label="${esc(`${title}: colours from ${legend.low} to ${legend.high}, the range on the surface`)}"><span class="m3-cb-title">${esc(title)} · ${esc(locationWords3d(f.location))}</span><span data-mp-chain-low>${esc(legend.low)}</span><span class="m3-ramp" data-mp-chain-ramp></span><span data-mp-chain-high>${esc(legend.high)}</span></div>`+
   `<p class="muted" data-mp-chain-range>${esc(legend.note)}</p>`+
   `<div class="toolbar mp-chain-views" role="group" aria-label="View">${CHAIN_VIEWS.map(([v,t])=>`<button type="button" data-mp-chain-view="${v}">${t}</button>`).join('')}</div>`+
   `<div class="m3-stage mp-chain-stage" data-mp-chain-stage data-label="${esc(`${title} on the outer surface of the body, from ${legend.low} to ${legend.high}. Arrow keys turn it; plus and minus zoom; 1 to 6 look along an axis.`)}"><p class="muted">Drawing…</p></div>`+
   `<p class="muted" data-mp-chain-drawing>The picture is the outer surface of the mesh. ${f.location==='node'?'Each surface node has the value the engine stored for it.':'Each surface triangle has the value of the tetrahedron behind it.'} Colours come from 32-bit copies of the stored values; the tables give the stored 64-bit numbers.</p>`
  :`<p class="mp-no-maps" data-mp-no-maps>${esc(noMaps||'The maps of this run are not kept; its numbers are.')}</p>`;
 return `<h2>${esc(label(name))} · ${esc(typeLabel||p.type)}</h2>`+
  `<div class="mp-chain-controls"><label>Colour by<select data-mp-chain-field>${options}</select></label>${canDeform?`<label class="mp-chain-deformed"><input type="checkbox" data-mp-chain-deformed ${deformed?'checked':''}> Deformed shape <span data-mp-chain-scale></span></label>`:''}</div>`+picture+
  `<h3>${esc(title)}: the whole body</h3><div class="table-scroll"><table class="mp-check" data-mp-chain-extremes><thead><tr><th></th><th>Value</th><th>Where</th><th>In the picture</th></tr></thead><tbody>${extremes.map(e=>`<tr data-end="${e.end}"${e.inside?' data-inside':''}><td>${esc(e.label)}</td><td data-value>${esc(e.value)}</td><td data-place>${esc(e.place)}</td><td data-shown>${e.inside?`<strong>${esc(e.note)}</strong>`:esc(e.note)}</td></tr>`).join('')}</tbody></table></div>`+
  `<h3>Summary of ${esc(label(name))}</h3><div data-mp-chain-summary>${summaryRows(p.type,p.summary).map(([a,b,k])=>`<div class="pair" data-summary-key="${esc(k)}"><span>${esc(a)}</span><strong>${esc(b)}</strong></div>`).join('')}</div>`+
  (counts?pair('Mesh',`${counts.nodes.toLocaleString('en-US')} nodes · ${counts.tetrahedra.toLocaleString('en-US')} tetrahedra · ${counts.surface_triangles.toLocaleString('en-US')} surface triangles drawn`):'')+
  (diag.warnings.length?`<h3 data-mp-chain-warnings tabindex="-1">Warnings of this run</h3>${diag.warnings.map(w=>`<p class="validation-warning" data-mp-chain-warning="${esc(w.path)}">${esc(w.text)} <small><code>${esc(w.code)}</code> at <code>${esc(w.path||'document')}</code></small></p>`).join('')}`:'')+
  (diag.notes.length?`<details class="mp-file-details" data-mp-chain-notes><summary>What the engine assumed (${diag.notes.length})</summary>${diag.notes.map(n=>`<p>${esc(n.text)} <small><code>${esc(n.path)}</code></small></p>`).join('')}</details>`:'');
}
/** The loops of a chain result: how many iterations each took and its change at every one, in the engine's numbers. chart:
 * the page's drawing of them. */
export function loopsResultHtml(result,{label=physicsLabel,chart=()=>''}={}){
 return (result.loops||[]).map(l=>{const last=l.residuals.at(-1),port=String(l.tolerance?.port??'');
  return `<section data-mp-chain-loop><h3>${esc(l.physics.map(label).join(' ⇄ '))} · settled in ${l.iterations} iterations</h3>`+
   pair('Measured on',`${label(port.split('.')[0])} ${port.split('.').slice(1).join('.').replace(/_/g,' ')}, the largest change`)+pair('Tolerance',String(l.tolerance?.value??'—'))+pair('Relaxation',String(l.relaxation))+
   (last?pair('Last change',`${shown(last.value)} ${unitWords(last.unit)}`):'')+chart(l.residuals,l.tolerance?.value)+
   `<p>${esc(LOOP_MEANING)}</p>`+
   `<details class="mp-file-details"><summary>The change at every iteration</summary><div class="table-scroll"><table class="mp-check"><thead><tr><th>Iteration</th><th>Largest change</th></tr></thead><tbody>${l.residuals.map((r,i)=>`<tr><td>${l.iterations-l.residuals.length+i+1}</td><td data-residual>${esc(`${String(r.value)} ${unitWords(r.unit)}`)}</td></tr>`).join('')}</tbody></table></div></details></section>`;}).join('');
}
export const LOOP_MEANING='The last change is not the error of the answer. Close to the voltage where the steady states end, the answer can be several times the last change away from the steady state. The mesh has an error of its own.';
/** What a loop costs, said before a run: the numbers are of one machine. */
export const LOOP_COST='Every iteration solves the electric conduction and the heat once more, so a large model takes minutes. Measured on one core of a 4-core Linux machine, one BLAS thread: about 1 s for each iteration at 49,152 tetrahedra and 10 s at 417,792; the bar at 0.2 V took 25 iterations, 5 minutes in all at the larger size. Stop ends the run after the iteration being solved.';
/** Whether a model of this page iterates between its electric conduction and its heat. */
export const iterates=doc=>isModel3d(doc)&&Array.isArray(doc?.study?.loops)&&doc.study.loops.length>0;
/** The warnings on the row of a loop, {} without any: their number together, and the first member that has one. */
export function loopRowWarnings(row,counts,stopped){
 const warned=row.state==='done'&&row.group.length>1?row.group.filter(n=>counts.has(n)):[];
 return warned.length?{warnings:warned.reduce((n,p)=>n+counts.get(p),0),warned:warned[0],stopped}:{};
}
/** Where on this page the things are that an engine's words about a loop ask to change, and what only the file can change:
 * {places: [{node, words}], file} or null for a failure outside a loop, and for one the engine has no words for. */
export function loopFixes(error,doc,label=physicsLabel){
 const members=Array.isArray(error?.physics)?error.physics:null;if(!members||!isModel3d(doc)||!(error.code==='E-LOOP-DIVERGED'||error.diagnostics?.length))return null;
 const loops=Array.isArray(doc.study?.loops)?doc.study.loops:[],key=[...members].sort().join(),at=loops.findIndex(l=>Array.isArray(l?.physics)&&[...l.physics].sort().join()===key);if(at<0)return null;
 const dc=members.find(n=>doc.physics?.[n]?.type==='electric.steady3d'),places=[{node:'loop:'+at,words:`Iteration step ${at+1}: relaxation, iteration limit, tolerance`}];
 if(dc)places.push({node:'physics:'+dc,words:`${label(dc)}: initial temperature, potentials`});
 return {places,file:'The conductivity model and its range (valid.temperature) are changed in the model file, not on this page.'};
}
/** The couplings of a chain result: what each handed over, and the engine's check of it. */
export function couplingsResultHtml(result,{label=physicsLabel,title=name=>name,chart=()=>''}={}){
 const rows=handedOverRows(result,label),inLoop=r=>(result.loops||[]).some(l=>[r.from,r.to].every(port=>l.physics.includes(port.split('.')[0])));
 return `<h2>Coupling check</h2>${pair('Solve order used',result.solve_order.map(g=>g.map(label).join(' ⇄ ')).join(' → '))}`+
  `<div class="table-scroll"><table class="mp-check" data-mp-chain-couplings><thead><tr><th>Coupling</th><th>Handed over</th><th>Sent · read from</th><th>Received · read from</th><th>The engine’s check</th></tr></thead><tbody>${rows.map(r=>`<tr data-coupling="${esc(r.name)}"><td>${esc(title(r.name))}<br><small>${esc(r.name)} · ${esc(r.location)}</small></td><td>${esc(r.what)}</td><td data-sent>${esc(r.sent)}</td><td data-received>${esc(r.received)}</td><td class="${r.passed?'passed':'failed'}" data-check>${esc(r.check)}</td></tr>`).join('')}</tbody></table></div>`+
  `<p class="muted">The values pass on the same mesh, unchanged: the largest difference between what was sent and what arrived, and for a conserved quantity the conservation residual, are the engine’s records. The totals and ranges are the numbers each physics wrote in its own summary, under the keys named.${rows.some(r=>r.array&&inLoop(r))?' The temperature that went back into the electric conduction is the one its last solve used: the loop ended when the heat gave it back within the tolerance, so the two ranges can differ by that much.':''}</p>`+loopsResultHtml(result,{label,chart});
}

// ---- the surface, for the drawing --------------------------------------------------------------------------
/** A base64 text of little-endian values as a typed array. */
export function decode(text,Type=Float32Array){
 const bytes=typeof atob==='function'?Uint8Array.from(atob(text),c=>c.charCodeAt(0)):new Uint8Array(Buffer.from(text,'base64'));
 return new Type(bytes.buffer,bytes.byteOffset,Math.floor(bytes.byteLength/Type.BYTES_PER_ELEMENT));
}
export function encode(array){
 const bytes=new Uint8Array(array.buffer,array.byteOffset,array.byteLength);
 if(typeof btoa!=='function')return Buffer.from(bytes).toString('base64');
 let s='';for(let i=0;i<bytes.length;i+=0x8000)s+=String.fromCharCode(...bytes.subarray(i,i+0x8000));return btoa(s);
}
const AXES=['x','y','z'];
/** The surface as the page keeps it for drawing: positions about the middle of their box, triangles, and for each
 * triangle the face it lies on. A face is a boundary name with the axis its triangles mostly face. */
export function surfaceOf(mesh){
 const p=decode(mesh.positions),n=p.length/3,lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<p.length;i++){const a=i%3;if(p[i]<lo[a])lo[a]=p[i];if(p[i]>hi[a])hi[a]=p[i];}
 const origin=lo.map((v,a)=>(v+hi[a])/2),half=lo.map((v,a)=>(hi[a]-v)/2),positions=new Float32Array(p.length);
 for(let i=0;i<p.length;i++)positions[i]=p[i]-origin[i%3];
 const t=mesh.triangles.length,indices=new Uint32Array(3*t),owner=new Uint32Array(t),names=[...mesh.boundaries.names],weight=names.map(()=>[0,0,0]),behind=names.map(()=>new Set());
 let unnamed=-1;
 for(let k=0;k<t;k++){const [a,b,c]=mesh.triangles[k];indices.set([a,b,c],3*k);
  let f=mesh.boundaries.triangle[k];if(f<0){if(unnamed<0){unnamed=names.length;names.push('surface');weight.push([0,0,0]);behind.push(new Set());}f=unnamed;}owner[k]=f;behind[f].add(mesh.region_names[mesh.regions[k]]);
  const u=[0,1,2].map(q=>positions[3*b+q]-positions[3*a+q]),v=[0,1,2].map(q=>positions[3*c+q]-positions[3*a+q]);
  const normal=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];for(let q=0;q<3;q++)weight[f][q]+=Math.abs(normal[q]);}
 const faces=names.map((name,id)=>({id,names:[name],axis:AXES[weight[id].indexOf(Math.max(...weight[id]))],minus:[],plus:[...behind[id]],exterior:true}));
 return {nodes:n,triangles:t,origin_m:origin,half_extent_m:half,positions,indices,owner,faces,regions:mesh.region_names.map(name=>({name,void:false}))};
}
/** The answer the 3D view loads for one field: its values as the reply has them, one per surface node, or one per
 * triangle with each triangle's three corners its own. `shift` moves the nodes (a deformed shape): one [x,y,z] per
 * surface node, already scaled; the undeformed positions go along as the rest shape. */
export function viewAnswer(surface,field,{unit='m',metres=1,shift=null}={}){
 const values=decode(field.values),moved=shift?surface.positions.map((v,i)=>v+shift[i]):surface.positions;
 if(values.length!==(field.location==='node'?surface.nodes:surface.triangles))throw new Error(`${fieldTitle(field)} has ${values.length} values for ${field.location==='node'?surface.nodes+' surface nodes':surface.triangles+' surface triangles'}.`);
 let positions=moved,rest=shift?surface.positions:null,indices=surface.indices,temperature=values;
 if(field.location!=='node'){
  const t=surface.triangles;positions=new Float32Array(9*t);rest=shift?new Float32Array(9*t):null;indices=new Uint32Array(3*t);temperature=new Float32Array(3*t);
  for(let k=0;k<t;k++)for(let j=0;j<3;j++){const i=surface.indices[3*k+j],o=3*(3*k+j);
   positions.set(moved.subarray(3*i,3*i+3),o);if(rest)rest.set(surface.positions.subarray(3*i,3*i+3),o);indices[3*k+j]=3*k+j;temperature[3*k+j]=values[k];}
 }
 return {unit,metres_per_unit:metres,origin_m:surface.origin_m,half_extent_m:surface.half_extent_m,faces:surface.faces,regions:surface.regions,
  counts:{vertices:positions.length/3,triangles:surface.triangles},positions:encode(positions),...(rest?{rest_positions:encode(rest)}:{}),
  indices:encode(indices),triangle_faces:encode(surface.owner),temperature:encode(temperature),
  temperature_min:{value:field.surface.min,unit:field.unit},temperature_max:{value:field.surface.max,unit:field.unit}};
}
/** The deformed shape's shift per surface node: the three displacement maps of a structure result, times a scale
 * that draws the largest displacement as 2 % of the body's diagonal. {scale, shift} or null without those maps. */
export function deformedShift(surface,fields){
 const parts=['x','y','z'].map(c=>fields.find(f=>f.name==='displacement'&&f.component!=='magnitude'&&String(f.component).replace(/^.*_/,'')===c)),size=fields.find(f=>f.name==='displacement'&&f.component==='magnitude');
 if(parts.some(f=>!f||!hasValues(f))||!size||!(size.volume.max.value>0))return null;
 const diagonal=2*Math.hypot(...surface.half_extent_m),scale=0.02*diagonal/size.volume.max.value,u=parts.map(f=>decode(f.values)),shift=new Float32Array(surface.positions.length);
 for(let i=0;i<surface.nodes;i++)for(let a=0;a<3;a++)shift[3*i+a]=scale*u[a][i];
 return {scale,shift};
}
export const scaleWords=scale=>`(drawn × ${shown(Number(scale.toPrecision(3)))})`;
