// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Structure and Natural frequencies on hexahedra (mesh.element_type "hexahedron" with physics.<name>.element_order):
// Mesh 1's choice of elements, the two run records, and the words that count a mesh's cells. A record on hexahedra has a
// format of its own, so a Studio before this one refuses it by name; here it is drawn and compared as its tetrahedral
// sibling (recordKind). Pure functions; the view mounts them.
export const HEX_ELASTIC_RECORD='mechanics-elasticity3d-hexahedra-run-v1';
export const HEX_MODES_RECORD='mechanics-modes3d-hexahedra-run-v1';
const SIBLING=Object.freeze({[HEX_ELASTIC_RECORD]:'mechanics-elasticity3d-run-v1',[HEX_MODES_RECORD]:'mechanics-modes3d-run-v1'});
/** The record format whose pages, fields and rows a record takes: its own, or its tetrahedral sibling's. */
export const recordKind=result=>Object.hasOwn(SIBLING,result??'')?SIBLING[result]:result;

const ELASTIC='mechanics.elasticity3d',KINDS=new Set([ELASTIC,'mechanics.modes3d']);
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const entry=doc=>{const list=Object.entries(isObject(doc?.physics)?doc.physics:{});return list.length===1&&isObject(list[0][1])?list[0]:null;};
export const STRINGS=Object.freeze({
 en:Object.freeze({label:'Element type',tetrahedron:'Tetrahedra, 4 nodes',hexahedron_1:'Hexahedra, 8 nodes',hexahedron_2:'Hexahedra, 27 nodes',
  hexahedron_other:'Hexahedra',
  note:'Hexahedra bend correctly with one cell through a thin plate; tetrahedra of 4 nodes are far too stiff there. They need boxes, slab layers and rectangular extrudes only, and one element size.',
  use_tetrahedra:'Hexahedra do not take this model. To go on, choose Tetrahedra under Element type in Mesh 1.',
  started:'The mesh is of hexahedra, which bend correctly; Mesh 1 changes it.',left:'The mesh is of tetrahedra again.',many:'The mesh is of tetrahedra: the sides of each box would cut the whole model, into so many hexahedra that they are slow to solve or not solved. Boxes in line need fewer.',
  unfit:'The mesh is of tetrahedra now: hexahedra take boxes, layers and rectangular extrudes of one element size only.',
  failed:'The mesh is of tetrahedra: the grid of hexahedra could not be made for this model.',
  tetrahedra:'tetrahedra',hexahedra:'hexahedra of {nodes} nodes',Hexahedra:'Hexahedra',nodes_per_cell:'Nodes per hexahedron',
  aspect:'Longest side over shortest',mean:'Largest cell mean of the von Mises stress',
  corners:'Stress is the value at the corners of each hexahedron. Neighbouring cells are not averaged, so the colour can jump between them; the mean of a cell leaves out the bending inside it.'}),
 ko:Object.freeze({label:'요소 종류',tetrahedron:'사면체, 4절점',hexahedron_1:'육면체, 8절점',hexahedron_2:'육면체, 27절점',
  hexahedron_other:'육면체',
  note:'육면체는 얇은 판의 두께에 셀 하나로도 바르게 휩니다. 4절점 사면체는 거기서 지나치게 뻣뻣합니다. 상자, 전면 층, 사각 단면 extrude에만 쓸 수 있고 요소 크기는 하나입니다.',
  use_tetrahedra:'육면체로는 이 모델을 풀 수 없습니다. 메시 1의 요소 종류에서 사면체를 고르면 됩니다.',
  started:'메시는 바르게 휘는 육면체입니다. 메시 1에서 바꿀 수 있습니다.',left:'메시는 다시 사면체입니다.',many:'메시는 사면체입니다. 상자마다 옆면이 모델 전체를 가르므로 육면체가 너무 많아져, 풀이가 느리거나 풀리지 않습니다. 상자의 줄을 맞추면 줄어듭니다.',
  unfit:'이제 메시는 사면체입니다. 육면체는 요소 크기가 하나인 상자, 층, 사각 단면 extrude에만 쓸 수 있습니다.',
  failed:'메시는 사면체입니다. 이 모델에서는 육면체 격자를 만들 수 없었습니다.',
  tetrahedra:'사면체',hexahedra:'{nodes}절점 육면체',Hexahedra:'육면체',nodes_per_cell:'육면체의 절점 수',
  aspect:'가장 긴 변 / 짧은 변',mean:'셀 평균 von Mises 응력의 최댓값',
  corners:'응력은 육면체마다 꼭짓점의 값입니다. 이웃 셀과 평균하지 않아 셀 사이에서 색이 끊길 수 있습니다. 셀 평균에는 셀 안의 굽힘이 빠집니다.'}),
});
const W=STRINGS.en;

/** The element choice of a document: 'tetrahedron', 'hexahedron:1', 'hexahedron:2', or 'hexahedron:' with an order that is neither. */
export function elementChoice(doc){
 if(doc?.mesh?.element_type!=='hexahedron')return 'tetrahedron';
 const order=entry(doc)?.[1].element_order;
 return `hexahedron:${order===1||order===2?order:''}`;
}
/** Whether Mesh 1 shows the choice: a kind that takes hexahedra, or a document that already asks for them (so that it can go back). */
export const offersElements=doc=>KINDS.has(entry(doc)?.[1].type)||doc?.mesh?.element_type!==undefined;
/** The document with its elements chosen: one edit. Hexahedra write mesh.element_type and element_order; tetrahedra remove both. */
export function setElementChoice(doc,choice){
 const m=/^(tetrahedron|hexahedron:([12]))$/.exec(choice);
 if(!m)throw new Error('Choose tetrahedra, or hexahedra of 8 or 27 nodes.');
 const out=structuredClone(doc),found=entry(out);
 out.mesh=isObject(out.mesh)?out.mesh:{};
 if(m[2]){
  if(!KINDS.has(found?.[1].type))throw new Error('Hexahedra are for Structure and Natural frequencies.');
  out.mesh.element_type='hexahedron';found[1].element_order=Number(m[2]);
 }else{
  delete out.mesh.element_type;if(found&&KINDS.has(found[1].type))delete found[1].element_order;
 }
 return out;
}
/** element_order goes with the document from one of the two kinds to the other: ``to`` is the new physics entry. */
export function keepElementOrder(from,to){
 const order=entry(from)?.[1].element_order;
 if(from?.mesh?.element_type==='hexahedron'&&KINDS.has(to?.type)&&order!==undefined)to.element_order=order;
 return to;
}
/** Whether a refusal is of the hexahedra: the engine then names the document's key, and Messages adds where Studio changes it (use_tetrahedra). */
export const refusesHexahedra=(doc,...refusals)=>doc?.mesh?.element_type==='hexahedron'&&refusals.some(text=>/\bmesh\.element_type\b|\bhexahedra\b|\bdisplacement unknowns\b/.test(text??''));
/** Whether every face of the model is normal to x, y or z and one element size holds for all of it: slab layers, boxes, rectangular extrudes. */
function fitsGrid(doc){
 const parts=Object.values(isObject(doc.geometry?.components)?doc.geometry.components:{}),part=parts[0];
 return parts.length===1&&part?.dimension==='3d'&&Array.isArray(part.features)&&!doc.mesh?.controls&&!doc.results?.derived&&!doc.results?.mesh_check
  &&part.background?.element_size===undefined&&!Object.values(doc.materials??{}).some(m=>isObject(m)&&m.orthotropic!==undefined)
  &&part.features.every(f=>f.element_size===undefined&&(f.type==='box'||f.type==='layers'&&(f.layers??[]).every(l=>l.footprint===undefined)||
   f.type==='extrude'&&(f.profile?.type??f.profile_type)==='rect'));
}
/** The document and notice of a change of the physics with the elements that go with it. A model of slab layers and boxes starts Structure on hexahedra of 8 nodes: the
 * first model's four-node tetrahedra moved it 9 % too little, these 1 %. A document that already has a choice, or had one of the two kinds, keeps
 * its own. A kind that takes no hexahedra gives the choice back, as it would refuse it. */
export function startElements(before,edit){
 const from=entry(before)?.[1].type,to=entry(edit.doc)?.[1].type,hex=edit.doc.mesh?.element_type;
 if(edit.doc===before||KINDS.has(from)===KINDS.has(to))return edit;
 if(to===ELASTIC&&hex===undefined&&fitsGrid(edit.doc))return {...edit,doc:setElementChoice(edit.doc,'hexahedron:1')};
 if(!KINDS.has(to)&&hex==='hexahedron')return {...edit,doc:setElementChoice(edit.doc,'tetrahedron')};
 return edit;
}
/** More nodes than this, and hexahedra that Studio chose go back to tetrahedra. The sides of every box cut the whole model, so boxes that are not in
 * line multiply the cells. Measured on 8-node hexahedra, one thread (2026-12-24): 52 layouts up to 7,000 nodes take at most 7.7 s, 8,000 nodes 9 to
 * 13 s, 14,000 nodes 40 s, and from 23,000 on vias out of line are not solved at all, where tetrahedra take 3 to 16 s. */
export const MOST_STARTED_NODES=7000;
/** Whether the check's answer for the mesh (its exact count, or a refusal of the count) says that Studio's hexahedra are too many. */
export const tooManyHexahedra=mesh=>mesh?.ok===false?['E-MESH-ESTIMATE','E-MESH-COUNT'].includes(mesh.code):mesh?.estimate?.hexahedra!==undefined&&mesh.estimate.nodes>MOST_STARTED_NODES;
/** Whether a check may have failed on the hexahedra themselves: refused at mesh.element_type, or no model at all. With Studio's own hexahedra the page
 * then asks for the same model on tetrahedra. A model that still lacks a support or a material is refused elsewhere, and keeps its hexahedra. */
export const hexahedraMayFail=reply=>!reply?.ok||reply.mesh?.ok===false&&reply.mesh.path==='mesh.element_type';
/**
 * An edit of a document whose hexahedra Studio chose (`mine`, kept with each Undo entry): {doc, said, mine}, `said` the key of the words
 * that Messages shows (started, left, unfit; many and failed come with the check), or null. When the grid no longer fits, a cylinder or a
 * local size, say, the document goes back to tetrahedra, because nobody asked for the hexahedra. A choice made in Mesh 1 is the user's, and stays.
 */
export function followElements(before,next,mine){
 const hex=next?.mesh?.element_type==='hexahedron',from=entry(before)?.[1].type,to=entry(next)?.[1].type;
 if(!hex)return {doc:next,said:before?.mesh?.element_type==='hexahedron'&&KINDS.has(from)&&!KINDS.has(to)?'left':null,mine:false};
 const started=before?.mesh?.element_type===undefined&&!KINDS.has(from)&&to===ELASTIC;           // startElements
 if(started)mine=true;
 else if(elementChoice(before)!==elementChoice(next))mine=false;
 if(!mine||fitsGrid(next))return {doc:next,said:started?'started':null,mine};
 return {doc:setElementChoice(next,'tetrahedron'),said:'unfit',mine:false};
}
/** Mesh 1's control, or '' (offersElements). */
export function elementsHtml(doc,esc){
 if(!offersElements(doc))return '';
 const now=elementChoice(doc),rows=[['tetrahedron',W.tetrahedron],['hexahedron:1',W.hexahedron_1],['hexahedron:2',W.hexahedron_2]];
 if(now==='hexahedron:')rows.push(['hexahedron:',W.hexahedron_other]);
 return `<label class="m3-field" for="m3-elements"><span id="m3-elements-label">${esc(W.label)}</span><select id="m3-elements" aria-labelledby="m3-elements-label" aria-describedby="m3-elements-note">`+
  rows.map(([v,t])=>`<option value="${esc(v)}"${v===now?' selected':''}${v==='hexahedron:'?' disabled':''}>${esc(t)}</option>`).join('')+
  `</select><small class="m3-si" id="m3-elements-note">${esc(W.note)}</small></label>`;
}

/** The cells of a mesh or an estimate: how many, whatever they are. */
export const cellCount=mesh=>mesh?.hexahedra??mesh?.tetrahedra;
export const isHexMesh=mesh=>mesh?.hexahedra!==undefined;
/** "tetrahedra", or "hexahedra of 27 nodes". */
export const cellWords=mesh=>isHexMesh(mesh)?W.hexahedra.replace('{nodes}',String(mesh.nodes_per_cell)):W.tetrahedra;
const shown=n=>Number(n).toLocaleString('en-US');
/** "2,583 nodes, 200 hexahedra of 27 nodes (hexahedra)": a run's mesh in its page. */
export const meshText=mesh=>`${shown(mesh.nodes)} nodes, ${shown(cellCount(mesh))} ${cellWords(mesh)} (${mesh.route})`;
/** The statistics rows of a mesh answer on hexahedra; null for tetrahedra (model3d-mesh-model.mjs has theirs). */
export function cellRows(stats){
 if(!isHexMesh(stats))return null;
 return [['Nodes',shown(stats.nodes)],[W.Hexahedra,shown(stats.hexahedra)],[W.nodes_per_cell,String(stats.nodes_per_cell)],['Regions',String(stats.regions)],
  [W.aspect,String(Number(stats.longest_over_shortest.toPrecision(3)))],['Surface triangles',shown(stats.surface_triangles)]];
}
/** The rows of the largest cell means, beside the largest corner values, and the note that says what is drawn. */
export const meanStressRows=values=>Object.entries(values?.maximum_cell_mean_von_mises_stress_by_region||{})
 .map(([region,v])=>[`${W.mean}, ${region}`,`${Number(Number(v.value).toPrecision(4))} Pa`]);
export const stressNote=record=>record?.result===HEX_ELASTIC_RECORD?W.corners:'';
