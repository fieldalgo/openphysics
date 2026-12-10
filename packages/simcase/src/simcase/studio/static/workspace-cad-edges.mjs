// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Edge picking in the 3D view (cad_document_v7.md sections 6 and 10). The display keeps, per drawn
// edge, both faces it bounds (`edge_faces`, two display face IDs per edge, the second 2^32 - 1 for an
// edge with one face) and the first segment of each edge (`edge_first`). An edge can be named only by
// its two faces' references: Studio offers no seam edge (one face on both sides), no edge of one face,
// and no edge with a face that has no reference, and says which face has none.

/** The display value for "no second face". */
export const NO_FACE=0xFFFFFFFF;

/**
 * The edges of a display. arrays: {edgeFaces (two face IDs per edge), edgeFirst (first segment per
 * edge), segments (the number of drawn segments)}; faces: the display's faces ({id, names}).
 * Each edge: {index, faces: [a, b|null], references: [ra|null, rb|null], first, end, pickable,
 * reason: null | 'seam' | 'unnamed' | 'group', unnamed: the face ID without a reference}.
 */
export function displayEdges({edgeFaces,edgeFirst,segments},faces){
 const name=new Map(faces.map(f=>[f.id,f.names?.length===1?f.names[0]:null])),out=[];
 for(let e=0;e<edgeFirst.length;e++){
  const a=edgeFaces[2*e],b=edgeFaces[2*e+1]===NO_FACE?null:edgeFaces[2*e+1];
  const first=edgeFirst[e],end=e+1<edgeFirst.length?edgeFirst[e+1]:segments;
  const references=[name.get(a)??null,b===null?null:name.get(b)??null];
  let reason=null,unnamed=null;
  if(b===null||a===b)reason='seam';
  else if(references[0]===null||references[1]===null){reason='unnamed';unnamed=references[0]===null?a:b;}
  // two faces of one face group (section 5) carry one reference: no pair of distinct references names
  // the edge between them
  else if(references[0]===references[1])reason='group';
  out.push({index:e,faces:[a,b],references,first,end,pickable:reason===null,reason,unnamed});
 }
 return out;
}

/** The squared distance from point p to the segment a-b, in screen pixels. */
function segmentDistance2([px,py],[ax,ay],[bx,by]){
 const dx=bx-ax,dy=by-ay,l2=dx*dx+dy*dy,t=l2>0?Math.max(0,Math.min(1,((px-ax)*dx+(py-ay)*dy)/l2)):0;
 const x=ax+t*dx-px,y=ay+t*dy-py;return x*x+y*y;
}

/**
 * The edge nearest to a screen point, within `pixels`, or null. positions: the segment end points
 * (6 numbers per segment); project(x, y, z) gives screen [x, y] or null when the point is not drawn
 * (clipped or hidden). Ties go to the lower edge index, so a pick is stable.
 */
export function nearestEdge(edges,positions,project,point,pixels=6){
 let best=null,bestD=pixels*pixels;
 for(const e of edges)for(let s=e.first;s<e.end;s++){
  const a=project(positions[6*s],positions[6*s+1],positions[6*s+2]),b=project(positions[6*s+3],positions[6*s+4],positions[6*s+5]);
  if(!a||!b)continue;
  const d=segmentDistance2(point,a,b);
  if(d<bestD){bestD=d;best=e;}
 }
 return best;
}

/** Why an edge cannot be picked, {en, ko}, or null when it can. */
export function edgeRefusal(edge){
 if(!edge||edge.pickable)return null;
 if(edge.reason==='seam')return {en:'This is the seam of one closed face (a full cylinder or cone): it bounds the same face on both sides, so no pair of faces names it, and it cannot be rounded or bevelled.',
  ko:'이 모서리는 닫힌 한 면(완전한 원기둥·원뿔)의 이음선입니다. 양쪽이 같은 면이라 두 면으로 이름할 수 없어 필렛이나 모따기를 할 수 없습니다.'};
 if(edge.reason==='group')return {en:`Both sides of this edge belong to ${edge.references[0]}, one face of the file split into pieces, so no pair of faces names it.`,
  ko:`이 모서리의 양쪽이 모두 ${edge.references[0]}입니다. 파일의 한 면이 여러 조각으로 나뉜 것이라 두 면으로 이름할 수 없습니다.`};
 return {en:`Face ${edge.unnamed} on one side of this edge has no reference (it was split or merged by a later feature), so the edge cannot be named. Pick an edge between two named faces.`,
  ko:`이 모서리 한쪽의 면 ${edge.unnamed}에 참조가 없어(뒤의 형상이 나누거나 합침) 모서리를 이름할 수 없습니다. 이름이 있는 두 면 사이의 모서리를 고르세요.`};
}

/**
 * Toggle a picked edge in a selection of edge entries' face pairs ([[ra, rb], ...]): the same pair
 * in either order counts as the same edge. Returns the new selection.
 */
export function toggleEdge(selection,edge){
 const [ra,rb]=edge.references,same=p=>(p[0]===ra&&p[1]===rb)||(p[0]===rb&&p[1]===ra);
 return selection.some(same)?selection.filter(p=>!same(p)):[...selection,[ra,rb]];
}

/** The display edges whose two faces are the given references (either order): one entry may name a
 * chain of several drawn edges (section 6). */
export function edgesOfPair(edges,[ra,rb]){
 return edges.filter(e=>(e.references[0]===ra&&e.references[1]===rb)||(e.references[0]===rb&&e.references[1]===ra));
}

// ---- the section that adds fillets, chamfers and face edits ---------------------------------------
// Fillet and chamfer take edges picked in the 3D view (Pick edges, then click near an edge; a click
// on a picked edge drops it); offset and delete take the faces selected in the face list or the view.
// Each Add is one feature through track A's addFeature, which writes the edge entries in order and
// gives them their IDs (cad_document_v7.md sections 6 and 7).

const EDGE_KINDS=Object.freeze({fillet:['Fillet (round edges)','필렛(모서리 둥글리기)'],chamfer:['Chamfer (bevel edges)','모따기(모서리 깎기)'],
 offset_faces:['Offset faces','면 오프셋'],delete_faces:['Delete faces','면 삭제']});
/** The body a reference is on: its first part. */
export const bodyOfReference=ref=>typeof ref==='string'?ref.split('/')[0]:null;

/** The spec of a new feature from the section's state, or throws {code, params} words can use. */
export function edgeFeatureSpec(kind,{size,pairs=[],faces=[]}){
 const refs=kind==='fillet'||kind==='chamfer'?pairs.flat():faces;
 if(!refs.length)throw Object.assign(new Error('nothing picked'),{studio:kind==='fillet'||kind==='chamfer'?'no_edges':'no_faces'});
 const bodies=[...new Set(refs.map(bodyOfReference))];
 if(bodies.length>1)throw Object.assign(new Error('several bodies'),{studio:'bodies',bodies});
 const body=bodies[0];
 if(kind==='fillet')return {op:'fillet',body,radius:size,edges:pairs.map(p=>({faces:[...p]}))};
 if(kind==='chamfer')return {op:'chamfer',body,distance:size,edges:pairs.map(p=>({faces:[...p]}))};
 if(kind==='offset_faces')return {op:'offset_faces',body,distance:size,faces:[...faces]};
 return {op:'delete_faces',body,faces:[...faces]};
}
const STUDIO_WORDS={
 no_edges:()=>({en:'Pick at least one edge in the 3D view first.',ko:'먼저 3D 보기에서 모서리를 하나 이상 고르세요.'}),
 no_faces:()=>({en:'Select at least one face in the face list or the 3D view first.',ko:'먼저 면 목록이나 3D 보기에서 면을 하나 이상 고르세요.'}),
 bodies:e=>({en:`The picks are on several bodies (${e.bodies.join(', ')}); one feature changes one body.`,ko:`고른 것이 여러 바디(${e.bodies.join(', ')})에 있습니다. 형상 하나는 바디 하나만 바꿉니다.`}),
};

/**
 * Mount the section in host. viewer: the 3D view (its display arrays, projectPoint, edgePick and
 * highlightEdges); state: kept across renders ({kind, picking, pairs}); selection: the face list's
 * ({faces}); run(make, label): the panel's edit path; label(op): the history label; say({en, ko}).
 */
export function mountEdgeEditor(host,doc,viewer,state,{word,run,ops,selection,label,say,refusal}){
 state.kind??='fillet';state.pairs??=[];state.picking??=false;
 const el=(tag,props={},...children)=>{const n=document.createElement(tag);for(const [k,v] of Object.entries(props)){if(k==='dataset')Object.assign(n.dataset,v);else if(k in n)n[k]=v;else n.setAttribute(k,v);}n.append(...children);return n;};
 const box=el('section',{id:'cad-edge-editor',className:'cad-edge-editor'},el('h3',{},word('Rounds, bevels and face edits','필렛, 모따기, 면 편집')));
 const note=el('p',{role:'status',id:'cad-edge-note'});
 const arrays=viewer?.edgeFirst?{edgeFaces:viewer.edgeFaces,edgeFirst:viewer.edgeFirst,segments:viewer.edgePositions.length/6}:null;
 const edges=arrays?displayEdges(arrays,viewer.view.faces):[];
 const kind=el('select',{id:'cad-edge-kind','aria-label':word('Feature','형상')});
 for(const [k,[en,ko]] of Object.entries(EDGE_KINDS))kind.add(new Option(word(en,ko),k));
 kind.value=state.kind;
 const u=doc.unit,size=el('input',{type:'number',step:'any',id:'cad-edge-size'});
 const sizeLabel=el('label',{},'',size);
 const pick=el('button',{type:'button',id:'cad-edge-pick'});
 const picked=el('ul',{id:'cad-edge-picked','aria-label':word('Picked edges','고른 모서리')});
 const faces=el('p',{id:'cad-edge-faces'});
 const add=el('button',{type:'button',id:'cad-edge-add'},word('Add','추가'));
 const showPicked=()=>viewer?.highlightEdges?.(state.pairs.flatMap(p=>edgesOfPair(edges,p)));
 const draw=()=>{
  const k=kind.value,onEdges=k==='fillet'||k==='chamfer';
  sizeLabel.hidden=k==='delete_faces';
  sizeLabel.firstChild.textContent=k==='fillet'?word(`Radius (${u}) `,`반지름 (${u}) `):k==='offset_faces'?word(`Distance (${u}, negative moves inward) `,`거리 (${u}, 음수는 안쪽으로) `):word(`Distance (${u}) `,`거리 (${u}) `);
  pick.hidden=!onEdges;picked.hidden=!onEdges;faces.hidden=onEdges;
  pick.textContent=state.picking?word('Picking edges… (Esc or click here to stop)','모서리 고르는 중… (Esc나 여기를 눌러 끝내기)'):word('Pick edges','모서리 고르기');
  pick.setAttribute('aria-pressed',String(state.picking));
  picked.replaceChildren(...state.pairs.map((p,i)=>{const drop=el('button',{type:'button','aria-label':word(`Drop edge ${i+1}`,`모서리 ${i+1} 빼기`)},word('Drop','빼기'));
   drop.onclick=()=>{state.pairs=state.pairs.filter((_,j)=>j!==i);draw();showPicked();};
   return el('li',{dataset:{pair:p.join('|')}},el('span',{translate:false},p.join(' ∩ ')),' ',drop);}));
  const n=(selection.faces??[]).length;
  faces.textContent=word(`Selected faces: ${n}`,`고른 면: ${n}개`);
 };
 kind.onchange=()=>{state.kind=kind.value;if(kind.value!=='fillet'&&kind.value!=='chamfer')stopPicking();draw();};
 const stopPicking=()=>{state.picking=false;if(viewer)viewer.edgePick=null;};
 const startPicking=()=>{
  if(!arrays){say({en:'This model\'s display has no edge pairs (an older worker), so edges cannot be picked.',ko:'이 모델의 표시에는 모서리의 면 쌍이 없어(이전 작업기) 모서리를 고를 수 없습니다.'});return;}
  state.picking=true;
  viewer.edgePick=(px,py)=>{
   const shown=viewer.shownFaces(),visible=edges.filter(e=>shown.has(e.faces[0])||(e.faces[1]!==null&&shown.has(e.faces[1])));
   const hit=nearestEdge(visible,viewer.edgePositions,(x,y,z)=>viewer.projectPoint(x,y,z),[px,py]);
   if(!hit){cadTextOf(note,{en:'No edge near that point. Click closer to an edge.',ko:'그 점 근처에 모서리가 없습니다. 모서리에 더 가깝게 누르세요.'});return;}
   const why=edgeRefusal(hit);if(why){cadTextOf(note,why);return;}
   state.pairs=toggleEdge(state.pairs,hit);note.textContent='';draw();showPicked();
  };
 };
 pick.onclick=()=>{if(state.picking)stopPicking();else startPicking();draw();};
 if(state.picking){if(arrays)startPicking();else state.picking=false;}
 add.onclick=()=>{
  let spec;
  try{spec=edgeFeatureSpec(kind.value,{size:size.valueAsNumber,pairs:state.pairs,faces:selection.faces??[]});}
  catch(e){const w=STUDIO_WORDS[e.studio]?.(e);if(w)cadTextOf(note,w);return;}
  if(kind.value!=='delete_faces'&&!Number.isFinite(spec.radius??spec.distance)){cadTextOf(note,{en:'Enter a size first.',ko:'먼저 크기를 입력하세요.'});return;}
  const done=run(()=>ops.addFeature(doc,spec),label(spec.op));
  if(done!==false&&(kind.value==='fillet'||kind.value==='chamfer')){state.pairs=[];stopPicking();}
 };
 box.append(el('p',{},kind,' ',sizeLabel),pick,picked,faces,add,note);
 draw();showPicked();
 if(!ops)for(const c of box.querySelectorAll('button,input,select'))c.disabled=true;
 host.append(box);
 return box;
}
const cadTextOf=(element,t)=>{element.textContent=t.en;element.setAttribute('data-cad-ko',t.ko);};
