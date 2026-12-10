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
 * reason: null | 'seam' | 'one_face' | 'unnamed', unnamed: the face ID without a reference}.
 */
export function displayEdges({edgeFaces,edgeFirst,segments},faces){
 const name=new Map(faces.map(f=>[f.id,f.names?.length===1?f.names[0]:null])),out=[];
 for(let e=0;e<edgeFirst.length;e++){
  const a=edgeFaces[2*e],b=edgeFaces[2*e+1]===NO_FACE?null:edgeFaces[2*e+1];
  const first=edgeFirst[e],end=e+1<edgeFirst.length?edgeFirst[e+1]:segments;
  const references=[name.get(a)??null,b===null?null:name.get(b)??null];
  let reason=null,unnamed=null;
  if(b===null)reason='one_face';
  else if(a===b)reason='seam';
  else if(references[0]===null||references[1]===null){reason='unnamed';unnamed=references[0]===null?a:b;}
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
 if(edge.reason==='one_face')return {en:'This edge bounds only one face, so no pair of faces names it.',ko:'이 모서리는 면 하나에만 닿아 두 면으로 이름할 수 없습니다.'};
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
