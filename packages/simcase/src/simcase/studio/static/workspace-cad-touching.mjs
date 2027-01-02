// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// What Results says of a current that passes where two conductors touch only along an edge or at a point
// (cad_document_v17.md section 13). Not the state `contact` of a touching pair, which the pair's own words name.
/**
 * A record's `contacts_without_area` (version 17 section 13) as Results says it, {en, ko}, or null for a run without it: the
 * bodies, the place and what to do. `name(body)` gives a body's shown name. A sweep's points keep only the summary's share, so a
 * sweep says at how many of its values there is one.
 */
export function contactAreaText(record,name=b=>b){
 const points=Array.isArray(record?.values?.points)?record.values.points:null;
 if(points){
  const at=points.filter(p=>(p.summary??[]).some(([n])=>n==='contact_without_area_share')).length;
  return at?{en:`At ${at} of the ${points.length} values two conductors touch only along an edge or at a point, and a current passes there. They have no area in common, so the currents and the heat of these points change with the mesh: do not use them. Run such a point to see where it is.`,
   ko:`값 ${points.length}개 가운데 ${at}개에서 두 도체가 변이나 점으로만 닿아 있고 거기로 전류가 지나갑니다. 거기에는 함께 나누는 넓이가 없어 이 점들의 전류와 열은 메시에 따라 달라지므로 쓰지 마세요. 그 점을 실행하면 어디인지 보입니다.`}:null;
 }
 const c=record?.contacts_without_area;if(!c)return null;
 const [a,b]=c.bodies.map(name),at=`(${c.at_mm.map(x=>String(Number(x.toPrecision(4))+0)).join(', ')}) mm`;
 return {en:`${b===undefined?`${a} touches an electrode, or another part of itself,`:`${a} and ${b} touch`} only along an edge or at a point, near ${at}, and a current passes there. They have no area in common, so the currents and the heat of this run change with the mesh: do not use them. ${b===undefined?`Give the electrode a face of ${a} there, or keep the two apart,`:'Let the two touch over a face and bond them there, or leave a gap between them,'} and run again.`,
  ko:`${b===undefined?`${a}이(가) 전극이나 자신의 다른 부분과`:`${a}, ${b}이(가)`} ${at} 근처에서 변이나 점으로만 닿아 있고 거기로 전류가 지나갑니다. 거기에는 함께 나누는 넓이가 없어 이 실행의 전류와 열은 메시에 따라 달라지므로 쓰지 마세요. ${b===undefined?`전극이 거기서 ${a}의 면을 갖게 하거나 둘 사이를 떼고`:'둘이 면으로 닿아 접합되게 하거나 사이를 떼고'} 다시 실행하세요.`};
}
