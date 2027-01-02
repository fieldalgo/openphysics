// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Second-order elements in structural studies (cad_document_v16.md section 15, draft): what the study editor says
// about a study at element_order 2 before it runs (its cost on the current mesh, its curved faces that carry
// conditions), what the structural results say of the stresses they list (element means, at either order) and of
// the mesh a run solved on (ten-node tetrahedra).

/** The two orders the study editor offers, {value: [en, ko]}. */
export const ORDER_WORDS=Object.freeze({1:['First order (4-node tetrahedra)','1차 (4절점 사면체)'],2:['Second order (10-node tetrahedra)','2차 (10절점 사면체)']});

/** The engine's factored bound at order 2 (section 15.4): a direct factorization up to this many unknowns, the
 * iteration alone above it. */
export const DIRECT_LIMIT=76000;
/** A measured second-order solve (a box, the direct factorization): its unknowns, seconds and memory. */
export const MEASURED={unknowns:70000,seconds:283,gib:4.8};

/**
 * The unknowns of a study's solves on a mesh of `stats` {nodes, tetrahedra, triangles?}, at first and second
 * order: a displacement has three per node, a temperature one. At order 2 every edge gains a node. A tetrahedral
 * mesh of one solid with V vertices, T tetrahedra and B boundary triangles has V + T + B/2 − 1 edges (Euler's
 * relation, each inner face shared by two tetrahedra): exact for one body, an estimate for several (their
 * interfaces), so `about` is true. Without B, V + T edges. null without a mesh.
 */
export function orderUnknowns(stats,kind){
 const v=stats?.nodes,t=stats?.tetrahedra,b=stats?.triangles;
 if(!Number.isSafeInteger(v)||v<=0||!Number.isSafeInteger(t)||t<=0)return null;
 const edges=v+t+(Number.isSafeInteger(b)&&b>0?b/2-1:0);
 const quadratic=v+edges;
 return {first:3*v,second:3*quadratic,heat:kind==='thermo_structural'?{first:v,second:quadratic}:null,about:true};
}

const n=(x,lang)=>Math.round(x).toLocaleString(lang==='ko'?'ko-KR':'en-US');
const CURVED_SHOWN=5;

/** The faces that carry a condition (any kind) and lie on a curved surface in the model reply, in document order. */
export function curvedConditionFaces(doc,reply){
 const surface=new Map();
 for(const b of reply?.bodies??[])for(const f of b.face_table??[])if(typeof f.reference==='string')surface.set(f.reference,f.surface);
 const out=[];
 for(const c of doc?.conditions??[])for(const f of c.faces??[]){
  const s=surface.get(f);
  if(s&&s!=='plane'&&!out.includes(f))out.push(f);
 }
 return out;
}

/**
 * What the editor says of a study at element_order 2, [{en, ko}]: its cost on the current mesh (or that the mesh
 * gives it), and its curved faces that carry conditions. Nothing at order 1.
 */
/**
 * Bending at first order (measurements on public parts, whose numbers are in the guide with their parts and
 * conditions, not on the screen): the deflection can come out much too small. One line beside the Element order of a
 * first-order structural or thermo-structural study; the default order does not change.
 */
export const BENDING_NOTE=Object.freeze({key:'bending',en:'First-order elements can give much too small a bending deflection. Second order is recommended where the part bends.',
 ko:'1차 요소는 굽힘 처짐을 크게 작게 낼 수 있습니다. 부품이 굽는 경우 2차를 권합니다.'});
/** The same for a modes study (cad_document_v17.md section 3): too stiff in bending, its frequencies come out too high. */
export const MODES_BENDING_NOTE=Object.freeze({key:'bending',en:'First-order elements are much too stiff in bending, so the frequencies of bending modes come out too high. Second order is recommended.',
 ko:'1차 요소는 굽힘에서 크게 뻣뻣하므로, 굽힘 모드의 진동수가 높게 나옵니다. 2차를 권합니다.'});
/** A modes study at second order (version 17 section 3): its edges stay straight, so a round face is the mesh's polygon. */
export const MODES_STRAIGHT_NOTE=Object.freeze({key:'straight',en:'At second order the edges of a modes study stay straight: a round face is the mesh\'s polygonal face, so a round part\'s frequencies carry the error of that shape. A smaller curve tolerance or mesh size there reduces it.',
 ko:'고유 진동수 스터디는 2차에서도 모서리가 곧습니다. 둥근 면은 메시의 다각형 면이므로, 둥근 부품의 진동수에는 그 모양의 오차가 들어갑니다. 그곳의 곡선 허용 오차나 메시 크기를 줄이면 작아집니다.'});
/** A buckling study at first order (version 17 section 17.4): refused before meshing (buckling_order), in the refusal's
 * words, since first-order elements put the buckling loads too high, on the unsafe side. */
export const BUCKLING_BENDING_NOTE=Object.freeze({key:'bending',warn:true,en:'Buckling is solved with second-order elements only: first-order elements are far too stiff in bending, so their buckling loads are too high, by 4 % to more than four times on slender and thin parts. Set the element order to 2; the run is refused at first order.',
 ko:'좌굴은 2차 요소로만 풉니다. 1차 요소는 굽힘에서 크게 뻣뻣하므로 좌굴 하중이 높게 나오며, 가늘고 얇은 부품에서는 4 %에서 네 배 넘게까지 높습니다. 요소 차수를 2로 하세요. 1차에서는 실행이 거부됩니다.'});
/** A buckling study at second order (version 17 section 17.4): straight edges, so a round part's factor is a little low, and a
 * curved structural study of the same part has a different section. */
export const BUCKLING_STRAIGHT_NOTE=Object.freeze({key:'straight',en:'At second order the edges of a buckling study stay straight: a round face is the mesh\'s polygon, whose section is a little smaller than the circle\'s, so a round part\'s factor comes out a little low (0.8 % on a thin tube at the usual sizes). A structural study of the same part with curved edges has the round section, so the two compare slightly different parts.',
 ko:'좌굴 스터디는 2차에서도 모서리가 곧습니다. 둥근 면은 메시의 다각형이고 그 단면은 원보다 조금 작으므로, 둥근 부품의 배수는 조금 낮게 나옵니다(보통 크기에서 얇은 관은 0.8 %). 같은 부품을 모서리를 휜 구조 스터디로 풀면 둥근 단면이므로, 둘은 조금 다른 부품을 비교하게 됩니다.'});
/** The study option of version 16 section 17.1: `element_shape` "curved", beside an element_order of 2. */
export const SHAPE_WORDS=Object.freeze(['Curve the edges along round faces','둥근 면을 따라 모서리 휘기']);
/**
 * What the editor says of a study with curved edges (section 17; the measurements on public parts are in the guide with
 * their parts, not on the screen, and are not ranges for other parts): where they help, the curve tolerance they need,
 * their cost on the parts measured, and that a face can keep straight edges.
 */
export const SHAPE_NOTE=Object.freeze({key:'shape',
 en:'The middle node of each edge of a round face goes on the CAD surface, so that a circle is no longer a polygon. This helps where a round face carries the load, the heat or the support, where the part itself is round and bends, or for the stress at a hole or a fillet; on flat stacks with small round joints the mesh size is the larger error. Give the mesh a curve tolerance that cuts a circle into 12 pieces: with the default, often 8, the stress at a hole stays about 8 % low, curved or not. On the parts measured in the guide a solve took 0.8 to 1.6 times as long as with straight edges. Where the mesh is too coarse for a face to bend, that face keeps straight edges and the results list it.',
 ko:'둥근 면의 모든 모서리 가운데 절점을 CAD 곡면 위에 놓아, 원이 더 이상 다각형이 아닙니다. 둥근 면이 하중·열·지지를 받는 경우, 부품 자체가 둥글고 굽는 경우, 구멍이나 필렛의 응력을 볼 때 도움이 됩니다. 작은 둥근 접합부가 있는 평평한 적층에서는 메시 크기가 더 큰 오차입니다. 메시의 곡선 허용 오차를 원이 12조각이 되게 주세요. 기본값(흔히 8조각)에서는 휘든 곧든 구멍의 응력이 약 8 % 낮게 남습니다. 안내서에서 잰 부품들에서 풀이 시간은 곧은 모서리의 0.8~1.6배였습니다. 메시가 너무 거칠어 면이 휠 수 없으면 그 면은 곧은 모서리로 남고 결과에 나열됩니다.'});
/** Beside the note on curved faces with conditions, when the study could curve its edges and does not. */
export const SHAPE_OFFER=Object.freeze({key:'shape-offer',
 en:'Or choose Curve the edges along round faces, which puts the middle nodes of their edges on the surface.',
 ko:'또는 «둥근 면을 따라 모서리 휘기»를 고르면 그 면의 모서리 가운데 절점이 곡면 위에 놓입니다.'});
/**
 * `shaped` (default false): the document takes `element_shape` (version 16 section 17.1), so a study with straight
 * edges and curved faces with conditions is offered the option.
 */
export function orderNotes(doc,study,reply,stats,shaped=false){
 if(study?.element_order!==2)return study?.kind==='modes'?[{...MODES_BENDING_NOTE}]:study?.kind==='buckling'?[{...BUCKLING_BENDING_NOTE}]:['structural','thermo_structural'].includes(study?.kind)?[{...BENDING_NOTE}]:[];
 const out=[];
 const u=orderUnknowns(stats,study.kind);
 const measured={en:` The direct solver's time and memory grow much faster than the count: a solve of about ${n(MEASURED.unknowns,'en')} second-order unknowns took ${MEASURED.seconds} s and ${MEASURED.gib} GB. Above ${n(DIRECT_LIMIT,'en')} unknowns only the iterative solver runs, and it can fail to converge.`,
  ko:` 직접 솔버의 시간과 메모리는 개수보다 훨씬 빨리 늘어납니다. 2차 미지수 약 ${n(MEASURED.unknowns,'ko')}개의 풀이에 ${MEASURED.seconds} s, ${MEASURED.gib} GB가 들었습니다. 미지수가 ${n(DIRECT_LIMIT,'ko')}개를 넘으면 반복 솔버만 쓰며, 수렴하지 못할 수 있습니다.`};
 if(u){
  const over=u.second>DIRECT_LIMIT;
  const heat=u.heat?{en:`, and the heat solve about ${n(u.heat.second,'en')} instead of ${n(u.heat.first,'en')}`,ko:`, 열해석은 ${n(u.heat.first,'ko')}개 대신 약 ${n(u.heat.second,'ko')}개`}:{en:'',ko:''};
  out.push({key:over?'cost-over':'cost',en:`At second order each tetrahedron gains a node at the middle of each edge: on the current mesh about ${n(u.second,'en')} unknowns instead of ${n(u.first,'en')}${heat.en}.${measured.en}`,
   ko:`2차에서는 사면체의 모든 모서리 가운데에 절점이 더해집니다. 지금 메시에서 미지수는 ${n(u.first,'ko')}개 대신 약 ${n(u.second,'ko')}개입니다${heat.ko}.${measured.ko}`});
 }else out.push({key:'cost-mesh',en:`At second order each tetrahedron gains a node at the middle of each edge, about seven to eight times the unknowns of first order on the same mesh. Generate the mesh to see the count.${measured.en}`,
  ko:`2차에서는 사면체의 모든 모서리 가운데에 절점이 더해져, 같은 메시에서 1차의 약 7~8배의 미지수가 됩니다. 메시를 만들면 개수를 보입니다.${measured.ko}`});
 // version 17: a modes study has no curved edges and no stress to read; its round faces stay polygons
 if(study.kind==='modes'){out.push({...MODES_STRAIGHT_NOTE});return out;}
 // version 17 section 17.4: nor a buckling study
 if(study.kind==='buckling'){out.push({...BUCKLING_STRAIGHT_NOTE});return out;}
 const curved=study.element_shape==='curved'?[]:curvedConditionFaces(doc,reply);
 if(study.element_shape==='curved')out.push({...SHAPE_NOTE});
 if(curved.length){
  const listed=curved.slice(0,CURVED_SHOWN).join(', ')+(curved.length>CURVED_SHOWN?` (+${curved.length-CURVED_SHOWN})`:'');
  out.push({key:'curved',faces:curved,en:`Curved faces carry conditions (${listed}). At second order the elements' faces stay flat, as at first order, so near these faces the stress converges no faster than the mesh follows the surface: refine the mesh there rather than rely on the order.`,
   ko:`곡면에 조건이 있습니다(${listed}). 2차에서도 요소의 면은 1차처럼 평평하므로, 이 면 가까이의 응력은 메시가 곡면을 따르는 것보다 빨리 수렴하지 않습니다. 차수에 기대기보다 그곳의 메시를 촘촘하게 하세요.`});
  if(shaped)out.push({...SHAPE_OFFER});
 }
 return out;
}

/** What the structural results say of the stresses they list (section 15.5, at either order). */
export const ELEMENT_MEANS={en:'Stresses are each tetrahedron\'s mean, and the largest listed is the largest mean: not a peak at a point or a node. At a stress concentration a tool that extrapolates the stress to the nodes reports more.',
 ko:'응력은 사면체마다의 평균이며, 표의 최댓값은 가장 큰 평균입니다. 한 점이나 절점의 최댓값이 아닙니다. 응력 집중부에서는 응력을 절점으로 외삽하는 도구가 더 큰 값을 보입니다.'};

/** What the structural results of a run on curved edges say of their two stresses (version 16 section 17.4). */
export const NODAL_MEANS={en:'The element mean is each tetrahedron\'s average; the value read at the nodes averages, at each node, the stress of the body\'s elements that meet there, and is the one to compare with a peak stress. The colours on the surface still come from the element means, so their largest value is the mean\'s, lower than the nodal one.',
 ko:'요소 평균은 사면체마다의 평균이고, 절점에서 읽은 값은 각 절점에서 그 바디의 요소들의 응력을 평균한 것으로, 최대 응력과 견줄 값입니다. 표면의 색은 여전히 요소 평균에서 나오므로 색의 최댓값은 평균의 값이며 절점 값보다 낮습니다.'};

/** How far the listed stress may be from a peak, measured on one stepped bar with fillets of 1 to 10 mm (the guide,
 * workspace.md, "Second-order elements with curved edges"); not a range for other parts. */
export const FIRST_ORDER_PEAK={en:'To read a peak stress, use second order with curved edges. Measured on one test part, a stepped bar with fillets of 1 to 10 mm: in its fillets first-order elements gave 9 to 32 % less than a fine reference solve at the default curve tolerance.',
 ko:'최대 응력은 휘어진 2차 요소로 보세요. 시험 부품 하나(필렛 1~10 mm의 계단형 막대)에서 잰 값으로, 그 필렛에서 1차 요소의 값은 기본 곡선 허용오차에서 정밀한 기준 해보다 9~32 % 낮았습니다.'};
export const CURVED_PEAK={en:'For a peak stress in a fillet, set Curve tolerance (mm, optional) to at most 0.012 times the fillet\'s radius: 0.012 mm for a radius of 1 mm. That cuts its quarter turn into 6 pieces or more. On a part with many small fillets this tolerance for the whole model can be refused (too many elements, or a face that cannot be cut so finely): then use it on a model cut down to the region of interest, or accept fewer pieces. Measured on one test part, a stepped bar with fillets of 1 to 10 mm: in its fillets the nodal value was within 2 % of a fine reference solve with 6 pieces or more, and 2 to 31 % low with 2.',
 ko:'필렛의 최대 응력은 곡선 허용오차 (mm, 선택)를 필렛 반지름의 0.012배 이하로 넣어 읽으세요. 반지름 1 mm이면 0.012 mm입니다. 그러면 90도가 6조각 이상으로 나뉩니다. 작은 필렛이 많은 부품에서는 모델 전체에 이 허용오차를 주면 거부될 수 있습니다(요소가 너무 많거나, 그렇게 잘게 나눌 수 없는 면이 있음). 그때는 관심 영역만 남긴 모델에 쓰거나, 더 적은 조각을 받아들이세요. 시험 부품 하나(필렛 1~10 mm의 계단형 막대)에서 잰 값으로, 그 필렛에서 절점 값은 6조각 이상이면 정밀한 기준 해와 2 % 안이었고, 2조각이면 2~31 % 낮았습니다.'};
/** What the structural results say of their stresses, {en, ko}; `nodal`: the record lists the value read at the nodes too
 * (curved edges). A second-order run with straight edges was not measured, so it is told no figure. */
/** Batch 14: what the results of a "nodal_average" record say of their stresses: the colours are read at the nodes. */
export const NODAL_AVERAGE={en:'The colours are the stress read at the nodes: at each vertex, the average of the stress of its own body\'s elements there, so two bodies are never averaged together. The colour bar ends at the largest and smallest values read at the nodes in the table. The element mean beside them is each tetrahedron\'s average.',
 ko:'색은 절점에서 읽은 응력입니다. 각 꼭짓점에서 그 바디의 요소들의 응력을 평균한 값이라 두 바디가 함께 평균되지 않습니다. 색 막대는 표에서 절점에서 읽은 최댓값과 최솟값에서 끝납니다. 옆의 요소 평균은 사면체마다의 평균입니다.'};

/** Whether a structural record's stresses are read at the nodes (batch 14): its surface says "nodal_average", or, without
 * its maps, its bodies list the principal stresses read there. */
export function readsAtNodes(record){
 if(record?.surface?.stress_reading==='nodal_average')return true;
 const v=record?.values?.structure??record?.values;
 return Object.values(v?.bodies??{}).some(b=>Number.isFinite(b?.min_principal_nodal_pa));
}

export function stressReadingText(record,nodal){
 if(readsAtNodes(record)){const peak=record?.mesh?.moved?CURVED_PEAK:null;return peak?{en:`${NODAL_AVERAGE.en} ${peak.en}`,ko:`${NODAL_AVERAGE.ko} ${peak.ko}`}:NODAL_AVERAGE;}
 const [means,peak]=nodal?[NODAL_MEANS,CURVED_PEAK]:[ELEMENT_MEANS,record?.mesh?.element_order===2?null:FIRST_ORDER_PEAK];
 return peak?{en:`${means.en} ${peak.en}`,ko:`${means.ko} ${peak.ko}`}:means;
}

/**
 * How a second-order run's elastic system was solved (version 16 section 15.5, the record's `solver`), {en, ko},
 * or null when the record has none (a first-order record, or a server before it): by factorization, by an
 * iteration with its preconditioner and count (and that its second solve was left out, `solver.refinement`), or an
 * iteration that a factorization then finished.
 */
export function recordSolverText(record){
 const s=record?.solver;
 if(!s||typeof s!=='object')return null;
 const it=Number.isSafeInteger(s.iterations)&&s.iterations>0?s.iterations:0,f=s.factorized===true;
 const pre={amg:['AMG','AMG'],diagonal:['diagonal','대각']}[s.preconditioner]??null;
 const how=pre?{en:` with the ${pre[0]} preconditioner`,ko:`(${pre[1]} 전처리)`}:{en:'',ko:''};
 if(it&&f)return {en:`Solved by factorization after ${n(it,'en')} iterations${how.en} that were not accepted.`,
  ko:`반복 ${n(it,'ko')}회${how.ko}가 받아들여지지 않아 직접 분해로 풀었습니다.`};
 const left=s.refinement==='skipped'?{en:' The second solve, which corrects and checks the first, was not run: the imbalance the first left was at most 1e-13 of the load. The result has one check fewer.',
  ko:' 첫 풀이를 바로잡고 확인하는 둘째 풀이는 하지 않았습니다. 첫 풀이가 남긴 불균형이 하중의 1e-13 이하였습니다. 결과에는 확인이 하나 적습니다.'}:{en:'',ko:''};
 if(it)return {en:`Solved by iteration${how.en}: ${n(it,'en')} iterations.${left.en}`,ko:`반복${how.ko}으로 풀었습니다: ${n(it,'ko')}회.${left.ko}`};
 if(f)return {en:'Solved by factorization.',ko:'직접 분해로 풀었습니다.'};
 return null;
}
/**
 * Why a second-order run was solved twice (version 16 section 15.5, the record's `solver.memory_stop`), {en, ko},
 * or null when the record has no such key: the first solve was stopped at the study's memory limit and the
 * structure was solved again with factorization forbidden, by the preconditioner the second solve reports.
 */
export function recordMemoryStopText(record){
 const m=record?.solver?.memory_stop;
 if(!m||typeof m!=='object'||!Number.isFinite(m.limit_mb))return null;
 const pre={amg:['AMG','AMG'],diagonal:['diagonal','대각']}[record.solver.preconditioner]??null;
 const peak=Number.isFinite(m.peak_mb)?{en:` (its resident peak ${n(m.peak_mb,'en')} MB)`,ko:`(최대 상주 ${n(m.peak_mb,'ko')} MB)`}:{en:'',ko:''};
 const again=pre?{en:`with the ${pre[0]} iteration`,ko:`${pre[1]} 반복으로`}:{en:'without factoring',ko:'분해 없이'};
 return {en:`The direct solve was stopped at the ${n(m.limit_mb,'en')} MB memory limit${peak.en}; the structure was solved again ${again.en}.`,
  ko:`직접 분해 풀이가 메모리 한도 ${n(m.limit_mb,'ko')} MB에서 멈춰${peak.ko}, 구조를 ${again.ko} 다시 풀었습니다.`};
}
/**
 * How a curved second-order run placed its nodes (version 16 section 17.4), {en, ko}, or null for a run with straight
 * edges: its edge nodes on the round faces, apart from the faces `mesh.straight_faces` lists; the inner nodes it moved to
 * keep every element valid (`mesh.moved`, none in a mesh already valid) and the least Jacobian left.
 */
export function recordShapeText(record){
 const m=record?.mesh?.moved;
 if(!m||typeof m!=='object')return null;
 const lj=Number(Number(m.least_jacobian).toPrecision(3)),some=(record.mesh.straight_faces??[]).length>0;
 const inner=m.vertices||m.edge_nodes
  ?{en:` To keep every element valid, ${n(m.vertices,'en')} inner vertices and ${n(m.edge_nodes,'en')} inner edge nodes moved, in ${m.rings} layer${m.rings===1?'':'s'} of elements.`,
    ko:` 모든 요소가 유효하도록 안쪽 꼭짓점 ${n(m.vertices,'ko')}개와 안쪽 모서리 절점 ${n(m.edge_nodes,'ko')}개를 요소 ${m.rings}겹 안에서 옮겼습니다.`}
  :{en:' No inner node had to move.',ko:' 옮겨야 한 안쪽 절점은 없습니다.'};
 return {en:`Its edges follow the round faces (curved ten-node tetrahedra)${some?', except on the faces listed below':''}.${inner.en} The least Jacobian is ${lj} of the straight element's.`,
  ko:`모서리가 둥근 면을 따릅니다(휘어진 10절점 사면체)${some?'. 아래에 든 면은 예외입니다':''}.${inner.ko} 가장 작은 야코비안은 곧은 요소의 ${lj}배입니다.`};
}
const STRAIGHT_WHY={fold:['an element would fold','요소가 접힘'],no_point:['the CAD gives no exact point','CAD가 정확한 점을 주지 않음'],
 rim:['beside a face left straight','곧은 채로 남은 면 옆'],eased:['edge nodes moved part of the way','모서리 절점을 일부만 옮김']};
/** One face of `mesh.straight_faces` in words, {en, ko}: what was kept straight and why; `label` names the face. */
export function straightFaceText(entry,label=f=>f){
 const [we,wk]=STRAIGHT_WHY[entry.reason]??[entry.reason,entry.reason];
 const part=entry.kept==='straight'?{en:'the whole face',ko:'면 전체'}:{en:`${n(entry.triangles,'en')} of its triangles`,ko:`삼각형 ${n(entry.triangles,'ko')}개`};
 return {en:`${label(entry.face)}: ${part.en}, ${we}`,ko:`${label(entry.face)}: ${part.ko}, ${wk}`};
}
/**
 * The warning of a curved run some of whose faces kept straight edges (section 17.3), {en, ko}, or null when every
 * middle node is on its face (or the run is not curved).
 */
export function straightFacesWarning(record){
 const list=record?.mesh?.straight_faces;
 if(!Array.isArray(list)||!list.length)return null;
 const k=list.length;
 return {en:`${k} face${k===1?' was':'s were'} solved with straight edges, where the elements could not follow the round surface. Near ${k===1?'it':'them'} the result is that of straight elements, not of curved ones.`,
  ko:`면 ${k}개는 요소가 둥근 면을 따를 수 없어 곧은 모서리로 풀었습니다. 그 가까이의 결과는 휘어진 요소가 아니라 곧은 요소의 결과입니다.`};
}
/** The order a run solved at, {en, ko}, or null for a first-order record (which has no element_order). */
export function recordOrderText(record){
 const m=record?.mesh;
 if(m?.element_order!==2)return null;
 const q=Number.isSafeInteger(m.quadratic_nodes)?m.quadratic_nodes:null;
 return {en:`Solved at second order: ten-node tetrahedra${q===null?'':`, ${n(q,'en')} edge nodes added to the mesh's ${n(m.nodes,'en')}`}.`,
  ko:`2차로 풀었습니다: 10절점 사면체${q===null?'':`, 메시의 절점 ${n(m.nodes,'ko')}개에 모서리 절점 ${n(q,'ko')}개를 더함`}.`};
}
