/**
 * Solids that fail only the kernel's strict check (contract version 16 section 4.9, docs/packages/simcase/
 * cad_document_v16.md): the tests the section lets through in plain words, the listing's `acceptable`, the
 * replay's `accepted` and the record's `accepted_bodies`.
 *
 * A test is named by its class, number and label, as the kernel's check prints them
 * (`<class>::Test #<n> <name>: <message>`); the same number names different tests in different tables, so a test
 * is matched by its class, number and name (the label before its first colon). The message after the colon can
 * carry values: it is shown as printed, never compared. A test this table does not know is shown as printed.
 */

/** Section 4.9's table, in its order: {class, number, label, en, ko}. */
export const ACCEPT_TESTS=Object.freeze([
 ['SmBrep',0,'Bad Gap: Edge/Vertex gap across Edgeuse start larger than tol','an edge does not quite reach its first corner','모서리가 첫 꼭짓점에 조금 못 미칩니다'],
 ['SmBrep',1,'Bad Gap: Vertex/Face gap across Edgeuse start larger than tol','a corner lies slightly off a face, at an edge\'s start','모서리 시작점에서 꼭짓점이 면에서 조금 벗어나 있습니다'],
 ['SmBrep',2,'Bad Gap: Edge/Vertex gap across Edgeuse end larger than tol','an edge does not quite reach its last corner','모서리가 끝 꼭짓점에 조금 못 미칩니다'],
 ['SmBrep',3,'Bad Gap: Vertex/Face gap across Edgeuse end larger than tol','a corner lies slightly off a face, at an edge\'s end','모서리 끝점에서 꼭짓점이 면에서 조금 벗어나 있습니다'],
 ['SmFace',12,'Face->Vertex: Every Face->Vertex must classify back to the face','a corner of a face lies just outside it','면의 꼭짓점이 면 바로 바깥에 있습니다'],
 ['SmFace',36,'Face Near missing Seam: Face Surface Seam has suspicious Edge near seam','an edge runs close to where a round surface closes on itself','둥근 곡면이 스스로 닫히는 곳 가까이로 모서리가 지납니다'],
 ['SmSurface',5,'Bad Surf Pole Approximation: Surface is close to singular at boundary - should be tightened to exactly singular','a surface almost, but not exactly, closes to a point (a cone\'s tip)','곡면이 한 점(원뿔의 꼭짓점)으로 거의, 그러나 정확히는 아니게 모입니다'],
 ['SmSurfOfRevolution',10,'Dist U: Bad GenCurve eval does not map to Surface eval within dScaledZero','a turned surface\'s profile does not quite match the surface','회전 곡면의 단면 곡선이 곡면과 조금 어긋납니다'],
 ['SmBSplineCurve',13,'Bad CurveCusp: 2D BSplineCurve Warning: Extremely small radius of curvature (often an almost kink point - sometimes what\'s desired)','a curve on a face bends almost to a point','면 위의 곡선이 거의 한 점으로 꺾입니다'],
 ['SmBSplineCurve',14,'Bad CurveCusp: 3D BSplineCurve Warning: Extremely small radius of curvature (often an almost kink point - sometimes what\'s desired)','an edge\'s curve bends almost to a point','모서리의 곡선이 거의 한 점으로 꺾입니다'],
 ['SmBSplineCurve',15,'Bad Repeated CPts: BSplineCurve has Internal Coincident ControlPoints (causes internal point singularity)','a curve repeats one of its control points','곡선이 제어점 하나를 되풀이합니다'],
].map(([cls,number,label,en,ko])=>Object.freeze({class:cls,number,label,en,ko})));

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const exactly=(x,keys)=>isObject(x)&&Object.keys(x).length===keys.length&&keys.every(k=>Object.hasOwn(x,k));
const text=x=>typeof x==='string'&&x.length>0;
const whole=(x,least)=>Number.isSafeInteger(x)&&x>=least;
const testName=label=>String(label).split(':')[0].trim();
const known=t=>ACCEPT_TESTS.find(k=>k.class===t.class&&k.number===t.number&&testName(k.label)===testName(t.label))??null;
/** A test as the kernel's check prints it: `<class>::Test #<n> <label>`. */
export const printedTest=t=>`${t.class}::Test #${t.number} ${t.label}`;

/** Whether `x` is a list of section 4.9's tests: at least one `{class, number, label, count}`, none twice. */
export function isAcceptTests(x){
 if(!Array.isArray(x)||!x.length)return false;
 if(!x.every(t=>exactly(t,['class','number','label','count'])&&text(t.class)&&whole(t.number,0)&&text(t.label)&&whole(t.count,1)))return false;
 return new Set(x.map(t=>`${t.class}\u0000${t.number}\u0000${t.label}`)).size===x.length;
}

/** One test in words, {en, ko}: the table's line, or the test as the kernel prints it when the table does not list
 * it, with how many places fail it when more than one. */
export function acceptTestWords(t){
 const k=known(t),many=t.count>1;
 const en=k?k.en:printedTest(t),ko=k?k.ko:printedTest(t);
 return {en:many?`${en} (${t.count} places)`:en,ko:many?`${ko}(${t.count}곳)`:ko};
}

/** A listed solid's `acceptable` (section 4.9 "Listing"), or null: a solid that is not acceptable, a listing before
 * the key, or a value that is not well formed. */
export function listingAcceptable(x){
 if(!exactly(x,['tests','volume_mm3','mesh_volume_mm3','bound_mm3'])||!isAcceptTests(x.tests))return null;
 if(![x.volume_mm3,x.mesh_volume_mm3,x.bound_mm3].every(Number.isFinite)||x.bound_mm3<0)return null;
 return {tests:x.tests.map(t=>({...t})),volume_mm3:x.volume_mm3,mesh_volume_mm3:x.mesh_volume_mm3,bound_mm3:x.bound_mm3};
}

/** The bodies a document imports with `"accept": "kernel_check"` (section 4.9 "Accepting"), named as its records
 * name bodies: the body ID in a part document, `<instance>:<body>` in an assembly, one per instance of the part. */
export function acceptedImports(doc){
 const of=commands=>(Array.isArray(commands)?commands:[]).filter(c=>c?.op==='import'&&c.accept==='kernel_check'&&text(c.body)).map(c=>c.body);
 if(doc?.kind!=='assembly')return new Set(of(doc?.commands));
 const parts=new Map((Array.isArray(doc.parts)?doc.parts:[]).map(p=>[p?.id,p]));
 return new Set((Array.isArray(doc.instances)?doc.instances:[]).flatMap(x=>of(parts.get(x?.part)?.commands).map(b=>`${x.id}:${b}`)));
}

/** The accepted bodies (as acceptedImports names them) that a `repair` on the same body follows (section 4.9
 * "Accepted, then repaired"): the repair worked on the body as read, which keeps `accepted`. */
export function repairedAccepted(doc){
 const of=commands=>{
  const list=Array.isArray(commands)?commands:[],out=[];
  list.forEach((c,i)=>{if(c?.op==='import'&&c.accept==='kernel_check'&&text(c.body)&&list.slice(i+1).some(d=>d?.op==='repair'&&d.body===c.body))out.push(c.body);});
  return out;
 };
 if(doc?.kind!=='assembly')return new Set(of(doc?.commands));
 const parts=new Map((Array.isArray(doc.parts)?doc.parts:[]).map(p=>[p?.id,p]));
 return new Set((Array.isArray(doc.instances)?doc.instances:[]).flatMap(x=>of(parts.get(x?.part)?.commands).map(b=>`${x.id}:${b}`)));
}

/**
 * Whether `x` is a record's `accepted_bodies` (section 4.9 "Every result says so"): at least one `{body, tests}`,
 * no body twice, each body imported by the run's document with the key.
 */
export function isAcceptedBodies(x,doc){
 if(!Array.isArray(x)||!x.length)return false;
 const imports=acceptedImports(doc);
 if(!x.every(b=>exactly(b,['body','tests'])&&text(b.body)&&isAcceptTests(b.tests)&&imports.has(b.body)))return false;
 return new Set(x.map(b=>b.body)).size===x.length;
}

/** What a listed acceptable solid fails, before the user imports it, {en, ko, printed}: each test in words; `printed`,
 * each test Studio has words for as the kernel printed it (its message can carry values), one per line, for the
 * reader's text under the note. A test Studio has no words for is shown in the sentence as printed. */
export function acceptableWords(acceptable){
 const tests=acceptable.tests.map(acceptTestWords);
 const printed=acceptable.tests.filter(known).map(printedTest).join('\n');
 return {printed,en:`The kernel's strict check fails this solid only on tests that leave its shape for analysis as it is: ${tests.map(t=>t.en).join('; ')}. It is closed and its volume can be trusted (${volume(acceptable.volume_mm3)} mm³, its mesh ${volume(acceptable.mesh_volume_mm3)} mm³, within ${volume(acceptable.bound_mm3)} mm³). It can be imported as read if you accept this, and every result that uses it then says so.`,
  ko:`커널의 엄격한 검사가 이 솔리드를 해석용 형상을 바꾸지 않는 시험에서만 통과시키지 않습니다: ${tests.map(t=>t.ko).join('; ')}. 닫혀 있고 부피를 믿을 수 있습니다(${volume(acceptable.volume_mm3)} mm³, 메시 ${volume(acceptable.mesh_volume_mm3)} mm³, 차이 한계 ${volume(acceptable.bound_mm3)} mm³). 이를 받아들이면 읽은 그대로 가져올 수 있고, 이 솔리드를 쓰는 모든 결과가 그 사실을 알립니다.`};
}

/** The warning beside a run's results, {en, ko}, or null when the record has no `accepted_bodies`. `name(body)`
 * gives a body's display name; `repaired` the accepted bodies a repair followed (repairedAccepted of the record's
 * document, by default). A body used as read is worded so; one repaired after its accepted import (section 4.9
 * "Accepted, then repaired") says that the repair worked on the body as read. */
export function acceptedWarning(record,name=b=>b,{repaired=repairedAccepted(record?.document)}={}){
 const list=record?.accepted_bodies;
 if(!Array.isArray(list)||!list.length)return null;
 const fixed=list.filter(b=>repaired.has(b.body));
 const each=list.map(b=>{const t=b.tests.map(acceptTestWords);
  const after=fixed.length&&fixed.length<list.length&&repaired.has(b.body)?{en:' (then repaired)',ko:'(그 뒤 수리함)'}:{en:'',ko:''};
  return {en:`${name(b.body)}${after.en}: ${t.map(x=>x.en).join('; ')}`,ko:`${name(b.body)}${after.ko}: ${t.map(x=>x.ko).join('; ')}`};});
 const one=list.length===1;
 if(fixed.length===list.length)
  return {en:`Imported despite the kernel's strict check, then repaired: the repair worked on ${one?'this body':'these bodies'} as read. ${each.map(x=>x.en).join('. ')}. Check the results near those edges and faces.`,
   ko:`커널의 엄격한 검사를 통과하지 못했지만 가져온 뒤 수리했습니다: 수리는 이 바디${one?'':'들'}를 읽은 그대로에서 시작했습니다. ${each.map(x=>x.ko).join('. ')}. 해당 모서리와 면 가까이의 결과를 확인하세요.`};
 if(fixed.length)
  return {en:`Imported despite the kernel's strict check: these bodies were used as read, or repaired after the import where said. ${each.map(x=>x.en).join('. ')}. Check the results near those edges and faces.`,
   ko:`커널의 엄격한 검사를 통과하지 못했지만 가져왔습니다: 이 바디들은 읽은 그대로 쓰였거나, 적힌 곳은 가져온 뒤 수리했습니다. ${each.map(x=>x.ko).join('. ')}. 해당 모서리와 면 가까이의 결과를 확인하세요.`};
 return {en:`Imported despite the kernel's strict check: ${one?'this body was':'these bodies were'} used as read. ${each.map(x=>x.en).join('. ')}. These tests leave the shape for analysis as it is; check the results near those edges and faces.`,
  ko:`커널의 엄격한 검사를 통과하지 못했지만 가져왔습니다: 이 바디${one?'는':'들은'} 읽은 그대로 쓰였습니다. ${each.map(x=>x.ko).join('. ')}. 이 시험들은 해석용 형상을 바꾸지 않지만, 해당 모서리와 면 가까이의 결과를 확인하세요.`};
}

function volume(x){
 const a=Math.abs(x);
 return a!==0&&(a<1e-3||a>=1e9)?x.toExponential(3):String(Number(x.toPrecision(6)));
}
