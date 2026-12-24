// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D page's Natural frequencies under load (workspace-model3d-prestressed.mjs) and the words of a run that ended
// with something to check (workspace-run-state.mjs). Registered before the implementation (2026-12-23): SP4 the table's
// text is the record's numbers; SP5 the drawn positions and colours are the stored arrays; SP6 the warnings; SP7 no
// "complete" with something to check; SP9 a refusal marks its value; SP12 write, read and write again; SP15 the words in
// both languages; SP17 no frequency of a buckled static state without its mark. The two records are the route's
// (test_studio_prestressed_modes3d.py checks them; studio_prestressed3d_fixtures.py makes them).
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
let P,K,S,M,C,R,W;
before(async()=>{[P,K,S,M,C,R,W]=await Promise.all(['model3d-prestressed','run-state','model3d-session','model3d','model3d-compare','model3d-recovery','warnings'].map(n=>import(`${STATIC}workspace-${n}.mjs`)));});
const record=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures',`model3d-prestressed-${name}-run-record.json`),'utf8'));
const clean=()=>{const r=record('unstable');delete r.warnings;r.values.unstable_static_modes=0;return r;};
const card=()=>JSON.parse(fs.readFileSync(path.join(STATIC_DIR,'model3d-layer-stack-3d.json'),'utf8'));
const f32=b64=>new Float32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);
const u32=b64=>new Uint32Array(Uint8Array.from(Buffer.from(b64,'base64')).buffer);
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'})[c]);
const field=(kind,key,label,value)=>`<input data-kind="${kind}" data-key="${key}" value="${esc(value)}" aria-label="${esc(label)}">`;
const page=(r,o={})=>P.prestressedRunPage(r,{index:0,mode:1,field:'mode_shape_magnitude',live:'h3d-000000000001',foot:'',esc,language:'en',...o});
const close=(a,b,scale)=>assert.ok(Math.abs(a-b)<=1e-6*scale,`${a} ${b}`);
const MARK={en:'not of a real state',ko:'실제 상태의 값이 아님'};

test('the inputs: supports, static supports and loads are the keys of the document, one edit each',()=>{
 let {doc,notice}=P.addPrestressed(card());
 assert.equal(notice,'Heat transfer settings removed; Undo restores them.');
 assert.deepEqual(doc.physics,{solid:{type:P.PRESTRESSED,supports:{},mode_count:6,element_order:2}});
 const set=(k,v)=>{doc=P.setPrestressedField(doc,k,v);};
 set('supports:z0','fixed');set('supports:z1','Roller');set('prestress_supports:z0','fixed');set('traction:z1','0, 0, 1e2 MPa');
 set('gauge_pressure:x1','2 kPa');set('body','0, 0, -77 kN/m³');set('modes',' 4 ');set('order','1');
 assert.deepEqual(doc.physics.solid,{type:P.PRESTRESSED,supports:{z0:'fixed',z1:'roller'},mode_count:4,element_order:1,prestress_supports:{z0:'fixed'},
  traction:{z1:['0 MPa','0 MPa','1e2 MPa']},gauge_pressure:{x1:'2 kPa'},body_force_density:['0 kN/m^3','0 kN/m^3','-77 kN/m^3']});
 const before=JSON.stringify(doc);
 for(const [k,v,said] of [['modes','0',/from 1 to 100/],['modes','101',/from 1 to 100/],['modes','2.5',/whole number/],['order','3',/1 or 2/],['supports:z0','pinned',/fixed or roller/],
  ['supports:','fixed',/Name one boundary/],['traction:z1','1 MPa',/three components/],['traction:z1','1, 2, 3',/unit/],['traction:z1','0, 0, 1 K',/K is not a unit of Traction/],
  ['gauge_pressure:x1','high',/number and a unit/],['gauge_pressure:x1','1e999 Pa',/finite/],['traction:x9','',/nothing on x9/]])assert.throws(()=>P.setPrestressedField(doc,k,v),said,k+v);
 assert.equal(JSON.stringify(doc),before);
 assert.equal(P.useSameSupports(doc).physics.solid.prestress_supports,undefined);
 set('prestress_supports:z0','');assert.ok(!('prestress_supports' in doc.physics.solid));      // none left: the vibration's hold the loads
 set('supports:z0','');set('supports:z1','');assert.deepEqual(doc.physics.solid.supports,{});
 for(const k of ['traction:z1','gauge_pressure:x1','body'])set(k,'');
 assert.deepEqual(Object.keys(doc.physics.solid),['type','supports','mode_count','element_order']);
 assert.deepEqual(P.removePrestressed(doc).doc.physics,undefined);
});

test('a vector load written as {unit, values} is shown, and stays as it is until it is changed',()=>{
 const doc=structuredClone(record('released').document),e=Object.values(doc.physics)[0];
 e.traction={z1:{unit:'MPa',values:[0,0,-5]}};e.body_force_density={unit:'kN/m^3',values:[0,0.5,1e-7]};
 const rows=Object.fromEntries(P.prestressedRows(doc,null,null,'en').map(r=>[r.key,r.note]));
 assert.equal(rows['pre:traction:z1'],'z1 · (0 MPa, 0 MPa, -5 MPa)');assert.equal(rows['pre:body'],'(0 kN/m³, 0.5 kN/m³, 1e-7 kN/m³)');
 for(const [selection,key,text] of [['pre:traction:z1','traction:z1','0 MPa, 0 MPa, -5 MPa'],['pre:body','body','0 kN/m^3, 0.5 kN/m^3, 1e-7 kN/m^3']]){
  assert.ok(P.prestressedPage(doc,selection,{field,esc,language:'en'}).includes(`value="${text}"`));
  assert.deepEqual(P.setPrestressedField(doc,key,text),doc);
 }
 assert.deepEqual(Object.values(P.setPrestressedField(doc,'traction:z1','0, 0, 2 ksi').physics)[0].traction,{z1:['0 ksi','0 ksi','2 ksi']});
 for(const [path,key] of [['physics.bar.traction.z1[2]','pre:traction:z1'],['physics.bar.traction.z1.values[2]','pre:traction:z1'],['physics.bar.gauge_pressure.stack.sub.domain.x0','pre:gauge_pressure:stack.sub.domain.x0']])assert.equal(P.rowOf(path),key);
});

test('supports by component are shown, named when released, and kept',()=>{
 const doc=structuredClone(record('released').document),e=Object.values(doc.physics)[0];
 e.supports={};delete e.prestress_supports;e.prescribed_displacement={z0:{x:'0 mm',y:'0 mm',z:'0 mm'},z1:{x:'0 mm'}};e.prestress_displacement={z0:{z:'0 mm'}};
 for(const language of ['en','ko']){
  const T=P.STRINGS[language],rows=Object.fromEntries(P.prestressedRows(doc,null,null,language).map(r=>[r.key,r]));
  assert.ok(!rows.pre.problem&&rows.pre.note==='');                       // held, though not by a word
  assert.equal(rows['pre:prescribed_displacement'].note,'z0: x, y, z · z1: x');assert.equal(rows['pre:prestress_displacement'].note,'z0: z');assert.equal(rows['pre:static'].note,'z0');
  assert.ok(P.prestressedPage(doc,'pre:prescribed_displacement',{field,esc,language}).includes(T.component_note));
 }
 assert.deepEqual(Object.values(P.setPrestressedField(doc,'modes','3').physics)[0].prescribed_displacement,e.prescribed_displacement);
 assert.equal(Object.values(P.useSameSupports(doc).physics)[0].prestress_displacement,undefined);
 assert.equal(P.rowOf('physics.bar.prescribed_displacement.z1.x'),'pre:prescribed_displacement');
 const at=message=>P.noticeLines({values:{},warnings:[{code:P.RELEASED,path:'p',message}]},'en')[0];
 for(const [held,free] of [['prestress_supports holds','supports does'],['prestress_supports and prestress_displacement hold','supports and prescribed_displacement do'],['prestress_displacement holds','prescribed_displacement does']])
  assert.ok(at(`${held} left: normal; z1: x, y and ${free} not: the reaction`).includes('(left: normal; z1: x, y)'),held);
});

test('a structure keeps its supports and loads when it becomes this kind',()=>{
 const doc={...card(),physics:{s:{type:'mechanics.elasticity3d',supports:{z0:'fixed'},traction:{z1:['0 Pa','0 Pa','1 MPa']}}}};
 const out=P.addPrestressed(doc);
 assert.equal(out.notice,'Structure settings removed; Undo restores them.');
 assert.deepEqual(out.doc.physics.solid.traction,{z1:['0 Pa','0 Pa','1 MPa']});assert.deepEqual(out.doc.physics.solid.supports,{z0:'fixed'});
});

test('SP9: a refusal is said and marked at its value; heat keys are shown and kept',()=>{
 const doc=record('released').document,options={field,esc,language:'en'};
 for(const [where,key] of [['physics.bar.prestress_supports','pre:static'],['physics.bar.prestress_supports.z1','pre:prestress_supports:z1'],['physics.bar.gauge_pressure.left','pre:gauge_pressure:left'],
  ['physics.bar.element_order','pre:order'],['materials.steel.mass_density','pre:material'],['physics.bar.prescribed_temperature','pre:heat'],['physics.bar','pre']]){
  const check={run:{ok:false,refused:'Refused <words>',path:where}},rows=P.prestressedRows(doc,check,null,'en');
  assert.deepEqual(rows.filter(r=>r.problem).map(r=>r.key),[key],where);
  assert.deepEqual(P.prestressedRows(doc,null,{path:where},'en').filter(r=>r.problem).map(r=>r.key),[key]);
  for(const node of new Set([key,'pre']))assert.match(P.prestressedPage(doc,node,{...options,refused:'Refused <words>',path:where}),/Refused &lt;words&gt;/);
  assert.doesNotMatch(P.prestressedPage(doc,'pre:modes',{...options,refused:'Refused <words>',path:where}),/Refused/);
 }
 const heat=P.prestressedPage(doc,'pre:heat',options);
 assert.match(heat,/stress_free_temperature<\/th><td translate="no">300 K/);assert.doesNotMatch(heat,/<input/);
 const later=P.setPrestressedField(doc,'modes','5').physics.bar;
 for(const k of ['stress_free_temperature','prescribed_temperature'])assert.deepEqual(later[k],doc.physics.bar[k]);
 const all=P.prestressedPage(doc,'pre:material',options);
 for(const kind of ['E','nu','rho','k','alpha'])assert.ok(all.includes(`data-kind="${kind}"`),kind);
 const tree=M.treeRows(doc,null,null,null,{runs:[record('unstable')]});
 assert.ok(tree.some(r=>r.label==='Natural frequencies under load (3D)')&&!tree.some(r=>r.label==='Heat transfer (3D)'));
 assert.match(tree.at(-1).label,new RegExp(MARK.en));
});

test('SP4: the table and the values are the record\'s numbers to six figures',()=>{
 for(const name of ['unstable','released']){
  const r=record(name),rows=P.prestressedFrequencyRows(r,'en');
  assert.equal(rows.length,r.values.frequencies.length);
  rows.forEach((row,i)=>{const hz=r.values.frequencies[i].frequency.value,[,n,unit]=/^([\d.]+) (Hz|kHz|MHz)/.exec(row[1]);
   assert.equal(row[0],String(i+1));assert.equal(Number(n),Number((hz/{Hz:1,kHz:1e3,MHz:1e6}[unit]).toPrecision(6)));
   assert.ok(page(r).includes(`<th scope="row">${i+1}</th><td>${row[1]}</td><td>${row[2]}</td>`));});
  const s=r.values.static_state,values=P.prestressedValueRows(r,'en');
  assert.ok(values[0][1].startsWith(`${Number(s.maximum_displacement.value.toPrecision(6))} m at (`));
  assert.ok(values[1][1].startsWith(`${Number(s.maximum_von_mises_stress.value.toPrecision(6))} Pa at (`)&&values[1][1].endsWith(name==='unstable'?`in steel (${MARK.en})`:'in steel'));
  assert.equal(values[2][1],r.values.unloaded_frequencies);
 }
});

test('SP5: a mode draws its own shape, the static state its own displacement and stress',()=>{
 for(const name of ['unstable','released']){
  const r=record(name),s=r.surface,rest=f32(s.positions),count=r.values.frequencies.length,shapes=f32(s.mode_shapes),n=rest.length/3,ix=u32(s.indices);
  const span=Math.hypot(...[0,1,2].map(a=>{const v=[...rest].filter((_,k)=>k%3===a);return Math.max(...v)-Math.min(...v);}));
  for(let mode=1;mode<=count;mode++){
   const phi=shapes.subarray((mode-1)*3*n,mode*3*n),largest=Math.max(...Array.from({length:n},(_,i)=>Math.hypot(phi[3*i],phi[3*i+1],phi[3*i+2])));
   const scale=Number((0.05*span/largest).toPrecision(2)),drawn=P.prestressedSurface(r,mode,'mode_shape_magnitude'),at=f32(drawn.positions),colour=f32(drawn.temperature),x=f32(P.prestressedSurface(r,mode,'mode_shape_x').temperature);
   for(let k=0;k<3*n;k++)close(at[k],rest[k]+scale*phi[k],span);
   for(let i=0;i<n;i++){close(colour[i],Math.hypot(phi[3*i],phi[3*i+1],phi[3*i+2]),largest);assert.equal(x[i],phi[3*i]);}
   assert.equal(drawn.temperature_max.unit,'relative');assert.ok(!Object.keys(drawn).some(k=>k.startsWith('static_')));
  }
  const u=f32(s.static_displacement),umax=r.values.static_state.maximum_displacement.value,scale=Number((0.01*span/umax).toPrecision(2));
  const drawn=P.prestressedSurface(r,1,'static_displacement_magnitude');
  f32(drawn.positions).forEach((v,k)=>close(v,rest[k]+scale*u[k],span));
  f32(drawn.temperature).forEach((v,i)=>close(v,Math.hypot(u[3*i],u[3*i+1],u[3*i+2]),umax));
  assert.equal(drawn.temperature_max.unit,'m');
  for(const f of ['static_von_mises_stress','static_stress_zz','static_stress_xy']){
   const want=f32(s[f]),out=P.prestressedSurface(r,2,f),got=f32(out.temperature),at=f32(out.positions);
   assert.equal(got.length,ix.length);got.forEach((v,k)=>assert.equal(v,want[Math.floor(k/3)]));
   ix.forEach((node,k)=>{for(let a=0;a<3;a++)close(at[3*k+a],rest[3*node+a]+scale*u[3*node+a],span);});
   assert.equal(out.temperature_max.unit,'Pa');assert.equal(out.field,f);
  }
  assert.equal(P.prestressedSurface(R.valuesOnlyRecord(r),1,'mode_shape_x'),null);
 }
 const b64=a=>Buffer.from(new Float32Array(a).buffer).toString('base64');
 const cut=P.prestressedCut({field:'static_stress_zz',location:'triangles',values:b64([7]),positions:b64([0,0,0,1,0,0,0,1,0]),indices:Buffer.from(new Uint32Array([0,1,2]).buffer).toString('base64'),counts:{}});
 assert.deepEqual([cut.field,cut.temperature_max],['static_stress_zz',{value:7,unit:'Pa'}]);
});

test('the static state is named apart from the modes',()=>{
 const r=record('released');
 for(const language of ['en','ko']){
  const T=P.STRINGS[language];
  for(const q of P.quantitiesOf('static',language)){assert.ok(q.label.endsWith(`(${T.static_word})`)&&['m','Pa'].includes(q.unit)&&q.title.includes(T.view_static));}
  for(const q of P.quantitiesOf('mode',language))assert.ok(q.field.startsWith('mode_shape')&&q.unit===T.relative&&q.title.includes(T.relative));
  assert.ok(P.prestressedText(r,1,'static',language).startsWith(T.static_note));
  assert.ok(P.prestressedText(r,1,'mode',language).includes(T.corners));                      // ten-node elements
  assert.ok(!P.prestressedText(record('unstable'),1,'mode',language).includes(T.corners));
  const shown=page(r,{field:'static_stress_zz',language});
  assert.ok(!shown.includes('data-m3-mode>')&&!shown.includes('aria-current'));               // no mode is chosen in this view
  assert.ok(page(r,{language}).includes('data-m3-mode>'));
 }
});

test('SP6, SP17: a frequency of a buckled static state has its mark everywhere, and the notice stands above the table',()=>{
 const bad=record('unstable'),good=clean();
 assert.ok(P.isUnstable(bad)&&!P.isUnstable(good)&&!P.isUnstable(record('released')));
 const answer={mode:1,frequency:{value:1234.5},mode_shape:{value:[1,2,3]},static_displacement:{value:[0,0,1e-5]},static_displacement_magnitude:{value:1e-5},
  static_stress:{value:{xx:0,yy:0,zz:5,xy:0,yz:0,xz:0}},static_von_mises_stress:{value:5},point:[1,2,3],region:'steel'};
 for(const language of ['en','ko']){
  const mark=MARK[language],everywhere=r=>[P.prestressedText(r,1,'mode',language),P.prestressedProbeText(r,answer,'mm',language),P.prestressedListText(r,language),
   P.prestressedCompleteText(0,r,language),...P.prestressedFrequencyRows(r,language).map(x=>x[1]),...P.prestressedCompareRows(r,good,language).slice(0,3).map(x=>x[1]),
   ...P.prestressedCompareRows(good,r,language).slice(0,3).map(x=>x[2]),P.frequenciesTitle(r,language),
   // the static state is as unreal: its text, its largest values, the title of its colours, Compare
   P.prestressedText(r,1,'static',language),...P.prestressedValueRows(r,language).slice(0,2).map(x=>x[1]),...['static_displacement_z','static_von_mises_stress'].map(q=>P.quantityOf(q,language,r).title),
   ...P.prestressedCompareRows(r,good,language).slice(3).map(x=>x[1]),...P.prestressedCompareRows(good,r,language).slice(3).map(x=>x[2])];
  for(const text of everywhere(bad))assert.ok(text.includes(mark),text);
  for(const text of everywhere(good))assert.ok(!text.includes(mark),text);
  assert.ok(P.prestressedCompareRows(bad,good,language).every(x=>x[3]==='—'));       // no difference of a value that is not one
  assert.equal(P.prestressedProbeText(bad,answer,'mm',language).split(mark).length,3);         // the frequency and the static state
  const shown=page(bad,{language}),lines=P.noticeLines(bad,language);
  assert.equal(lines.length,1);assert.ok(shown.indexOf(esc(lines[0]))>=0&&shown.indexOf(esc(lines[0]))<shown.indexOf('m3-frequencies'));
  // every number with a frequency unit on the page is followed by the mark
  for(const m of shown.matchAll(/[\d.]+ k?Hz(.{0,60})/g))assert.ok(m[1].startsWith(` (${mark})`),m[0]);
  assert.deepEqual(P.noticeLines(good,language),[]);assert.ok(!page(good,{language}).includes('data-m3-pre-warning'));
  const let_go=P.noticeLines(record('released'),language);
  assert.equal(let_go.length,1);assert.ok(let_go[0].includes('z1: x, y, z'));
 }
 // the count alone, or the warning alone (accepted by the document or not), is enough
 const count=structuredClone(bad);delete count.warnings;assert.ok(P.isUnstable(count));
 const accepted=structuredClone(bad);accepted.values.unstable_static_modes=0;accepted.warnings.find(w=>w.code==='W-PRESTRESS-UNSTABLE').acknowledged='a jig holds it';assert.ok(P.isUnstable(accepted));
 for(const csv of [P.prestressedFrequenciesCsv(bad),P.prestressedShapeCsv(bad,1)])assert.match(csv,/^# WARNING W-P1-LOCKING at physics\.bar\.element_order: [^\n]+\n# WARNING W-PRESTRESS-UNSTABLE at physics\.bar\.prestress_supports: [^\n]+\n/);
 assert.match(P.prestressedFrequenciesCsv(good),/^mode,frequency_Hz,relative_residual\n1,/);
});

test('SP7: a run with something to check is finished, not complete',()=>{
 const twice=record('unstable'),r={...twice,warnings:twice.warnings.slice(0,1)};assert.equal(twice.warnings.length,2);
 assert.match(P.prestressedCompleteText(1,r,'en'),/^Run 2 finished — 1 thing to check\. The lowest of 3/);
 assert.match(P.prestressedCompleteText(1,twice,'en'),/^Run 2 finished — 2 things to check\. /);
 assert.match(P.prestressedCompleteText(0,twice,'ko'),/^해석 1 끝남 — 확인할 것 2개\. /);
 for(const [run,state] of [[r,'attention'],[twice,'attention'],[clean(),'complete']])assert.ok(page(run).includes(`data-run-state="${state}"`));
 const accepted=structuredClone(r);accepted.warnings[0].acknowledged='a jig holds it';assert.ok(page(accepted).includes('data-run-state="attention"'));   // it still counts
 assert.doesNotMatch(P.prestressedCompleteText(0,r,'en'),/complete/);assert.match(P.prestressedCompleteText(0,clean(),'en'),/^Run 1 complete\. The lowest of 3/);
});

test('SP12: a session with the kind is written, read and written again unchanged; its warnings stay without the maps too',()=>{
 for(const name of ['unstable','released']){
  const r=record(name),text=S.writeModel3dSession(r.document,null,[r]),read=S.readModel3dSession(JSON.parse(text));
  assert.equal(read.version,2);assert.equal(S.writeModel3dSession(read.document,read.view,read.runs),text);
  assert.equal(page(read.runs[0]),page(r));
  for(let mode=1;mode<=r.values.frequencies.length;mode++)assert.deepEqual(P.prestressedSurface(read.runs[0],mode,'mode_shape_z'),P.prestressedSurface(r,mode,'mode_shape_z'));
  const small=R.valuesOnlyRecord(r);
  assert.deepEqual(small.warnings,r.warnings);assert.equal(small.maps,'not kept');assert.ok(S.isRecord(small,2));
  assert.equal(small.counts.surface_nodes,f32(r.surface.positions).length/3);
  assert.equal(P.isUnstable(small),name==='unstable');assert.ok(!page(small,{live:null}).includes('m3-mode-text'));
  for(const key of ['mode_shapes','static_displacement','static_stress_xz']){const bad=structuredClone(r);delete bad.surface[key];assert.ok(!S.isRecord(bad,2),key);}
  assert.equal(M.keptRunFor(r.document,[r]),0);assert.equal(M.keptRunFor(P.setPrestressedField(r.document,'modes','2'),[r]),-1);      // SP8: bound to its document
 }
 // found on the way: every kind's record lost its warnings without its maps
 const heat=JSON.parse(fs.readFileSync(path.join(__dirname,'studio_session_fixtures','model3d-run-record.json'),'utf8')),warned={...heat,warnings:record('unstable').warnings};
 assert.deepEqual(R.valuesOnlyRecord(warned).warnings,warned.warnings);assert.ok(!('warnings' in R.valuesOnlyRecord(heat)));
 assert.equal(C.pairProblem([record('unstable'),record('released')],0,1),null);
 assert.match(C.pairProblem([record('unstable'),heat],0,1),/one study type/);
});

test('SP15: both languages have the same words and the same placeholders, and Korean pages are Korean',()=>{
 const holes=s=>[...s.matchAll(/\{(\w+)\}/g)].map(m=>m[1]).sort();
 for(const T of [P.STRINGS,K.STRINGS]){
  assert.deepEqual(Object.keys(T.ko),Object.keys(T.en));
  for(const k of Object.keys(T.en)){assert.match(T.ko[k],/[가-힣]/,k);assert.deepEqual(holes(T.ko[k]),holes(T.en[k]),k);}
 }
 const r=record('released'),bare=html=>html.replace(/<[^>]*>/g,' ');
 for(const node of ['pre','pre:static','pre:modes','pre:order','pre:material','pre:heat','pre:gauge_pressure:left'])
  assert.doesNotMatch(bare(P.prestressedPage(r.document,node,{field:(a,b,label)=>label,esc,language:'ko'})).replace(/steel|stress_free_temperature|prescribed_temperature|300 K|\{.*?\}|&quot;|z0|z1|left|fixed|roller/g,''),/[a-z]{4,}/,node);
});
