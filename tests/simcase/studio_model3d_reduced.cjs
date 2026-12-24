// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's reduced models (thermal.state_space3d, mechanics.state_space3d) in workspace-model3d-reduced.mjs.
// Gates T4, T6 (page part) and T7 of the registration of 2026-12-23, and what the page adds:
//  R1  (T7) both shipped examples set from their bare geometry by the page's own edits are the shipped documents, byte for
//      byte; Undo and Redo give every step back; a session holds document and run (write → read → write equal);
//  R2  a name is changed in place, so the order of the model stays; Delete and Remove undo what Add wrote;
//  R3  what a document reader refuses about names, points, directions, numbers and damping is refused before the edit;
//  R4  (T4) a refusal of the check marks the row it is about and no other entry; a new model says what is missing;
//  R5  (T6) every warning is text on the page, not in a tooltip, beside the downloads, with the line about the files;
//  R6  the table: outputs are rows and inputs columns, as the record says; more than 1 % carries a sign and a class;
//  R7  the curve is the record's pair, from the first to the last point of its range, with the natural frequencies;
//  R8  the view shows the field of the chosen input with its unit; a free body's page says it is a mode;
//  R9  Compare takes two of one physics; the values-only record of browser recovery keeps no curve;
//  R10 the English and Korean words have the same keys and placeholders; what the pages write is translated.
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const read=(...p)=>JSON.parse(fs.readFileSync(path.join(__dirname,...p),'utf8'));
let X,S,M,C,R,L,G,H;
before(async()=>{
 X=await import(STATIC+'workspace-model3d-reduced.mjs');S=await import(STATIC+'workspace-model3d-session.mjs');M=await import(STATIC+'workspace-model3d.mjs');
 C=await import(STATIC+'workspace-model3d-compare.mjs');R=await import(STATIC+'workspace-model3d-recovery.mjs');L=await import(STATIC+'workspace-cad-language.mjs').catch(()=>null);
 G=await import(STATIC+'workspace-model3d-legend.mjs');H=await import(STATIC+'workspace-model3d-history.mjs');
});
const record=kind=>read('studio_session_fixtures',`model3d-reduced-${kind}-run-record.json`);
const example=name=>read('..','..','examples','simcase',`${name}.json`);
const text=d=>JSON.stringify(d);
const f32=b64=>{const b=Buffer.from(b64,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const visible=html=>html.replace(/<svg[\s\S]*?<\/svg>/g,'').replace(/<wbr>/g,'').replace(/<[^>]*>/g,'\n').replace(/&lt;/g,'<').replace(/&gt;/g,'>').replace(/&quot;/g,'"').replace(/&amp;/g,'&');

/** The steps a person takes on the page from a component without physics. */
function steps(name){
 if(name==='state_space_chip_plate')return [d=>X.addReduced(d,X.HEAT_MODEL).doc,d=>X.setReducedValue(d,'T0','300 K'),
  d=>X.reducedForm(d,'conv',{name:'z1',coefficient:'10 W/(m^2 K)',value:'300 K'}).doc,
  d=>X.reducedForm(d,'in',{name:'power',type:'heat_rate',region:'chip',boundary:''}).doc,
  d=>X.reducedForm(d,'in',{name:'coolant',type:'ambient_temperature',boundary:'z0',coefficient:'500 W/(m^2 K)',start:'300 K'}).doc,
  d=>X.reducedForm(d,'out',{name:'chip',type:'mean_temperature',region:'chip'}).doc,d=>X.reducedForm(d,'out',{name:'corner',type:'temperature',point:'0 mm, 0 mm, 7 mm'}).doc,
  d=>X.setReducedValue(d,'t0','0.1 s'),d=>X.setReducedValue(d,'t1','1000 s')];
 return [d=>X.addReduced(d,X.PART_MODEL).doc,d=>X.reducedForm(d,'support',{name:'left',kind:'fixed'}).doc,d=>X.reducedForm(d,'if',{name:'tip',boundary:'right',reference:'100 mm, 10 mm, 2.5 mm'}).doc,
  d=>X.reducedForm(d,'in',{name:'push',type:'traction',boundary:'z1',direction:'0, 0, -1'}).doc,d=>X.reducedForm(d,'out',{name:'middle',type:'displacement',point:'50 mm, 10 mm, 5 mm',direction:'0, 0, 1'}).doc,
  d=>X.setReducedValue(d,'f','2 kHz'),d=>X.setReducedValue(d,'zeta','0.02')];
}
const sorted=v=>Array.isArray(v)?v.map(sorted):v&&typeof v==='object'?Object.fromEntries(Object.keys(v).sort().map(k=>[k,sorted(v[k])])):v;

for(const name of ['state_space_chip_plate','state_space_arm'])
 test(`R1: ${name} set by the page's edits; undo and redo; a saved session`,()=>{
  const wanted=example(name),key=Object.keys(wanted.physics)[0],start={...example(name)};delete start.physics;
  let d=start;const seen=[text(d)],history=new H.Model3dHistory(d);
  for(const step of steps(name)){d=step(d);history.record(d);if(text(d)!==seen.at(-1))seen.push(text(d));}
  const made=Object.values(d.physics)[0];
  assert.deepEqual(made,wanted.physics[key]);
  assert.deepEqual([Object.keys(made.inputs),Object.keys(made.outputs)],[Object.keys(wanted.physics[key].inputs),Object.keys(wanted.physics[key].outputs)]);
  assert.equal(text(sorted({...d,physics:{[key]:made}})),text(sorted(wanted)));
  for(let i=seen.length-2;i>=0;i--)assert.equal(text(history.undo()),seen[i]);
  for(let i=1;i<seen.length;i++)assert.equal(text(history.redo()),seen[i]);
  const t=S.writeModel3dSession(d,null,[]),back=S.readModel3dSession(JSON.parse(t));
  assert.equal(text(back.document),text(d));assert.equal(S.writeModel3dSession(back.document,back.view,back.runs),t);
 });

test('R1: a session with runs of both kinds is written, read and written the same',()=>{
 for(const kind of ['heat','part']){const r=record(kind),t=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(t));
  assert.equal(back.version,2);assert.equal(S.writeModel3dSession(back.document,back.view,back.runs),t);assert.ok(S.isRecord(r,2)&&!S.isRecord(r,1));}
});

test('R2: a rename keeps the place; Delete and Remove',()=>{
 const doc=example('state_space_chip_plate'),was=text(doc);
 const out=X.reducedForm(doc,'in',{name:'heater',type:'heat_rate',boundary:'z1',region:''},'power');
 assert.deepEqual(Object.keys(out.doc.physics.heat.inputs),['heater','coolant']);assert.deepEqual(out.doc.physics.heat.inputs.heater,{type:'heat_rate',boundary:'z1'});assert.equal(out.selection,'rd:in:heater');
 assert.equal(text(doc),was);
 const added=X.reducedForm(doc,'fixed',{name:'left',value:'300 K'}).doc;assert.equal(text(X.deleteReduced(added,'rd:fixed:left')),was);
 assert.throws(()=>X.deleteReduced(doc,'rd:in:nobody'));
 assert.equal(X.removeReduced(doc).doc.physics,undefined);assert.equal(X.removeReduced(doc).notice,X.STRINGS.en.removed);
 const heat={...doc,physics:{heat1:{type:'thermal.steady3d'}}};
 assert.match(X.addReduced(heat,X.HEAT_MODEL).notice,/thermal\.steady3d settings removed; Undo restores them\./);
});

test('R3: refused before the document changes',()=>{
 const heat=example('state_space_chip_plate'),part=example('state_space_arm'),W=X.STRINGS.en;
 const rate={type:'heat_rate',region:'chip'};
 for(const [name,why] of [['',W.e_name],['a.b',W.e_point],['time',W.e_time],['corner',/^corner is already used/],['power',/^power is already used/]])assert.throws(()=>X.reducedForm(heat,'in',{name,...rate}),{message:why});
 assert.throws(()=>X.reducedForm(part,'out',{name:'tip',type:'displacement',point:'0 mm, 0 mm, 0 mm',direction:'0, 0, 1'}),/tip is already used/);
 assert.throws(()=>X.reducedForm(heat,'in',{name:'x',type:'heat_rate',region:'chip',boundary:'z0'}),{message:W.e_both});assert.throws(()=>X.reducedForm(heat,'in',{name:'x',type:'heat_rate'}),{message:W.e_none});
 assert.throws(()=>X.reducedForm(heat,'in',{name:'x',type:'traction',boundary:'z0'}),{message:W.e_type});
 assert.throws(()=>X.reducedForm(part,'in',{name:'x',type:'traction',boundary:'z1',direction:'0, 0, 0'}),{message:W.e_direction});
 assert.throws(()=>X.reducedForm(part,'in',{name:'x',type:'traction',boundary:'z1',direction:'0, 1'}),/give three values/);
 assert.throws(()=>X.reducedForm(heat,'out',{name:'x',type:'temperature',point:'1, 2 mm, 3 mm'}),/enter a number and a unit/);
 assert.throws(()=>X.reducedForm(part,'if',{name:'x',boundary:'left'}),/left has a support/);assert.throws(()=>X.reducedForm(part,'support',{name:'right',kind:'fixed'}),/right is a rigid interface/);
 for(const [k,v] of [['t0','-1 s'],['t1','5'],['tol','2'],['T0','warm']])assert.throws(()=>X.setReducedValue(heat,k,v),undefined,k);
 for(const [k,v] of [['f','0 Hz'],['zeta','1'],['alpha','1 1/s'],['order','3'],['m:poisson_ratio:aluminium','0.5'],['t0','1 s']])assert.throws(()=>X.setReducedValue(part,k,v),undefined,k);
 const free=X.setReducedValue(part,'zeta','');assert.equal(free.physics.arm.modal_damping_ratio,undefined);assert.equal(X.setReducedValue(free,'alpha','1 1/s').physics.arm.mass_proportional_damping_coefficient,'1 1/s');
 const accepted=X.setReducedValue(part,'accept:W-MODEL-ERROR','checked');assert.deepEqual(accepted.physics.arm.accept,{'W-MODEL-ERROR':'checked'});assert.equal(text(X.setReducedValue(accepted,'accept:W-MODEL-ERROR','')),text(part));
});

test('R4: a refusal marks its own row; a new model says what is missing',()=>{
 const doc=example('state_space_arm'),marked=p=>X.reducedRows(doc,{run:{ok:false,path:p}}).filter(r=>r.problem).map(r=>r.key);
 assert.deepEqual(X.reducedRows(doc).filter(r=>r.problem),[]);
 for(const [p,k] of [['physics.arm.inputs.push.boundary','rd:in:push'],['physics.arm.outputs["middle"].position','rd:out:middle'],['physics.arm.interfaces.tip.boundary','rd:if:tip'],['physics.arm.supports.left','rd:support:left'],
  ['physics.arm.modal_damping_ratio','rd:settings'],['physics.arm.frequency_limit','rd:settings'],['materials.aluminium','rd:material'],['physics.arm','rd'],['physics.arm.inputs','rd']])assert.deepEqual(marked(p),[k],p);
 const bare={...doc};delete bare.physics;
 for(const [kind,list] of [[X.HEAT_MODEL,'an input, an output, a fixed temperature or a convection or an ambient temperature input'],[X.PART_MODEL,'an input, an output, a support or an interface']]){
  const top=X.reducedRows(X.addReduced(bare,kind).doc)[0];assert.equal(top.problem,true);assert.equal(top.note,`still missing: ${list}`);}
 const rows=M.treeRows(doc).map(r=>r.label);assert.ok(rows.includes('Rigid interface · tip')&&rows.includes('Study 1 · Reduced model'));assert.ok(!rows.some(l=>/^Heat transfer/.test(l)));
});

test('R5: every warning is text beside the downloads',()=>{
 const r=record('part');r.values.warnings=[...r.values.warnings,'W-MODEL-ERROR: the estimated error <b> & more (acknowledged: "seen")'];
 const html=X.runHtml(r,{pair:{input:0,output:0},live:'run-1'}),words=visible(html);
 for(const w of r.values.warnings)assert.ok(words.includes(w),w);
 assert.equal((html.match(/data-m3-rd-warning/g)||[]).length,4);assert.ok(!/title=/.test(html));assert.ok(words.includes(X.STRINGS.en.inside));assert.match(words,/4 warnings/);
 assert.ok(html.lastIndexOf('data-m3-rd-warning')<html.indexOf('m3-rd-downloads')&&html.indexOf('m3-rd-downloads')<html.indexOf('m3-rd-errors'));
 for(const k of ['npz','mat','fmu'])assert.ok(html.includes(`href="/api/model3d/runs/run-1/export/state_space.${k}" download`));
 const opened=X.runHtml(r,{pair:{input:0,output:0}});assert.ok(!opened.includes('/export/')&&opened.includes(X.STRINGS.en.recompute));
 for(const trial of [undefined,0.02]){const q=record('part');q.values.trial_damping_ratio=trial;assert.equal(visible(X.runHtml(q,{pair:{input:0,output:0}})).includes(X.STRINGS.en.trial_damping),trial===0.02);}
 const clean=visible(X.runHtml(record('heat'),{pair:{input:0,output:0}}));assert.match(clean,/no warnings/);assert.ok(!clean.includes(X.STRINGS.en.inside));
});

test('R6: outputs are rows and inputs columns; above 1 % has a sign',()=>{
 const r=record('part');r.values.inputs.forEach((x,i)=>{x.estimated_relative_error=[0.001*(i+1),0.1*(i+1)];});      // output 0: 0.1, 0.2, 0.3 %; output 1: 10, 20, 30 %
 const html=X.errorTable(r,{input:1,output:0});
 const head=[...html.matchAll(/<th scope="col"[^>]*>([^<]+)/g)].map(m=>m[1]);assert.deepEqual(head,['pull','side','lift']);
 const body=[...html.matchAll(/<tr><th scope="row"[^>]*>([^<]+)<\/th>(.*?)<\/tr>/g)].map(m=>[m[1],...[...m[2].matchAll(/<button[^>]*>([^<]+)</g)].map(b=>b[1])]);
 assert.deepEqual(body,[['end','0.1 %','0.2 %','0.3 %'],['root','▲ 10 %','▲ 20 %','▲ 30 %']]);
 assert.equal((html.match(/class="above"/g)||[]).length,3);assert.match(html,/data-m3-rd-pair="1:2"[^>]*aria-label="root for lift: 30 %, above 1 %"/);
 assert.match(html,/data-m3-rd-pair="0:1" aria-pressed="true"/);assert.equal((html.match(/aria-pressed="true"/g)||[]).length,1);
 assert.equal(X.percent(1.8e-8),'< 0.01 %');assert.equal(X.percent(0),'0 %');assert.equal(X.percent(0.01),'1 %');
});

test('R7: the curve is the pair\'s own and ends with the range',()=>{
 for(const kind of ['heat','part']){
  const r=record(kind);
  X.outputNames(r).forEach((o,output)=>X.inputNames(r).forEach((i,input)=>{
   const c=X.keptCurve(r,{input,output});assert.deepEqual([c.output,c.input],[o,i]);
   const at=c.at.values,range=r.values.time_range?.values??[at[0],r.values.frequency_limit.served.value];assert.deepEqual([at[0],at.at(-1)],range);
   const html=X.curveHtml(r,c),lines=[...html.matchAll(/points="([^"]*)"/g)];
   const zero=(c.change??c.magnitude).values.every(v=>v===0);
   if(zero){assert.ok(html.includes(X.STRINGS.en.curve_zero));return;}
   assert.equal(lines.length,kind==='heat'?1:2);
   for(const [,points] of lines){const xs=points.split(' ').map(p=>+p.split(',')[0]);assert.equal(xs.length,at.length);assert.equal(xs[0],58);assert.equal(xs.at(-1),288);assert.ok(xs.every((x,k)=>k===0||x>=xs[k-1]));}
   const words=visible(html);assert.ok(words.includes(X.STRINGS.en.range_note));assert.ok(words.includes(o)&&words.includes(i));
   if(kind==='part')assert.equal((html.match(/m3-graph-mark/g)||[]).length,2*r.values.natural_frequency.values.length);
  }));}
 const r=record('heat');delete r.surface.curves;assert.equal(X.keptCurve(r,{input:0,output:0}),null);assert.ok(X.curveHtml(r,null).includes(X.STRINGS.en.curve_missing));
});

test('R8: the view shows the field of the chosen input with its unit',()=>{
 for(const [kind,unit] of [['heat','K'],['part','m']]){
  const r=record(kind),all=f32(r.surface.input_fields),n=r.values.inputs.length;
  for(let i=0;i<n;i++){const s=X.reducedSurface(r,i),v=f32(s.temperature);assert.deepEqual([...v],[...all.slice(i*all.length/n,(i+1)*all.length/n)]);
   assert.equal(s.temperature_max.value,r.surface.input_field_max.values[i]);assert.equal(s.temperature_max.unit,unit);assert.equal(s.curves,undefined);
   assert.equal(G.legendOf({result:r.result,document:r.document,values:null},s.field).unit,unit);}
  assert.match(X.viewNote(r,0),/^Steady answer to 1 /);}
 const free=record('part');free.values.view={field:'mode_shape_magnitude',unit:'relative',per_input:false};assert.equal(X.viewNote(free,0),X.STRINGS.en.view_mode);
 assert.equal(X.probeText({input:'power',point:[1,2,3],region:'chip',temperature_change:{value:4.91234567,unit:'K'}},'mm'),'Temperature change per unit input (power): 4.9123 K · (1, 2, 3) mm, chip');
 const chosen=new Map([[0,{input:9,output:0}],[1,{input:1,output:1}]]);assert.deepEqual(X.shownPair(chosen,0,record('heat')),{input:0,output:0});assert.deepEqual(X.shownPair(chosen,1,record('heat')),{input:1,output:1});
});

test('R9: Compare and the values-only record',()=>{
 const h=record('heat'),p=record('part');assert.equal(C.pairProblem([h,h],0,1),null);
 assert.match(C.pairProblem([h,p],0,1),/two runs of one kind; Run 2 is reduced model of a vibrating part, Run 1 is reduced heat model/);assert.match(C.pairProblem([h,{result:'mechanics-elasticity3d-run-v1'}],0,1),/one study type/);
 const rows=X.reducedCompareRows(h,h);assert.equal(rows.filter(x=>/^Estimated error: /.test(x[0])).length,4);assert.equal(rows[0][3],'0');
 for(const r of [h,p]){const v=R.valuesOnlyRecord(r);assert.equal(v.maps,'not kept');assert.equal(v.surface,undefined);assert.ok(S.isRecord(v,2));}
});

test('R10: the words in English and Korean',()=>{
 const {en,ko}=X.STRINGS;assert.deepEqual(Object.keys(ko),Object.keys(en));
 const holes=t=>(t.match(/\{\w+\}/g)||[]).sort();
 for(const [k,v] of Object.entries(ko)){assert.match(v,/[\uac00-\ud7a3]/,k);assert.deepEqual(holes(v),holes(en[k]),k);}
 const field=(key,label,value)=>`<label>${label}</label><input value="${value}">`,own=new Set(['aluminium','silicon','chip','plate','arm','z0','z1','left','tip','push','middle','power','coolant','corner','pull','side','lift','end','root']);
 const texts=[];
 for(const name of ['state_space_chip_plate','state_space_arm']){const doc=example(name);
  for(const row of X.reducedRows(doc)){texts.push(row.label,row.note);texts.push(...visible(X.settingsHtml(doc,row.key,{field,regions:['chip'],codes:['W-MODEL-ERROR']})).split('\n'));}
  const bare={...doc};delete bare.physics;const fresh=X.addReduced(bare,name.includes('chip')?X.HEAT_MODEL:X.PART_MODEL).doc;texts.push(X.reducedRows(fresh)[0].note,...visible(X.settingsHtml(fresh,'rd',{field})).split('\n'));}
 for(const kind of ['heat','part']){const r=record(kind),pair={input:0,output:0};r.values.warnings=[];texts.push(X.completeText(0,r),...visible(X.runHtml(r,{pair,live:'a',curve:X.keptCurve(r,pair)})).split('\n'));}
 const left=[];
 for(const t of new Set(texts.map(t=>t.trim()).filter(t=>/[A-Za-z]{2}/.test(t)&&!own.has(t)))){
  const k=X.reducedKorean(t);if(k===null||!/[\uac00-\ud7a3]/.test(k))left.push(t);}
 assert.deepEqual(left.filter(t=>!/^(10 W\/\(m\^2 K\) · 300 K|≤ 2 kHz|[\d. kmsHz,–-]+|aluminium · silicon|right · \(100 mm, 10 mm, 2\.5 mm\))$/.test(t)),[]);
 assert.equal(X.reducedKorean('Mesh 1 · foo'),null);assert.equal(X.reducedKorean('no such words here'),null);
});
