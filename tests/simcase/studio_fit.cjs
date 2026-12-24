// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's parameter-fit page module (fit-model.mjs) without a server: G6 (English and Korean words, the fixed flags
// and statuses in Hangul, the fit's free messages verbatim), G13 (the number formatter's exact strings), G7's band
// rules on records built here, the spec as typed (S1) and the session's refusals. The checks on records the server
// writes (G1, G2, G5, G7, G12a, G14) are in test_studio_fit.py through studio_fit_runner.mjs.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(root+'fit-model.mjs');});
const hangul=/[\uac00-\ud7a3]/;

function record({status='converged',flags=[[],[]],band=true,conditional=[]}={}){
 const p=(name,v,se,f)=>({name,path:`materials.m.${name}`,unit:'W/(m K)',value:v,value_si:v,text:`${v} W/(m K)`,
  standard_error:se,standard_error_si:se,interval:se===null?null:[v-2*se,v+2*se],interval_si:se===null?null:[v-2*se,v+2*se],
  at_bound:f.some(x=>/^at the .* bound$/.test(x))?'upper':null,flags:f});
 return {result:M.RECORD,run:'fit-test',kind:'thermal.steady2d',document:{physics:{h:{type:'thermal.steady2d'}}},spec:{parameters:[],data:{}},
  csv_text:'name,value,unit,sigma\n',seconds:1.5,fit:{status,message:'scipy least_squares: `ftol` termination condition is satisfied.',
   parameters:[p('k',1.997436479505506,0.004163464376465737,flags[0]),p('q',19957.99840974582,52.7,flags[1])],
   residuals:[{name:'T0',result:'derived.T[0]',unit:'K',data:310,sigma:0.05,model:310.02,residual:0.4},
              {name:'T1',result:'derived.T[1]',unit:'K',data:320,sigma:0.05,model:319.99,residual:-0.2}],
   level:0.95,conditional_on:conditional,not_determined:[],correlation:[[1,0.5],[0.5,1]],strongly_correlated:[],
   singular_values:[1,0.5],cost:0.1,dof:0,sigma:'absolute',scale:null,quantile:1.96,evaluations:9,starts:[],
   jacobian:{scheme:'forward',step:1e-6,output_noise:1e-12,noise_source:'a direct solve',rule:'sqrt(output_noise)'}},
  fitted_document:null,curve:{view:'rows',x:{label:'row',unit:null,values:[0,1]},rows_x:[0,1],model:{unit:'K',values:[310.02,319.99]},
   at_rows:null,status,band:band?{half_width:[0.01,0.02],level:0.95,quantile:1.96,conditional_on:conditional,free:['k','q']}:null,
   band_reason:band?null:'not_converged',si_units:{k:'W/(m K)',q:'W/m^2'},runs:0}};
}

test('G6: every page string has an English and a Korean entry; flags and statuses in Hangul',()=>{
 assert.deepEqual(M.missingKeys('ko'),[]);
 assert.deepEqual(Object.keys(M.STRINGS.ko).sort(),Object.keys(M.STRINGS.en).sort());
 try{
  M.setLanguage('ko');
  for(const flag of M.FLAGS)assert.match(M.flagWords(flag),hangul,flag);
  for(const s of M.STATUSES)assert.match(M.statusWords(s),hangul,s);
  assert.match(M.flagWords('strongly correlated with q'),/^q.*[\uac00-\ud7a3]/);
  const r=record(),s=M.statusOf(r);
  assert.equal(s.message,r.fit.message);                      // free text verbatim, in English
  assert.match(s.messageLabel,/영어 원문/);
  assert.equal(M.flagWords('a flag this page does not know'),'a flag this page does not know');
 }finally{M.setLanguage('en');}
 assert.equal(M.flagWords('not determined'),'not determined');
});

test('G13: a value at one digit beyond the first two significant digits of its standard error',()=>{
 const f=(v,se)=>M.formatValue(v,se).text;
 assert.equal(f(1.997436479505506,0.004163464376465737),'1.99744');
 assert.equal(f(0.004163464376465737,0.004163464376465737),'0.00416');
 assert.equal(f(19957.99840974582,52.7),'19958.0');
 assert.equal(f(19957.99840974582,5270),'19960');
 assert.equal(f(2.5e-7,1.234e-9),'2.5000e-7');
 assert.equal(f(312.31,null),'312.310');
 // the full value in the record's JSON spelling (amendment 1c): shortest digits, Python's exponent form
 for(const [v,se,text] of [[1.997436479505506,0.0041,'1.997436479505506'],[19957.99840974582,52.7,'19957.99840974582'],
  [2.5e-7,1.234e-9,'2.5e-07'],[312.31,null,'312.31'],[9.999999999999999e-06,null,'9.999999999999999e-06'],[1e20,null,'1e+20']]){
  assert.equal(M.formatValue(v,se).title,text);
  assert.equal(M.formatValue(v,se,{fullPrecision:true}).text,text);
 }
 assert.equal(M.placeOf(0.001),-5);
 assert.equal(M.placeOf(1000),1);
 const rows=M.parameterRows(record());
 assert.deepEqual(rows.map(r=>[r.value.text,r.standardError.text,r.interval.map(e=>e.text)]),
  [['1.99744','0.00416',['1.98911','2.00576']],['19958.0','52.7',['19852.6','20063.4']]]);
});

test('G7: no band for a fit that did not converge, a parameter not determined or not within its bounds',()=>{
 assert.equal(M.bandReason(record()),null);
 assert.ok(M.plotOf(record()).band);
 const stopped=record({status:'not_converged'});
 assert.equal(M.bandReason(stopped).key,'band_none_not_converged');
 assert.equal(M.plotOf(stopped).band,null);                  // S9: even with a band in the record
 for(const flag of ['not determined','not determined within the bounds']){
  const r=record({flags:[[flag],[]]});
  assert.deepEqual(M.bandReason(r),{key:'band_none_not_determined',names:['k']});
  assert.equal(M.plotOf(r).band,null);
  assert.match(M.bandText(r),/No band: k/);
 }
 const bound=record({flags:[[],['at the upper bound']],conditional:['q']});
 assert.match(M.bandText(bound),/conditional on q held at the bound/);
 assert.equal(M.statusOf(record({status:'run_failed'})).messageLabel,'Error of the run (English, verbatim)');
});

test('G12a: the residuals drawn are data − model, not the fit\'s (model − data) / σ',()=>{
 const p=M.plotOf(record());
 assert.deepEqual(p.rows.map(r=>r.residual),[310-310.02,320-319.99]);
 assert.ok(p.rows[0].residual<0);
});

test('G8 reader: the conditional flag is read from the entry alone (the fit\'s amendment 2 field)',()=>{
 const r=record();
 assert.equal(M.parameterRows(r)[0].conditional,null);       // nothing withheld: no flag
 r.fit.parameters[0].conditional_on=['q'];r.fit.parameters[0].flags=['conditional on q'];
 const row=M.parameterRows(r)[0];
 assert.equal(row.conditional.text,'conditional on q');
 assert.deepEqual(row.flags,[]);                              // shown beside the interval, not twice
});

test('S1: the spec carries every text as typed',()=>{
 const spec=M.specOf({parameters:[{name:'k',path:'materials.m.k',lower:'0.5 W/(m K)',upper:'10 W/(m K)',start:'1.2345678 W/(m K)'}],result:'derived.T',level:'0.95',scheme:'central',starts:'2',maxEvaluations:''});
 assert.deepEqual(spec,{parameters:[{name:'k',path:'materials.m.k',lower:'0.5 W/(m K)',upper:'10 W/(m K)',start:'1.2345678 W/(m K)'}],
  data:{result:'derived.T'},level:0.95,jacobian:{scheme:'central'},starts:{count:2,seed:0}});
});

test('G5: a session keeps its records and refuses what is not one',()=>{
 const r=record(),text=M.writeSession({document:r.document,spec:r.spec,csvText:'a,b\n',runs:[r]});
 const back=M.readSession(text);
 assert.equal(JSON.stringify(back.runs[0]),JSON.stringify(r));
 assert.equal(back.csvText,'a,b\n');
 const doc=JSON.parse(text);delete doc.csv_text;
 assert.throws(()=>M.readSession(doc),/no CSV text/);       // S7
 assert.throws(()=>M.readSession({...JSON.parse(text),version:2}),/version 2/);
 assert.throws(()=>M.readSession({...JSON.parse(text),application:'physics2d'}),/not a parameter-fit session/);
 assert.throws(()=>M.writeSession({document:r.document,runs:[r,r,r,r,r]}),/at most 4/);
});

test('G16 reader: an interval that reaches a bound is shown beside the interval, verbatim, not in the flags column',()=>{
 const r=record({flags:[[],['interval reaches the upper bound']]});
 const row=M.parameterRows(r)[1];
 assert.deepEqual(row.reach,[{flag:'interval reaches the upper bound',text:'interval reaches the upper bound'}]);
 assert.deepEqual(row.flags,[]);
 assert.ok(row.interval);
 assert.deepEqual(M.parameterRows(record())[1].reach,[]);
 try{M.setLanguage('ko');assert.match(M.parameterRows(r)[1].reach[0].text,hangul);}finally{M.setLanguage('en');}
});

test('G17: a parameter at its bound is named beside the other intervals, in English and Korean',()=>{
 const r=record({flags:[[],['at the upper bound']]});r.fit.parameters[1].interval=null;
 const rows=M.parameterRows(r);
 assert.deepEqual(rows[0].boundNotes,['q ended at its bound; the other intervals hold only if that bound is right.']);
 assert.deepEqual(rows[1].boundNotes,[]);
 assert.deepEqual(M.parameterRows(record()).map(x=>x.boundNotes),[[],[]]);
 try{M.setLanguage('ko');assert.match(M.parameterRows(r)[0].boundNotes[0],/^q.*[\uac00-\ud7a3]/);}finally{M.setLanguage('en');}
});

test('F23 reader: an unacknowledged warning of the last run is named beside every interval; strict is sent when ticked',()=>{
 const r=record();
 r.fit.run_warnings=[{code:'W-MAGNITUDE',path:'materials.m.poisson_ratio',message:'outside the band',acknowledged:null,runs:9,last_run:true},
  {code:'W-OTHER',path:'physics.h',message:'once',acknowledged:null,runs:1,last_run:false},
  {code:'W-SEEN',path:'physics.h.x',message:'seen',acknowledged:'a model value',runs:9,last_run:true}];
 r.fit.interval_note='the interval counts the data\'s noise only';
 const rows=M.parameterRows(r);
 assert.deepEqual(rows.map(p=>p.runWarning),['unacknowledged in the last run: W-MAGNITUDE','unacknowledged in the last run: W-MAGNITUDE']);
 const lines=M.runWarningLines(r);
 assert.equal(lines.length,3);
 assert.match(lines[0],/^W-MAGNITUDE at materials\.m\.poisson_ratio \(unacknowledged\), in 9 of 9 run\(s\), the last run included: outside the band$/);
 assert.match(lines[1],/not in the last run/);assert.match(lines[2],/acknowledged: a model value/);
 assert.equal(M.intervalNoteOf(r),r.fit.interval_note);
 const bare=record();assert.deepEqual(M.parameterRows(bare).map(p=>p.runWarning),[null,null]);assert.equal(M.intervalNoteOf(bare),null);
 try{M.setLanguage('ko');assert.match(M.parameterRows(r)[0].runWarning,/[\uac00-\ud7a3]/);}finally{M.setLanguage('en');}
 assert.equal(M.specOf({parameters:[],strict:true}).strict,true);
 assert.equal('strict' in M.specOf({parameters:[]}),false);
});

test('C11 reader: a curve flagged W-FIT-CORRELATED gives its sentence and the mark beside every interval, in English and Korean',()=>{
 const MARK='too narrow if the residuals are correlated (W-FIT-CORRELATED)';
 const r=record();
 r.fit.goodness_of_fit={dof:18,chi_square:20,reduced_chi_square:1.1,probability:0.3,
  correlation:{order:'rows',d:0.557,phi:0.7215,probability:1.7e-16,method:'exact',tested:true,reason:null,flagged:true}};
 for(const p of r.fit.parameters)p.interval_warning=MARK;
 r.fit.warnings=[{code:'W-FIT-CORRELATED',path:'data',message:'…',acknowledged:null}];
 const lines=M.correlationLines(r);
 assert.equal(lines.length,2);
 assert.match(lines[0],/^the residuals are correlated in row order \(Durbin–Watson d = 0\.557/);
 assert.match(lines[0],/either the noise is correlated or the model misses a smooth trend/);
 assert.equal(lines[1],'only positive correlation is tested; negative correlation would make the intervals too wide, not too narrow');
 const rows=M.parameterRows(r);
 assert.ok(rows.every(row=>row.correlated===MARK&&row.warning===null));
 r.fit.parameters[0].interval_warning='with an estimate at a bound the interval is not a 95 % one; '+MARK;
 assert.equal(M.parameterRows(r)[0].warning,'with an estimate at a bound the interval is not a 95 % one');
 r.fit.warnings[0].acknowledged='a slow drift';
 assert.match(M.correlationLines(r)[0],/\(accepted: a slow drift\)$/);
 try{
  M.setLanguage('ko');
  const ko=M.correlationLines(r);
  assert.match(ko[0],/^잔차가 행 순서로 상관되어 있습니다/);
  assert.match(ko[0],/매끄러운 추세/);
  assert.match(ko[1],/음의 상관/);
  assert.equal(M.parameterRows(r)[1].correlated,'잔차가 상관되어 있으면 너무 좁음 (W-FIT-CORRELATED)');
 }finally{M.setLanguage('en');}
 r.fit.goodness_of_fit.correlation={...r.fit.goodness_of_fit.correlation,flagged:false};
 for(const p of r.fit.parameters)p.interval_warning=null;
 assert.deepEqual(M.correlationLines(r),['only positive correlation is tested; negative correlation would make the intervals too wide, not too narrow']);
 assert.ok(M.parameterRows(r).every(row=>row.correlated===null));
 delete r.fit.goodness_of_fit.correlation;                 // a record saved before: nothing is said
 assert.deepEqual(M.correlationLines(r),[]);
});

test('C11 reader: with several curves the flagged curve is named',()=>{
 const r=record();
 const c=(name,flagged)=>({name,goodness_of_fit:{correlation:{order:'rows',d:flagged?0.6:1.9,phi:flagged?0.7:0.05,
  probability:flagged?1e-6:0.4,method:'exact',tested:true,reason:null,flagged}}});
 r.fit.curves=[c('A',false),c('B',true)];
 r.fit.warnings=[{code:'W-FIT-CORRELATED',path:'curves[1].data',message:'…',acknowledged:'B drifts'}];
 const lines=M.correlationLines(r);
 assert.equal(lines.length,2);
 assert.match(lines[0],/^the residuals of curve B are correlated in row order/);
 assert.match(lines[0],/\(accepted: B drifts\)$/);
});

test('S3 reader: a strict fit that finished and refused keeps its refusal beside the result',()=>{
 assert.equal(M.strictRefusal({}),null);
 const r={strict_refusal:{detail:'materials.m.nu: the fit finished, then strict refused its unacknowledged warnings: W-MAGNITUDE at materials.m.nu (12 runs)',code:'E-FIT-STRICT',path:'materials.m.nu'}};
 assert.deepEqual(M.refusalLines(M.strictRefusal(r)),[r.strict_refusal.detail,M.words('refused_at',{path:'materials.m.nu'}),'E-FIT-STRICT']);
 assert.match(M.words('strict'),/finish the fit, then refuse/);
 assert.match(M.STRINGS.ko.strict_refused,/[\uac00-\ud7a3]/);
});

test('S3b reader: the selected record shows its own strict refusal and the list marks it; a session keeps it',()=>{
 const refused=record(),plain=record();
 refused.strict_refusal={detail:'data: the fit finished, then strict refused its unacknowledged warnings: W-FIT-CORRELATED at data (the fit): …',code:'E-FIT-STRICT',path:'data'};
 assert.equal(M.runLabel(refused,0),`1: ${M.statusWords(refused.fit.status)}, refused by strict`);
 assert.equal(M.runLabel(plain,1),`2: ${M.statusWords(plain.fit.status)}`);
 assert.deepEqual(M.strictLines(plain),[]);
 assert.deepEqual(M.strictLines(refused),[refused.strict_refusal.detail,M.words('refused_at',{path:'data'}),'E-FIT-STRICT']);
 const back=M.readSession(M.writeSession({document:refused.document,spec:refused.spec,csvText:refused.csv_text,runs:[refused,plain]}));
 assert.deepEqual(back.runs.map(M.strictLines),[M.strictLines(refused),[]]);
 assert.deepEqual(back.runs.map(M.runLabel),[M.runLabel(refused,0),M.runLabel(plain,1)]);
 try{M.setLanguage('ko');assert.match(M.runLabel(refused,0),/엄격이 거부함$/);}finally{M.setLanguage('en');}
});
