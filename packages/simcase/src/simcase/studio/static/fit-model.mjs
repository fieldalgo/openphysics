// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The parameter-fit page's model, without the DOM: its words (English and Korean), the one number formatter, what a
// studio-fit-run-v1 record (written by fit_runs.py) shows: statuses, flags, the parameter table, the data, the model
// curve, the band and the residuals, and the page's sessions. Every number shown is the record's own, formatted here;
// the page computes nothing of the fit except the residual data − model of each row.

export const RECORD='studio-fit-run-v1';
export const APPLICATION='fit';
export const SESSION_VERSION=1;
export const MAX_RUNS=4;
export const FLAGS=Object.freeze(['at the lower bound','at the upper bound','not determined','not determined within the bounds',
 'interval reaches the lower bound','interval reaches the upper bound']);
/** The fit's flags shown beside the interval they qualify (amendment 1d), not in the flags column. */
export const BESIDE_INTERVAL=/^(conditional on |interval reaches the (lower|upper) bound$)/;
export const STATUSES=Object.freeze(['converged','not_converged','run_failed']);
/** A flag that withholds the band (amendment 1, point 2; amendment 1b, section 2). */
export const NO_BAND_FLAGS=Object.freeze(['not determined','not determined within the bounds']);

export const STRINGS=Object.freeze({
 en:Object.freeze({app:'Parameter fit',title:'Fit document values to measured data',
  scope:'Fits physics and material values of a thermal.steady2d or mechanics.elasticity2d document to the rows of a CSV file with simcase.fit, one fit at a time.',
  example:'Example',choose:'Choose…',open_document:'Open document',open_session:'Open session',save_session:'Save session',
  language:'Language',full_precision:'Full precision',parameters:'Parameters',leaf:'Value',name:'Name',lower:'Lower',upper:'Upper',
  start:'Start',start_default:'document value {value}',refused_leaf:'not a fit parameter',data:'Data',csv:'CSV (name,value,unit,sigma)',
  open_csv:'Open CSV file',result_list:'Summary list (data.result)',settings:'Settings',level:'Level',scheme:'Finite differences',
  starts:'Starts',max_evaluations:'Most runs per start',run:'Fit',running:'Fitting… {runs} run(s)',cancel:'Cancel',
  cancelled:'The fit was cancelled; nothing was kept.',refused:'Refused',refused_at:'at {path}',csv_line:'CSV line {line}',
  no_document:'Open an example or a document.',checking:'Checking…',ready:'Ready: {rows} row(s), {n} parameter(s).',
  status:'Status',message:'Message from simcase.fit (English, verbatim)',run_error:'Error of the run (English, verbatim)',
  fit_done:'Fit {n} finished: {status} after {runs} run(s), {seconds} s.',fit_other_document:'A fit of the document open before finished ({status}); it is not added to this document\'s runs.',cancelling:'Cancelling as soon as the fit has started…',runs_list:'Fits',
  plot:'Data and model',residuals:'Residuals (data − model)',x_rows:'row',x_segment:'distance along the probe line ({unit})',
  model_curve:'model at the fitted values',model_last:'model at the last point (not converged)',data_points:'data ± σ',
  band:'Band',show_band:'Show the band',band_label:'{level} confidence band of the model (linearized, not a prediction band)',
  band_conditional:'conditional on {names} held at the bound',band_none_not_converged:'No band: the fit did not converge.',
  band_none_not_determined:'No band: {names} not determined by the data, or not within the bounds; a band would look exact where the data say nothing.',
  band_none_free:'No band: every parameter is at a bound.',no_curve:'No curve: the fit has no point to draw.',
  value:'Value',unit:'Unit',standard_error:'Standard error',interval:'{level} interval',flags:'Flags',conditional:'conditional on {names}',
  correlation:'Correlation',strongly_correlated:'strongly correlated (|ρ| > 0.99)',identifiability:'What the data determine',
  singular_values:'Singular values: {values}',direction:'Not determined: {combo} (singular value ratio {ratio})',
  identifiability_given:'As the fit reports it',jacobian:'Jacobian: {scheme}, step {step} of each range ({rule}); output noise {noise} from {source}',
  cost:'Cost {cost}; {m} row(s); σ {sigma}; {dof} degree(s) of freedom',scale:'s² = {scale} (σ estimated from the residuals)',
  runs_seconds:'{runs} run(s) in {seconds} s',starts_table:'Starts',start_row:'start {i}: {status}, cost {cost}, {runs} run(s)',
  stale:'Fit {n} was run on another document, spec or CSV',current:'Fit {n} was run on these inputs',
  saved:'Saved {file}',opened:'Opened {file}',
  'status:converged':'converged','status:not_converged':'not converged','status:run_failed':'run failed',
  'flag:at the lower bound':'at the lower bound','flag:at the upper bound':'at the upper bound','flag:not determined':'not determined',
  'flag:not determined within the bounds':'not determined within the bounds','flag:strongly correlated with':'strongly correlated with {name}',
  'flag:interval reaches the lower bound':'interval reaches the lower bound','flag:interval reaches the upper bound':'interval reaches the upper bound',
  goodness:'Goodness of fit',chi_square:'χ² = {chi} with {dof} degree(s) of freedom; reduced χ² = {reduced}; probability {p}',
  residual_sd:'residual standard deviation s = {s} {unit} with {dof} degree(s) of freedom (σ not given)',
  misfit:'the residuals are larger than sigma explains; the intervals assume that the model is right',
  bound_note:'{name} ended at its bound; the other intervals hold only if that bound is right.',
  level_note:'{text}',
  left_out_heading:'Points left out',left_out_hint:'Tick a row to leave it out of the fit and say why; the CSV stays as it is.',
  leave_out:'Leave out',reason:'Reason',reason_needed:'Give a reason for each point left out.',
  left_out_some:'Points left out (not in the fit): {k} of {m} — {items}',left_out_none:'Points left out: none of {m}',
  left_out_item:'{name} (line {line}): {reason}',left_out_item_no_line:'{name}: {reason}',left_out_marker:'left out: {reason}',
  strict:'Strict: finish the fit, then refuse a warning nobody acknowledged',strict_refused:'Strict refused this finished fit',strict_mark:', refused by strict',run_warnings:'Warnings of the runs',
  correlated:'the residuals{of} are correlated in row order (Durbin–Watson d = {d}, lag-1 correlation about {phi}, p = {p}): either the noise is correlated or the model misses a smooth trend in the data; the intervals assume independent residuals and a right model, and are too narrow then',
  correlated_of:' of curve {name}',correlated_acknowledged:' (accepted: {reason})',
  correlated_tail:'only positive correlation is tested; negative correlation would make the intervals too wide, not too narrow',
  correlated_mark:'too narrow if the residuals are correlated (W-FIT-CORRELATED)',
  run_warning_line:'{code} at {path} ({said}), in {runs} of {total} run(s){last}: {message}',unacknowledged:'unacknowledged',
  acknowledged:'acknowledged: {reason}',last_included:', the last run included',last_not:', not in the last run',
  beside_warning:'unacknowledged in the last run: {codes}'}),
 ko:Object.freeze({app:'매개변수 맞춤',title:'문서의 값을 측정 데이터에 맞춤',
  scope:'thermal.steady2d 또는 mechanics.elasticity2d 문서의 물리 값과 재료 값을 simcase.fit으로 CSV 파일의 행에 맞춥니다. 한 번에 하나씩 맞춥니다.',
  example:'예제',choose:'선택…',open_document:'문서 열기',open_session:'세션 열기',save_session:'세션 저장',
  language:'언어',full_precision:'전체 자릿수',parameters:'매개변수',leaf:'값',name:'이름',lower:'하한',upper:'상한',
  start:'시작값',start_default:'문서 값 {value}',refused_leaf:'맞춤 매개변수가 아님',data:'데이터',csv:'CSV (name,value,unit,sigma)',
  open_csv:'CSV 파일 열기',result_list:'요약 목록 (data.result)',settings:'설정',level:'신뢰 수준',scheme:'유한 차분',
  starts:'시작점 수',max_evaluations:'시작점당 최대 실행 수',run:'맞춤',running:'맞추는 중… 실행 {runs}회',cancel:'취소',
  cancelled:'맞춤을 취소했습니다. 아무것도 남지 않습니다.',refused:'거부됨',refused_at:'위치 {path}',csv_line:'CSV {line}번째 줄',
  no_document:'예제나 문서를 여세요.',checking:'확인 중…',ready:'준비됨: 행 {rows}개, 매개변수 {n}개.',
  status:'상태',message:'simcase.fit의 메시지(영어 원문)',run_error:'실행 오류(영어 원문)',
  fit_done:'맞춤 {n} 끝: 실행 {runs}회 후 {status}, {seconds}초.',fit_other_document:'앞서 열었던 문서의 맞춤이 끝났습니다({status}). 이 문서의 맞춤 목록에는 넣지 않습니다.',cancelling:'맞춤이 시작되는 대로 취소합니다…',runs_list:'맞춤 목록',
  plot:'데이터와 모델',residuals:'잔차(데이터 − 모델)',x_rows:'행',x_segment:'탐침 선을 따른 거리 ({unit})',
  model_curve:'맞춘 값에서의 모델',model_last:'마지막 점에서의 모델(수렴하지 않음)',data_points:'데이터 ± σ',
  band:'신뢰대',show_band:'신뢰대 보이기',band_label:'모델의 {level} 신뢰대(선형화, 예측대가 아님)',
  band_conditional:'{names}를 경계에 고정한 조건부',band_none_not_converged:'신뢰대 없음: 맞춤이 수렴하지 않았습니다.',
  band_none_not_determined:'신뢰대 없음: {names}는 데이터로 정해지지 않거나 범위 안에서 정해지지 않습니다. 데이터가 아무것도 말하지 않는 곳에서 신뢰대가 정확해 보일 것입니다.',
  band_none_free:'신뢰대 없음: 모든 매개변수가 경계에 있습니다.',no_curve:'곡선 없음: 맞춤에 그릴 점이 없습니다.',
  value:'값',unit:'단위',standard_error:'표준오차',interval:'{level} 구간',flags:'표시',conditional:'{names}에 대한 조건부',
  correlation:'상관계수',strongly_correlated:'강한 상관(|ρ| > 0.99)',identifiability:'데이터가 정하는 것',
  singular_values:'특잇값: {values}',direction:'정해지지 않음: {combo}(특잇값 비 {ratio})',
  identifiability_given:'맞춤이 보고한 그대로',jacobian:'야코비안: {scheme}, 각 범위의 {step} 걸음({rule}); 출력 잡음 {noise}, 출처 {source}',
  cost:'비용 {cost}; 행 {m}개; σ {sigma}; 자유도 {dof}',scale:'s² = {scale}(잔차로 추정한 σ)',
  runs_seconds:'실행 {runs}회, {seconds}초',starts_table:'시작점',start_row:'시작점 {i}: {status}, 비용 {cost}, 실행 {runs}회',
  stale:'맞춤 {n}은 다른 문서, 명세 또는 CSV로 실행했습니다',current:'맞춤 {n}은 이 입력으로 실행했습니다',
  saved:'{file} 저장함',opened:'{file} 열었음',
  'status:converged':'수렴','status:not_converged':'수렴하지 않음','status:run_failed':'실행 실패',
  'flag:at the lower bound':'하한에 있음','flag:at the upper bound':'상한에 있음','flag:not determined':'정해지지 않음',
  'flag:not determined within the bounds':'범위 안에서 정해지지 않음','flag:strongly correlated with':'{name}와 강한 상관',
  'flag:interval reaches the lower bound':'구간이 하한에 닿음','flag:interval reaches the upper bound':'구간이 상한에 닿음',
  goodness:'맞음의 정도',chi_square:'χ² = {chi}, 자유도 {dof}; 축소 χ² = {reduced}; 확률 {p}',
  residual_sd:'잔차 표준편차 s = {s} {unit}, 자유도 {dof} (σ 없음)',
  misfit:'잔차가 σ로 설명되는 것보다 큽니다. 구간은 모델이 옳다고 가정합니다',
  bound_note:'{name}이(가) 경계에서 끝났습니다. 다른 구간은 그 경계가 옳을 때만 성립합니다.',
  level_note:'{text}',
  left_out_heading:'제외한 점',left_out_hint:'행을 표시하면 맞춤에서 빼고 이유를 적습니다. CSV는 그대로 둡니다.',
  leave_out:'제외',reason:'이유',reason_needed:'제외한 점마다 이유를 적으세요.',
  left_out_some:'제외한 점 (맞춤에 쓰지 않음): {m}개 중 {k}개 — {items}',left_out_none:'제외한 점: {m}개 중 없음',
  left_out_item:'{name} ({line}행): {reason}',left_out_item_no_line:'{name}: {reason}',left_out_marker:'제외: {reason}',
  strict:'엄격: 맞춤을 끝낸 뒤, 아무도 인정하지 않은 경고를 거부',strict_refused:'엄격이 끝난 이 맞춤을 거부함',strict_mark:', 엄격이 거부함',run_warnings:'실행의 경고',
  correlated:'{of}잔차가 행 순서로 상관되어 있습니다(Durbin–Watson d = {d}, 지연 1 상관 약 {phi}, p = {p}): 잡음이 상관되어 있거나 모델이 데이터의 매끄러운 추세를 놓칩니다. 구간은 잔차가 독립이고 모델이 옳다고 가정하므로 그때는 너무 좁습니다',
  correlated_of:'곡선 {name}의 ',correlated_acknowledged:' (받아들임: {reason})',
  correlated_tail:'양의 상관만 검사합니다. 음의 상관은 구간을 너무 좁게가 아니라 너무 넓게 만듭니다',
  correlated_mark:'잔차가 상관되어 있으면 너무 좁음 (W-FIT-CORRELATED)',
  run_warning_line:'{code}, 위치 {path} ({said}), 실행 {total}회 중 {runs}회{last}: {message}',unacknowledged:'인정되지 않음',
  acknowledged:'인정됨: {reason}',last_included:', 마지막 실행 포함',last_not:', 마지막 실행에는 없음',
  beside_warning:'마지막 실행에서 인정되지 않은 경고: {codes}'}),
});

let LANG='en';
export const setLanguage=lang=>{if(!STRINGS[lang])throw new Error(`No words in ${JSON.stringify(lang)}; the page has ${Object.keys(STRINGS).join(', ')}.`);LANG=lang;};
export const language=()=>LANG;
export const words=(key,vars={})=>String(STRINGS[LANG][key]??STRINGS.en[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
/** The keys missing from a language, against English (G6). */
export const missingKeys=lang=>Object.keys(STRINGS.en).filter(k=>!(k in STRINGS[lang]));

const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const isNumber=v=>typeof v==='number'&&Number.isFinite(v);

// -- numbers: the page's one formatter (G1, G13)
/** The shortest text that reads back as the record's float. */
export function full(v){
 if(!isNumber(v))return '—';
 const a=Math.abs(v);
 if(v!==0&&(a<1e-4||a>=1e16)){
  const [m,e]=v.toExponential().split('e'),n=Number(e);
  return `${m}e${n<0?'-':'+'}${String(Math.abs(n)).padStart(2,'0')}`;
 }
 return String(v);
}
/** floor(log10 |x|), corrected for the rounding of Math.log10. */
export function decade(x){
 let p=Math.floor(Math.log10(Math.abs(x)));
 if(10**(p+1)<=Math.abs(x))p++;
 if(10**p>Math.abs(x))p--;
 return p;
}
/** The decimal place (as a power of ten) a value with this standard error is rounded at: one digit beyond the first
 * two significant digits of the standard error (amendment 1b, section 4), or null without one. */
export const placeOf=se=>isNumber(se)&&se>0?decade(se)-2:null;
/** A number rounded at the place 10^q, without an exponent unless |v| < 1e-4 or ≥ 1e9. */
export function atPlace(v,q){
 if(!isNumber(v))return '—';
 if(v!==0&&(Math.abs(v)<1e-4||Math.abs(v)>=1e9)){
  const rounded=Number(v.toExponential(Math.max(0,decade(v)-q)));
  return rounded.toExponential(Math.max(0,decade(rounded)-q));
 }
 if(q>=0){const s=10**q,r=Math.round(v/s)*s;return (Object.is(r,-0)?0:r).toFixed(0);}
 return v.toFixed(-q);
}
/** {text, title} of a value with its standard error (null for none), at the page's precision. */
export function formatValue(v,se=null,{fullPrecision=false}={}){
 if(!isNumber(v))return {text:'—',title:''};
 const title=full(v);
 if(fullPrecision)return {text:title,title};
 const q=placeOf(se);
 return {text:q===null?v.toPrecision(6):atPlace(v,q),title};
}
/** The fit's sentence when the residuals are larger than σ explains (simcase.fit's MISFIT_WORDS, a line of
 * report()); the page shows it when the record's report holds it, and decides nothing itself. */
export const MISFIT='the residuals are larger than sigma explains; the intervals assume that the model is right';
/** A number shown on its own (a cost, a step, a ratio): 6 significant digits, the full value as its title. */
export const formatNumber=(v,{fullPrecision=false}={})=>formatValue(v,null,{fullPrecision});

// -- words of the fit's fixed texts (Korean for the fixed flags and the statuses only)
export const statusWords=status=>STATUSES.includes(status)?words(`status:${status}`):String(status);
export function flagWords(flag){
 if(FLAGS.includes(flag))return words(`flag:${flag}`);
 const corr=/^strongly correlated with (.+)$/.exec(flag);
 if(corr)return words('flag:strongly correlated with',{name:corr[1]});
 const cond=/^conditional on (.+)$/.exec(flag);
 if(cond)return words('conditional',{names:cond[1]});
 return flag;
}
/** The API's per-parameter conditional flag (fit amendment 2: ``conditional_on`` in the entry), or null. */
export function conditionalOf(entry){
 const names=entry?.conditional_on;
 return Array.isArray(names)&&names.length?{names:names.slice(),text:words('conditional',{names:names.join(', ')})}:null;
}
/** The flags shown in the flags column: the entry's own, less the conditional flag (shown beside the interval). */
export const shownFlags=entry=>(entry?.flags??[]).filter(f=>!BESIDE_INTERVAL.test(f)).map(f=>({flag:f,text:flagWords(f)}));
/** The fit's sentence that an interval is not at its stated level (``interval_warning`` of the entry, written by
 * simcase.fit when an estimate is at a bound), verbatim, or null; the page decides nothing about it. */
export const intervalWarningOf=entry=>{
 if(typeof entry?.interval_warning!=='string'||!entry.interval_warning)return null;
 const parts=entry.interval_warning.split('; ').filter(part=>part!==CORRELATED_MARK);
 return parts.length?parts.join('; '):null;
};
/** The fit's mark that an interval is too narrow if the residuals are correlated (W-FIT-CORRELATED), in the page's
 * language, or null; the page shows it only where the fit's ``interval_warning`` carries it. */
export const CORRELATED_MARK='too narrow if the residuals are correlated (W-FIT-CORRELATED)';
export const correlatedMarkOf=entry=>typeof entry?.interval_warning==='string'&&entry.interval_warning.split('; ').includes(CORRELATED_MARK)?words('correlated_mark'):null;
/** The fit's flags that reach a bound, shown beside the interval (amendment 1d), verbatim from the entry. */
export const reachFlags=entry=>(entry?.flags??[]).filter(f=>/^interval reaches the (lower|upper) bound$/.test(f)).map(f=>({flag:f,text:flagWords(f)}));

// -- records
export function checkRecord(r,what='The record'){
 if(!isObject(r)||r.result!==RECORD)fail(`${what} is not a ${RECORD} record.`);
 for(const key of ['run','kind','document','spec','csv_text','fit'])if(r[key]===undefined)fail(`${what} has no ${key}.`);
 if(!isObject(r.fit)||!STATUSES.includes(r.fit.status))fail(`${what}'s fit has no status of ${STATUSES.join(', ')}.`);
 if(!Array.isArray(r.fit.parameters)||!Array.isArray(r.fit.residuals))fail(`${what}'s fit has no parameters or residuals.`);
 if(r.curve!==null&&r.curve!==undefined){
  const c=r.curve;
  if(!['segment','rows'].includes(c.view)||!Array.isArray(c.x?.values)||!Array.isArray(c.model?.values)||c.x.values.length!==c.model.values.length)
   fail(`${what}'s curve has a view, x values and as many model values.`);
  if(c.band&&(!Array.isArray(c.band.half_width)||c.band.half_width.length!==c.model.values.length))fail(`${what}'s band has one half-width per curve point.`);
  if(!Array.isArray(c.rows_x)||c.rows_x.length!==r.fit.residuals.length)fail(`${what}'s curve places every row.`);
 }
 return r;
}

/** The status block: the status in words, the fit's message verbatim and labelled, what is withheld (G7). */
export function statusOf(r){
 const f=r.fit;
 return {status:f.status,text:statusWords(f.status),message:f.message,
  messageLabel:f.status==='run_failed'?words('run_error'):words('message'),
  intervals:f.status==='converged',curve:!!r.curve&&f.status!=='run_failed'};
}

/** Why the band is withheld (null when it is drawn): not converged; a parameter not determined or not determined
 * within its bounds; every parameter at a bound. The page checks the record itself, not only the server's word. */
export function bandReason(r){
 const f=r.fit;
 if(f.status!=='converged')return {key:'band_none_not_converged',names:[]};
 const names=f.parameters.filter(p=>(p.flags??[]).some(x=>NO_BAND_FLAGS.includes(x))).map(p=>p.name);
 for(const d of f.not_determined??[])for(const n of d.parameters??[])if(!names.includes(n))names.push(n);
 if(names.length)return {key:'band_none_not_determined',names};
 if(!r.curve?.band)return {key:r.curve?.band_reason==='no_free_parameter'?'band_none_free':'band_none_not_converged',names:[]};
 return null;
}
export function bandText(r){
 const why=bandReason(r);
 if(why)return words(why.key,{names:why.names.join(', ')});
 const b=r.curve.band,level=`${formatNumber(100*b.level).text.replace(/\.?0+$/,'')} %`;
 return words('band_label',{level})+(b.conditional_on?.length?`; ${words('band_conditional',{names:b.conditional_on.join(', ')})}`:'');
}

/** What the plot draws, in the result's SI unit: the rows (x, data, σ, model, residual data − model), the curve and
 * the band (lower and upper), all from the record (G2, G12a, G14). */
export function plotOf(r,{band=true}={}){
 const f=r.fit,c=r.curve;
 if(!c)return null;
 const rows=f.residuals.map((row,i)=>({name:row.name,x:c.rows_x[i],data:row.data,sigma:row.sigma,model:row.model,
  residual:row.data-row.model}));
 const curve=c.x.values.map((x,i)=>({x,y:c.model.values[i]}));
 const drawn=band&&!bandReason(r)?c.band.half_width.map((h,i)=>({x:c.x.values[i],lower:c.model.values[i]-h,upper:c.model.values[i]+h,half:h})):null;
 return {view:c.view,unit:c.model.unit,xLabel:c.view==='segment'?words('x_segment',{unit:c.x.unit}):words('x_rows'),
  rows,curve,band:drawn,label:f.status==='converged'?words('model_curve'):words('model_last'),
  left:(Array.isArray(f.left_out)?f.left_out:[]).map((e,i)=>({name:e.name,reason:e.reason,data:e.value_si,
   x:c.left_out?.[i]?.x??null})).filter(q=>isNumber(q.x)&&isNumber(q.data))};
}

const esc=s=>String(s).replace(/[&<>"']/g,ch=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[ch]);
/** The plot and the residual panel below it, on one x axis, as SVG markup (no inline style). */
export function plotSvg(p,{width=640,height=420}={}){
 if(!p)return `<p class="note" data-fit-no-curve>${esc(words('no_curve'))}</p>`;
 const padL=64,right=12,top=12,mainH=Math.round(height*0.62),gap=34,resTop=top+mainH+gap,resH=height-resTop-34;
 const left=p.left??[];
 const xs=[...p.curve.map(q=>q.x),...p.rows.map(q=>q.x),...left.map(q=>q.x)],x0=Math.min(...xs),x1=Math.max(...xs);
 const ys=[...p.curve.map(q=>q.y),...p.rows.flatMap(q=>q.sigma?[q.data-q.sigma,q.data+q.sigma]:[q.data]),...left.map(q=>q.data)];
 if(p.band)ys.push(...p.band.flatMap(b=>[b.lower,b.upper]));
 const y0=Math.min(...ys),y1=Math.max(...ys);
 const rs=p.rows.flatMap(q=>q.sigma?[q.residual-q.sigma,q.residual+q.sigma]:[q.residual]),rmax=Math.max(...rs.map(Math.abs),0)||1;
 const X=x=>padL+(width-padL-right)*(x1>x0?(x-x0)/(x1-x0):0.5);
 const Y=y=>top+mainH*(y1>y0?(y1-y)/(y1-y0):0.5);
 const R=v=>resTop+resH*(0.5-v/(2*rmax));
 const n=v=>v.toFixed(2);
 let s=`<svg class="fit-plot" viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(`${words('plot')}; ${words('residuals')}`)}">`;
 s+=`<rect class="fit-frame" x="${padL}" y="${top}" width="${width-padL-right}" height="${mainH}"/>`;
 if(p.band){
  const upper=p.band.map(b=>`${n(X(b.x))},${n(Y(b.upper))}`),lower=p.band.slice().reverse().map(b=>`${n(X(b.x))},${n(Y(b.lower))}`);
  s+=`<polygon class="fit-band" data-fit-band points="${upper.concat(lower).join(' ')}"/>`;
 }
 s+=`<polyline class="fit-curve" data-fit-curve points="${p.curve.map(q=>`${n(X(q.x))},${n(Y(q.y))}`).join(' ')}"/>`;
 p.rows.forEach((q,i)=>{
  if(q.sigma)s+=`<line class="fit-bar" data-fit-bar="${i}" x1="${n(X(q.x))}" x2="${n(X(q.x))}" y1="${n(Y(q.data-q.sigma))}" y2="${n(Y(q.data+q.sigma))}"/>`;
  s+=`<circle class="fit-point" data-fit-point="${i}" cx="${n(X(q.x))}" cy="${n(Y(q.data))}" r="3.5"><title>${esc(`${q.name}: ${full(q.data)} ${p.unit}`)}</title></circle>`;
 });
 left.forEach((q,i)=>{
  s+=`<circle class="fit-left-out" data-fit-left-out="${i}" cx="${n(X(q.x))}" cy="${n(Y(q.data))}" r="4"><title>${esc(`${q.name}: ${words('left_out_marker',{reason:q.reason})}`)}</title></circle>`;
 });
 s+=`<rect class="fit-frame" x="${padL}" y="${resTop}" width="${width-padL-right}" height="${resH}"/>`;
 s+=`<line class="fit-zero" x1="${padL}" x2="${width-right}" y1="${n(R(0))}" y2="${n(R(0))}"/>`;
 p.rows.forEach((q,i)=>{
  if(q.sigma)s+=`<line class="fit-bar" x1="${n(X(q.x))}" x2="${n(X(q.x))}" y1="${n(R(q.residual-q.sigma))}" y2="${n(R(q.residual+q.sigma))}"/>`;
  s+=`<circle class="fit-residual" data-fit-residual="${i}" cx="${n(X(q.x))}" cy="${n(R(q.residual))}" r="3"><title>${esc(`${q.name}: ${full(q.residual)} ${p.unit}`)}</title></circle>`;
 });
 const t=(x,y,text,cls='fit-tick')=>`<text class="${cls}" x="${n(x)}" y="${n(y)}">${esc(text)}</text>`;
 s+=t(4,top+10,`${formatNumber(y1).text} ${p.unit}`)+t(4,top+mainH,formatNumber(y0).text);
 s+=t(4,resTop+10,`+${formatNumber(rmax).text}`)+t(4,resTop+resH,`−${formatNumber(rmax).text}`);
 s+=t(padL,resTop-8,words('residuals'),'fit-axis');
 s+=t(padL,height-18,formatNumber(x0).text)+t(width-right-60,height-18,formatNumber(x1).text)+t(padL+(width-padL-right)/2-60,height-4,p.xLabel,'fit-axis');
 return s+'</svg>';
}

/** The codes of the last run's unacknowledged warnings (``run_warnings`` of the fit), each once, in order. */
export function unacknowledgedOf(f){
 const out=[];for(const w of f?.run_warnings??[])if(w.last_run&&w.acknowledged===null&&!out.includes(w.code))out.push(w.code);
 return out;
}
/** One line per warning of the fit's runs: code, path, acknowledgement, how many runs gave it; its message verbatim. */
export const runWarningLines=r=>(r.fit.run_warnings??[]).map(w=>words('run_warning_line',{code:w.code,path:w.path,
 said:w.acknowledged===null?words('unacknowledged'):words('acknowledged',{reason:w.acknowledged}),runs:w.runs,total:r.fit.evaluations,
 last:w.last_run?words('last_included'):words('last_not'),message:w.message}));
/** The fit's note on what its interval leaves out (a document fit), verbatim, or null. */
export const intervalNoteOf=r=>typeof r.fit.interval_note==='string'&&r.fit.interval_note?r.fit.interval_note:null;

/** The parameter table: each entry's value, standard error and interval in its unit or in SI, its flags and the
 * API's conditional flag beside the interval; no interval where the fit gives none (G1, G7, G8, G13). */
export function parameterRows(r,{units={},fullPrecision=false}={}){
 const f=r.fit,si=r.curve?.si_units??{},level=`${formatNumber(100*f.level).text.replace(/\.?0+$/,'')} %`;
 const atBound=f.parameters.filter(p=>(p.flags??[]).some(x=>x==='at the lower bound'||x==='at the upper bound')).map(p=>p.name);
 const codes=unacknowledgedOf(f),runWarning=codes.length?words('beside_warning',{codes:codes.join(', ')}):null;
 return f.parameters.map(p=>{
  const inSi=units[p.name]==='si',suffix=inSi?'_si':'',unit=inSi?(si[p.name]||p.unit):p.unit;
  const v=p[`value${suffix}`],se=p[`standard_error${suffix}`],iv=p[`interval${suffix}`];
  const opt={fullPrecision};
  return {name:p.name,unit,units:[p.unit,...(si[p.name]&&si[p.name]!==p.unit?[si[p.name]]:[])],
   value:formatValue(v,se,opt),standardError:se===null||se===undefined?null:formatValue(se,se,opt),
   interval:Array.isArray(iv)?iv.map(e=>formatValue(e,se,opt)):null,intervalLabel:words('interval',{level}),
   conditional:conditionalOf(p),reach:reachFlags(p),warning:intervalWarningOf(p),correlated:correlatedMarkOf(p),runWarning,
   boundNotes:Array.isArray(iv)?atBound.filter(n=>n!==p.name).map(n=>words('bound_note',{name:n})):[],flags:shownFlags(p)};
 });
}

/** The correlation matrix with the fit's strongly correlated pairs marked. */
export function correlationRows(r){
 const f=r.fit,names=f.parameters.map(p=>p.name),strong=new Set((f.strongly_correlated??[]).map(c=>c.pair.join('\u0000')));
 if(!f.correlation)return null;
 return names.map((a,i)=>({name:a,cells:names.map((b,j)=>{const v=f.correlation[i][j];
  return {text:v===null?'—':v.toFixed(6),title:full(v),strong:strong.has(`${a}\u0000${b}`)||strong.has(`${b}\u0000${a}`)};})}));
}

/** What the data determine, as the record holds it: the fit's ``identifiability`` block (amendment 2 of the fit: the
 * ratio and threshold, shown character for character), else its singular values and not-determined directions. */
export function identifiabilityLines(r){
 const f=r.fit,out=[];
 if(isObject(f.identifiability)){
  out.push(words('identifiability_given'));
  for(const [k,v] of Object.entries(f.identifiability))out.push(`${k}: ${isNumber(v)?full(v):Array.isArray(v)?v.map(x=>isNumber(x)?full(x):String(x)).join(', '):JSON.stringify(v)}`);
 }else if(f.singular_values?.length)out.push(words('singular_values',{values:f.singular_values.map(full).join(', ')}));
 for(const d of f.not_determined??[])
  out.push(words('direction',{combo:Object.entries(d.scaled??{}).map(([k,v])=>`${formatNumber(v).text} ${k}`).join(' + '),ratio:full(d.ratio)}));
 return out;
}

/** The goodness of fit as the record's ``goodness_of_fit`` holds it (no arithmetic of the page). */
export function goodnessLines(r){
 const g=r.fit.goodness_of_fit;
 if(!isObject(g))return [];
 if(isNumber(g.reduced_chi_square))return [words('chi_square',{chi:formatNumber(g.chi_square).text,dof:g.dof,reduced:formatNumber(g.reduced_chi_square).text,p:formatNumber(g.probability).text})];
 if(isNumber(g.residual_standard_deviation))return [words('residual_sd',{s:formatNumber(g.residual_standard_deviation).text,unit:r.fit.residuals[0]?.unit??'',dof:g.dof})];
 return [];
}
/** The line of the points the reader left out, from the record's fit alone: which, how many of all the rows given,
 * and why (the reasons verbatim). A fit without a left_out list (simcase-fit-v1, saved before) left none out. */
export function leftOutLine(r){
 const f=r.fit,left=Array.isArray(f.left_out)?f.left_out:[],m=f.residuals.length+left.length;
 if(!left.length)return words('left_out_none',{m});
 const items=left.map(e=>e.line!==null&&e.line!==undefined?words('left_out_item',{name:e.name,line:e.line,reason:e.reason})
  :words('left_out_item_no_line',{name:e.name,reason:e.reason}));
 return words('left_out_some',{k:left.length,m,items:items.join('; ')});
}
/** Each curve's test of correlation in row order (``goodness_of_fit.correlation``, the curve's own with several
 * curves): a sentence per flagged curve with the record's numbers, and, when any curve was tested, the sentence that
 * only positive correlation is tested. */
export function correlationLines(r){
 const f=r.fit,several=(f.curves??[]).length>1;
 const entries=several?f.curves.map(c=>({name:c.name,c:c.goodness_of_fit?.correlation})):[{name:null,c:f.goodness_of_fit?.correlation}];
 const accepted=new Map((f.warnings??[]).filter(w=>w.code==='W-FIT-CORRELATED').map(w=>[w.path,w.acknowledged]));
 const out=[];
 entries.forEach((e,i)=>{
  if(!isObject(e.c)||!e.c.flagged)return;
  const reason=accepted.get(several?`curves[${i}].data`:'data');
  out.push(words('correlated',{of:several?words('correlated_of',{name:e.name}):'',d:formatNumber(e.c.d).text,
   phi:formatNumber(e.c.phi).text,p:formatNumber(e.c.probability).text})+(reason?words('correlated_acknowledged',{reason}):''));
 });
 if(entries.some(e=>isObject(e.c)&&e.c.tested))out.push(words('correlated_tail'));
 return out;
}
/** The misfit sentence when the record's report() text holds it, else null. */
export const misfitOf=r=>typeof r.report==='string'&&r.report.split('\n').some(l=>l.trim()===MISFIT)?words('misfit'):null;
/** The Jacobian line, the cost line and the starts, as report() states them. */
export function summaryLines(r){
 const f=r.fit,j=f.jacobian,out=[];
 if(j)out.push(words('jacobian',{scheme:j.scheme,step:full(j.step),rule:j.rule,noise:full(j.output_noise),source:j.noise_source}));
 if(isNumber(f.cost))out.push(words('cost',{cost:formatNumber(f.cost).text,m:f.residuals.length,sigma:f.sigma,dof:f.dof??'—'}));
 if(isNumber(f.scale))out.push(words('scale',{scale:formatNumber(f.scale).text}));
 out.push(words('runs_seconds',{runs:f.evaluations,seconds:formatNumber(r.seconds).text}));
 return out;
}
export const startLines=r=>(r.fit.starts??[]).map(s=>words('start_row',{i:s.start,status:statusWords(s.status),cost:isNumber(s.cost)?formatNumber(s.cost).text:'—',runs:s.runs}));

// -- inputs: the request the page sends
/** Base64 of bytes (a Uint8Array), as the run and check routes read the CSV. */
export function base64Of(bytes){let s='';for(let i=0;i<bytes.length;i+=0x8000)s+=String.fromCharCode(...bytes.subarray(i,i+0x8000));return btoa(s);}
export const utf8=text=>new TextEncoder().encode(text);
/** The spec the page sends: the chosen parameters (texts as typed) and the settings; no rounding of any text (S1). */
export function specOf({parameters,result='',level=null,scheme='forward',starts=null,maxEvaluations=null,leftOut=[],strict=false}){
 const spec={parameters:parameters.map(p=>{const e={name:p.name,path:p.path,lower:p.lower,upper:p.upper};
  if(p.start!==undefined&&p.start!==null&&String(p.start).trim()!=='')e.start=p.start;return e;}),data:{}};
 if(result&&result.trim())spec.data.result=result.trim();
 if(level!==null&&level!=='')spec.level=Number(level);
 if(scheme&&scheme!=='forward')spec.jacobian={scheme};
 if(starts!==null&&starts!==''&&Number(starts)>1)spec.starts={count:Number(starts),seed:0};
 if(maxEvaluations!==null&&maxEvaluations!=='')spec.max_evaluations=Number(maxEvaluations);
 if(leftOut.length)spec.left_out=leftOut.map(e=>({row:e.row,reason:e.reason}));
 if(strict)spec.strict=true;
 return spec;
}
/** The row names of a CSV text, in order (the column "name"; a quoted field may hold commas), for the left-out list. */
export function csvNames(text){
 const lines=String(text??'').replace(/^\ufeff/,'').split(/\r?\n/),cells=line=>{const out=[];let cur='',q=false;
  for(let i=0;i<line.length;i++){const ch=line[i];if(q){if(ch==='"'&&line[i+1]==='"'){cur+='"';i++;}else if(ch==='"')q=false;else cur+=ch;}
   else if(ch==='"')q=true;else if(ch===','){out.push(cur);cur='';}else cur+=ch;}
  out.push(cur);return out;};
 let k=0;while(k<lines.length&&!lines[k].trim())k++;
 if(k>=lines.length)return [];
 const col=cells(lines[k]).indexOf('name');if(col<0)return [];
 const out=[];for(let i=k+1;i<lines.length;i++){if(!lines[i].trim())continue;const c=cells(lines[i]);if(c[col])out.push({name:c[col],line:i+1});}
 return out;
}
/** A refusal in the page's words: detail, its path and, for a CSV row, the CSV line. */
/** A strict fit that finished and then refused (fit amendment 6): the refusal the record keeps beside its result. */
export function strictRefusal(r){return isObject(r?.strict_refusal)?r.strict_refusal:null;}
/** The lines of the strict refusal of record ``r``, shown whenever that record is selected (fit amendment 6c, R3). */
export const strictLines=r=>strictRefusal(r)?refusalLines(strictRefusal(r)):[];
/** The list's label of record ``r``, the i-th fit: its number, its status, and the strict mark. */
export const runLabel=(r,i)=>`${i+1}: ${statusWords(r.fit.status)}${strictRefusal(r)?words('strict_mark'):''}`;

export function refusalLines(e){
 if(!e)return [];
 const out=[e.detail??String(e)];
 if(e.path)out.push(words('refused_at',{path:e.path}));
 if(e.line)out.push(words('csv_line',{line:e.line}));
 if(e.code)out.push(e.code);
 return out;
}

// -- canonical text: a record names the inputs it ran on
export function canonicalJson(value){
 if(Array.isArray(value))return `[${value.map(canonicalJson).join(',')}]`;
 if(isObject(value))return `{${Object.keys(value).sort().map(k=>`${JSON.stringify(k)}:${canonicalJson(value[k])}`).join(',')}}`;
 return JSON.stringify(value);
}
const withoutData=spec=>{const s=JSON.parse(JSON.stringify(spec));delete s.data;delete s.max_evaluations;return s;};
/** Whether a record was run on these inputs (its document, its spec apart from the page's data and budget, its CSV). */
export const matches=(r,{doc,spec,csvText})=>!!r&&canonicalJson(r.document)===canonicalJson(doc)&&
 canonicalJson(withoutData(r.spec))===canonicalJson(withoutData(spec))&&r.csv_text===csvText&&
 (r.spec.data?.result??'')===(spec.data?.result??'');

// -- sessions: {format, version, application: 'fit', document, spec, csv_text, runs}
const SESSION_KEYS=['format','version','application','document','spec','csv_text','runs'];
export function writeSession({document,spec,csvText,runs=[]}){
 if(!isObject(document))fail('A fit session has a document.');
 if(runs.length>MAX_RUNS)fail(`A fit session keeps at most ${MAX_RUNS} fits.`);
 runs.forEach((r,i)=>checkRecord(r,`Fit ${i+1} of the session`));
 return JSON.stringify({format:'openphysics-studio-session',version:SESSION_VERSION,application:APPLICATION,document,
  spec:spec??null,csv_text:csvText??'',runs},null,1)+'\n';
}
export function readSession(text){
 const doc=typeof text==='string'?JSON.parse(text):text;
 if(!isObject(doc)||doc.format!=='openphysics-studio-session'||doc.application!==APPLICATION)fail('This file is not a parameter-fit session.');
 if(doc.version!==SESSION_VERSION)fail(`This parameter-fit session is version ${JSON.stringify(doc.version)}; this Studio reads version ${SESSION_VERSION}.`);
 const unknown=Object.keys(doc).find(k=>!SESSION_KEYS.includes(k));if(unknown!==undefined)fail(`Unknown key ${JSON.stringify(unknown)} in the parameter-fit session.`);
 if(!isObject(doc.document))fail('The parameter-fit session has no document.');
 if(typeof doc.csv_text!=='string')fail('The parameter-fit session has no CSV text.');
 const runs=doc.runs??[];
 if(!Array.isArray(runs)||runs.length>MAX_RUNS)fail(`The parameter-fit session holds at most ${MAX_RUNS} fits.`);
 runs.forEach((r,i)=>checkRecord(r,`Fit ${i+1} of the session`));
 return {document:doc.document,spec:doc.spec,csvText:doc.csv_text,runs};
}
export const sessionFileName=(title,when=new Date())=>`${String(title||'fit').toLowerCase().replace(/[^a-z0-9]+/g,'-').replace(/^-|-$/g,'')||'fit'}-fit-session-${when.toISOString().slice(0,16).replace(/[-:T]/g,'')}.json`;
