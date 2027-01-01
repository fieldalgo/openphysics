// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The sweep page's model, without the DOM: its words (English and Korean), the values as they are typed, and what the
// server's replies (sweep_runs.py) show: the state of a run and of each point, the numbers worth a place in the menu,
// the table and the graph. Every number shown is one the run wrote, formatted here; nothing is computed from them.

export const STRINGS=Object.freeze({
 en:Object.freeze({app:'Solve at several values',language:'Language',commands:'Document commands',points_table:'Points table',
  scope:'Solves a document whose physics are joined (heat and light, current, heat and stress, …) at several values of one quantity. It runs what simcase run does, and keeps the files on this computer.',
  example:'Example',choose:'Choose…',open_document:'Open document',save_document:'Save document',
  inputs:'What changes',no_document:'Open an example or a document.',parameter:'Value to change',pick:'Choose a value…',unpicked:'Choose the value to change; then give its values.',
  now:'In the document it is {value}.',values:'Values',how_list:'List them',how_range:'From one value to another',list:'Values, separated by commas',
  from:'From',to:'To',count:'Number of points',unit:'Unit',preview:'{n} points: {list}',preview_one:'1 point: {list}',
  checking:'Checking…',run:'Solve all points',busy:'A sweep is running. Stop it or wait to start another.',
  results:'Results',no_run:'Nothing has been solved yet.',runs:'Sweeps on this computer',remove:'Remove',stop:'Stop',stopping:'Stopping…',
  number:'Number to show',every:'Show every number',csv:'Download table (CSV)',
  reading:'Reading the document…',solving:'Point {k} of {n} ({value}): solving {physics}{step}',solving_start:'Point {k} of {n} ({value})',iteration:', step {i} of its loop',
  'run:running':'running','run:done':'finished','run:stopped':'stopped','run:failed':'ended with an error','run:interrupted':'ended with the server',
  finished:'Finished: {done} of {n} points solved in {time}.',finished_refused:'Finished: {done} of {n} points solved in {time}; {refused} could not be solved.',
  stopped:'Stopped. {done} of {n} points were solved and are kept; the others were not solved.',
  failed:'The sweep ended with an error. {done} of {n} points were solved and are kept.',
  interrupted:'Studio was closed while this sweep was running. {done} of {n} points were solved and are kept; run the sweep again for the others.',
  elsewhere:'Another Studio on this computer is solving this sweep.',
  'point:done':'solved','point:refused':'could not be solved','point:waiting':'waiting','point:solving':'solving…','point:cancelled':'not solved',
  value:'Value',state:'State',time:'Time',look:'Show',look_at:'Show point {k} ({value})',
  point:'Point {k}: {value}',why:'Why it could not be solved',place:'Where: {path}',next:'The other points are not affected.',
  numbers:'Its numbers',warnings:'What the run said',no_warnings:'The run gave no warnings.',accepted:'accepted: {reason}',pictures:'Pictures',log:'Log of the run',
  files:'Download its files (ZIP)',reused:'{physics} does not depend on the value, and was solved once.',same_document:'These files are what simcase run writes for this point.',
  graph:'{name} against {parameter}',graph_none:'No solved point has this number.',not_number:'— marks points without a result',
  told_errors:'The document is refused ({n})',told_notes:'Notes on the document ({n})',at:'at {path}',
  many:'This sweep has {points} points; this page solves at most {limit}. Run it with simcase run.',
  not_joined:'This document has one physics, or none that are joined. This page solves documents whose physics are joined by couplings.',
  not_joined_modes:'This document has optical modes alone. Classic Studio (the page at /) sweeps it.',
  empty:'Type at least one value.',bad_value:'“{text}” is not a number.',value_refused:'Value {k} ({value}): {detail}',bad_count:'The number of points is a whole number from 2 to {limit}.',bad_end:'Give both ends of the range as numbers.',
  saved:'Saved {file}.',opened:'Opened {file}.',removed:'Removed.',remove_question:'Remove this sweep and its files from this computer?',unreachable:'Studio does not answer. Is it still running?',
  seconds:'{s} s',minutes:'{m} min {s} s',hours:'{h} h {m} min',other_document:'This sweep was run on another document or other values.'}),
 ko:Object.freeze({app:'값을 바꿔 여러 번 풀기',language:'언어',commands:'문서 명령',points_table:'점 표',
  scope:'물리가 서로 이어진 문서(열과 빛, 전류와 열과 응력 등)를 값 하나를 바꿔 가며 여러 번 풉니다. simcase run과 똑같이 풀고, 파일은 이 컴퓨터에 남깁니다.',
  example:'예제',choose:'선택…',open_document:'문서 열기',save_document:'문서 저장',
  inputs:'바꿀 것',no_document:'예제나 문서를 여십시오.',parameter:'바꿀 값',pick:'값을 고르십시오…',unpicked:'바꿀 값을 고른 다음, 풀 값들을 적으십시오.',
  now:'문서에는 {value}로 적혀 있습니다.',values:'값들',how_list:'하나씩 적기',how_range:'어디부터 어디까지',list:'값(쉼표로 구분)',
  from:'처음',to:'끝',count:'점의 수',unit:'단위',preview:'점 {n}개: {list}',preview_one:'점 1개: {list}',
  checking:'확인하는 중…',run:'모든 점 풀기',busy:'지금 푸는 중인 것이 있습니다. 멈추거나 끝난 뒤에 새로 시작하십시오.',
  results:'결과',no_run:'아직 푼 것이 없습니다.',runs:'이 컴퓨터에 남은 것',remove:'지우기',stop:'멈춤',stopping:'멈추는 중…',
  number:'보일 숫자',every:'모든 숫자 보이기',csv:'표 내려받기(CSV)',
  reading:'문서를 읽는 중…',solving:'점 {n}개 중 {k}번째({value}): {physics} 푸는 중{step}',solving_start:'점 {n}개 중 {k}번째({value})',iteration:', 되풀이 {i}번째',
  'run:running':'푸는 중','run:done':'끝남','run:stopped':'멈춤','run:failed':'오류로 끝남','run:interrupted':'서버와 함께 끝남',
  finished:'끝났습니다. 점 {n}개 중 {done}개를 {time}에 풀었습니다.',finished_refused:'끝났습니다. 점 {n}개 중 {done}개를 {time}에 풀었고, {refused}개는 풀지 못했습니다.',
  stopped:'멈췄습니다. 점 {n}개 중 푼 {done}개는 남아 있고, 나머지는 풀지 않았습니다.',
  failed:'오류로 끝났습니다. 점 {n}개 중 푼 {done}개는 남아 있습니다.',
  interrupted:'푸는 동안 Studio가 꺼졌습니다. 점 {n}개 중 푼 {done}개는 남아 있습니다. 나머지를 얻으려면 다시 푸십시오.',
  elsewhere:'이 컴퓨터의 다른 Studio가 풀고 있습니다.',
  'point:done':'풀었음','point:refused':'풀지 못함','point:waiting':'기다림','point:solving':'푸는 중…','point:cancelled':'풀지 않음',
  value:'값',state:'상태',time:'걸린 시간',look:'보기',look_at:'점 {k}({value}) 보기',
  point:'점 {k}: {value}',why:'풀지 못한 까닭',place:'자리: {path}',next:'다른 점에는 영향이 없습니다.',
  numbers:'이 점의 숫자',warnings:'푸는 동안 나온 말',no_warnings:'경고가 없습니다.',accepted:'받아들임: {reason}',pictures:'그림',log:'푼 기록',
  files:'파일 내려받기(ZIP)',reused:'{physics}은(는) 바꾼 값과 상관없어 한 번만 풀었습니다.',same_document:'simcase run이 이 점에 쓰는 것과 같은 파일입니다.',
  graph:'{parameter}에 따른 {name}',graph_none:'이 숫자가 있는 점이 없습니다.',not_number:'—는 결과가 없는 점입니다',
  told_errors:'문서를 받을 수 없습니다({n})',told_notes:'문서에 대한 알림({n})',at:'자리: {path}',
  many:'점이 {points}개입니다. 이 화면은 {limit}개까지 풉니다. simcase run으로 푸십시오.',
  not_joined:'물리가 하나이거나 서로 이어지지 않은 문서입니다. 이 화면은 물리가 이어진 문서를 풉니다.',
  not_joined_modes:'광학 모드만 있는 문서입니다. 옛 Studio 화면(주소 /)에서 여러 값으로 풀 수 있습니다.',
  empty:'값을 하나 이상 적으십시오.',bad_value:'«{text}»는 숫자가 아닙니다.',value_refused:'{k}번째 값({value}): {detail}',bad_count:'점의 수는 2에서 {limit} 사이의 정수입니다.',bad_end:'처음과 끝을 숫자로 적으십시오.',
  saved:'{file}을 저장했습니다.',opened:'{file}을 열었습니다.',removed:'지웠습니다.',remove_question:'이 결과와 파일을 이 컴퓨터에서 지울까요?',unreachable:'Studio가 대답하지 않습니다. 아직 켜져 있습니까?',
  seconds:'{s}초',minutes:'{m}분 {s}초',hours:'{h}시간 {m}분',other_document:'다른 문서나 다른 값으로 푼 결과입니다.'})});
let lang='en';
export const language=()=>lang;
export function setLanguage(value){lang=STRINGS[value]?value:'en';return lang;}
export function words(key,values={}){
 const text=STRINGS[lang][key];if(text===undefined)throw new Error(`no words for ${key}`);
 return text.replace(/\{(\w+)\}/g,(all,name)=>name in values?String(values[name]):all);
}

// -- the values as they are typed
const NUMBER=/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/;
/** A typed number in the spelling the document has: '.5' is 0.5, '5.' is 5; null when it is none. */
export function numberText(text){
 const t=String(text).trim().replace(/\u2212/g,'-');if(!NUMBER.test(t))return null;
 const [,sign,whole,rest,power]=/^([+-]?)(\d*)\.?(\d*)((?:[eE][+-]?\d+)?)$/.exec(t);
 return `${sign==='-'?'-':''}${whole||'0'}${rest?`.${rest}`:''}${power}`;
}
/** The list of typed values: {values} or {problem: [words key, its values]}. */
export function typedList(text){
 const parts=String(text).split(/[\s,;]+/).filter(Boolean);
 if(!parts.length)return {problem:['empty']};
 const values=[];for(const p of parts){const n=numberText(p);if(n===null)return {problem:['bad_value',{text:p}]};values.push(n);}
 return {values};
}
export function typedRange(from,to,count,limit){
 const a=numberText(from),b=numberText(to);if(a===null||b===null)return {problem:['bad_end']};
 const c=String(count).trim();if(!/^\d+$/.test(c)||Number(c)<2||Number(c)>limit)return {problem:['bad_count',{limit}]};
 return {from:a,to:b,count:Number(c)};
}

// -- numbers and times as text
export function formatNumber(value){
 if(value===null||value===undefined)return '—';
 const size=Math.abs(value);if(value===0)return '0';
 const text=size>=1e-3&&size<1e6?String(Number(value.toPrecision(6))):value.toExponential(5).replace(/\.?0+e/,'e');
 return text.replace('e+','e');
}
export function formatTime(seconds){
 if(seconds===null||seconds===undefined)return '';
 if(seconds<60)return words('seconds',{s:seconds<10?Number(seconds.toPrecision(2)):Math.round(seconds)});
 const whole=Math.round(seconds),h=Math.floor(whole/3600),m=Math.floor(whole%3600/60);
 return h?words('hours',{h,m}):words('minutes',{m,s:whole%60});
}

// -- a run
/** The state of every point of a status or result reply: done, refused, solving, waiting or cancelled. */
export function pointStates(run){
 return run.values.map((_,k)=>{const s=run.points[k]?.status;
  if(s==='done'||s==='refused')return s;
  if(run.status!=='running')return 'cancelled';
  return run.now?.point===k?'solving':'waiting';});
}
export const countOf=(run,state)=>pointStates(run).filter(s=>s===state).length;
/** What a run says of itself in one line. */
export function runLine(run){
 const n=run.values.length,done=countOf(run,'done'),refused=countOf(run,'refused');
 if(run.status==='running'){
  if(!run.now)return words('elsewhere');
  if(run.now.stopping)return words('stopping');
  if(run.now.point===null)return words('reading');
  const k=run.now.point,at={k:k+1,n,value:run.values[k]};
  return run.now.physics.length?words('solving',{...at,physics:run.now.physics.join(', '),step:run.now.iteration?words('iteration',{i:run.now.iteration}):''}):words('solving_start',at);
 }
 const time=formatTime(run.seconds);
 if(run.status==='done')return words(refused?'finished_refused':'finished',{done,n,time,refused});
 return words(run.status,{done,n});
}
export const progressOf=run=>({max:run.values.length,value:countOf(run,'done')+countOf(run,'refused')});
export function runLabel(entry){
 const when=new Date(entry.created),shown=Number.isNaN(when.getTime())?'':when.toLocaleString(lang==='ko'?'ko-KR':'en-US',{dateStyle:'short',timeStyle:'short'});
 return [shown,entry.name,words(`run:${entry.status}`)].filter(Boolean).join(' · ');
}

// -- its numbers
// how well a solve closed its balances: rounding, which changes from point to point and says nothing of the value
const CHECKS=/residual|imbalance|error|iteration/;
export const columnLabel=([name,unit])=>name.replaceAll('_',' ').replaceAll('/',' › ')+(unit==='1'?'':` [${unit}]`);
/** The places of the columns worth a look: those whose number changes from point to point, without the checks of the
 * solve. All of them with ``every``, and when nothing else is left. */
export function shownColumns(result,every=false){
 const all=result.columns.map((_,i)=>i);if(every)return all;
 const some=all.filter(i=>{if(CHECKS.test(result.columns[i][0]))return false;
  const seen=new Set(result.rows.filter(r=>r.status==='done').map(r=>r.numbers[i]));return seen.size>1;});
 return some.length?some:all;
}
/** The number shown first: the largest value of the last physics solved, else its first that changes. */
export function firstColumn(result,places){
 const physics=i=>result.columns[i][0].split('/')[0],told=places.filter(i=>!CHECKS.test(result.columns[i][0]));
 const order=(result.solve_order??[]).flat().reverse();
 for(const name of order)for(const word of [/maximum_(von_mises_)?stress/,/maximum|largest|effective_index/,/./]){
  const hit=told.find(i=>physics(i)===name&&word.test(result.columns[i][0]));if(hit!==undefined)return hit;}
 return told[0]??places[0]??null;
}
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);
/** The graph of one number against the value: a line through the solved points in the order of the values, a cross on the
 * axis for a point that has none. SVG text without inline style. */
export function graphSvg(result,place,{chosen=null,width=640,height=300}={}){
 const label=place===null?'':columnLabel(result.columns[place]);
 const points=result.rows.map((r,k)=>({k,x:r.value,y:r.status==='done'?r.numbers[place]??null:null,status:r.status,text:result.values[k]})).sort((a,b)=>a.x-b.x);
 const real=points.filter(p=>p.y!==null);
 if(place===null||!real.length)return `<p class="note">${esc(words('graph_none'))}</p>`;
 const L=86,R=18,T=14,B=46,xs=points.map(p=>p.x),ys=real.map(p=>p.y);
 const x0=Math.min(...xs),x1=Math.max(...xs),y0=Math.min(...ys),y1=Math.max(...ys);
 const X=x=>(L+(width-L-R)*(x1>x0?(x-x0)/(x1-x0):.5)).toFixed(2),Y=y=>(T+8+(height-T-B-16)*(y1>y0?(y1-y)/(y1-y0):.5)).toFixed(2);
 const title=words('graph',{name:label,parameter:result.parameter});
 let s=`<svg viewBox="0 0 ${width} ${height}" role="img" aria-label="${esc(title)}"><title>${esc(title)}</title><rect class="frame" x="${L}" y="${T}" width="${width-L-R}" height="${height-T-B}"/>`;
 s+=`<polyline class="line" points="${real.map(p=>`${X(p.x)},${Y(p.y)}`).join(' ')}"/>`;
 for(const p of points){
  if(p.y!==null)s+=`<circle class="dot${p.k===chosen?' chosen':''}" data-sweep-dot="${p.k}" cx="${X(p.x)}" cy="${Y(p.y)}" r="${p.k===chosen?6:4}"><title>${esc(`${p.text}: ${formatNumber(p.y)}`)}</title></circle>`;
  else if(p.status==='refused')s+=`<path class="missing" data-sweep-missing="${p.k}" d="M${X(p.x)-4} ${height-B-5}l8 -8m0 8l-8 -8"><title>${esc(`${p.text}: ${words('point:refused')}`)}</title></path>`;
 }
 const t=(x,y,text,cls)=>`<text class="${cls}" x="${x}" y="${y}">${esc(text)}</text>`;
 if(y1>y0)s+=t(L-6,Number(Y(y1))+4,formatNumber(y1),'tick end');s+=t(L-6,Number(Y(y0))+4,formatNumber(y0),'tick end');
 if(x1>x0)s+=t(X(x0),height-B+15,formatNumber(x0),'tick middle');s+=t(X(x1),height-B+15,formatNumber(x1),'tick middle');
 return s+t((L+width-R)/2,height-10,`${result.parameter}${result.unit&&result.unit!=='1'?` [${result.unit}]`:''}`,'axis middle')+'</svg>';
}
export const documentName=(name,file)=>(file||`${String(name||'model').normalize('NFC').replace(/[^\p{L}\p{N}._-]+/gu,'-').replace(/^-+|-+$/g,'').slice(0,60)||'model'}.json`);
export {esc};
