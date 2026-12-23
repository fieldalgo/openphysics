// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A question to a server that may be slow or gone. The answer is taken however late it comes; the seconds without one only
// count, so that a page can say that the server has not answered and may be left (`holder.unanswered` reaches SILENT).

export const ANSWER_MS=5000,SILENT=3;
/** The answer to `question()`, or its refusal. Every ANSWER_MS without one counts in `holder.unanswered`; at `after` counts
 * `silent()` is called, and `heard()` when an answer comes after that. With `again` a question that got no answer is asked once
 * more beside the first, in case it was lost, and the first answer to either is taken. Nothing is counted or called once
 * `here()` is false: the answer is then no longer this page's. */
export function ask(question,holder,{here=()=>true,again=false,after=SILENT,silent=()=>{},heard=()=>{}}={}){
 return new Promise((ok,no)=>{
  let count=0,sent=0,told=false,timer=null;
  const end=(settle,value)=>{
   if(timer===null)return;clearInterval(timer);timer=null;
   if(here()){holder.unanswered=0;if(told)heard();}
   settle(value);};
  const send=()=>{sent++;question().then(v=>end(ok,v),e=>end(no,e));};
  const wait=()=>{
   if(!here()||told)return;
   count++;holder.unanswered=Math.max(holder.unanswered,count);
   if(count>=after){told=true;holder.unanswered=SILENT;silent();}
   if(again&&sent<2)send();};
  timer=setInterval(wait,ANSWER_MS);send();
 });
}
