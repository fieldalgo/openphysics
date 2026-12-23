// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

// The installed physics providers (GET /api/providers), shown as text. A provider's
// strings are data: every one is escaped, and nothing a provider supplies is run or
// inserted as markup (docs/packages/simcase/providers.md).
import {WORKER_INFO_ROUTE,readWorkerInfo,workerInfoLine,workerMismatch} from './workspace-cad-worker-info.mjs';

const STATUSES=['available','unavailable'];
const UNREADABLE='Studio sent a provider list this page cannot read. Update Studio and retry.';
// Longer strings (an error can quote a long import message) are cut for display, never refused.
export const MAX_SHOWN=2000;
const ESCAPES={'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'};
export function escapeHtml(value){return String(value).replace(/[&<>"']/g,c=>ESCAPES[c]);}
const shown=value=>escapeHtml(value.length>MAX_SHOWN?value.slice(0,MAX_SHOWN)+'…':value);
const optionalText=value=>value===null||typeof value==='string';
// The checked list, as fresh plain objects. Only the types are checked: any string that
// providers() reports (empty, long, odd) is shown; a reply of another shape is refused.
export function readProviders(data){
 const list=data?.providers;
 if(!Array.isArray(list))throw new Error(UNREADABLE);
 return list.map(p=>{
  if(!p||typeof p!=='object'||Array.isArray(p))throw new Error(UNREADABLE);
  const {name,version,distribution,protocol,status,error,kinds}=p;
  if(typeof name!=='string'||!optionalText(version)||!optionalText(distribution)||!(protocol===null||Number.isInteger(protocol))||!STATUSES.includes(status)||!optionalText(error)||!Array.isArray(kinds)||!kinds.every(k=>typeof k==='string'))throw new Error(UNREADABLE);
  if((status==='unavailable')!==(error!==null))throw new Error(UNREADABLE);
  return {name,version,distribution,protocol,status,error,kinds:[...kinds]};
 });
}
const muted=text=>`<span class="muted">${text}</span>`;
const cell=(value,missing='unknown')=>`<td>${value===null||value===''?muted(missing):shown(value)}</td>`;
// A table of the checked list: name, version, distribution, status and physics kinds,
// and the error of an unavailable provider on its own row.
export function providersHtml(list){
 if(list.length===0)return '<p class="muted">No physics providers are installed.</p>';
 const rows=list.map(p=>`<tr class="provider-${p.status}">${cell(p.name,'unnamed')}${cell(p.version)}${cell(p.distribution)}<td>${p.status==='available'?'Available':'Unavailable'}</td>${cell(p.kinds.length?p.kinds.map(k=>k===''?'(unnamed)':k).join(', '):null,'none')}</tr>`+(p.error===null?'':`<tr class="provider-error"><td colspan="5">${shown(p.error)}</td></tr>`)).join('');
 return `<table class="providers"><thead><tr><th scope="col">Provider</th><th scope="col">Version</th><th scope="col">Distribution</th><th scope="col">Status</th><th scope="col">Physics kinds</th></tr></thead><tbody>${rows}</tbody></table>`;
}
// The CAD worker lines under the providers (GET /api/model3d/cad/worker): where the worker Studio runs comes from,
// what a reply must carry and the versions, then a warning when the worker wheel is another release than simcase.
// Each element holds its English and, in data-cad-ko, its Korean; a reply this page cannot read adds nothing.
export function workerInfoElements(info){
 if(!info)return [];
 const line=(t,id,cls)=>{const p=document.createElement('p');p.id=id;if(cls)p.className=cls;p.textContent=t.en;p.setAttribute('data-cad-ko',t.ko);return p;};
 const out=[line(workerInfoLine(info),'cad-worker-info',null)],warn=workerMismatch(info);
 if(warn)out.push(line(warn,'cad-worker-mismatch','validation-warning'));
 return out;
}
// Lists the providers into `target` each time `details` opens (one request at a time).
// A failure is shown as text; `request` is solverApi, whose error carries the reply's detail.
export function installProviderList(details,target,request){
 let pending=null;
 const load=async()=>{
  target.textContent='Listing installed physics…';
  try{target.innerHTML=providersHtml(readProviders(await request('/api/providers')));}
  catch(error){target.textContent='Installed physics could not be listed: '+(error?.message||'the request failed.');}
 };
 details.addEventListener('toggle',()=>{if(details.open&&!pending)pending=load().finally(()=>{pending=null;});});
 return ()=>pending;
}
// Shows the CAD worker lines in their own `target` beside the provider list each time `details` opens, one
// request at a time and apart from the list's own request, so a slow or failing worker route never touches
// the list. Each answer replaces the lines; a route that fails, or a reply this page cannot read, leaves none.
export function installWorkerInfo(details,target,request){
 let pending=null;
 const load=async()=>{
  let info=null;
  try{info=readWorkerInfo(await request(WORKER_INFO_ROUTE));}catch{info=null;}
  target.replaceChildren(...workerInfoElements(info));
 };
 details.addEventListener('toggle',()=>{if(details.open&&!pending)pending=load().finally(()=>{pending=null;});});
 return ()=>pending;
}
