// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The CAD worker lines under Installed physics load by their own request into their own element, apart from
// the provider list: one request at a time when the panel opens, nothing shown when the route fails or its
// reply cannot be read, and each answer replacing the lines, so reopening never doubles them.
const test=require('node:test'),assert=require('node:assert/strict');
let P;
// the few DOM calls the lines make: createElement, id, className, textContent, setAttribute
class Node{constructor(tag){this.tag=tag;this.id='';this.className='';this.textContent='';this.attrs={};this.children=[];}
 setAttribute(k,v){this.attrs[k]=String(v);} replaceChildren(...c){this.children=c;}}
test.before(async()=>{global.document={createElement:t=>new Node(t)};
 P=await import('../../packages/simcase/src/simcase/studio/static/workspace-providers.mjs');});
const info=(over={})=>({ok:true,found:true,source:'wheel',wheel_version:'0.0.1',simcase_version:'0.0.2',protocol:10,step_protocol:8,kernel_commit:'021f71592a29056834e713a49926b41980b15825',...over});
const panel=()=>{const listeners=[];return {open:false,listeners,addEventListener:(type,fn)=>{assert.equal(type,'toggle');listeners.push(fn);}};};

test('opening the panel makes one worker request, and its lines go to their own element',async()=>{
 const details=panel(),target=new Node('div'),requests=[];let reply=info();
 const pending=P.installWorkerInfo(details,target,async path=>{requests.push(path);if(reply instanceof Error)throw reply;return reply;});
 details.listeners[0]();assert.equal(requests.length,0,'a closing toggle requests nothing');
 details.open=true;details.listeners[0]();details.listeners[0]();await pending();
 assert.deepEqual(requests,['/api/model3d/cad/worker'],'one request at a time, and never /api/providers');
 assert.deepEqual(target.children.map(c=>c.id),['cad-worker-info','cad-worker-mismatch']);
 assert.match(target.children[0].textContent,/installed openphysics-cad-worker wheel's, version 0\.0\.1/);
 assert.ok(target.children[0].attrs['data-cad-ko'].length>0,'the Korean is carried');
 assert.equal(target.children[1].className,'validation-warning');
 // reopening replaces the lines: never doubled
 details.listeners[0]();await pending();
 assert.equal(target.children.length,2);
 reply=info({source:'variable',wheel_version:null});details.listeners[0]();await pending();
 assert.deepEqual(target.children.map(c=>c.id),['cad-worker-info'],'no warning when the wheel is not the worker run');
});

test('a failing worker route or an unreadable reply shows nothing, and leaves the provider list alone',async()=>{
 const details=panel(),lines=new Node('div'),list={textContent:'',innerHTML:''},requests=[];
 let worker=new Error('the route failed');
 const providers={providers:[{name:'openphysics-fem',version:'1',distribution:'openphysics',protocol:1,status:'available',kinds:['heat'],error:null}]};
 const request=async path=>{requests.push(path);if(path==='/api/providers')return providers;if(worker instanceof Error)throw worker;return worker;};
 const listed=P.installProviderList(details,list,request),shown=P.installWorkerInfo(details,lines,request);
 details.open=true;for(const fn of details.listeners)fn();await listed();await shown();
 assert.deepEqual(requests.sort(),['/api/model3d/cad/worker','/api/providers']);
 assert.match(list.innerHTML,/openphysics-fem/,'the list is shown whatever the worker route does');
 assert.deepEqual(lines.children,[],'nothing shown when the route fails');
 lines.replaceChildren(new Node('p'));worker={ok:true,found:'yes'};for(const fn of details.listeners)fn();await shown();
 assert.deepEqual(lines.children,[],'an unreadable reply clears the lines');
});
