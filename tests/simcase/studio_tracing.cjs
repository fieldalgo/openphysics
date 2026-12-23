// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's Particles and rays page without a server: its words in both languages (T10), the paths up to a time and the
// markers (T2, T12), the empty values (T5), the colours, the picked path and the numbers in words. The comparison with a
// real run is in test_studio_tracing.py; the drawing itself in tools/studio_browser/tracing_browser.mjs.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
let T,M,KO;
test.before(async()=>{
 T=await import(root+'workspace-tracing.mjs');M=await import(root+'model3d-model.mjs');KO=await import(root+'workspace-cad-ko.mjs');
});
test.afterEach(()=>T.setLanguage('en'));
const read=name=>fs.readFileSync(path.join(__dirname,root,name),'utf8');
const b64=(Type,values)=>Buffer.from(new Type(values).buffer).toString('base64');
const STATUSES=['completed','stopped','escaped','reflection_limit','speed_limit','lost'];
/** Four particles, three output times (0, 1, 2 s): 0 moves on, 1 stops at 1 s, 2 escapes at 0.5 s, 3 reaches a limit. */
function record(){
 const none={wall_action:'escape',stopped:0,escaped:0,arrival_time:null,arrival_speed:null};
 const at=v=>({minimum:{value:v,unit:'s'},mean:{value:v,unit:'s'},maximum:{value:v,unit:'s'}});
 const speed=v=>({minimum:{value:v,unit:'m/s'},mean:{value:v,unit:'m/s'},maximum:{value:v,unit:'m/s'}});
 return {result:T.RECORD,kind:T.DRAG,what:'particles',total:4,count_by_status:{completed:1,stopped:1,escaped:1,reflection_limit:1,speed_limit:0,lost:0},
  count_not_arrived:2,arrivals:{floor:{...none,wall_action:'stop',stopped:1,arrival_time:at(1),arrival_speed:speed(2)},side:{...none,escaped:1,arrival_time:at(0.5),arrival_speed:speed(1)},roof:none},
  release_names:['a','b'],statuses:STATUSES,boundary_names:['floor','side','roof'],time:[0,1,2],
  paths:{count:4,id:b64(Uint32Array,[0,1,2,3]),release:b64(Uint32Array,[0,0,1,1]),status:b64(Uint32Array,[0,1,2,3]),boundary:b64(Int32Array,[-1,0,1,-1]),
   value:b64(Float64Array,[2,1,0.5,1.5]),end_speed:b64(Float64Array,[1,0,1,0]),points:12,speed_scale:2,speed:b64(Uint16Array,[0,65535,0,0,0,65535,0,0,0,0,0,0]),
   position:b64(Float32Array,[0,0,0, 1,0,0, 2,0,0, 3,0,0,  0,0,1, 1,0,2, 2,0,1, 3,0,1,  0,0,2, 1,0,2, 2,0,1, 3,0,1.5])},
  surface:{nodes:b64(Float32Array,[0,0,0, 4,0,0, 0,2,0, 0,0,2]),triangles:b64(Uint32Array,[0,1,2]),groups:[{name:'floor',kind:'boundary',first:0,count:1}]},
  diagnostics:[],summary:[]};
}
function rays(){
 const r=record();r.kind=T.RAYS;r.what='rays';r.time=null;r.total=2;
 r.paths={count:2,id:b64(Uint32Array,[0,1]),release:b64(Uint32Array,[0,1]),status:b64(Uint32Array,[1,2]),boundary:b64(Int32Array,[0,1]),value:b64(Float64Array,[0.02,0.03]),
  points:5,offsets:b64(Uint32Array,[0,3,5]),position:b64(Float32Array,[0,0,0, 1,0,0, 1,1,0, 0,0,1, 2,0,1])};
 return r;
}

test('T10: every word of the page is there in English and Korean, and every word is used',()=>{
 assert.deepEqual(T.wordKeys('ko'),T.wordKeys('en'));
 const source=read('workspace-tracing-view.mjs')+read('workspace-tracing.mjs');
 for(const key of T.wordKeys('en')){
  T.setLanguage('en');const en=T.words(key);T.setLanguage('ko');const ko=T.words(key);
  assert.ok(en&&ko,key);
  if(!['none','where'].includes(key))assert.match(ko,/[\uac00-\ud7a3]/,key);
  const holes=s=>[...s.matchAll(/\{(\w+)\}/g)].map(m=>m[1]).sort();
  const raw=read('workspace-tracing.mjs').match(new RegExp(`[ ,{]${key}:'((?:[^'])*)'`,'g')).map(holes);
  assert.equal(raw.length,2,key);assert.deepEqual(raw[0],raw[1],key);
  if(!/^[sa]_/.test(key))assert.ok(source.split(`'${key}'`).length>1,`${key} is not used`);
 }
 for(const s of STATUSES.concat('path_limit','interaction_limit'))assert.notEqual(T.statusWords(s),'s_'+s);
});

test('T10: the card and its note have Korean words',async()=>{
 const A=await import(root+'workspace-applications.mjs'),source=read('workspace-applications.mjs'),ko=read('workspace-cad-ko.mjs');
 const card=source.split('\n').find(l=>l.includes("id:'tracing'"));
 for(const key of ['title','status','description','scope']){const text=card.match(new RegExp(`${key}:'([^']*)'`))[1];assert.ok(ko.includes(JSON.stringify(text)+': "'),text);}
 const note=source.match(/'(Particles and rays: [^']*)'/)[1];assert.ok(ko.includes(JSON.stringify(note)+': "'));
 assert.ok(A);assert.ok(KO);
});

test('T2: a path is drawn up to its end and no further, and an ended particle keeps its marker there',()=>{
 const m=T.modelOf(record()),s=T.segments(m);
 assert.deepEqual([...s.indices],[0,4,1,5,2,6,3,7, 4,8,7,11]);
 assert.deepEqual(s.upTo,[0,8,12]);
 assert.deepEqual(T.markers(m,0),{moving:[0,1,2,3],stopped:[],escaped:[],ended:[]});
 assert.deepEqual(T.markers(m,1),{moving:[4,7],stopped:[5],escaped:[6],ended:[]});
 assert.deepEqual(T.markers(m,2),{moving:[8],stopped:[9],escaped:[10],ended:[11]});
 const r=T.modelOf(rays());
 assert.deepEqual([...T.segments(r).indices],[0,1,1,2,3,4]);assert.deepEqual(T.markers(r,0),{moving:[],stopped:[2],escaped:[4],ended:[]});
});

test('T5: a boundary nobody reached reads a dash, and every status is counted',()=>{
 const t=T.arrivalTable(record());
 assert.deepEqual(t.rows.map(r=>r.cells),[['floor','stop','1','0','1 s, 1 s, 1 s','2 m/s, 2 m/s, 2 m/s'],['side','escape','0','1','500 ms, 500 ms, 500 ms','1 m/s, 1 m/s, 1 m/s'],['roof','escape','0','0','—','—']]);
 assert.deepEqual(T.statusRows(record()).map(x=>x[1]),['1','1','1','1','0','0']);
 assert.equal(T.notArrivedText(record()),'2 of 4 reached no wall.');
});

test('T4: the notice says how many of how many are drawn, in both languages',()=>{
 const r={total:10000,paths:{count:2000}};
 assert.equal(T.drawnText(r),'2000 of 10000 paths are drawn; the tables count all 10000.');
 T.setLanguage('ko');assert.match(T.drawnText(r),/^전체 10000개 중 2000개를 그림/);
 assert.equal(T.drawnText({total:4,paths:{count:4}}),'전체 4개를 모두 그림.');
});

test('T4: at a chosen boundary the page says how many of its arrivals are drawn',()=>{
 const r=record(),m=T.modelOf(r);
 assert.equal(T.drawnAtText(r,m,0),'floor: 1 of 1 arrivals are drawn.');assert.equal(T.drawnAtText(r,m,2),'roof: 0 of 0 arrivals are drawn.');
 r.arrivals.side.escaped=7;T.setLanguage('ko');assert.equal(T.drawnAtText(r,m,1),'side: 도착 7개 중 1개를 그림.');
});

test('colours: by status, release and speed; a chosen boundary leaves the others grey; rays offer no speed',()=>{
 const m=T.modelOf(record()),row=(a,r)=>[...a.slice(3*r,3*r+3)];
 const s=T.colours(m,'status');assert.deepEqual(row(s,9),T.statusColour('stopped'));assert.notDeepEqual(row(s,9),row(s,10));
 const g=T.colours(m,'release');assert.deepEqual(row(g,0),row(g,1));assert.notDeepEqual(row(g,1),row(g,2));
 const v=T.colours(m,'speed');assert.deepEqual(row(v,1),T.speedColour(1));assert.deepEqual(row(v,0),T.speedColour(0));
 const h=T.colours(m,'status',0);assert.deepEqual(row(h,9),T.statusColour('stopped'));assert.deepEqual(row(h,8),row(h,10));
 assert.deepEqual(T.colouringsOf(T.modelOf(rays())),['status','release']);
});

test('the nearest path within ten pixels is picked, and only at the time shown',()=>{
 const m=T.modelOf(record()),cam=M.viewCamera({half_extent_m:m.halfExtent},'iso'),frame=M.frameOf(cam,600,400);
 const at=row=>T.project(frame,[0,1,2].map(c=>m.position[3*row+c]-m.centre[c]));
 for(const [k,rows] of [[0,[0,1,2,3]],[2,[8,9,10,11]]])rows.forEach((row,i)=>assert.equal(T.nearest(m,frame,k,...at(row)),i));
 const [a,b]=[at(0),at(4)],mid=[(a[0]+b[0])/2,(a[1]+b[1])/2];
 assert.equal(T.nearest(m,frame,1,...mid),0);assert.equal(T.nearest(m,frame,0,...mid),null);
 assert.equal(T.nearest(m,frame,2,-100,-100),null);
});

test('a path in words: its release and number there, its end and its place',()=>{
 const m=T.modelOf(record());m.first=[0,2];
 assert.deepEqual(T.describe(m,2,1),['Point 0 of release b: left through a boundary at side.','Ended at 500 ms','speed 1 m/s','position 2 m, 0 m, 1 m']);
 assert.match(T.describe(m,1,0).join(' '),/at 0 s still moving/);
 const doc={physics:{x:{type:T.DRAG,releases:{a:{grid:{counts:[3,2]}},b:{position:[[0,0,0]]},c:{position:[[0,0,0]]}}}}};
 assert.deepEqual(T.firstOfReleases(doc),[0,6,7]);
});

test('quantities keep four digits and a prefix between 1 and 1000',()=>{
 for(const [v,u,s] of [[3.3716e-9,'s','3.372 ns'],[0.02396,'m','23.96 mm'],[4,'s','4 s'],[0,'s','0 s'],[5.9311e6,'m/s','5.931e+6 m/s'],[3.249e-4,'m/s','3.249e-4 m/s'],[0.5,'m/s','0.5 m/s'],[null,'s','—'],[0.99999,'s','1 s'],[-0.002,'m','-2 mm']])assert.equal(T.quantity(v,u),s);
});

test('another record or document type is refused in words',()=>{
 assert.throws(()=>T.modelOf({result:'other'}),/not one of the Particles and rays page/);
 assert.throws(()=>T.entryOf({physics:{f:{type:'flow.stokes2d'}}}),/flow\.stokes2d/);
 assert.throws(()=>T.entryOf({}),/—/);
});
