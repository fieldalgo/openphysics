// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's spinning component (workspace-model3d-rotating.mjs) and how a run ended (workspace-run-state.mjs): the
// criteria RS2 to RS6, RS8, RS13 and RS16 of the page's functions, registered before the implementation (2026-12-23).
const {test,before}=require('node:test');const assert=require('node:assert/strict');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let V,S,R,E,C,T,TR;
before(async()=>{[V,S,R,E,C,T,TR]=await Promise.all(['workspace-model3d-wave','workspace-model3d-session','workspace-model3d-rotating','workspace-model3d-recovery','workspace-document-route','workspace-run-state','workspace-model3d-transient'].map(n=>import(`${STATIC}${n}.mjs`)));});
const RPM=Math.PI/30,b64=values=>Buffer.from(Float32Array.from(values).buffer).toString('base64');
const f32=t=>{const b=Buffer.from(t,'base64');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const document=(entry={})=>({openphysics:'0.3',name:'rotor',geometry:{version:1,components:{c:{dimension:'3d',length_unit:'mm',domain:{xmin:0,xmax:10,ymin:0,ymax:10,zmin:0,zmax:100},background:{material:null},features:[]}}},
 materials:{steel:{youngs_modulus:'200 GPa',poisson_ratio:0.3,mass_density:'7850 kg/m^3'}},
 physics:{rotor:{type:'mechanics.rotating_modes3d',supports:{z0:'fixed'},rotation_axis:[0,0,1],position:['5 mm','5 mm','0 mm'],angular_velocity:{unit:'rpm',values:[0,30000,60000]},mode_count:2,element_order:2,...entry}},mesh:{element_size:'5 mm'}});
/** Three speeds of two modes on four surface nodes: at rest, below and above the critical speed 49000 rpm. */
function record({axisymmetric=true,shapes=true,critical=true,unstable=false,outside=null,warnings=null}={}){
 const speeds=[0,30000,60000].map(x=>x*RPM),row=(k,frequency,whirl,seen,direction,why)=>({angular_velocity:speeds[k],stable:!(unstable&&k===2),static_deformation_in_range:outside===null||k<outside,unstable_static_modes:0,
  frequency,growth_rate:[unstable&&k===2?12.5:0,0],mode_stable:[!(unstable&&k===2),true],whirl,stationary_frequency:axisymmetric?seen:[null,null],stationary_direction:axisymmetric?direction:[null,null],stationary_absent:axisymmetric?why:[2,2]});
 const values={run:'h3d-00000000d001',frame:'rotating',axisymmetric_rotor:axisymmetric,mode_count:2,speeds:[row(0,[814.587246,814.589703],[0,0],[null,null],[null,null],[0,0]),
   row(1,[316.487305,1312.69171],[0.99998,-0.99998],[816.487305,812.69171],['forward','backward'],[null,null]),row(2,[181.611812,1810.79704],[-0.9999,-0.3],[818.388188,null],['forward',null],[null,1])],
  stationary_absent_reasons:['the body is at rest: both frames are the same','the mode is no circular whirl','the document does not declare axisymmetric_rotor'],unstable_speeds:unstable?[speeds[2]]:[],
  critical_speed_count:critical?1:0,critical_speeds:critical?[{angular_velocity:49061.6*RPM,relative_residual:3.06e-10}]:[],
  static_deformation:{form:'small',first_speed_outside_range:outside===null?null:{value:speeds[outside],unit:'rad/s'},note:''},mode_shape_speed:shapes?{value:speeds[1],unit:'rad/s'}:null,element_order:2,mesh:{nodes:8,tetrahedra:6}};
 const phi=Array.from({length:2*4*6},(_,i)=>Math.sin(1+i)*0.7),u=Array.from({length:12},(_,i)=>i*1e-7);
 return {result:R.ROTATING_RECORD,run:values.run,document:document(),document_sha256:'',values,mesh:{nodes:8,tetrahedra:6},maps:'kept',...(warnings?{warnings}:{}),
  surface:{positions:b64([0,0,0, .01,0,0, 0,.01,0, .01,.01,.1]),indices:Buffer.from(Uint32Array.from([0,1,2,1,3,2]).buffer).toString('base64'),counts:{vertices:4,triangles:2},origin_m:[0,0,0],
   ...(shapes?{rotating_mode_shapes:b64(phi),rotating_mode_shape_max:{values:[1.5,1.6],unit:'relative'},static_displacement:b64(u),static_displacement_max:{value:1e-6,unit:'m'}}:{field:null})}};
}
const LARGE={code:'W-LARGE-STATIC-DEFORMATION',path:'physics.rotor.angular_velocity',message:'at 3141.59 rad/s …',acknowledged:null};
const show=(r,state={},shown={},language='en')=>R.rotatingSections(r,{...R.openState(r),...state},{mode:1,field:'mode_shape_magnitude',...shown},language);
const cells=(html,id)=>[...new RegExp(`id="${id}"[\\s\\S]*?<tbody>([\\s\\S]*?)</tbody>`).exec(html)[1].matchAll(/<tr[^>]*>([\s\S]*?)<\/tr>/g)].map(m=>[...m[1].matchAll(/<t[hd][^>]*>([^<]*)</g)].map(x=>x[1]));

test('the document opens on the 3D page; a value keeps the form it is written in',()=>{
 let doc=document();assert.equal(C.documentRoute(doc),'model3d');assert.equal(V.waveOf(doc).type,R.ROTATING);assert.throws(()=>V.addWave(document({}),'nothing'),/Not a kind/);
 const e=d=>d.physics.rotor;
 assert.deepEqual(e(R.setValue(doc,'speeds','0, 1500, 3000 rpm')).angular_velocity,{unit:'rpm',values:[0,1500,3000]});assert.equal(e(R.setValue(doc,'speeds','3000 rpm')).angular_velocity,'3000 rpm');
 assert.equal(e(R.setValue(doc,'speeds','-5 Hz')).angular_velocity,'-5 Hz');          // whether it may be so is the engine's to say
 for(const bad of ['','1, 2','a rpm','1 rpm, 2 rpm'])assert.throws(()=>R.setValue(doc,'speeds',bad),/numbers separated by commas/);
 assert.deepEqual(e(R.setValue(doc,'axis','0, 1, -1')).rotation_axis,[0,1,-1]);assert.deepEqual(e(R.setValue(doc,'point','1 mm, 2 mm, 0 mm')).position,['1 mm','2 mm','0 mm']);
 assert.throws(()=>R.setValue(doc,'point','1, 2, 3'),/lengths with units/);
 assert.equal(e(R.setValue(doc,'critical_speed_count','3')).critical_speed_count,3);assert.ok(!('critical_speed_count' in e(R.setValue(R.setValue(doc,'critical_speed_count','3'),'critical_speed_count',''))));
 assert.equal(e(R.setValue(doc,'shape_speed','30000 rpm')).mode_shape_speed,'30000 rpm');assert.ok(!('mode_shape_speed' in e(R.setValue(doc,'shape_speed',''))));
 assert.equal(e(R.setStaticForm(doc,'large')).static_deformation,'large');assert.equal(e(R.setAxisymmetric(doc,true)).axisymmetric_rotor,true);
 assert.deepEqual(e(R.setSupport(doc,'z1','roller')).supports,{z0:'fixed',z1:'roller'});assert.deepEqual(e(R.removeSupport(doc,'z0')).supports,{});
 assert.deepEqual(doc,document());                                                     // no setter changes the document it is given
 doc=document({traction:{z1:['1 Pa','0 Pa','0 Pa']},prestress_supports:{z0:'fixed'}});
 assert.deepEqual(e(R.setValue(doc,'mode_count','4')).traction,e(doc).traction);
});

test('supports by component are shown, count as supports and stay as the file has them',()=>{
 const doc=document({prescribed_displacement:{x0:{y:'0 mm',z:'0 mm'},x1:{x:'0 mm'}},prestress_displacement:{'stack.sub.x1':{x:'0 mm'}}});delete doc.physics.rotor.supports;
 const rows=V.waveRows(doc),of=k=>rows.find(r=>r.key===k);
 assert.equal(of('wave').note,'');assert.ok(rows.every(r=>!r.problem));                    // not "not set: add a support"
 assert.deepEqual(rows.filter(r=>/component/.test(r.key)).map(r=>[r.key,r.label,r.note]),[['wave:component_support:x0',R.STRINGS.en.component_support,'x0 · y, z'],
  ['wave:component_support:x1',R.STRINGS.en.component_support,'x1 · x'],['wave:static_component:stack.sub.x1',R.STRINGS.en.static_component,'stack.sub.x1 · x']]);
 for(const key of ['prescribed_displacement','prestress_displacement'])assert.ok(R.KEPT.includes(key),key);
 const held=d=>[d.physics.rotor.prescribed_displacement,d.physics.rotor.prestress_displacement];
 for(const next of [R.setValue(doc,'mode_count','4'),R.setSupport(doc,'z1','fixed'),R.removeSupport(R.setSupport(doc,'z1','fixed'),'z1')])assert.deepEqual(held(next),held(doc));
 for(const [path,key] of [['prescribed_displacement.x0.y','component_support:x0'],['prescribed_displacement.x1','component_support:x1'],['prestress_displacement.stack.sub.x1.x','static_component:stack.sub.x1'],['prescribed_displacement','']])
  assert.deepEqual([...R.markedRotatingRows(`physics.rotor.${path}`)],[key?`wave:${key}`:'wave'],path);
 const bare=document();delete bare.physics.rotor.supports;assert.equal(V.waveRows(bare).find(r=>r.key==='wave').problem,true);
});

test('the tree has its Korean, row by row, and the same keys',()=>{
 const doc=document({prescribed_displacement:{x0:{y:'0 mm'}},prestress_displacement:{x1:{x:'0 mm'}},prestress_supports:{z1:'roller'},gauge_pressure:{z1:'1 Pa'},static_deformation:'large'});
 const rows=V.waveRows(doc).filter(r=>r.key!=='wave:material');assert.ok(rows.length>12);
 for(const r of rows)assert.match(r.labelKo,/[가-힣]/,r.key);
 const of=k=>rows.find(r=>r.key===k);assert.equal(of('wave:component_support:x0').labelKo,'성분별 지지');assert.equal(of('wave:static').noteKo,'큼(large)');assert.equal(of('wave:static_support:z1').noteKo,'z1 · 롤러');
 const bare=document();delete bare.physics.rotor.supports;const first=V.waveRows(bare)[0];assert.deepEqual([first.note,first.noteKo,first.problem],['not set: add a support','미설정: 지지를 추가하세요',true]);
});

test('RS10: the refused value is marked in the tree',()=>{
 const doc=document({prestress_supports:{z1:'fixed'},traction:{z1:['1 Pa','0 Pa','0 Pa']}}),marked=path=>V.waveRows(doc,{run:{ok:false,path}}).filter(r=>r.problem).map(r=>r.key);
 assert.ok(V.waveRows(doc).every(r=>!r.problem));
 for(const [path,key] of Object.entries({angular_velocity:'speeds',rotation_axis:'axis',position:'point',mode_shape_speed:'shape_speed',critical_speed_count:'critical_speed_count',axisymmetric_rotor:'axisymmetric',
  static_deformation:'static',element_order:'element_order','supports.z0':'support:z0','prestress_supports.z1':'static_support:z1','traction.z1':'load:z1'}))assert.deepEqual(marked(`physics.rotor.${path}`),[`wave:${key}`],path);
 assert.deepEqual(marked('physics.rotor'),['wave']);assert.deepEqual(marked('materials.steel.mass_density'),['wave:material']);
});

test('RS2: every cell of the tables is the record to six figures',()=>{
 const r=record(),v=r.values,six=x=>String(Number(x.toPrecision(6)));
 v.speeds.forEach((s,k)=>{
  const rows=cells(show(r,{speed:k}),'rk-modes');assert.equal(rows.length,2);
  rows.forEach((c,j)=>{assert.equal(c[0],String(j+1));assert.equal(c[1],`${six(s.frequency[j])} Hz`);assert.equal(c[2],`${six(s.growth_rate[j])} 1/s`);
   assert.equal(Number(c[3].replace('−','-')),Number(s.whirl[j].toFixed(3)));assert.equal(c[5],s.mode_stable[j]?'yes':'no');
   assert.equal(c[4],s.stationary_frequency[j]===null?'—':`${six(s.stationary_frequency[j])} Hz, ${s.stationary_direction[j]}`);});
 });
 assert.deepEqual(cells(show(r),'rk-critical'),[['1','49061.6 rpm',`${six(49061.6*RPM)} rad/s`,'3.06e-10']]);
 assert.equal(R.speedText(100*Math.PI),'3000 rpm');
});

test('RS3: the diagram draws every point where the record says, and joins none',()=>{
 for(const frame of ['rotating','stationary'])for(const unstable of [false,true]){
  const r=record({unstable}),v=r.values,state={...R.openState(r),frame},svg=R.diagramSvg(r,state,'en'),g=R.diagramScale(v,frame);
  const want=v.speeds.flatMap((s,k)=>s.frequency.map((f,j)=>({k,j,w:s.angular_velocity,f:frame==='rotating'?f:s.stationary_frequency[j],stable:s.mode_stable[j],
   sense:frame==='rotating'?(s.whirl[j]>=.95?'forward':s.whirl[j]<=-.95?'backward':'plain'):s.stationary_direction[j]}))).filter(p=>p.f!==null);
  const drawn=[...svg.matchAll(/<path class="rk-point ([a-z]+)[^"]*" data-rk-point="(\d+):(\d+)" d="([^"]*)"/g)];assert.equal(drawn.length,want.length);
  drawn.forEach(([,cls,k,j,d],i)=>{const p=want[i];assert.deepEqual([+k,+j-1],[p.k,p.j]);assert.equal(cls,p.stable?p.sense:'unstable');
   const xy=[...d.matchAll(/[ML](-?[\d.]+) (-?[\d.]+)/g)].map(m=>[+m[1],+m[2]]),mid=c=>(Math.min(...c)+Math.max(...c))/2;
   const x=cls==='plain'?xy[0][0]+4:mid(xy.map(q=>q[0])),y=cls==='plain'?xy[0][1]:mid(xy.map(q=>q[1]));
   assert.ok(Math.abs(x-(g.L+p.w/g.x1*(g.width-g.L-g.R)))<=.5);assert.ok(Math.abs(y-(g.height-g.B-p.f/(1.04*g.y1)*(g.height-g.T-g.B)))<=.5);});
  assert.ok(!/<poly/.test(svg));assert.equal(svg.match(/<path\b/g).length,drawn.length);         // every path is a point's mark
  const lines=[...svg.matchAll(/<line class="([a-z-]+)"/g)].map(m=>m[1]);assert.equal(svg.match(/<line\b/g).length,lines.length);assert.deepEqual([...new Set(lines)].filter(c=>!['rk-axis','rk-critical','rk-turn'].includes(c)),[]);
  assert.equal(lines.filter(c=>c==='rk-turn').length,frame==='stationary'?1:0);assert.equal(lines.filter(c=>c==='rk-critical').length,1);
 }
 assert.match(show(record()),/id="rk-why">The points are not joined: each speed is sorted on its own/);       // why, beside the diagram
 assert.equal((R.diagramSvg(record({outside:1}),{speed:0,frame:'rotating'},'en').match(/class="rk-range"/g)||[]).length,2);
});

test('RS4: the stationary frame is offered to a declared rotor only, and a missing value has its reason',()=>{
 const r=record(),html=show(r,{speed:2,frame:'stationary'});
 assert.equal((html.match(/data-rk-frame/g)||[]).length,2);assert.match(html,/id="rk-absent">3 points have no single value/);assert.match(html,/— Mode 2: the mode is no circular whirl/);
 assert.ok(r.values.speeds[2].whirl[0]<0&&r.values.speeds[2].stationary_direction[0]==='forward');       // above the critical speed the two senses differ
 const rotating=R.diagramPoints(r.values,'rotating').points.find(p=>p.k===2&&p.j===0),still=R.diagramPoints(r.values,'stationary').points.find(p=>p.k===2&&p.j===0);
 assert.deepEqual([rotating.sense,still.sense],['backward','forward']);assert.match(cells(html,'rk-modes')[0][4],/818\.388 Hz, forward/);
 const plain=show(record({axisymmetric:false}));assert.ok(!/data-rk-frame/.test(plain));assert.match(plain,/id="rk-frame-why">The stationary frame is not offered/);
 assert.ok(cells(plain,'rk-modes').every(c=>c[4]==='—'));
});

test('RS5: the surface at a phase is Re(phi exp(-i theta)), and the shape turns as its whirl says',()=>{
 const r=record(),rest=f32(r.surface.positions),phi=f32(r.surface.rotating_mode_shapes);
 for(const mode of [1,2])for(const phase of [0,90,225]){
  const s=V.waveSurface(r,'mode_shape_magnitude',mode,phase),p=f32(s.positions),c=f32(s.temperature),scale=R.shapeScale(r,mode),a=phase*Math.PI/180;
  for(let i=0;i<4;i++){let size=0;
   for(let k=0;k<3;k++){const re=phi[(mode-1)*24+6*i+2*k],im=phi[(mode-1)*24+6*i+2*k+1];size+=re*re+im*im;
    assert.ok(Math.abs(p[3*i+k]-(rest[3*i+k]+scale*(re*Math.cos(a)+im*Math.sin(a))))<=1e-6*Math.max(.01,Math.abs(p[3*i+k])));}
   assert.ok(Math.abs(c[i]/Math.sqrt(size)-1)<=1e-6);}
  for(const k of R.PACKED_ROTATING)assert.equal(s[k],undefined);
 }
 // x = 1, y = i under exp(-i omega t) is x = cos, y = sin: a circle with the spin about +z
 const turning=structuredClone(r);turning.surface.rotating_mode_shapes=b64(Array.from({length:8},()=>[1,0,0,1,0,0]).flat());
 const at=phase=>{const p=f32(V.waveSurface(turning,'mode_shape_magnitude',1,phase).positions);return Math.atan2(p[1]-rest[1],p[0]-rest[0]);};
 assert.ok(at(30)>at(0)&&at(60)>at(30));
 const u=f32(r.surface.static_displacement),still=f32(V.waveSurface(r,'static_displacement_magnitude',1,90).positions);
 still.forEach((x,i)=>assert.ok(Math.abs(x-(rest[i]+u[i]))<=1e-6*Math.max(.01,Math.abs(x))));
 assert.match(R.shapeCsv(r,1).split('\n')[0],/mode 1 at 3141\.59\d* rad\/s: 316\.487305 Hz/);assert.equal(R.shapeCsv(r,1).trim().split('\n').length,7);
});

test('RS6: what a run does not have is said, not drawn as nothing or as something else',()=>{
 let html=show(record({critical:false}));assert.match(html,/id="rk-critical-none">Not searched for/);assert.ok(!/id="rk-critical"/.test(html));
 const bare=record({shapes:false});html=show(bare);assert.match(html,/id="rk-shape-words"[^>]*>No mode shapes/);assert.equal(V.waveSurface(bare,'mode_shape_magnitude',1),null);assert.deepEqual(V.menuOf(bare),[]);
 for(const r of [bare,record()]){const s=R.restSurface(r);assert.equal(s.positions,r.surface.positions);assert.ok(f32(s.temperature).length===4&&f32(s.temperature).every(Number.isNaN));assert.equal(s.rotating_mode_shapes,undefined);}
 const r=record();assert.equal(R.openState(r).speed,1);html=show(r,{speed:2});assert.ok(!R.shapesHere(r,{speed:2}));
 assert.match(html,/id="rk-shape-words"[^>]*>Mode shapes were saved at 30000 rpm only/);assert.ok(!/id="m3-mode"/.test(html)&&!/id="rk-phase"/.test(html));
});

// as simcase words it (mesh3d_locking.py; test_studio_rotating_modes3d.py holds the page to the engine's sentence)
const COARSE={code:'W-P1-LOCKING',path:'mesh.element_size',message:'the body is 10 mm thick along z and reaches 100 mm from its supports, with about 1 elements across the thickness (fewer than 6); linear tetrahedra lock in bending: deflections come out too small (about 45 % at 2 elements, 20 % at 4) and frequencies too high. Use a mesh.element_size of at most 2.5 mm. A body that does not bend is not affected',acknowledged:null};
test('RS8: "complete" is for a run with nothing to check',()=>{
 const cases=[[record(),[]],[record({unstable:true}),[/^Unstable at 60000 rpm/]],[record({outside:1,warnings:[LARGE]}),[/^From 30000 rpm on, the static deformation is larger.*large\.$/]],
  [record({outside:1,warnings:[{...LARGE,acknowledged:'known'}]}),[/larger.*\(accepted in the document: known\)$/]],[record({unstable:true,outside:2,warnings:[LARGE,{code:'W-PRESTRESS-SUPPORT-RELEASED',path:'physics.rotor.prestress_supports',message:'prestress_supports hold z1: x and supports do not: the reaction stays on. And more.',acknowledged:null}]}),[/^Unstable/,/^From 60000 rpm/,/^prestress_supports hold z1: x and supports do not: the reaction stays on\.$/]],
  [record({warnings:[COARSE]}),[/^About 1 element across the thickness: .*a mesh element size of at most 2\.5 mm\.$/]],[record({warnings:[{...COARSE,acknowledged:'a trend'}]}),[/2\.5 mm\. \(accepted in the document: a trend\)$/]]];
 assert.match(R.attention(record({warnings:[COARSE]}),'ko')[0],/1개.*2\.5 mm 이하로/);assert.match(R.attention(record({warnings:[{...COARSE,code:'W-P2-THIN-PLATE',message:'x'}]}),'ko')[0],/10절점 사면체가 너무 김/);
 for(const [r,want] of cases){
  const found=R.attention(r,'en');assert.equal(found.length,want.length);want.forEach((w,i)=>assert.match(found[i],w));
  const state=T.finishedState(found),html=T.stateHtml(state,{n:3,count:found.length},'en');assert.equal(/complete/.test(html),want.length===0);assert.equal(/run-state complete/.test(html),want.length===0);
  if(want.length)assert.match(html,new RegExp(`Run 3 finished — ${want.length} things? to check`));
 }
 for(const state of T.STATES)for(const language of ['en','ko'])if(state!=='complete'){const html=T.stateHtml(state,{n:1,count:2},language);assert.ok(!/complete|완료/.test(html),html);}
 assert.match(T.stateHtml('attention',{n:2,count:3},'ko'),/해석 2 끝남 — 확인할 것 3개/);
 assert.match(T.attentionHtml([],'en'),/Nothing to check/);assert.match(T.attentionHtml(['<b>'],'en'),/&lt;b&gt;/);assert.throws(()=>T.stateText('done',{n:1}),/Not a run state/);
});

test('RS13: a session keeps the record as it is, and an opened one draws every speed and mode',()=>{
 for(const r of [record(),record({shapes:false}),record({outside:1,warnings:[LARGE]})]){
  r.document_sha256=S.documentDigest(r.document);const text=S.writeModel3dSession(r.document,null,[r]),back=S.readModel3dSession(JSON.parse(text));
  assert.deepEqual(back.runs,[r]);assert.equal(S.writeModel3dSession(back.document,null,back.runs),text);
  for(let speed=0;speed<3;speed++)assert.equal(show(back.runs[0],{speed}),show(r,{speed}));
  const bare=E.valuesOnlyRecord(r);assert.equal(bare.maps,'not kept');assert.equal(cells(show(bare),'rk-modes').length,2);
 }
 assert.deepEqual(V.waveCompareRows(record(),record()).map(x=>x[3]),['0 rpm','0 Hz','0 Hz','0 Hz']);
});

test('RS15: 100 speeds of 20 modes are drawn in well under a second',()=>{
 const r=record();r.values.speeds=Array.from({length:100},(_,k)=>({...r.values.speeds[1],angular_velocity:k*10,frequency:Array(20).fill(100+k),growth_rate:Array(20).fill(0),mode_stable:Array(20).fill(true),whirl:Array(20).fill(1),
  stationary_frequency:Array(20).fill(5),stationary_direction:Array(20).fill('forward'),stationary_absent:Array(20).fill(null)}));
 const t=performance.now();assert.equal((R.diagramSvg(r,{speed:0,frame:'rotating'},'en').match(/data-rk-point/g)||[]).length,2000);assert.ok(performance.now()-t<1000);
});

test('RS16: the English and Korean words have equal keys and placeholders, and the Korean page has no English section',()=>{
 for(const table of [R.STRINGS,T.STRINGS]){assert.deepEqual(Object.keys(table.ko).sort(),Object.keys(table.en).sort());
  for(const [k,en] of Object.entries(table.en)){const holes=s=>[...s.matchAll(/\{\w+\}/g)].map(m=>m[0]).sort();assert.deepEqual(holes(table.ko[k]),holes(en),k);if(k!=='one_per_turn')assert.match(table.ko[k],/[가-힣]/,k);}}
 const html=show(record({unstable:true,outside:2}),{speed:2},{},'ko');assert.match(html,/lang="ko"/);
 const text=html.replace(/<li>— [^<]*<\/li>/g,'').replace(/<[^>]*>/g,' ');for(const word of ['Frame','Mode','Speed','unstable','joined','Phase'])assert.ok(!text.includes(word),word);
});

test('the Study step lists the speeds, not heat transfer',()=>{
 const doc=record().document;
 for(const [language,words] of [['en',/Rotation speeds: \d/],['ko',/회전수: \d/]]){
  const html=R.rotatingStudy(doc,language);assert.match(html,words);assert.match(html,/id="rk-study-speeds">[^<]*\d/);assert.ok(!/[Hh]eat|temperature|열전달/.test(html),html);}
 assert.equal(TR.studyRow(doc).label,'Study 1 · Rotation speeds');
});

test('a run kept without its map keeps its warnings, and is not called complete',()=>{
 const r=record({outside:1,warnings:[LARGE]});r.document_sha256=S.documentDigest(r.document);const bare=E.valuesOnlyRecord(r);
 assert.deepEqual(bare.warnings,[LARGE]);assert.equal(T.finishedState(R.attention(bare,'en')),'attention');
 const back=S.readModel3dSession(JSON.parse(S.writeModel3dSession(bare.document,null,[bare]))).runs[0];assert.deepEqual(back.warnings,[LARGE]);
 assert.ok(!('warnings' in E.valuesOnlyRecord(record())));
});

test('a row that has no value is seen in either language of the tree',async()=>{
 const D=await import(`${STATIC}workspace-model3d-study.mjs`),row=(key,label,level,note,problem=false)=>({key,label,level,note,problem});
 for(const notes of [['not set: add a support','E, ν; not set for steel, air'],['미설정: 지지를 추가하세요','재료에서 (E, ν); steel, air에 값 없음']]){
  const rows=[row('materials','Materials',2,''),row('pre','A kind',2,notes[0]),row('pre:material','Material',3,notes[1]),row('pre:order','Order',3,'2'),row('mesh','Mesh 1',2,'')];
  assert.deepEqual(D.missingRows(rows).map(m=>[m.key,m.note,m.materials]),[['pre',notes[0],null],['pre:material',null,'steel, air']]);}
});

test('a buckled static state is marked wherever its frequencies stand',()=>{
 const r=record();r.values.speeds[2].unstable_static_modes=2;const mark=/static state (has )?buckled/;
 assert.ok(R.modeRows(r.values,2,'en').every(x=>x[5]==='static state buckled'));assert.ok(R.modeRows(r.values,1,'en').every(x=>x[5]==='yes'));
 const svg=R.diagramSvg(r,{...R.openState(r),frame:'rotating'},'en');assert.equal((svg.match(/class="rk-buckled"/g)||[]).length,1);
 for(const [,at,title] of svg.matchAll(/data-rk-point="(\d+):\d+"[^>]*><title>([^<]*)/g))assert.equal(mark.test(title),at==='2',title);
 const html=show(r,{speed:2});assert.match(html,/60000 rpm · static state buckled/);assert.match(html,/not of a real state/);
 const lines=V.waveCompareRows(r,record()).filter(x=>/Lowest frequency, 60000 rpm/.test(x[0]));assert.equal(lines.length,1);assert.match(lines[0][1],mark);assert.ok(!mark.test(lines[0][2]));assert.equal(lines[0][3],'—');
 assert.ok(R.rotatingValueRows(r.values).some(x=>mark.test(x[1])));
 const own=record();own.values.speeds.forEach(s=>{s.unstable_static_modes=1;});assert.ok(R.rotatingMenu(own).every(x=>mark.test(x.label)));assert.match(R.shapeWords(own,R.openState(own),'mode_shape_magnitude',1,'en'),mark);
 own.warnings=[{code:'W-PRESTRESS-UNSTABLE',path:'physics.rotor.prestress_supports',message:'two\nlines',acknowledged:null}];
 assert.match(R.shapeCsv(own,1),/^# mode 1[^\n]*\n# WARNING W-PRESTRESS-UNSTABLE at physics\.rotor\.prestress_supports: two lines\n/);
});
test('typed numbers are written as the reader takes them, and a refusal finds the row of a name with dots',()=>{
 const doc=record().document,e=d=>Object.values(d.physics)[0];
 assert.deepEqual(e(R.setPoint(doc,'.5 mm, 5. mm, 0 mm')).position,['0.5 mm','5 mm','0 mm']);assert.equal(e(R.setShapeSpeed(doc,'8000. rpm')).mode_shape_speed,'8000 rpm');assert.equal(e(R.setSpeeds(doc,'.5 rpm')).angular_velocity,'0.5 rpm');
 assert.ok(R.markedRotatingRows('physics.rotor.supports.stack.sub.domain.x0').has('wave:support:stack.sub.domain.x0'));
 for(const p of ['physics.rotor.traction.a.b[2]','physics.rotor.traction.a.b.values[1]','physics.rotor.traction.a.b'])assert.ok(R.markedRotatingRows(p).has('wave:load:a.b'),p);
});

test('the run\'s name, the colour bar and the probe have their Korean',()=>{
 assert.equal(R.rotatingRunWords(),'Campbell diagram · critical speeds');assert.equal(R.rotatingRunWords('ko'),'캠벨 선도 · 임계 회전수');
 for(const q of R.ROTATING_QUANTITIES)assert.match(q.titleKo,/[가-힣]/);
 const a={mode:2,frequency:{value:100},angular_velocity:{value:10},mode_shape_magnitude:{value:1.5},static_displacement:{value:[0,1e-6,0]},point:[1,2,3],region:'shaft'};
 const said=R.rotatingProbeTextKo(a,'mm');assert.match(said,/^\(1, 2, 3\) mm, shaft: 모드 2\(100 Hz/);assert.ok(!/relative|static|Mode/.test(said),said);
});
