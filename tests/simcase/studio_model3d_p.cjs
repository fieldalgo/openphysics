// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio 3D view backlog P1–P3 (agent round 3D-5): pure helpers and the page's own statements. The browser
// checks of the same items are tools/studio_browser/model3d_p_browser.mjs.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const STATIC_DIR=path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static');
const read=name=>fs.readFileSync(path.join(STATIC_DIR,name),'utf8');
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});
const card1=()=>JSON.parse(read('model3d-layer-stack-3d.json'));
// the check's features as the server answers them: a layers feature's evaluated z ranges, bottom first
const checkOf=(...layers)=>({features:layers.map(l=>l?{type:'layers',layers:l}:{type:'box'})});

test('P1: the middle of each layer, from the check\'s evaluated ranges, for the Section box',()=>{
 const pick=rows=>rows.map(r=>[r.label,r.value]);
 assert.deepEqual(pick(M.layerMiddles(card1(),checkOf([[0,500],[500,510],[510,610]],null))),
  [['sub (stack) · 0–500 µm','250'],['oxide (stack) · 500–510 µm','505'],['top (stack) · 510–610 µm','560']]);
 const t5=card1();t5.geometry.parameters.t_ox={value:'5 um'};
 assert.deepEqual(pick(M.layerMiddles(t5,checkOf([[0,500],[500,505],[505,605]],null))),
  [['sub (stack) · 0–500 µm','250'],['oxide (stack) · 500–505 µm','502.5'],['top (stack) · 505–605 µm','555']]);
 // two layers features: the feature's name keeps the labels distinct
 const two=card1();two.geometry.components.stack3d.features.push({name:'cap',type:'layers',z0:605,layers:[{name:'oxide',thickness:'10/3',material:'SiO2'}]});
 const rows=M.layerMiddles(two,checkOf([[0,500],[500,505],[505,605]],null,[[605,605+10/3]]));
 assert.deepEqual(rows.filter(r=>r.layer==='oxide').map(r=>r.label),['oxide (stack) · 500–505 µm','oxide (cap) · 605–608.333 µm']);
 assert.equal(new Set(rows.map(r=>r.label)).size,rows.length);
 // a middle that is no short decimal: the value reads back to the same double, (z0 + z1) / 2
 const odd=M.layerMiddles(two,checkOf([[0,500],[500,505],[505,605]],null,[[0,10/3]])).find(r=>r.feature==='cap');
 assert.equal(odd.middle,(0+10/3)/2);assert.equal(odd.value,'1.6666666666666667');assert.equal(Number(odd.value),odd.middle);
 // no check yet, or no layers feature: none
 assert.deepEqual(M.layerMiddles(card1(),null),[]);
 const c2=JSON.parse(read('model3d-via-slab-3d.json'));
 assert.deepEqual(M.layerMiddles(c2,{features:[{type:'cylinder'}]}),[]);assert.equal(M.hasLayers(c2),false);assert.equal(M.hasLayers(card1()),true);
 // the page: the select beside the Section box applies the middle as Apply does
 const page=read('workspace-model3d-view.mjs');
 assert.ok(page.includes('<select id="m3-section-layer" aria-label="middle of a layer"'));
 assert.ok(page.includes("host.querySelector('#m3-section-axis').value='z';host.querySelector('#m3-section-at').value=v;applySection('z',v);"));
});

test('P2: the axis triad draws each world axis where the camera shows it',async()=>{
 const G=await import(STATIC+'model3d-model.mjs');
 const frame=name=>{const v=G.VIEWS[name];return G.frameOf({eye:v.eye,up:v.up,r:1,zoom:1,target:[0,0,0]},100,100);};
 const at=(f,a)=>G.triadAxes(f).find(t=>t.axis===a);
 // +z view (key 5): x to the right, y up on the screen (SVG's y grows down), z along the view (a dot)
 const z=frame('+z'),close=(t,dx,dy)=>Math.abs(t.dx-dx)<1e-12&&Math.abs(t.dy-dy)<1e-12;
 assert.ok(close(at(z,'x'),1,0)&&close(at(z,'y'),0,-1));
 assert.ok(Math.abs(at(z,'z').dx)<1e-12&&Math.abs(at(z,'z').dy)<1e-12);
 // +x view (key 1): x along the view; every view: (e·x, −e·y) of the frame, to 1e-12
 const x=frame('+x');assert.ok(Math.hypot(at(x,'x').dx,at(x,'x').dy)<1e-12);
 for(const name of ['+x','-y','iso']){const f=frame(name);
  for(const [a,e] of [['x',[1,0,0]],['y',[0,1,0]],['z',[0,0,1]]]){const t=at(f,a);
   assert.ok(Math.abs(t.dx-G.dot(e,f.x))<1e-12&&Math.abs(t.dy+G.dot(e,f.y))<1e-12,`${name} ${a}`);}}
 const view=read('model3d-view.mjs');
 assert.ok(view.includes("svg.setAttribute('class','m3-triad');svg.setAttribute('aria-hidden','true');"));
 assert.ok(view.includes('this.drawTriad(f);'));
 for(const css of ['workspace.css','geometry-lab.css'])assert.ok(read(css).includes('svg.m3-triad{position:absolute;left:8px;bottom:8px;width:56px;height:56px;max-width:none;pointer-events:none;'),css);
});

test('P3: the wheel zooms a 3D view only once it is engaged (focused), or with Ctrl or Cmd',async()=>{
 const G=await import(STATIC+'model3d-model.mjs');
 assert.equal(G.wheelZooms({focused:true}),true);
 assert.equal(G.wheelZooms({ctrlKey:true}),true);
 assert.equal(G.wheelZooms({metaKey:true}),true);
 assert.equal(G.wheelZooms({}),false);
 assert.equal(G.wheelZooms({focused:false,ctrlKey:false,metaKey:false}),false);
 const view=read('model3d-view.mjs');
 // the one wheel handler leaves an unengaged wheel to the page (no preventDefault before the rule)
 assert.ok(view.includes("c.addEventListener('wheel',e=>{if(!wheelZooms({focused:this.engaged||document.activeElement===c,ctrlKey:e.ctrlKey,metaKey:e.metaKey}))return;\n   e.preventDefault();this.zoom(e.deltaY<0?1.15:1/1.15);},{passive:false});"));
 assert.equal(view.split("addEventListener('wheel'").length-1,1);
 // a press or focus engages the view; a press elsewhere or focus moving to another element ends it
 assert.ok(view.includes("this.engaged=true;if(c.tabIndex>=0&&document.activeElement!==c)c.focus({preventScroll:true});"));
 assert.ok(view.includes("c.addEventListener('focus',()=>{this.engaged=true;});"));
 assert.ok(view.includes("c.addEventListener('blur',e=>{if(e.relatedTarget)this.engaged=false;});"));
 assert.ok(view.includes("document.addEventListener('pointerdown',e=>{if(e.target!==c)this.engaged=false;},true);"));
});
