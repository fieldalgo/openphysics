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
const checkOf=(...layers)=>({domain:{xmin:0,xmax:200,ymin:0,ymax:200,zmin:0,zmax:1e9},features:layers.map(l=>l?{type:'layers',layers:l}:{type:'box'})});
// P10: the same with the check's domain z range (the server's evaluated domain)
const inDomain=(zmin,zmax,...layers)=>({...checkOf(...layers),domain:{xmin:0,xmax:200,ymin:0,ymax:200,zmin,zmax}});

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
 // P10: the ranges the model holds: each layer clipped to the check's domain z range; a layer outside it not offered
 const stack=[[0,500],[500,510],[510,610]];
 assert.deepEqual(pick(M.layerMiddles(card1(),inDomain(0,550,stack,null))),
  [['sub (stack) · 0–500 µm','250'],['oxide (stack) · 500–510 µm','505'],['top (stack) · 510–550 µm','530']]);
 assert.deepEqual(pick(M.layerMiddles(card1(),inDomain(0,505,stack,null))),[['sub (stack) · 0–500 µm','250'],['oxide (stack) · 500–505 µm','502.5']]);
 assert.deepEqual(pick(M.layerMiddles(card1(),inDomain(0,400,stack,null))),[['sub (stack) · 0–400 µm','200']]);
 assert.deepEqual(pick(M.layerMiddles(card1(),inDomain(0,500,stack,null))),[['sub (stack) · 0–500 µm','250']],'a layer of zero thickness inside: not offered');
 assert.deepEqual(pick(M.layerMiddles(card1(),inDomain(505,700,stack,null))),[['oxide (stack) · 505–510 µm','507.5'],['top (stack) · 510–610 µm','560']]);
 assert.deepEqual(M.layerMiddles(card1(),{features:checkOf(stack,null).features}),[],'no domain in the check: none');
 // P10: the select's text says what is true: refused geometry, nothing inside the domain, no answer yet
 const html=(rows,state)=>M.layerSelectHtml(rows,state);
 const offered=html(M.layerMiddles(card1(),inDomain(0,550,stack,null)),'checked');
 assert.ok(offered.startsWith('<select id="m3-section-layer" aria-label="middle of a layer"><option value="">Middle of a layer…</option>'));
 assert.ok(offered.includes('<option value="530">top (stack) · 510–550 µm</option>'));
 assert.equal(html([],'refused'),'<select id="m3-section-layer" aria-label="middle of a layer" disabled><option value="">No layers to offer: the geometry is refused (see Messages)</option></select>');
 assert.equal(html([],'checked'),'<select id="m3-section-layer" aria-label="middle of a layer" disabled><option value="">No layer lies inside the domain</option></select>');
 assert.equal(html([],'checking'),'<select id="m3-section-layer" aria-label="middle of a layer" disabled><option value="">Checking…</option></select>');
 // P10: a section the server refuses is not applied: the drawn one stays (and so the box shows it), and Messages
 // carries the server's words; an answer with an outline applies the new section
 const refusal={ok:false,refused:"section z = 560 um is outside the domain of 'stack3d' (0 to 550 um)"};
 const before={axis:'z',at:505};
 assert.deepEqual(M.sectionAnswer(before,{axis:'z',at:560},refusal),{section:before,notice:refusal.refused});
 assert.deepEqual(M.sectionAnswer(null,{axis:'z',at:560},refusal),{section:null,notice:refusal.refused});
 assert.deepEqual(M.sectionAnswer(before,{axis:'z',at:560},new Error('the Studio server is not reachable')),{section:before,notice:'the Studio server is not reachable'});
 const outline={ok:true,polygons:[]};
 assert.deepEqual(M.sectionAnswer(before,{axis:'z',at:530},outline),{section:{axis:'z',at:530,outline},notice:null});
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
 // P11: the triad's place is the canvas's bottom-left corner, 8 px in, in its container's coordinates. The geometry
 // lab's #view3d holds its toolbar above the canvas and Names and Mesh below it (canvas [303,195,1023,699] in a
 // container from y = 120 to 1100): the triad goes at the canvas's corner, not the container's
 const box=(left,top,right,bottom)=>({left,top,right,bottom});
 assert.deepEqual(G.triadPlacement(box(303,195,1023,699),box(295,120,1031,1100)),{left:16,top:515});
 // the workspace's stage, where the canvas fills its container: the container's corner, as before
 assert.deepEqual(G.triadPlacement(box(586,1,1306,505),box(586,1,1306,505)),{left:8,top:440});
 // the container's border and scroll are taken out
 assert.deepEqual(G.triadPlacement(box(100,100,500,400),box(90,80,510,900),{borderLeft:2,borderTop:3,scrollLeft:0,scrollTop:40}),{left:16,top:293});
 // inside the canvas's box for any canvas at least 72 px square (56 + 2 × 8)
 for(const [w,h] of [[72,72],[720,504],[390,273]]){const c=box(10,20,10+w,20+h),at=G.triadPlacement(c,box(0,0,2000,2000));
  assert.ok(at.left>=c.left&&at.left+56<=c.right&&at.top>=c.top&&at.top+56<=c.bottom,`${w}×${h}`);}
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
