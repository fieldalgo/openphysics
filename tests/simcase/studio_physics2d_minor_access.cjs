// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page for screen-reader and touch readers: the smaller points.
//  M1 the map's name (mapLabel): the unit once, the colour range choice in words, the grey notes, no range;
//  M2 the inspector's fields are named once: aria-labelledby the visible name, no aria-label; a long unit list and the
//     hint are the description;
//  M3 the Over time history's text alternative names the dashed mark and each series' value there; its legend and
//     axis title are 12 units;
//  M4 a redraw keeps the live regions (keepLive): same words say nothing new, new words change the same node, and a
//     reading cleared back to its hint is a new node;
//  M5 the words of these points exist in English and Korean (Hangul), and the view help without a vector field
//     names no streamline seed;
//  M6 the stylesheet: 24px targets (slider, file inputs, footer summaries), the colour bar's labels on one line, the
//     confirmation's backdrop.
// The page itself is checked in Chromium by tools/studio_browser/physics2d_access_browser.mjs (A5 to A13).
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const css=fs.readFileSync(path.resolve(__dirname,root,'workspace.css'),'utf8');
let V,P;
test.before(async()=>{V=await import(root+'workspace-physics2d-view.mjs');P=await import(root+'workspace-physics2d.mjs');});

test('M1 the map is named with its unit once, its range choice and what is grey',()=>{
 const base={title:'φ',unit:'V',min:-0.00668617,max:0,flat:false,none:false};
 assert.equal(V.mapLabel(base),'φ map from -0.00668617 to 0 V');   // a record without time
 const all={...base,range:'all',rangeNote:'Colour range over all 5 instants: -0.00668617 to 0 V'};
 assert.equal(V.mapLabel(all),'φ map: Colour range over all 5 instants: -0.00668617 to 0 V');
 assert.doesNotMatch(V.mapLabel(all),/\(V\)/);
 assert.equal(V.mapLabel({...all,noValueNote:"at t = 0 the potential is the solver's start, not a solution"}),
  "φ map: Colour range over all 5 instants: -0.00668617 to 0 V; at t = 0 the potential is the solver's start, not a solution (grey)");
 assert.equal(V.mapLabel({...all,title:'φ₁',maskNote:'outside the porous electrodes: no solid phase'}),
  'φ₁ map: Colour range over all 5 instants: -0.00668617 to 0 V; outside the porous electrodes: no solid phase (grey)');
 // no value at this instant: the field first, then the range note that says so
 assert.equal(V.mapLabel({...base,title:'φ₁',none:true,range:'instant',min:Infinity,max:-Infinity,rangeNote:'Colour range at this instant: none (φ₁ has no value at this instant)'}),
  'φ₁ map: Colour range at this instant: none (φ₁ has no value at this instant)');
 assert.equal(V.mapLabel({...base,absent:true,absentNote:'the fields of this instant were not kept'}),'φ map: the fields of this instant were not kept');
 assert.equal(V.mapLabel({...base,flat:true,flatNote:'uniform φ'}),'φ map: uniform φ');
 assert.equal(V.mapLabel({...base,unit:'1',title:'Pe',min:0,max:2}),'Pe map from 0 to 2');   // dimensionless: no unit
 assert.equal(V.mapLabel({...base,range:'fixed',rangeNote:'Colour range fixed at 0 to 1',min:0,max:1}),'φ map from 0 to 1 V');
});

test('M2 a field is named once by its visible name; a long unit list and the hint describe it',()=>{
 const h=V.settingsHelpers();
 const short=h.input('Value','Value (mV, V)','-50 mV');
 assert.doesNotMatch(short,/aria-label=/);
 const id=/aria-labelledby="([^"]+)"/.exec(short)[1];
 assert.match(short,new RegExp(`<label><span id="${id}">Value \\(mV, V\\)</span> <input `));
 assert.doesNotMatch(short,/aria-describedby/);
 const long=h.input('size','Element size (pm, nm, Angstrom, um, mm, cm, m, km, in, mil)','0.05 mm','',"a length");
 const lid=/aria-labelledby="([^"]+)"/.exec(long)[1];
 assert.match(long,new RegExp(`<span id="${lid}">Element size</span> <span id="${lid}-units">\\(pm, nm, Angstrom, um, mm, cm, m, km, in, mil\\)</span>`));
 assert.match(long,new RegExp(`aria-describedby="${lid}-units ${lid}-hint"`));
 assert.match(long,new RegExp(`<small class="p2d-hint" id="${lid}-hint">a length</small></label>$`));
 const select=h.select('kind','Kind',[['a','A'],['b','B']],'b');
 assert.doesNotMatch(select,/aria-label=/);assert.match(select,/<select name="kind" aria-labelledby="p2d-field-\d+"><option value="a">A<\/option><option value="b" selected>B<\/option><\/select><\/label>$/);
 assert.notEqual(id,lid);   // each field its own ids
 assert.deepEqual(V.labelParts('Value (mV, V)'),{name:'Value (mV, V)',units:''});
 assert.deepEqual(V.labelParts('Size (a, b, c, d)'),{name:'Size',units:'a, b, c, d'});
 assert.deepEqual(V.labelParts('Porosity'),{name:'Porosity',units:''});
});

test('M3 the history names its mark and each series there; legend and axis title are 12 units',()=>{
 const h={title:'Inward current',unit:'A/m',x:{title:'t',unit:'s'},series:[{name:'right',points:[[0,1],[0.5,2],[1,3]]},{name:'left',points:[[0,-1],[0.5,-2],[1,-3]]}]};
 const svg=V.seriesSvg(h,{at:0.5});
 const label=/aria-label="([^"]+)"/.exec(svg)[1];
 assert.equal(label,'Inward current: right from 1 to 3 A/m, 2 A/m at the mark; left from -1 to -3 A/m, -2 A/m at the mark; the dashed line marks t = 0.5 s');
 assert.equal(/aria-label="([^"]+)"/.exec(V.seriesSvg(h))[1],'Inward current: right from 1 to 3 A/m; left from -1 to -3 A/m');   // no mark
 const texts=[...svg.split('</svg>')[0].matchAll(/<text [^>]*font-size="(\d+)"[^>]*>([^<]*)</g)].map(m=>[m[2],Number(m[1])]);
 for(const name of ['t (s), 0 to 1; A/m','right','left'])assert.equal(texts.find(([t])=>t===name)?.[1],12,name);
});

/** A node of a tiny fake page: attributes, text, a parent's list of children (keepLive's needs). */
function node(tag,attrs,text,parent=null){
 const n={tagName:tag,children:[],attributes:[],textContent:text,parent,
  getAttribute(k){return this.attributes.find(a=>a.name===k)?.value??null;},hasAttribute(k){return this.attributes.some(a=>a.name===k);},
  setAttribute(k,v){const a=this.attributes.find(x=>x.name===k);if(a)a.value=String(v);else this.attributes.push({name:k,value:String(v)});},
  removeAttribute(k){this.attributes=this.attributes.filter(a=>a.name!==k);},
  matches(sel){return this.hasAttribute(sel.slice(1,-1));},
  replaceWith(o){const list=this.parent.list;list[list.indexOf(this)]=o;o.parent=this.parent;}};
 for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);
 return n;
}
const host=()=>{const h={list:[]};h.querySelectorAll=()=>h.list.slice();h.add=(...a)=>{const n=node(...a,h);h.list.push(n);return n;};return h;};
test('M4 a redraw keeps the live regions: same words, the same node; new words, the same node changed',()=>{
 const before=host(),label=before.add('P',{'data-p2d-stale':'false',role:'status'},'Run 1 matches the model'),
  probe=before.add('P',{'data-p2d-probe':'','aria-live':'polite'},'φ = 1 V'),note=before.add('SPAN',{'data-p2d-export-note':'',role:'status'},'');
 const after=host();
 after.add('P',{'data-p2d-stale':'true',role:'status',class:'p2d-stale'},'Run 1 does not match the model');
 after.add('P',{'data-p2d-probe':'','aria-live':'polite'},'φ = 2 V');
 after.add('SPAN',{'data-p2d-export-note':'',role:'status'},'');
 V.keepLive([label,probe,note],after);
 assert.equal(after.list[0],label);assert.equal(label.textContent,'Run 1 does not match the model');
 assert.equal(label.getAttribute('data-p2d-stale'),'true');assert.equal(label.getAttribute('class'),'p2d-stale');
 assert.equal(after.list[1],probe);assert.equal(probe.textContent,'φ = 2 V');
 assert.equal(after.list[2],note);
 // a reading cleared back to the hint: a new node (nothing to announce); an attribute the new node lacks goes
 const again=host();const hint=again.add('P',{'data-p2d-probe':'','aria-live':'polite'},'Click the field');
 const back=again.add('P',{'data-p2d-stale':'false',role:'status'},'Run 1 matches the model');
 V.keepLive([label,probe],again,n=>n.matches('[data-p2d-probe]'));
 assert.equal(again.list[0],hint);assert.equal(again.list[1],label);assert.equal(label.getAttribute('class'),null);
 assert.ok(back);
});

test('M5 the new words are in English and Korean, and the scalar view help names no seed',()=>{
 const {en,ko}=P.STRINGS;
 for(const k of ['confirm_title','applied','grey','map_label','map_range','history_mark','history_at_mark','view_help_scalar']){
  assert.ok(en[k],k);assert.ok(ko[k],k);assert.match(ko[k],/[\uac00-\ud7a3]/,k);
  assert.deepEqual([...ko[k].matchAll(/\{(\w+)\}/g)].map(m=>m[1]).sort(),[...en[k].matchAll(/\{(\w+)\}/g)].map(m=>m[1]).sort(),k);
 }
 assert.doesNotMatch(en.view_help_scalar,/seed|streamline/);assert.match(en.view_help_scalar,/Enter reads a value/);
 assert.match(en.view_help,/streamline seed/);
 assert.equal(P.words('applied',{what:'Collector potential: right'}),'Applied: Collector potential: right.');
});

test('M6 24px targets, a one-line colour bar and the confirmation\'s backdrop in the stylesheet',()=>{
 const rule=sel=>{const at=css.indexOf(`${sel}{`);assert.ok(at>=0,sel);return css.slice(at+sel.length+1,css.indexOf('}',at));};
 assert.match(rule('.p2d-time input[type=range]'),/height:24px/);
 assert.match(rule('main:has(.p2d-tree) .p2d-toolbar input[type=file]'),/min-height:24px/);
 assert.match(rule('body:has(.p2d-tree) #workspace-tools>summary,body:has(.p2d-tree) #installed-physics>summary'),/min-height:24px/);
 assert.match(rule('.p2d-stage .shell-bar>span:not(.shell-gradient)'),/white-space:nowrap/);
 assert.match(rule('.p2d-stage .shell-bar'),/width:auto/);
 assert.ok(rule('.p2d-confirm::backdrop'));
});
