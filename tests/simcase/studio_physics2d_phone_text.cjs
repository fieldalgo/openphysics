// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page at phone width (workspace.css): its notes and the page heading's detail are at least 12px
// inside the narrow media block (the shared narrow rule makes notes and the detail 9px), the detail wraps instead of
// being cut with an ellipsis, and the detail's colour has a text contrast of at least 4.5:1 on the tab's background.
// The real layout is checked in Chromium by tools/studio_browser/physics2d_access_browser.mjs (A3).
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const css=fs.readFileSync(path.resolve(__dirname,'../../packages/simcase/src/simcase/studio/static/workspace.css'),'utf8');

/** The declarations of `selector` inside each `@media(max-width:600px){…}` block, and outside any block. */
function blocks(){
 const out=[];let i=0;
 for(const m of css.matchAll(/@media\s*\(max-width:\s*600px\)\s*\{/g)){
  let depth=1,j=m.index+m[0].length;for(;j<css.length&&depth;j++){if(css[j]==='{')depth++;else if(css[j]==='}')depth--;}
  out.push(css.slice(m.index+m[0].length,j-1));i=j;
 }
 return out;
}
const rule=(text,selector)=>{const at=text.indexOf(`${selector}{`);if(at<0)return null;const end=text.indexOf('}',at);
 return Object.fromEntries(text.slice(at+selector.length+1,end).split(';').filter(Boolean).map(d=>d.split(':').map(s=>s.trim())));};
const px=v=>Number(/^([\d.]+)px$/.exec(v??'')?.[1]??NaN);
function contrast(a,b){
 const lum=h=>{const c=[1,3,5].map(i=>parseInt(h.slice(i,i+2),16)/255).map(v=>v<=0.03928?v/12.92:((v+0.055)/1.055)**2.4);return 0.2126*c[0]+0.7152*c[1]+0.0722*c[2];};
 const [x,y]=[lum(a),lum(b)];return (Math.max(x,y)+0.05)/(Math.min(x,y)+0.05);
}

test('at phone width the 2D page\'s notes and heading detail are 12px or more, and the detail wraps',()=>{
 const narrow=blocks().find(b=>b.includes('main:has(.p2d-tree) .note{'));
 assert.ok(narrow,'a narrow block for the 2D page');
 assert.ok(px(rule(narrow,'main:has(.p2d-tree) .note')['font-size'])>=12);
 const detail=rule(narrow,'main:has(.p2d-tree) #view-detail');
 assert.ok(px(detail['font-size'])>=12);
 assert.equal(detail.overflow,'visible');assert.equal(detail['text-overflow'],'clip');
 const tab=rule(narrow,'main:has(.p2d-tree) .document-tab');
 assert.equal(tab['white-space'],'normal');assert.equal(tab['flex-wrap'],'wrap');assert.equal(tab.height,'auto');
 // the shared narrow rule is still 9px for other pages: the 2D page's rule is the more specific one
 assert.ok(blocks().some(b=>/(^|[}\s])\.note\{font-size:9px\}/.test(b)));
});

test('the heading detail\'s colour on the 2D page reads at 4.5:1 or more on the tab',()=>{
 const colour=rule(css,'main:has(.p2d-tree) #view-detail').color;
 const tabBackground=rule(css,'.document-tab').background;
 assert.match(colour,/^#[0-9a-f]{6}$/i);assert.match(tabBackground,/^#[0-9a-f]{6}$/i);
 assert.ok(contrast(colour,tabBackground)>=4.5,`${colour} on ${tabBackground}: ${contrast(colour,tabBackground).toFixed(2)}`);
});
