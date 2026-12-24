// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// While the model is rebuilt every control of the CAD inspector is off; the library picker says why, once, in the
// words of the rebuild's status bar, and nothing is added where there is no picker.
const test=require('node:test'),assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
function fakeDocument(){
 class El{constructor(tag){this.tagName=tag.toUpperCase();this.children=[];this.attrs={};this.id='';this.className='';this._text='';this.parent=null;}
  append(...c){for(const x of c){x.parent=this;this.children.push(x);}}
  before(x){const sib=this.parent.children;x.parent=this.parent;sib.splice(sib.indexOf(this),0,x);}
  setAttribute(k,v){this.attrs[k]=String(v);}
  set textContent(v){this._text=String(v);}get textContent(){return this._text+this.children.map(c=>c.textContent).join('');}
  all(){return [this,...this.children.flatMap(c=>c.all())];}
  querySelector(sel){return this.all().slice(1).find(e=>e.id===sel.slice(1))??null;}
 }
 return {createElement:t=>new El(t)};
}

test('the library picker says the model is being rebuilt, once, in both languages',async()=>{
 const P=await import(root+'workspace-cad-library.mjs'),T=await import(root+'workspace-cad-task.mjs');
 const prev=globalThis.document;globalThis.document=fakeDocument();
 try{
  const inspector=document.createElement('div'),panel=document.createElement('div'),picker=document.createElement('div');
  picker.id='cad-material-library';panel.append(picker);inspector.append(panel);
  const line=P.rebuildingLine(inspector,en=>en);
  assert.equal(line.textContent,'Rebuilding the model… the library can be used again when it is done.');
  assert.ok(line.textContent.startsWith(T.cadTaskWords('replay',{}).en));
  assert.equal(panel.children[0],line);assert.equal(panel.children[1],picker);assert.equal(line.attrs.role,'status');
  assert.equal(P.rebuildingLine(inspector,en=>en),null);assert.equal(panel.children.length,2);
  const ko=document.createElement('div'),k=document.createElement('div');k.id='cad-material-library';ko.append(k);
  const kl=P.rebuildingLine(ko,(en,kr)=>kr);
  assert.equal(kl.textContent,'모델을 다시 만드는 중… 끝나면 라이브러리를 다시 쓸 수 있습니다.');
  assert.ok(kl.textContent.startsWith(T.cadTaskWords('replay',{}).ko));
  assert.equal(P.rebuildingLine(document.createElement('div'),en=>en),null);
 }finally{globalThis.document=prev;}
});
