// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The porous, semiconductor and conjugate heat pages take the units the document's reader takes: a value a file wrote in
// min, mK or W/(cm K) was refused by Apply, also when nothing was changed.
const {test}=require('node:test');const assert=require('node:assert/strict');
const path=require('node:path');const {pathToFileURL}=require('node:url');
const page=name=>import(pathToFileURL(path.join(__dirname,'..','..','packages','simcase','src','simcase','studio','static',`workspace-physics2d-${name}.mjs`)).href);
const near=(a,b)=>assert.ok(Math.abs(a-b)<=1e-12*Math.abs(b),`${a} ${b}`);

test('the units of the reader are taken, with their SI value',async()=>{
 const porous=await page('porous'),semiconductor=await page('semiconductor'),conjugate=await page('conjugate');
 for(const [m,text,kind,si] of [[porous,'2 min','time',120],[porous,'500 um','length',5e-4],[porous,'1 GPa','traction',1e9],[porous,'2 kPa','pressure',2e3],
  [semiconductor,'0.01 ms','lifetime',1e-5],[semiconductor,'200 mV','voltage',0.2],[semiconductor,'300000 mK','temperature',300],[semiconductor,'0.0004 cm','length',4e-6],[semiconductor,'1e16 1/cm^3','concentration',1e22],
  [conjugate,'1.5 W/(cm K)','conductivity',150],[conjugate,'10 W/cm^3','source',1e7],[conjugate,'26.85 degC','temperature',300]]){
  const got=m.quantity(text,kind,'the value');assert.equal(got.text,text);near(got.si,si);}
});
test('a temperature is judged in kelvin, not by the number typed',async()=>{
 for(const name of ['semiconductor','conjugate']){const {quantity}=await page(name),take=t=>quantity(t,'temperature','the temperature',{sign:'positive'});
  near(take('-10 degC').si,263.15);assert.throws(()=>take('-300 degC'),/must be above 0/);assert.throws(()=>take('0 K'),/must be above 0/);assert.throws(()=>take('300 F'),/is not a unit of the temperature/);}
});
