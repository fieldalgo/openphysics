// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Studio's 2D physics page shell, S16 (pre-registered 2026-12-23, the boundary-layer acoustics page): a field that
// gives `no_value_note` may hold NaN at some nodes of some steps (an acoustic phase where |p| is below 1e-6 of that
// frequency's largest). Those places have no value: they are left out of the colour range (at the step and over all
// steps), painted grey, probed as "no value (note)", and the model gives the note. A field without NaN, or an older
// record, reads as before; the record check refuses a note that is not text.
const test=require('node:test');
const assert=require('node:assert/strict');
const root='../../packages/simcase/src/simcase/studio/static/';
let P;
test.before(async()=>{P=await import(root+'workspace-physics2d.mjs');});
const b64=(Array,values)=>Buffer.from(new Array(values).buffer).toString('base64');
const NOTE='|p| below 1e-6 of its largest: no phase';
function record(extra={}){
 // two triangles: (0,1,2) and (1,3,2); node 0 has no phase at the first frequency
 const steps={fields:{ph:[[NaN,10,20,30],[5,15,25,35]].map(v=>b64(Float32Array,v))}};
 return {result:P.RECORD,run:'p2d-test',adapter:'scalar-test',kind:'test.scalar2d',document:{physics:{s:{type:'test.scalar2d'}}},
  mesh:{nodes:b64(Float64Array,[0,0,1,0,0,1,1,1]),node_count:4,triangles:b64(Uint32Array,[0,1,2,1,3,2]),triangle_count:2,boundary:{}},
  fields:[{name:'ph',title:'phase',unit:'deg',where:'nodes',no_value_note:NOTE,values:steps.fields.ph[1]}],default_field:'ph',vector:null,
  values:[],frequency:{values:[100,200],unit:'Hz'},steps,...extra};
}
const transform=P=>P.makeTransform({xmin:0,xmax:1,ymin:0,ymax:1},40,40,{margin:0});

test('S16: NaN places are out of the range, grey, and probed as no value with the note',()=>{
 const r=record();assert.ok(P.checkRecord(r));
 const a=P.atInstant(r,0),model=P.fieldModel(a,'ph',{range:'instant'});
 assert.deepEqual([model.min,model.max],[10,30]);
 assert.equal(model.noValueNote,NOTE);
 const all=P.fieldModel(a,'ph');
 assert.deepEqual([all.min,all.max],[5,35]);                 // over both steps, the NaN left out
 assert.equal(P.probeText(a,'ph',[0.1,0.1]),`phase: no value (${NOTE}) at x = 0.1 m, y = 0.1 m`);
 assert.match(P.probeText(a,'ph',[0.9,0.9]),/^phase = 2\d\.?\d* deg at x = 0\.9 m/);
 const image={width:40,height:40,data:new Uint8ClampedArray(40*40*4)},sample=new Float64Array(40*40);
 const painted=P.paintField(image,a,'ph',transform(P),{range:'instant',sample});
 assert.ok(painted>1000);
 const o=4*(38*40+1);                                        // a pixel near node 0 (screen y down)
 assert.ok(Number.isNaN(sample[38*40+1]));
 assert.deepEqual([...image.data.slice(o,o+3)],P.MASK_GREY);
});

test('S16: a step without NaN, a field without the note and an older record read as before',()=>{
 const r=record(),b=P.atInstant(r,1);
 assert.equal(P.fieldModel(b,'ph',{range:'instant'}).noValueNote,undefined);
 assert.deepEqual([P.fieldModel(b,'ph',{range:'instant'}).min,P.fieldModel(b,'ph',{range:'instant'}).max],[5,35]);
 const plain=record({frequency:undefined,steps:undefined});delete plain.fields[0].no_value_note;
 assert.ok(P.checkRecord(plain));
 assert.equal(P.fieldModel(plain,'ph').noValueNote,undefined);
 assert.throws(()=>P.checkRecord(record({fields:[{...record().fields[0],no_value_note:3}]})),/gives the words of its no-value places as text\./);
});
