// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The bodies a study map shows (workspace-cad-body-surface.mjs bodyFieldSurface): with every body of a one-body
// record, the surface built from the kept field is the server's own surface, value for value (the server's records of
// structural, thermo-structural, transient heat, electric and Joule runs); with some bodies of two, each stress is the
// volume-weighted mean over its own body's tetrahedra, with a vertex per body where bodies meet, and the ranges are the
// shown surface's.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const b64=(Type,values)=>Buffer.from(new Type(values).buffer).toString('base64');
const read=(Type,text)=>{const b=Buffer.from(text,'base64');return new Type(b.buffer,b.byteOffset,b.byteLength/Type.BYTES_PER_ELEMENT);};
let M;
test.before(async()=>{M=await import(root+'workspace-cad-body-surface.mjs');});

test('every body of a one-body record: the server\'s surface, value for value, at every saved time',()=>{
 let compared=0;
 for(const file of ['cad_structure_records.json','cad_study_records.json']){
  for(const [name,r] of Object.entries(JSON.parse(fs.readFileSync(path.join(__dirname,file),'utf8')).records)){
   if(!r.field||!r.surface?.positions||M.fieldBodies(r).length!==1)continue;
   const s=M.bodyFieldSurface(r,M.fieldBodies(r));
   const P=read(Float32Array,r.surface.positions),Q=read(Float32Array,s.positions);
   const at=new Map();for(let i=0;i<P.length/3;i++)at.set(`${P[3*i]},${P[3*i+1]},${P[3*i+2]}`,i);
   assert.equal(Q.length,P.length,name);
   for(const k of ['temperature','potential','displacement','von_mises','principal_max','principal_min']){
    if(r.surface[k]===undefined){assert.equal(s[k],undefined,`${name} ${k}`);continue;}
    const A=[r.surface[k]].flat(),B=[s[k]].flat(),c=k==='displacement'?3:1;
    assert.equal(B.length,A.length,`${name} ${k} times`);
    A.forEach((a,t)=>{const x=read(Float32Array,a),y=read(Float32Array,B[t]);
     for(let v=0;v<Q.length/3;v++){const i=at.get(`${Q[3*v]},${Q[3*v+1]},${Q[3*v+2]}`);
      for(let j=0;j<c;j++)assert.equal(y[c*v+j],x[c*i+j],`${name} ${k} t${t} vertex ${v}`);}});
    compared++;
   }
   for(const k of ['von_mises_min','von_mises_max','principal_min_min','principal_max_max'])
    if(r.surface[k])assert.ok(Math.abs(s[k].value-r.surface[k].value)<=1e-6*Math.abs(r.surface[k].value),`${name} ${k}`);
  }
 }
 assert.ok(compared>=20,`${compared} maps compared`);
});

// two tetrahedra sharing the face (0, 1, 2): body3 above (apex 3), body6 below (apex 4, twice as tall)
const X=[0,0,0, 1,0,0, 0,1,0, 0.2,0.2,1, 0.2,0.2,-2].map(v=>v*1e-3);
const record={surface:{origin_m:[0,0,0],unit:'mm'},field:{nodes_m:b64(Float64Array,X),tetrahedra:b64(Uint32Array,[0,1,2,3, 0,2,1,4]),
 regions:b64(Uint32Array,[0,1]),region_names:['body3','body6'],
 displacement_m:b64(Float64Array,[0,0,0, 1,0,0, 0,1,0, 0,0,1, 0,0,-1].map(v=>v*1e-6)),
 von_mises_pa:b64(Float64Array,[100,400]),principal_stress_pa:b64(Float64Array,[10,0,-10, 40,0,-40]),
 temperature_k:[b64(Float64Array,[300,300,300,300,300]),b64(Float64Array,[300,301,302,350,310])],saved_s:[0,1],
 potential_v:b64(Float64Array,[0,0.5,1,2,NaN])}};
const byNode=s=>{const P=read(Float32Array,s.positions),out=new Map();
 for(let v=0;v<P.length/3;v++){const i=[0,1,2,3,4].find(n=>[0,1,2].every(c=>Math.abs(P[3*v+c]-X[3*n+c])<1e-9));out.set(i,v);}return out;};

test('one body of two: its own vertices and stress; the ranges are its surface\'s',()=>{
 const s=M.bodyFieldSurface(record,['body3']),at=byNode(s);
 assert.deepEqual([...at.keys()].sort(),[0,1,2,3]);
 const vm=read(Float32Array,s.von_mises);
 for(const n of [0,1,2,3])assert.equal(vm[at.get(n)],100,'body6\'s 400 does not reach body3\'s faces');
 assert.deepEqual([s.von_mises_min.value,s.von_mises_max.value,s.principal_max_max.value,s.principal_min_min.value],[100,100,10,-10]);
 const u=read(Float32Array,s.displacement);assert.equal(u[3*at.get(3)+2],Math.fround(1e-6));
 assert.equal(s.temperature.length,2,'one temperature per saved time');
 assert.deepEqual([s.temperature_min.value,s.temperature_max.value],[300,350]);
 assert.deepEqual([s.potential_min.value,s.potential_max.value],[0,2]);
 assert.equal(M.bodyFieldSurface(record,['body6']).potential_max.value,1,'the insulating apex (NaN) is no part of the range');
});

test('both bodies: a shared node has a vertex in each body, each with its own body\'s stress',()=>{
 const s=M.bodyFieldSurface(record,['body3','body6']),vm=read(Float32Array,s.von_mises),hi=read(Float32Array,s.principal_max);
 const P=read(Float32Array,s.positions);
 const at=n=>[...Array(P.length/3).keys()].filter(v=>[0,1,2].every(c=>Math.abs(P[3*v+c]-X[3*n+c])<1e-9));
 // the three nodes of the shared face: one vertex in body3 (its stress 100) and one in body6 (400), not their mean
 for(const n of [0,1,2]){assert.deepEqual(at(n).map(v=>vm[v]).sort((a,b)=>a-b),[100,400],`node ${n}`);
  assert.deepEqual(at(n).map(v=>hi[v]).sort((a,b)=>a-b),[10,40]);}
 assert.deepEqual(at(3).map(v=>vm[v]),[100]);assert.deepEqual(at(4).map(v=>vm[v]),[400]);
 assert.equal(s.counts.vertices,8,'five nodes, three of them in both bodies');
 assert.equal(s.counts.triangles,6,'the shared face is inside');
 assert.deepEqual([s.von_mises_min.value,s.von_mises_max.value],[100,400]);
});

test('which bodies are shown, and when the map is partial',()=>{
 const hidden=new Set(['body6','gone']);
 assert.deepEqual(M.shownBodies(record,hidden),{bodies:['body3','body6'],shown:['body3'],partial:true});
 // stage 8 (item 9, step d): one set for every result shown; a name this record lacks is kept and ignored here
 assert.deepEqual([...hidden],['body6','gone'],'a name the record does not have is kept for the other runs');
 assert.deepEqual(M.shownBodies(record,new Set(['gone'])),{bodies:['body3','body6'],shown:['body3','body6'],partial:false},'and is not a partial map');
 assert.deepEqual(M.shownBodies({...record,field:undefined},new Set(['body3'])),{bodies:[],shown:[],partial:false});
 assert.deepEqual(M.partialScaleText(['body3'],'0–2 V'),{en:' · colour scale over the surface of the bodies shown (body3); the whole run: 0–2 V',
  ko:' · 색 범위: 보이는 바디(body3)의 표면; 실행 전체: 0–2 V'});
});
