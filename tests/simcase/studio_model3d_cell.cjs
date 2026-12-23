// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's periodic cells (workspace-model3d-cell.mjs) through the pages' shared functions, on a small record of the
// route's form: the words, the tree and the refusal's mark, the menu, the fields of each case and the drawn surface, the
// tensor tables (HS2: the summary's numbers to six digits), the probe, Compare, a session written and read, and the
// part of the page that keeps the run as a material. The route itself is in test_studio_homogenization3d.py.
const {test,before}=require('node:test');const assert=require('node:assert/strict');const {createHash}=require('node:crypto');
const root='../../packages/simcase/src/simcase/studio/static/';let C,V,S;
before(async()=>{C=await import(root+'workspace-model3d-cell.mjs');V=await import(root+'workspace-model3d-wave.mjs');S=await import(root+'workspace-model3d-session.mjs');});
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'})[c]);
const b64=(Type,values)=>Buffer.from(Type.from(values).buffer).toString('base64');
const VOIGT=['xx','yy','zz','yz','xz','xy'];
const document=kind=>({openphysics:'0.3',name:'cell',geometry:{version:1,components:{body:{dimension:'3d',length_unit:'mm',domain:{xmin:0,xmax:1,ymin:0,ymax:1,zmin:0,zmax:1},background:{material:'soft'},features:[]}}},
 materials:{soft:{youngs_modulus:'3.5 GPa',poisson_ratio:0.4,thermal_conductivity:'0.3 W/(m K)'}},physics:{c:{type:kind,cell:'whole'}},mesh:{element_size:'1 mm'}});
function record(kind){
 const stiff=kind===C.CELL_STIFFNESS,order=stiff?VOIGT:['x','y','z'],names=stiff?[...VOIGT,'1 K']:order,doc=document(kind),n=names.length;
 const tensor=order.map((_,i)=>({unit:stiff?'Pa':'W/(m K)',values:order.map((_,j)=>i===j?1.23456789*(i+1):0)}));
 const digest=createHash('sha256').update(JSON.stringify(doc)).digest('hex');
 const [node,tri]=stiff?['displacement_magnitude','von_mises_stress']:['temperature_fluctuation','heat_flux_magnitude'];
 const values={run:'h3d-0123456789ab',document_sha256:digest,cases:names.map((name,k)=>({index:k+1,name})),component_order:order,regions:{soft:{material:'soft',fraction:1}},
  cell_size:{unit:'m',values:[1e-3,1e-3,1e-3]},cell_mesh:{nodes:4,tetrahedra:1},relative_asymmetry:1.5e-16,mesh:{route:'extrude',nodes:4,tetrahedra:1},
  ...(stiff?{elasticity_tensor:tensor,linear_expansion_coefficient:{unit:'1/K',values:[1e-5,2e-5,3e-5,0,0,0]},thermal_conductivity:order.slice(0,3).map((_,i)=>({values:[0,1,2].map(j=>i===j?0.123456789:0)})),
   thermal_conductivity_component_order:['x','y','z']}:{thermal_conductivity:tensor})};
 return {result:stiff?C.CELL_STIFFNESS_RECORD:C.CELL_CONDUCTIVITY_RECORD,run:values.run,document:doc,document_sha256:digest,values,mesh:values.mesh,maps:'kept',
  surface:{ok:true,positions:b64(Float32Array,[0,0,0,1,0,0,0,1,0,0,0,1]),indices:b64(Uint32Array,[0,2,1,0,1,3]),triangle_faces:b64(Uint32Array,[0,1]),triangle_regions:b64(Uint32Array,[0,0]),
   counts:{vertices:4,triangles:2},region_names:['soft'],field:tri,
   case_node_field:node,case_triangle_field:tri,case_node_fields:b64(Float32Array,Array.from({length:4*n},(_,i)=>i)),case_triangle_fields:b64(Float32Array,Array.from({length:2*n},(_,i)=>100+i))}};
}
const KINDS=()=>[C.CELL_STIFFNESS,C.CELL_CONDUCTIVITY];

test('the English and Korean words have equal keys and placeholders, the Korean in Hangul',()=>{
 const {en,ko}=C.STRINGS;assert.deepEqual(Object.keys(ko).sort(),Object.keys(en).sort());
 for(const [k,v] of Object.entries(ko)){assert.match(v,/[가-힣]/,k);assert.deepEqual((v.match(/\{\w+\}/g)??[]).sort(),(en[k].match(/\{\w+\}/g)??[]).sort(),k);}
});

test('the tree names the cell and its materials, and marks the row a refusal names',()=>{
 for(const kind of KINDS()){
  const rows=V.waveRows(document(kind));assert.deepEqual(rows.map(r=>r.key),['wave','wave:material']);assert.equal(rows[0].note,'the whole cell');
  assert.match(rows[1].note,/^soft E 3\.5 GPa, ν 0\.4, k 0\.3 W/);assert.ok(rows.every(r=>!r.problem));
  for(const [path,key] of [['physics.c.cell','wave'],['materials.soft.youngs_modulus','wave:material']])
   assert.deepEqual(V.waveRows(document(kind),{run:{ok:false,path}}).filter(r=>r.problem).map(r=>r.key),[key]);
  assert.match(C.cellPage(document(kind),document(kind).physics.c,'wave',{esc}),new RegExp(kind.replace('.','\\.')));
 }
});

test('every case has its own fields, and the drawn surface is those of the case chosen',()=>{
 for(const kind of KINDS()){
  const r=record(kind),menu=V.menuOf(r),[tri,node]=C.CELL_QUANTITIES[r.result];
  assert.equal(menu.length,kind===C.CELL_STIFFNESS?7:3);assert.equal(menu[0].label,kind===C.CELL_STIFFNESS?'unit strain xx':'1 K/m along x');
  if(kind===C.CELL_STIFFNESS)assert.equal(menu[6].label,'heated by 1 K, free');
  menu.forEach((m,k)=>{
   assert.deepEqual([...V.recordValues(r,node.field,m.index)],[0,1,2,3].map(i=>4*k+i));assert.deepEqual([...V.recordValues(r,tri.field,m.index)],[100+2*k,101+2*k]);
   const drawn=V.waveSurface(r,tri.field,m.index);assert.deepEqual([drawn.temperature_min.value,drawn.temperature_max.value],[100+2*k,101+2*k]);
   assert.ok(!Object.keys(drawn).some(key=>key.startsWith('case_')));
  });
  assert.throws(()=>V.recordValues(r,node.field,menu.length+1),{message:`case: 1 to ${menu.length}`});
 }
});

test('the tables are the tensors to six digits, on their own components',()=>{
 const v=record(C.CELL_STIFFNESS).values,[c,alpha,k]=C.cellTables(v);
 assert.deepEqual(c.head,['',...VOIGT]);assert.deepEqual(c.rows[1],['yy','0','2.46914','0','0','0','0']);
 assert.deepEqual(alpha.rows,[['α','0.00001','0.00002','0.00003','0','0','0']]);assert.deepEqual(k.head,['','x','y','z']);assert.equal(k.rows[2][3],'0.123457');
 assert.deepEqual(C.cellTables(record(C.CELL_CONDUCTIVITY).values).map(t=>t.rows.length),[3]);
 assert.deepEqual(V.waveValueRows(v,C.CELL_STIFFNESS_RECORD).map(r=>r[0]),['Volume fraction of soft','Cell size','Mesh of the whole cell','Relative asymmetry']);
});

test('the probe, Compare and a session',()=>{
 const at={point:[0.1,0.2,0.3],region:'soft',case_index:7,case:'1 K',von_mises_stress:{value:5},displacement_magnitude:{value:2},stress:{value:{xx:1,yy:2}}};
 assert.match(V.waveProbeText(at,'mm'),/^heated by 1 K, free: von Mises 5 Pa, \|u\| = 2 m, σ = \(xx 1, yy 2\) Pa at \(0\.1, 0\.2, 0\.3\) mm, in soft\.$/);
 for(const kind of KINDS()){
  const r=record(kind),rows=V.waveCompareRows(r,r);assert.equal(rows.length,r.values.component_order.length);assert.match(rows[0][0],/^[CK]\((xx, xx|x, x)\)$/);assert.match(rows[0][3],/^0 /);
  const text=S.writeModel3dSession(r.document,null,[r]),again=S.readModel3dSession(typeof text==='string'?JSON.parse(text):text);
  assert.deepEqual(again.runs,[r]);
 }
});

test('only a run the server still holds is kept as a material; a refusal is shown escaped',()=>{
 assert.match(C.keepHtml('h3d-1','',esc),/<button type="button" data-m3-keep-material aria/);assert.match(C.keepHtml(null,'',esc),/data-m3-keep-material disabled/);
 assert.match(C.keepHtml('h3d-1','C(xx, yz) <1>',esc),/role="alert"[^>]*>C\(xx, yz\) &lt;1&gt;</);
});
