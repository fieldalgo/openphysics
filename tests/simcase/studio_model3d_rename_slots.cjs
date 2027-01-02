// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A renamed 3D feature carries its name along only at the places NAME_PATHS lists (workspace-model3d.mjs): the
// physics paths where a reader takes a face or region name. This test holds that list against slot_table.json
// (python -m simcase.slots --write): (1) every path of the list is a slot of a 3D physics type; (2) every map key
// position ("...*") and every string, id, reference or selector slot of a 3D physics type is in the list or in
// EXCLUDED below, with the reason it holds no face or region name; (3) the selector slots outside the physics are the
// ones the rename walks (named selections, boundary tags, mesh controls). A new slot fails (2) until it is placed.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const TABLE=path.join(__dirname,'..','..','packages','simcase','src','simcase','slot_table.json');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
let M;
test.before(async()=>{M=await import(STATIC+'workspace-model3d.mjs');});

// The 3D physics paths that hold no face or region name: the rename leaves them as written.
const EXCLUDED={
 // maps keyed by the physics' own items (their names are the user's, not the geometry's; the names they hold are
 // listed apart, as conductors.*.region or bolts.*.between[])
 'acoustic_screens.*':'item','bolts.*':'item','bonded_sheets.*':'item','circuit.elements.*':'item','coils.*':'item',
 'conductors.*':'item','connections.links.*':'item','connections.point_masses.*':'item','connections.springs.*':'item',
 'contact.*':'item','inputs.*':'item','interfaces.*':'item','joints.*':'item','load_cases.*':'item','motion.*':'item',
 'observation_points.*':'item','outputs.*':'item','perforated_plates.*':'item','releases.*':'item',
 'response_points.*':'item',
 // keyed by the sector of a cyclic model ("all", "0", ...; mechanics_cyclic_static3d), not by a region
 'wheel_body_force_density.*':'sector',
 // keyed by a contact pair's name (the rigid surface it translates)
 'load_path.translation.*':'item',
 // the sectors of a cyclic wheel traction ("0", "1", ...) under its boundary key
 'wheel_traction.*.*':'sector',
 // the crack's semi-axes (a, b)
 'crack.semi_axes.*':'axis',
 // circuit nodes, the ends of a spring (links or "ground"), frame nodes and members, not faces
 'circuit.elements.*.nodes[]':'node','circuit.ground':'node','coils.*.nodes[]':'node','conductors.*.nodes[]':'node',
 'connections.springs.*.between[]':'link','held.*':'frame node','prescribed.*':'frame node','springs.*':'frame node',
 'member_loads[].member':'frame member','nodal_loads[].node':'frame node','path.arc_length.stop_displacement.node':'frame node',
 // shells: edges and layers of a shell, not of a 3d component
 'line_force_density.*':'shell edge','prestress_held.*':'shell edge','laminate':'material','layers[].material':'material',
 // materials and a solver's name
 'porous_regions.*.gas':'material','surrounding_material':'material','solver':'setting',
};

const segs=p=>p.match(/\[\]|[^.[\]]+/g);
/** {path under a physics entry: Set of 3D types}: its map key positions and its string-like slots. */
function positions(){
 const out=new Map(),add=(p,types)=>{if(!out.has(p))out.set(p,new Set());types.forEach(t=>out.get(p).add(t));};
 for(const s of JSON.parse(fs.readFileSync(TABLE,'utf8')).slots){
  const m=/^physics\.\*\{([^}]+)\}\.(.*)$/.exec(s.pattern);if(!m)continue;
  const types=m[1].split('|').filter(t=>t.endsWith('3d'));if(!types.length)continue;
  let p='';for(const [i,g] of segs(m[2]).entries()){p+=g==='[]'?g:(i?'.':'')+g;if(g==='*')add(p,types);}
  if(['string','id','ref','selector'].includes(s.kind))add(m[2],types);
 }
 return out;
}

test('(1) every path of NAME_PATHS is a slot of a 3D physics type, and none is excluded too',()=>{
 const slots=positions();
 for(const p of M.NAME_PATHS){assert.ok(slots.has(p),`${p} is no map key or string slot of a 3D type`);assert.ok(!(p in EXCLUDED),p);}
 assert.equal(new Set(M.NAME_PATHS).size,M.NAME_PATHS.length);
 for(const p of Object.keys(EXCLUDED))assert.ok(slots.has(p),`excluded ${p} is no slot of a 3D type`);
});

test('(2) every map key and string slot of a 3D physics type is a name path or excluded with its reason',()=>{
 const names=new Set(M.NAME_PATHS),open=[...positions()].filter(([p])=>!names.has(p)&&!(p in EXCLUDED));
 assert.deepEqual(open.map(([p,types])=>`${p} (${[...types].join(', ')})`),[]);
});

test('(3) the selector slots are the named selections, the boundary tags and the mesh controls',()=>{
 const selectors=JSON.parse(fs.readFileSync(TABLE,'utf8')).slots.filter(s=>s.kind==='selector').map(s=>s.pattern).sort();
 assert.deepEqual(selectors,['geometry<v1>.components.*.boundary_tags[].select','geometry<v1>.components.*.selections.*',
  'mesh.controls[].select']);
});
