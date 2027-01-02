// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD document version 9 (docs/packages/simcase/cad_document_v9.md, extending cad_document_v8.md):
// validation, the in-memory upgrade of versions 1-8, identifier allocation and the per-face view of
// conditions.
// tools/studio_cad/document.rs applies the same checks with the same codes and pointers.
import {textDigest} from './workspace-cad-sha256.mjs';
export const CAD_DOCUMENT_VERSION=17;
/** Exact millimetres per document unit. */
export const CAD_UNITS=Object.freeze({mm:1,cm:10,m:1000,in:25.4});
/** Right-handed built-in planes: sketch x, sketch y and normal in model coordinates. */
export const CAD_PLANES=Object.freeze({
 XY:Object.freeze({x_axis:[1,0,0],y_axis:[0,1,0],normal:[0,0,1]}),
 YZ:Object.freeze({x_axis:[0,1,0],y_axis:[0,0,1],normal:[1,0,0]}),
 ZX:Object.freeze({x_axis:[0,0,1],y_axis:[1,0,0],normal:[0,1,0]})});

const MESSAGES={
 CAD_VERSION:'Unsupported CAD document version.',
 CAD_VERSION_NEWER:'This CAD document was written by a newer Studio. Open it in a newer Studio.',
 CAD_SCHEMA:'The CAD document has an unknown, missing or wrongly typed entry.',
 CAD_ID_INVALID:'A CAD ID must be 1 to 64 characters from A-Z, a-z, 0-9, _, . and -.',
 CAD_ID_DUPLICATE:'Two CAD entities have the same ID.',
 CAD_ID_UNKNOWN:'A CAD entry refers to an ID that does not exist.',
 CAD_UNIT:'The CAD length unit must be mm, cm, m or in.',
 CAD_RANGE:'A CAD length, temperature or physical value is outside its bounds.',
 CAD_PLANE_INVALID:'A CAD workplane needs nonzero, perpendicular x and normal axes.',
 CAD_PLANE_UNSUPPORTED:'Sketching on a face is not supported yet.',
 CAD_CONDITION_OVERLAP:'A face is in two thermal conditions or in two mesh size conditions.',
 CAD_FEATURE_ORDER:'A CAD command refers to an entity that a later command defines.',
 CAD_SKETCH_REUSED:'A sketch is used by two features.',
 CAD_FEATURE_IN_USE:'A later command, a workplane or a body entry still refers to this item.',
 CAD_IMPORT:'A STEP file of the CAD document cannot be used.',
 CAD_PATTERN:'A CAD pattern cannot repeat this feature, or the patterns make too many copies.',
 CAD_SWEEP:'A CAD sweep has a path that is not one open chain of lines and arcs.',
 CAD_LOFT:'A CAD loft has a section that is not one closed loop.',
 CAD_ENCLOSURE:'A CAD enclosure cannot be built around these bodies.',
};
/**
 * A document error: a stable code, a JSON pointer into the document, an English sentence and, for
 * some codes, `params` that Studio uses to word the message (contract section 11).
 */
export class CadDocumentError extends Error{
 constructor(code,path='',message=MESSAGES[code],params){
  super(message??MESSAGES[code]);this.name='CadDocumentError';this.code=code;this.path=path;
  if(params!==undefined)this.params=params;
 }
}
const fail=(code,path,message,params)=>{throw new CadDocumentError(code,path,message,params);};

const ID=/^[A-Za-z0-9_.-]{1,64}$/;
const MAX_SAFE=Number.MAX_SAFE_INTEGER;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const pointer=(path,key)=>path+'/'+String(key).replaceAll('~','~0').replaceAll('/','~1');

function shape(value,path,required,optional=[]){
 if(!isObject(value))fail('CAD_SCHEMA',path);
 for(const key of Object.keys(value))if(!required.includes(key)&&!optional.includes(key))fail('CAD_SCHEMA',pointer(path,key),`Unknown key ${JSON.stringify(key)} in the CAD document.`);
 for(const key of required)if(!Object.hasOwn(value,key))fail('CAD_SCHEMA',pointer(path,key),`Missing key ${JSON.stringify(key)} in the CAD document.`);
}
// a list a user grows (a limit of 16 or more) over its limit says how long it is and the limit (the walk of batch 13: the
// words name both); a short fixed list (a pair, a vector) is a shape, refused as before
const list=(value,path,max)=>{if(!Array.isArray(value))fail('CAD_SCHEMA',path);if(value.length>max)fail('CAD_SCHEMA',path,undefined,max>=16?{count:value.length,limit:max}:undefined);return value;};
const text=(value,path)=>{if(typeof value!=='string')fail('CAD_SCHEMA',path);return value;};
const number=(value,path)=>{if(typeof value!=='number'||!Number.isFinite(value))fail('CAD_SCHEMA',path);return value;};
const vector=(value,path,n)=>{list(value,path,n);if(value.length!==n)fail('CAD_SCHEMA',path);value.forEach((x,i)=>number(x,path+'/'+i));return value;};

/** The value as written, or the largest integer suffix it can raise next_id to. */
function suffix(id){
 const m=/(\d+)$/.exec(id),n=m?Number(m[1]):0;
 return n<MAX_SAFE?n:0;     // suffixes beyond 2^53-1 cannot equal a generated name
}

// ---- grammars: the command and constraint keys of each version -----------------------------------
const OPS3={sketch:['op','id','plane','points','lines','constraints'],extrude:['op','id','sketch','body','depth'],
 split_side:['op','line','children'],set_dimension:['op','target','value']};
const OPS4={sketch:['op','id','plane','points','lines','constraints'],extrude:['op','id','sketch','body','depth'],
 split_side:['op','id','line','children']};
const OPS5={sketch:['op','id','plane','points','lines','arcs','circles','constraints'],
 extrude:['op','id','sketch','body','operation','depth','flip'],
 revolve:['op','id','sketch','body','operation','axis','angle','flip'],
 hole:['op','id','sketch','body','diameter','depth'],
 boolean:['op','id','body','operation','tools'],
 split_side:['op','id','line','children']};
const RULES4={fixed:['id','kind','point'],origin:['id','kind','point'],horizontal:['id','kind','line'],
 vertical:['id','kind','line'],length:['id','kind','line','value']};
const RULES5={...RULES4,coincident:['id','kind','points'],point_on:['id','kind','point','curve'],
 midpoint:['id','kind','point','line'],parallel:['id','kind','lines'],perpendicular:['id','kind','lines'],
 equal:['id','kind','curves'],tangent:['id','kind','curves'],concentric:['id','kind','curves'],
 coordinate:['id','kind','point','axis','value'],distance:['id','kind','from','to','value'],
 radius:['id','kind','curve','value'],diameter:['id','kind','curve','value'],angle:['id','kind','lines','value']};
/** Version 7 adds the import and the edits of any body (version 7 sections 4 and 7). */
const OPS7={...OPS5,import:['op','id','file','body','item','occurrence'],
 fillet:['op','id','body','radius','edges'],chamfer:['op','id','body','distance','edges'],
 offset_faces:['op','id','body','distance','faces'],delete_faces:['op','id','body','faces']};
/**
 * The display keys an import may carry from version 16 on, in the writers' order after the version 7 keys
 * (version 16 section 4.1): `name` and `appearance`. Display only: no mesh key or record reads them.
 */
export const CAD_IMPORT_DISPLAY_KEYS=Object.freeze(['name','appearance']);
/**
 * The document version that brings an import's `surfaces` (version 16 section 4.1): `"analytic"` reads
 * the file's revolved lines as the cylinders, cones and planes they are; absent, the file is read as
 * written. One constant, as in the worker: a version is frozen once a release writes it, so this moves
 * if one is published first.
 */
export const CAD_SURFACES_VERSION=16;
/**
 * The document version that brings an import's `accept` (version 16 section 4.9): `"kernel_check"` accepts
 * a solid that fails only the kernel's named strict tests, with a warning on every result. One constant, as
 * in the worker, so it moves with the version if one is published first.
 */
export const CAD_ACCEPT_VERSION=16;
/** The keys an import may carry after the version 7 keys, in the writers' order, each with the version
 * that brought it: how its surfaces are read, whether a solid failing only the strict check is accepted,
 * then the display keys. */
/**
 * The document version that brings the keys of a STEP assembly read as an assembly document (version 16
 * section 4.2): an import's `unplaced`, an assembly's own `files` and an instance's `source`. One constant for
 * the three, as in the worker's reader.
 */
export const CAD_STEP_ASSEMBLY_SINCE=16;
export const CAD_IMPORT_OPTIONAL_KEYS=Object.freeze([['surfaces',CAD_SURFACES_VERSION],['accept',CAD_ACCEPT_VERSION],['name',16],['appearance',16],['unplaced',CAD_STEP_ASSEMBLY_SINCE]]);
const importOptional=grammar=>CAD_IMPORT_OPTIONAL_KEYS.filter(([,from])=>grammar>=from).map(([k])=>k);
/** The keys of an import's appearance (version 16 section 4.1). */
export const CAD_APPEARANCE_KEYS=Object.freeze(['color']);
/** The keys of a pattern by kind (version 8 section 4). */
export const CAD_PATTERN_KEYS=Object.freeze({
 linear:Object.freeze(['op','id','body','features','kind','direction','spacing','count']),
 circular:Object.freeze(['op','id','body','features','kind','axis','angle','count']),
 mirror:Object.freeze(['op','id','body','features','kind','plane'])});
/** Version 8 adds shells, patterns and drafts (version 8 section 4); a pattern's keys depend on its kind. */
const OPS8={...OPS7,shell:['op','id','body','thickness','open'],pattern:CAD_PATTERN_KEYS.linear,
 draft:['op','id','body','angle','neutral','flip','faces']};
/** The keys and constraint kinds of each grammar: 3 (versions 1-3), 4, 5, 6 (the commands of 5), 7 and 8. */
/** Version 9 adds sweeps and lofts (version 9 section 4). */
const OPS9={...OPS8,sweep:['op','id','sketch','body','operation','path'],loft:['op','id','body','operation','sections']};
/** The keys of a sweep's path: a path sketch or a helix (version 9 section 4). */
export const CAD_SWEEP_PATH_KEYS=Object.freeze({sketch:Object.freeze(['sketch']),helix:Object.freeze(['axis','pitch','turns','hand'])});
/**
 * Version 16 adds the clean-up features `repair` and `defeature` and the region features `enclosure` and
 * `cavity` (version 16 sections 5.1, 5.2, 6.1 and 6.2): their required keys here, their optional keys in
 * CAD_OPTIONAL_KEYS.
 */
const OPS16={...OPS9,repair:['op','id','body','gap_mm'],defeature:['op','id','body'],
 enclosure:['op','id','body','shape','around','margin'],cavity:['op','id','body','from']};
/** The optional keys of the version 16 features, in the writers' order after their required keys. */
export const CAD_OPTIONAL_KEYS=Object.freeze({repair:Object.freeze(['short_edge_mm','sliver_mm','patch_holes']),
 defeature:Object.freeze(['holes_mm','fillets_mm','chamfers_mm','keep']),enclosure:Object.freeze(['axis','subtract']),cavity:Object.freeze(['void'])});
/** The sizes of a defeature, at least one of which is given (version 16 section 5.2). */
export const CAD_DEFEATURE_SIZES=Object.freeze(['holes_mm','fillets_mm','chamfers_mm']);
/** The shapes of an enclosure and the axes of a cylinder enclosure (version 16 section 6.1). */
export const CAD_ENCLOSURE_SHAPES=Object.freeze(['box','cylinder','sphere']);
export const CAD_ENCLOSURE_AXES=Object.freeze(['x','y','z']);
/** The keys of an enclosure's margin object by shape, in the writers' order (version 16 section 6.1). */
export const CAD_MARGIN_KEYS=Object.freeze({box:Object.freeze(['x','y','z']),cylinder:Object.freeze(['radial','axial'])});
/** The limits of version 16 section 7: face references in a `keep`, bodies an enclosure is built around,
 * the largest repair gap (mm) and the largest enclosure margin (mm). */
export const CAD_V16_LIMITS=Object.freeze({keep:128,around:64,gap_mm:1,margin_mm:1e6});
/** The first version whose documents hold up to 512 commands and 512 body entries (version 16 section 7);
 * before it, 128 each. */
export const CAD_LONG_LISTS_VERSION=16;
/** The most commands, or body entries, a document of this grammar holds. */
export const cadListLimit=grammar=>grammar>=CAD_LONG_LISTS_VERSION?512:128;
/** The outer faces of an enclosure by shape (version 16 section 6.1): the source after `<enclosure>/`. */
export const CAD_ENCLOSURE_FACES=Object.freeze({box:Object.freeze(['x_low','x_high','y_low','y_high','z_low','z_high']),
 cylinder:Object.freeze(['side','low','high']),sphere:Object.freeze(['surface'])});
const GRAMMARS={3:{ops:OPS3,rules:RULES4},4:{ops:OPS4,rules:RULES4},5:{ops:OPS5,rules:RULES5},6:{ops:OPS5,rules:RULES5},
 7:{ops:OPS7,rules:RULES5},8:{ops:OPS8,rules:RULES5},9:{ops:OPS9,rules:RULES5},10:{ops:OPS9,rules:RULES5},11:{ops:OPS9,rules:RULES5},12:{ops:OPS9,rules:RULES5},13:{ops:OPS9,rules:RULES5},14:{ops:OPS9,rules:RULES5},15:{ops:OPS9,rules:RULES5},16:{ops:OPS16,rules:RULES5},17:{ops:OPS16,rules:RULES5}};
/** The features a pattern can repeat (version 8 section 4). */
const PATTERNABLE=['extrude','revolve','hole'];
/** The feature applications that the patterns of one document may make together (version 8 section 4). */
export const CAD_PATTERN_LIMIT=256;
/** The axis of a plane that a direction names (version 8 section 3). */
const PLANE_AXES=['x','y','normal'];
/** The commands of version 7 that change an existing body by naming its faces or edges (section 7). */
export const CAD_FACE_EDITS=Object.freeze(['fillet','chamfer','offset_faces','delete_faces']);
const REASONS=['split','merge','deleted'];
/** The commands of version 8 that name faces of a body to change it: shell `open`, draft `faces`. */
export const CAD_BODY_EDITS=Object.freeze(['shell','draft']);
const OPERATIONS=['new','join','cut','intersect'],BOOLEANS=['union','cut','intersect'];
/** Constraint dimensions: Studio edits their value in place (contract section 5). */
export const CAD_DIMENSION_KINDS=Object.freeze(['length','coordinate','distance','radius','diameter','angle']);
/** Constraint values that are lengths (bounded 1e-5 to 1e6 mm); a coordinate is a signed length. */
export const CAD_LENGTH_KINDS=Object.freeze(['length','distance','radius','diameter']);
const CURVES=['lines','arcs','circles'];
/** The required value fields of each condition kind (version 6 section 6, `potential` version 10
 * section 6, the structural kinds version 11 section 6); versions 4 and 5 know the first. */
export const CAD_CONDITION_FIELDS=Object.freeze({fixed_temperature:Object.freeze(['kelvin']),
 convection:Object.freeze(['coefficient','ambient_kelvin']),heat_flux:Object.freeze(['flux']),mesh_size:Object.freeze(['size']),
 potential:Object.freeze(['volts']),fixed:Object.freeze([]),displacement:Object.freeze([]),symmetry:Object.freeze([]),
 pressure:Object.freeze(['pa']),force:Object.freeze(['fx','fy','fz'])});
/** The optional value fields of a condition kind: a displacement prescribes one to three components. */
export const CAD_CONDITION_OPTIONAL=Object.freeze({displacement:Object.freeze(['dx','dy','dz'])});
/** The value fields a condition holds, in the writers' order. */
export const conditionValueFields=c=>[...CAD_CONDITION_FIELDS[c.kind],...(CAD_CONDITION_OPTIONAL[c.kind]??[]).filter(k=>Object.hasOwn(c,k))];
/** The thermal condition kinds; `mesh_size` is the other category (version 6 section 6). */
export const CAD_THERMAL_KINDS=Object.freeze(['fixed_temperature','convection','heat_flux']);
/** The electric condition kinds (version 10 section 6). */
export const CAD_ELECTRIC_KINDS=Object.freeze(['potential']);
/** The structural condition kinds (version 11 section 6): supports, then loads. */
export const CAD_STRUCTURAL_KINDS=Object.freeze(['fixed','displacement','symmetry','pressure','force']);
export const CAD_SUPPORT_KINDS=Object.freeze(['fixed','displacement','symmetry']);
/** The category of a condition kind: 'thermal', 'electric', 'structural' or 'mesh_size'. */
export const conditionCategory=kind=>kind==='mesh_size'?'mesh_size':CAD_ELECTRIC_KINDS.includes(kind)?'electric'
 :CAD_STRUCTURAL_KINDS.includes(kind)?'structural':'thermal';
/** The first grammar that knows a condition kind. */
const conditionSince=kind=>CAD_STRUCTURAL_KINDS.includes(kind)?11:CAD_ELECTRIC_KINDS.includes(kind)?10:6;
/** The study kinds and the keys of each (version 10 section 5); a `joule` study takes `initial_kelvin`
 * and `time` together or not at all. */
export const CAD_STUDY_KEYS=Object.freeze({transient_heat:Object.freeze(['id','name','kind','initial_kelvin','time']),
 electric:Object.freeze(['id','name','kind']),joule:Object.freeze(['id','name','kind']),
 structural:Object.freeze(['id','name','kind']),thermo_structural:Object.freeze(['id','name','kind','reference_kelvin']),
 sweep:Object.freeze(['id','name','kind','parameter','values']),modes:Object.freeze(['id','name','kind','count']),
 buckling:Object.freeze(['id','name','kind','count'])});
/** The optional keys of a study kind (version 10 section 5, version 11 section 5, version 12 section 5). */
export const CAD_STUDY_OPTIONAL=Object.freeze({joule:Object.freeze(['initial_kelvin','time']),thermo_structural:Object.freeze(['heat']),
 sweep:Object.freeze(['study'])});
/** The first grammar that knows a study kind. */
const studySince=kind=>kind==='modes'?CAD_MODES_SINCE:kind==='buckling'?CAD_BUCKLING_SINCE:kind==='sweep'?12:kind==='structural'||kind==='thermo_structural'?11:10;
/** The keys of each kind of sweep parameter, after `kind` (version 12 section 5). */
export const CAD_SWEEP_PARAMETERS=Object.freeze({dimension:Object.freeze(['sketch','constraint']),feature:Object.freeze(['feature','key']),
 material:Object.freeze(['material','key']),condition:Object.freeze(['condition','key']),body:Object.freeze(['body','key'])});
/** The keys of a sweep parameter after `kind`: in an assembly a dimension or feature parameter also
 * names its part definition, first (version 13 section 10). */
const sweepKeys=(kind,assembly)=>assembly&&(kind==='dimension'||kind==='feature')?['part',...CAD_SWEEP_PARAMETERS[kind]]:CAD_SWEEP_PARAMETERS[kind];
/** The numeric fields of a command that a sweep may name, and those that are lengths (version 12
 * sections 3 and 5); `pitch` and `turns` are those of a helix path. */
export const CAD_SWEEP_FEATURE_KEYS=Object.freeze(['depth','angle','diameter','radius','distance','thickness','spacing','count','pitch','turns']);
const SWEEP_FEATURE_LENGTHS=['depth','diameter','radius','distance','thickness','spacing','pitch'];
/** The most values of a sweep (version 12 section 5). */
export const CAD_SWEEP_LIMIT=16;
/** The study kinds a thermo-structural study's `heat` may name (version 11 section 5). */
export const CAD_HEAT_SOURCES=Object.freeze(['transient_heat','joule']);
/** The optional material properties of version 10 (section 4), in the order writers use. */
export const CAD_MATERIAL_PROPERTIES=Object.freeze(['density','specific_heat','electrical_conductivity']);
/** The elastic material properties of version 11 (section 4), after those of version 10. */
export const CAD_ELASTIC_PROPERTIES=Object.freeze(['young_modulus','poisson_ratio','thermal_expansion']);
/** The first document version whose materials take `yield_strength` (Pa), read by a buckling study only (version
 * 17 section 17.6); it comes after the elastic properties. */
export const CAD_YIELD_SINCE=17;
/** Every optional material property a reader knows, in the writers' order. */
export const CAD_ALL_MATERIAL_PROPERTIES=Object.freeze([...CAD_MATERIAL_PROPERTIES,...CAD_ELASTIC_PROPERTIES,'yield_strength']);
/** The optional material properties of a grammar, in the writers' order. */
/** The properties that take a temperature table from version 14 on (version 14 section 4), and the table's
 * limits. */
export const CAD_TABLE_PROPERTIES=Object.freeze(['electrical_conductivity','young_modulus','thermal_expansion']);
export const CAD_TABLE_LIMITS=Object.freeze({points:[2,64],kelvin:[1,5000]});
/** The study kinds that take `coupling` from version 14 on, with its keys in the writers' order (version 14
 * section 5), and the ranges of its values (section 3). */
export const CAD_COUPLING_KEYS=Object.freeze({joule:Object.freeze(['tolerance_k','iterations','relaxation']),
 thermo_structural:Object.freeze(['thermoelastic','tolerance_k','iterations','relaxation'])});
export const CAD_COUPLING_DEFAULTS=Object.freeze({thermoelastic:false,tolerance_k:1e-6,iterations:50,relaxation:1});
/** The mesh settings a study kind takes from version 15 on, in the writers' order (version 15 section 5):
 * `mesh` on every kind but a sweep, a `joule` study's `electric_mesh` and a `thermo_structural` study's
 * `heat_mesh` (only without `heat`). */
export const CAD_STUDY_MESH_KEYS=Object.freeze({transient_heat:Object.freeze(['mesh']),electric:Object.freeze(['mesh']),
 joule:Object.freeze(['mesh','electric_mesh']),structural:Object.freeze(['mesh']),thermo_structural:Object.freeze(['mesh','heat_mesh']),
 sweep:Object.freeze([]),modes:Object.freeze(['mesh']),buckling:Object.freeze(['mesh'])});
/** The study kinds that take `element_order` from version 16 on, and the orders it takes (version 16 section
 * 15.1): absent, a study is first order. */
export const CAD_ELEMENT_ORDER_KINDS=Object.freeze(['structural','thermo_structural']);
export const CAD_ELEMENT_ORDERS=Object.freeze([1,2]);
/** The first document version that knows the study kind `modes`, the natural frequencies of a part or assembly
 * (version 17 section 2). One constant, so that moving the kind to a later version is one change. */
export const CAD_MODES_SINCE=17;
/** The first document version that knows the study kind `buckling`, linear buckling of a part or assembly (version 17
 * section 16). One constant, so that moving the kind to a later version is one change. */
export const CAD_BUCKLING_SINCE=17;
/** The first document version whose interfaces take the state `contact`, frictionless contact (version 17 section
 * 11). One constant, so that moving the state to a later version is one change. */
export const CAD_CONTACT_SINCE=17;
/** The interface states a document of this grammar writes: `separated` (version 6 section 5) and, from version 17,
 * `contact` (version 17 section 11). A bonded pair has no entry. */
export const cadInterfaceStates=grammar=>grammar>=CAD_CONTACT_SINCE?['separated','contact']:['separated'];
/** The fewest and most frequencies a `modes` study finds (version 17 section 2). */
export const CAD_MODES_COUNT=Object.freeze([1,40]);
/** The fewest and most load factors a `buckling` study finds (version 17 section 16.2). */
export const CAD_BUCKLING_COUNT=Object.freeze([1,40]);
/** The first document version whose studies take `element_order` (version 16 section 15.1). It is one
 * constant so that moving the key to a later version, should version 16 be released without it, is one
 * change (version 16 section 11). */
export const CAD_ELEMENT_ORDER_SINCE=16;
/** The first document version whose structural and thermo-structural studies take `element_shape`, and the
 * one value it takes (version 16 section 17.1): absent, a second-order study's edges are straight. One
 * constant, so that moving the key to version 17, should version 16 be released first, is one change. */
export const CAD_ELEMENT_SHAPE_SINCE=16;
export const CAD_ELEMENT_SHAPES=Object.freeze(['curved']);
/** The first document version whose structural and thermo-structural studies take `bodies` (version 16 section
 * 18.1). One constant, so that moving the key to version 17, should version 16 be released first, is one change. */
export const CAD_STUDY_BODIES_SINCE=16;
/** The first document version whose structural and thermo-structural studies take `acceleration_m_s2` (version 16
 * section 19.1). One constant, so that moving the key to version 17, should version 16 be released first, is one change. */
export const CAD_ACCELERATION_SINCE=16;
/** Earth's standard gravity in m/s², the size of the vector Studio's gravity writes (version 16 section 19.1). */
export const CAD_GRAVITY_M_S2=9.80665;
/** The keys that follow a study's `acceleration_m_s2` (version 16 section 19.1): its mesh settings, then its coupling. */
const AFTER_ACCELERATION=Object.freeze(['mesh','electric_mesh','heat_mesh','coupling']);
/** The keys that follow a study's `bodies` (version 16 section 18.1): its acceleration, its mesh settings, then its coupling. */
const AFTER_STUDY_BODIES=Object.freeze(['acceleration_m_s2',...AFTER_ACCELERATION]);
/** The keys that follow a study's `element_order` (version 15 section 5, version 16 section 15.1): its mesh
 * settings, then its coupling. Its `element_shape` and `bodies` come between and are checked on their own. */
const AFTER_ELEMENT_ORDER=AFTER_ACCELERATION;
/** The keys of a study's mesh settings, in the writers' order (version 15 section 5). */
export const CAD_MESH_SETTING_KEYS=Object.freeze(['h_mm','curve_tolerance_mm']);
/** A material property value of grammar `grammar` that is a temperature table (version 14 section 4). */
export const cadIsTable=(value,key,grammar=CAD_DOCUMENT_VERSION)=>grammar>=14&&CAD_TABLE_PROPERTIES.includes(key)&&isObject(value);
const propertiesOf=grammar=>grammar>=CAD_YIELD_SINCE?CAD_ALL_MATERIAL_PROPERTIES
 :grammar>=11?[...CAD_MATERIAL_PROPERTIES,...CAD_ELASTIC_PROPERTIES]:grammar>=10?CAD_MATERIAL_PROPERTIES:[];
/** The most studies a document holds, the most steps of a study's time grid and the most times it saves
 * (version 10 sections 3, 5). */
export const CAD_STUDY_LIMIT=16,CAD_STEP_LIMIT=10000,CAD_SAVED_LIMIT=201;
/** The saved times of a grid of `steps` steps saving every `every`-th: t_0, every every-th step and
 * t_end (version 10 section 5). */
export const cadSavedTimes=(steps,every=1)=>1+Math.floor(steps/every)+(steps%every?1:0);
/** The keys of the top level of each grammar, in the order writers use. */
const TOP4=['format','version','name','unit','next_id','workplanes','commands','conditions'];
const TOP6=['format','version','name','unit','next_id','workplanes','commands','materials','bodies','interfaces','conditions'];
const TOP7=['format','version','name','unit','next_id','files','workplanes','commands','materials','bodies','interfaces','conditions'];
const TOP10=[...TOP7,'studies'];
/** The total size of a document's files (version 7 section 3). */
export const CAD_FILE_LIMIT=10*1024*1024;
/** The optional fields of a body entry (version 6 section 4). */
const BODY_FIELDS=['material','heat_source_density','mesh_size'];
/** Physical value bounds (version 6 section 3): [low, high, low excluded]. */
const BOUNDS={thermal_conductivity:[0,1e5,true],heat_source_density:[0,1e12,false],coefficient:[0,1e6,true],
 ambient_kelvin:[1,2000,false],kelvin:[1,2000,false],flux:[-1e9,1e9,false],
 // version 10 section 3
 density:[0,1e5,true],specific_heat:[0,1e5,true],electrical_conductivity:[0,1e9,true],volts:[-1e6,1e6,false],
 initial_kelvin:[1,2000,false],end_s:[1e-6,1e9,false],
 // version 11 section 3 (the Poisson ratio's upper bound is excluded, below)
 young_modulus:[0,1e13,true],poisson_ratio:[0,0.5,false],thermal_expansion:[-1e-4,1e-3,false],reference_kelvin:[1,2000,false],
 // version 17 section 17.6
 yield_strength:[0,1e10,true],
 pa:[-1e10,1e10,false],fx:[-1e9,1e9,false],fy:[-1e9,1e9,false],fz:[-1e9,1e9,false]};
const inBounds=(key,v)=>{const [lo,hi,open]=BOUNDS[key];return (open?v>lo:v>=lo)&&(key==='poisson_ratio'?v<hi:v<=hi);};

/** A face reference: text of 1-300 characters (version 4 section 5). */
function reference(value,path){if(typeof value!=='string'||!value||value.length>300)fail('CAD_SCHEMA',path);}
/** A shell's `open` or a draft's `faces`: 1-128 face references, none twice (version 8 section 4). */
function faceList(value,path,message){
 const faces=list(value,path,128);
 faces.forEach((f,k)=>reference(f,`${path}/${k}`));
 if(!faces.length||new Set(faces).size!==faces.length)fail('CAD_SCHEMA',path,message);
}
/** A direction or an axis: exactly {plane, axis, flip} or {face, flip} (version 8 section 3). */
function direction(value,path){
 if(isObject(value)&&Object.hasOwn(value,'face')){shape(value,path,['face','flip']);reference(value.face,path+'/face');}
 else{
  shape(value,path,['plane','axis','flip']);text(value.plane,path+'/plane');
  if(!PLANE_AXES.includes(value.axis))fail('CAD_SCHEMA',path+'/axis');
 }
 if(typeof value.flip!=='boolean')fail('CAD_SCHEMA',path+'/flip');
}
function pair(value,path){list(value,path,2);if(value.length!==2)fail('CAD_SCHEMA',path);value.forEach((x,k)=>text(x,`${path}/${k}`));}
/**
 * An import's appearance at path q (version 16 section 4.1): exactly {color}, CAD_SCHEMA at q (or at the
 * unknown or missing key); `color` an array of 3 finite numbers, CAD_SCHEMA at q/color (or at q/color/i);
 * then each component in [0, 1], CAD_RANGE at q/color/i.
 */
function appearance(a,q){
 shape(a,q,CAD_APPEARANCE_KEYS);
 vector(a.color,q+'/color',3);
 a.color.forEach((x,i)=>{if(!(x>=0&&x<=1))fail('CAD_RANGE',`${q}/color/${i}`,'A colour component is a number from 0 to 1.');});
}
/**
 * An enclosure's margin at path q for its shape (version 16 section 6.1), the form only: a number for a box
 * or a sphere; {x, y, z} of [low, high] for a box; {radial, axial: [low, high]} for a cylinder.
 */
function margin(m,shapeName,q){
 if((shapeName==='box'||shapeName==='sphere')&&typeof m==='number'){number(m,q);return;}
 if(shapeName==='box'&&isObject(m)){shape(m,q,CAD_MARGIN_KEYS.box);for(const k of CAD_MARGIN_KEYS.box)vector(m[k],`${q}/${k}`,2);return;}
 if(shapeName==='cylinder'){shape(m,q,CAD_MARGIN_KEYS.cylinder);number(m.radial,q+'/radial');vector(m.axial,q+'/axial',2);return;}
 fail('CAD_SCHEMA',q);
}
/** The lengths of an enclosure's margin with their pointers, in the writers' order (version 16 section 6.1). */
export function cadMarginLengths(m,q=''){
 if(typeof m==='number')return [[m,q]];
 if(Object.hasOwn(m,'radial'))return [[m.radial,q+'/radial'],[m.axial[0],q+'/axial/0'],[m.axial[1],q+'/axial/1']];
 return CAD_MARGIN_KEYS.box.flatMap(k=>[[m[k][0],`${q}/${k}/0`],[m[k][1],`${q}/${k}/1`]]);
}
function construction(curve,q){if(Object.hasOwn(curve,'construction')&&typeof curve.construction!=='boolean')fail('CAD_SCHEMA',q+'/construction');}

/** Keys and types of the commands of one grammar; pointers into the file as written. */
function checkCommands(commands,grammar){
 const {ops,rules}=GRAMMARS[grammar];
 list(commands,'/commands',cadListLimit(grammar)).forEach((c,i)=>{
  const path='/commands/'+i;
  if(!isObject(c)||!Object.hasOwn(ops,c.op))fail('CAD_SCHEMA',path+'/op',`Unknown CAD command ${JSON.stringify(c?.op)}.`);
  if(c.op==='pattern'&&!Object.hasOwn(CAD_PATTERN_KEYS,c.kind))fail('CAD_SCHEMA',path+'/kind',`Unknown CAD pattern kind ${JSON.stringify(c.kind)}.`);
  shape(c,path,c.op==='pattern'?CAD_PATTERN_KEYS[c.kind]:ops[c.op],c.op==='import'&&grammar>=16?importOptional(grammar):CAD_OPTIONAL_KEYS[c.op]??[]);
  // a pattern's axis is an object (version 8 section 3); every other of these keys is text
  for(const key of ['id','plane','sketch','body','line','target','axis','neutral'])
   if(Object.hasOwn(c,key)&&!(c.op==='pattern'&&key==='axis'))text(c[key],pointer(path,key));
  if(c.op==='sketch'){
   list(c.points,path+'/points',64).forEach((p,j)=>{shape(p,`${path}/points/${j}`,['id','xy']);text(p.id,`${path}/points/${j}/id`);vector(p.xy,`${path}/points/${j}/xy`,2);});
   const optional=grammar>=5?['construction']:[];
   list(c.lines,path+'/lines',64).forEach((l,j)=>{const q=`${path}/lines/${j}`;shape(l,q,['id','start','end'],optional);for(const k of ['id','start','end'])text(l[k],q+'/'+k);construction(l,q);});
   if(grammar>=5){
    list(c.arcs,path+'/arcs',64).forEach((a,j)=>{const q=`${path}/arcs/${j}`;shape(a,q,['id','center','start','end'],optional);for(const k of ['id','center','start','end'])text(a[k],q+'/'+k);construction(a,q);});
    list(c.circles,path+'/circles',64).forEach((o,j)=>{const q=`${path}/circles/${j}`;shape(o,q,['id','center','r'],optional);for(const k of ['id','center'])text(o[k],q+'/'+k);number(o.r,q+'/r');construction(o,q);});
   }
   list(c.constraints,path+'/constraints',192).forEach((r,j)=>{
    const q=`${path}/constraints/${j}`;
    if(!isObject(r)||!Object.hasOwn(rules,r.kind))fail('CAD_SCHEMA',q+'/kind',`Unknown CAD constraint ${JSON.stringify(r?.kind)}.`);
    shape(r,q,rules[r.kind]);for(const k of ['id','point','line','curve','from','to','axis'])if(Object.hasOwn(r,k))text(r[k],q+'/'+k);
    for(const k of ['points','lines','curves'])if(Object.hasOwn(r,k))pair(r[k],q+'/'+k);
    if(r.kind==='coordinate'&&!['x','y'].includes(r.axis))fail('CAD_SCHEMA',q+'/axis');
    if(Object.hasOwn(r,'value'))number(r.value,q+'/value');
   });
  }
  if(c.op==='extrude'||c.op==='revolve'){
   if(grammar>=5){
    if(!OPERATIONS.includes(c.operation))fail('CAD_SCHEMA',path+'/operation');
    if(typeof c.flip!=='boolean')fail('CAD_SCHEMA',path+'/flip');
   }
   number(c.op==='extrude'?c.depth:c.angle,path+(c.op==='extrude'?'/depth':'/angle'));
  }
  if(c.op==='hole'){number(c.diameter,path+'/diameter');if(c.depth!=='through')number(c.depth,path+'/depth');}
  if(c.op==='boolean'){
   if(!BOOLEANS.includes(c.operation))fail('CAD_SCHEMA',path+'/operation');
   list(c.tools,path+'/tools',32).forEach((x,k)=>text(x,`${path}/tools/${k}`));
   // at least one tool, none twice and not its own body (contract section 6)
   if(!c.tools.length||new Set(c.tools).size!==c.tools.length||c.tools.includes(c.body))
    fail('CAD_SCHEMA',path+'/tools','A boolean needs distinct tool bodies other than its own body.');
  }
  if(c.op==='import'){
   text(c.file,path+'/file');
   if(!Number.isSafeInteger(c.item)||c.item<1)fail('CAD_SCHEMA',path+'/item','A STEP item is a positive entity number.');
   list(c.occurrence,path+'/occurrence',64).forEach((x,k)=>{if(!Number.isSafeInteger(x)||x<0)fail('CAD_SCHEMA',`${path}/occurrence/${k}`);});
   // version 16 section 4.1: how the surfaces are read, then the display name and appearance (the keys
   // are unknown before their version)
   if(Object.hasOwn(c,'surfaces')&&c.surfaces!=='analytic')fail('CAD_SCHEMA',path+'/surfaces','An import\'s surfaces are "analytic", or the key is left out.');
   // version 16 section 4.9: a solid that fails only the kernel's named strict tests, accepted explicitly
   if(Object.hasOwn(c,'accept')&&c.accept!=='kernel_check')fail('CAD_SCHEMA',path+'/accept','An import\'s accept is "kernel_check", or the key is left out.');
   // version 16 section 4.2.3: the solid read at its occurrence, then moved back by that occurrence's placement
   if(Object.hasOwn(c,'unplaced')&&(c.unplaced!==true||!c.occurrence.length))
    fail('CAD_SCHEMA',path+'/unplaced','An import\'s unplaced is true, on an import with an occurrence, or the key is left out.');
   if(Object.hasOwn(c,'name')&&!materialName(c.name))fail('CAD_SCHEMA',path+'/name','An import name is 1 to 80 characters, not only spaces.');
   if(Object.hasOwn(c,'appearance'))appearance(c.appearance,path+'/appearance');
  }
  if(c.op==='fillet'||c.op==='chamfer'){
   number(c.op==='fillet'?c.radius:c.distance,path+(c.op==='fillet'?'/radius':'/distance'));
   const edges=list(c.edges,path+'/edges',64),pairs=new Set();
   if(!edges.length)fail('CAD_SCHEMA',path+'/edges','A fillet or chamfer names at least one edge.');
   edges.forEach((e,j)=>{
    const q=`${path}/edges/${j}`;shape(e,q,['id','faces']);text(e.id,q+'/id');pair(e.faces,q+'/faces');
    e.faces.forEach((f,k)=>reference(f,`${q}/faces/${k}`));
    if(e.faces[0]===e.faces[1])fail('CAD_SCHEMA',q+'/faces','An edge is named by two different faces.');
    const key=[...e.faces].sort().join('\n');
    if(pairs.has(key))fail('CAD_SCHEMA',path+'/edges','An edge is named twice.');
    pairs.add(key);
   });
  }
  if(c.op==='offset_faces')number(c.distance,path+'/distance');
  if(c.op==='offset_faces'||c.op==='delete_faces'){
   const faces=list(c.faces,path+'/faces',128);
   faces.forEach((f,k)=>reference(f,`${path}/faces/${k}`));
   if(!faces.length||new Set(faces).size!==faces.length)fail('CAD_SCHEMA',path+'/faces','A face edit names at least one face, each once.');
  }
  if(c.op==='shell'){number(c.thickness,path+'/thickness');faceList(c.open,path+'/open','A shell opens through at least one face, each named once.');}
  if(c.op==='draft'){
   number(c.angle,path+'/angle');
   if(typeof c.flip!=='boolean')fail('CAD_SCHEMA',path+'/flip');
   faceList(c.faces,path+'/faces','A draft names at least one face, each once.');
  }
  if(c.op==='pattern'){
   const features=list(c.features,path+'/features',64);
   features.forEach((x,k)=>text(x,`${path}/features/${k}`));
   if(!features.length||new Set(features).size!==features.length)fail('CAD_SCHEMA',path+'/features','A pattern names at least one feature, each once.');
   if(c.kind==='linear'){direction(c.direction,path+'/direction');number(c.spacing,path+'/spacing');}
   if(c.kind==='circular'){direction(c.axis,path+'/axis');number(c.angle,path+'/angle');}
   if(c.kind!=='mirror')number(c.count,path+'/count');
  }
  if(c.op==='sweep'||c.op==='loft'){if(!OPERATIONS.includes(c.operation))fail('CAD_SCHEMA',path+'/operation');}
  if(c.op==='sweep'){
   const q=path+'/path',p=c.path;
   // exactly {sketch} or {axis, pitch, turns, hand} (version 9 section 4), as a version 8 direction
   shape(p,q,isObject(p)&&Object.hasOwn(p,'sketch')?CAD_SWEEP_PATH_KEYS.sketch:CAD_SWEEP_PATH_KEYS.helix);
   if(Object.hasOwn(p,'sketch'))text(p.sketch,q+'/sketch');
   else{
    direction(p.axis,q+'/axis');number(p.pitch,q+'/pitch');number(p.turns,q+'/turns');
    if(p.hand!=='right'&&p.hand!=='left')fail('CAD_SCHEMA',q+'/hand');
   }
  }
  if(c.op==='loft'){
   const sections=list(c.sections,path+'/sections',16);
   sections.forEach((x,j)=>{shape(x,`${path}/sections/${j}`,['sketch']);text(x.sketch,`${path}/sections/${j}/sketch`);});
   if(sections.length<2||new Set(sections.map(x=>x.sketch)).size!==sections.length)
    fail('CAD_SCHEMA',path+'/sections','A loft names 2 to 16 sections, each sketch once.');
  }
  // version 16 sections 5 and 6: keys and types (ranges and references in checkFeatures)
  if(c.op==='repair'){
   number(c.gap_mm,path+'/gap_mm');
   for(const k of ['short_edge_mm','sliver_mm'])if(Object.hasOwn(c,k))number(c[k],pointer(path,k));
   if(Object.hasOwn(c,'patch_holes')&&typeof c.patch_holes!=='boolean')fail('CAD_SCHEMA',path+'/patch_holes');
  }
  if(c.op==='defeature'){
   const sizes=CAD_DEFEATURE_SIZES.filter(k=>Object.hasOwn(c,k));
   for(const k of sizes)number(c[k],pointer(path,k));
   if(!sizes.length)fail('CAD_SCHEMA',path,'A defeature gives at least one of holes_mm, fillets_mm and chamfers_mm.');
   if(Object.hasOwn(c,'keep'))list(c.keep,path+'/keep',CAD_V16_LIMITS.keep).forEach((f,k)=>reference(f,`${path}/keep/${k}`));
  }
  if(c.op==='enclosure'){
   if(!CAD_ENCLOSURE_SHAPES.includes(c.shape))fail('CAD_SCHEMA',path+'/shape');
   if(c.around!=='all'){
    const around=list(c.around,path+'/around',CAD_V16_LIMITS.around);
    around.forEach((x,k)=>text(x,`${path}/around/${k}`));
    if(new Set(around).size!==around.length)fail('CAD_SCHEMA',path+'/around','An enclosure names each body once.');
   }
   margin(c.margin,c.shape,path+'/margin');
   // version 16 section 6.1: only a cylinder has an axis; a box's or sphere's would have no effect
   if(Object.hasOwn(c,'axis')&&(c.shape!=='cylinder'||!CAD_ENCLOSURE_AXES.includes(c.axis)))fail('CAD_SCHEMA',path+'/axis');
   if(Object.hasOwn(c,'subtract')&&typeof c.subtract!=='boolean')fail('CAD_SCHEMA',path+'/subtract');
  }
  if(c.op==='cavity'){
   text(c.from,path+'/from');
   if(Object.hasOwn(c,'void')&&!(Number.isSafeInteger(c.void)&&c.void>=0))fail('CAD_SCHEMA',path+'/void');
  }
  if(c.op==='set_dimension')number(c.value,path+'/value');
  if(c.op==='split_side'){list(c.children,path+'/children',2);if(c.children.length!==2)fail('CAD_SCHEMA',path+'/children');c.children.forEach((x,j)=>text(x,`${path}/children/${j}`));}
 });
}

function checkLegacy(doc){
 shape(doc,'',['format','version','name','unit','commands'],['fixed_temperatures','pending_temperatures']);
 text(doc.name,'/name');
 if(!['mm','m'].includes(doc.unit))fail('CAD_UNIT','/unit');
 checkCommands(doc.commands,3);
 const fixed=list(doc.fixed_temperatures??[],'/fixed_temperatures',130),pending=list(doc.pending_temperatures??[],'/pending_temperatures',130);
 fixed.forEach((c,i)=>{const q='/fixed_temperatures/'+i;shape(c,q,['face','kelvin']);text(c.face,q+'/face');number(c.kelvin,q+'/kelvin');});
 pending.forEach((c,i)=>{const q='/pending_temperatures/'+i;shape(c,q,['face','kelvin','reason','candidates']);
  text(c.face,q+'/face');number(c.kelvin,q+'/kelvin');if(!REASONS.includes(c.reason))fail('CAD_SCHEMA',q+'/reason');
  list(c.candidates,q+'/candidates',128).forEach((x,j)=>text(x,`${q}/candidates/${j}`));});
 if(fixed.length+pending.length>130)fail('CAD_SCHEMA','/fixed_temperatures');
 // the version 1-3 rules for which version a file must declare
 const split=doc.commands.some(c=>c.op==='split_side');
 if(fixed.length&&doc.version<2)fail('CAD_VERSION','/version','Invalid CAD boundary condition list for this document version.');
 if((doc.version===3)!==(split||pending.length>0))fail('CAD_VERSION','/version','Unsupported CAD document version for face edits.');
}

/** Whether a feature creates the body it names: every extrusion before version 5, operation new, and an import. */
/** Whether a feature creates the body it names: every extrusion before version 5, and an extrusion,
 * revolve, sweep or loft with operation new, an import, an enclosure and a cavity (versions 5, 7, 9 and
 * 16). The one rule for
 * Studio's modules. */
export const cadCreatesBody=c=>c?.op==='import'||c?.op==='enclosure'||c?.op==='cavity'||['extrude','revolve','sweep','loft'].includes(c?.op)&&(c.operation===undefined||c.operation==='new');
const createsBody=cadCreatesBody;

/** Every entity ID in a document of any version, with its JSON pointer, in document order. Of an
 * assembly, the IDs of its own namespace (version 13 section 2): part definitions, instances,
 * constraints, materials, conditions and studies; a part definition's own IDs are its own. */
function entityIds(doc){
 if(doc?.kind==='assembly')return ['parts','instances','constraints','materials','conditions','studies']
  .flatMap(k=>(doc[k]??[]).map((x,i)=>[x.id,`/${k}/${i}/id`]));
 const out=[];
 (doc.files??[]).forEach((f,i)=>out.push([f.id,`/files/${i}/id`]));
 doc.commands.forEach((c,i)=>{
  const path='/commands/'+i;
  if(c.op==='sketch'){
   out.push([c.id,path+'/id']);
   for(const key of ['points',...CURVES,'constraints'])(c[key]??[]).forEach((x,j)=>out.push([x.id,`${path}/${key}/${j}/id`]));
  }else if(c.op==='split_side'){if(c.id!==undefined)out.push([c.id,path+'/id']);c.children.forEach((x,j)=>out.push([x,`${path}/children/${j}`]));}
  else if(c.op!=='set_dimension'){
   out.push([c.id,path+'/id']);if(createsBody(c))out.push([c.body,path+'/body']);
   (c.op==='fillet'||c.op==='chamfer'?c.edges:[]).forEach((e,j)=>out.push([e.id,`${path}/edges/${j}/id`]));
  }
 });
 (doc.workplanes??[]).forEach((w,i)=>out.push([w.id,`/workplanes/${i}/id`]));
 (doc.materials??[]).forEach((m,i)=>out.push([m.id,`/materials/${i}/id`]));
 (doc.conditions??[]).forEach((c,i)=>out.push([c.id,`/conditions/${i}/id`]));
 (doc.studies??[]).forEach((x,i)=>out.push([x.id,`/studies/${i}/id`]));
 return out;
}

function claim(doc,prefix,taken){
 let n=doc.next_id;
 while(taken.has(prefix+n))n++;
 if(n>=MAX_SAFE)fail('CAD_RANGE','/next_id');
 doc.next_id=n+1;taken.add(prefix+n);return prefix+n;
}

/** Version 1-3 to version 4 (version 4 contract section 9). The input is left unchanged. */
function upgradeLegacy(doc){
 checkLegacy(doc);
 const ids=entityIds(doc),taken=new Set(ids.map(([id])=>id));
 const out={format:doc.format,version:4,name:doc.name,unit:doc.unit,
  next_id:1+Math.max(0,...ids.map(([id])=>typeof id==='string'?suffix(id):0)),workplanes:[],commands:[],conditions:[]};
 const lengths=new Map();
 for(const [i,c] of doc.commands.entries()){
  if(c.op==='set_dimension'){
   if(!lengths.has(c.target))fail('CAD_ID_UNKNOWN',`/commands/${i}/target`,'A dimension edit names a length that does not exist.');
   lengths.get(c.target).value=c.value;continue;
  }
  const copy=structuredClone(c);
  if(copy.op==='sketch')for(const r of copy.constraints)if(r.kind==='length')lengths.set(r.id,r);
  // the v1-3 constraint order of a split command is kept apart from its new ID
  out.commands.push(copy.op==='split_side'?{op:'split_side',id:claim(out,'split',taken),line:copy.line,children:copy.children}:copy);
 }
 for(const c of doc.fixed_temperatures??[])
  out.conditions.push({id:claim(out,'bc',taken),kind:'fixed_temperature',kelvin:c.kelvin,faces:[c.face],unresolved:[]});
 for(const c of doc.pending_temperatures??[])
  out.conditions.push({id:claim(out,'bc',taken),kind:'fixed_temperature',kelvin:c.kelvin,faces:[],
   unresolved:[{face:c.face,reason:c.reason,candidates:[...c.candidates]}]});
 return out;
}

/**
 * Version 4 to version 5 (contract section 12): each sketch gains empty arcs and circles, each
 * extrusion operation new and flip false, in the key order a version 5 writer uses. Nothing else
 * changes. The input is left unchanged.
 */
function upgradeV4(doc){
 const commands=doc.commands.map(c=>{
  const copy=structuredClone(c);
  if(c.op==='sketch')return {op:'sketch',id:copy.id,plane:copy.plane,points:copy.points,lines:copy.lines,arcs:[],circles:[],constraints:copy.constraints};
  if(c.op==='extrude')return {op:'extrude',id:copy.id,sketch:copy.sketch,body:copy.body,operation:'new',depth:copy.depth,flip:false};
  return copy;
 });
 return {format:doc.format,version:5,name:doc.name,unit:doc.unit,next_id:doc.next_id,
  workplanes:structuredClone(doc.workplanes),commands,conditions:structuredClone(doc.conditions)};
}

/**
 * Version 5 to version 6 (version 6 section 11): `version` becomes 6 and `materials`, `bodies` and
 * `interfaces` are inserted as [] after `commands`. Nothing else changes. The input is left unchanged.
 */
function upgradeV5(doc){
 return {format:doc.format,version:6,name:doc.name,unit:doc.unit,next_id:doc.next_id,
  workplanes:structuredClone(doc.workplanes),commands:structuredClone(doc.commands),materials:[],bodies:[],interfaces:[],
  conditions:structuredClone(doc.conditions)};
}

/**
 * Version 6 to version 7 (version 7 section 11): `version` becomes 7 and `files` is inserted as []
 * after `next_id`. Nothing else changes. The input is left unchanged.
 */
function upgradeV6(doc){
 const {format,name,unit,next_id,...rest}=structuredClone(doc);
 return {format,version:7,name,unit,next_id,files:[],...rest,version:7};
}

/**
 * Version 7 to version 8 (version 8 section 9): `version` becomes 8. Nothing else changes. The input
 * is left unchanged.
 */
function upgradeV7(doc){
 return {...structuredClone(doc),version:8};
}

/**
 * Version 8 to version 9 (version 9 section 9): `version` becomes 9. Nothing else changes. The input
 * is left unchanged.
 */
function upgradeV8(doc){
 return {...structuredClone(doc),version:9};
}

/**
 * Version 9 to version 10 (version 10 section 12): `version` becomes 10 and `studies` is appended as []
 * after `conditions`. Nothing else changes. The input is left unchanged.
 */
function upgradeV9(doc){
 return {...structuredClone(doc),version:10,studies:[]};
}

/**
 * Version 10 to version 11 (version 11 section 12): `version` becomes 11. Nothing else changes. The
 * input is left unchanged.
 */
function upgradeV10(doc){
 return {...structuredClone(doc),version:11};
}

/**
 * Version 11 to version 12 (version 12 section 12): `version` becomes 12. Nothing else changes. The
 * input is left unchanged.
 */
function upgradeV11(doc){
 return {...structuredClone(doc),version:12};
}

/**
 * Version 12 to version 13 (version 13 section 12): `version` becomes 13; the document is a part document.
 * Nothing else changes.
 */
function upgradeV12(doc){
 return {...structuredClone(doc),version:13};
}

/**
 * Version 13 to version 14 (version 14 section 12): `version` becomes 14; a part document or an assembly
 * keeps its kind. Nothing else changes.
 */
function upgradeV13(doc){
 return {...structuredClone(doc),version:14};
}

/**
 * Version 14 to version 15 (version 15 section 12): `version` becomes 15; a part document or an assembly
 * keeps its kind. Nothing else changes.
 */
function upgradeV14(doc){
 return {...structuredClone(doc),version:15};
}

/**
 * Version 15 to version 16 (version 16 section 11): `version` becomes 16; a part document or an assembly
 * keeps its kind. Nothing else changes.
 */
function upgradeV15(doc){
 return {...structuredClone(doc),version:16};
}

/**
 * Version 16 to version 17 (version 17 section 1): `version` becomes 17; a part document or an assembly keeps its
 * kind. Nothing else changes, so a run of the upgraded document records as version 16 did but for that number.
 */
function upgradeV16(doc){
 return {...structuredClone(doc),version:17};
}

/** A document of version 1-16 as a version 17 copy: checked against its own grammar, then upgraded. */
export function upgradeCadDocument(doc){
 if(doc?.version===16)return upgradeV16(validateCadDocument(doc,16));
 if(doc?.version===15)return upgradeV16(upgradeV15(validateCadDocument(doc,15)));
 if(doc?.version===14)return upgradeV16(upgradeV15(upgradeV14(validateCadDocument(doc,14))));
 return upgradeV16(upgradeV15(upgradeV14(doc?.version===13?upgradeV13(validateCadDocument(doc,13)):upgradeV13(upgradeToV13(doc)))));
}
/** A document of version 1-12 as a version 13 copy. */
function upgradeToV13(doc){
 const up=d=>upgradeV12(upgradeV11(upgradeV10(d)));
 if(doc?.version===12)return upgradeV12(validateCadDocument(doc,12));
 if(doc?.version===11)return upgradeV12(upgradeV11(validateCadDocument(doc,11)));
 if(doc?.version===10)return up(validateCadDocument(doc,10));
 if(doc?.version===9)return up(upgradeV9(validateCadDocument(doc,9)));
 if(doc?.version===8)return up(upgradeV9(upgradeV8(validateCadDocument(doc,8))));
 if(doc?.version===7)return up(upgradeV9(upgradeV8(upgradeV7(validateCadDocument(doc,7)))));
 if(doc?.version===6)return up(upgradeV9(upgradeV8(upgradeV7(upgradeV6(validateCadDocument(doc,6))))));
 if(doc?.version===5)return up(upgradeV9(upgradeV8(upgradeV7(upgradeV6(upgradeV5(validateCadDocument(doc,5)))))));
 if(doc?.version===4)return up(upgradeV9(upgradeV8(upgradeV7(upgradeV6(upgradeV5(upgradeV4(validateCadDocument(doc,4))))))));
 return up(upgradeV9(upgradeV8(upgradeV7(upgradeV6(upgradeV5(upgradeV4(upgradeLegacy(doc))))))));
}

function checkPlane(w,path,scale,grammar){
 if(isObject(w)&&Object.hasOwn(w,'on_face')){
  if(grammar===4){shape(w,path,['id','on_face']);text(w.id,path+'/id');fail('CAD_PLANE_UNSUPPORTED',path+'/on_face');}
  shape(w,path,['id','on_face','offset']);text(w.id,path+'/id');
  if(typeof w.on_face!=='string'||!w.on_face||w.on_face.length>300)fail('CAD_SCHEMA',path+'/on_face');
  number(w.offset,path+'/offset');
  if(Math.abs(w.offset*scale)>1e6)fail('CAD_RANGE',path+'/offset');
  return;
 }
 shape(w,path,['id','origin','x_axis','normal']);text(w.id,path+'/id');
 vector(w.origin,path+'/origin',3);vector(w.x_axis,path+'/x_axis',3);vector(w.normal,path+'/normal',3);
 if(w.origin.some(c=>Math.abs(c*scale)>1e6))fail('CAD_RANGE',path+'/origin');
 const norm=v=>Math.hypot(...v),x=norm(w.x_axis),z=norm(w.normal);
 if(!(x>0)||!(z>0)||!Number.isFinite(x)||!Number.isFinite(z))fail('CAD_PLANE_INVALID',path);
 const dot=w.x_axis.reduce((s,c,i)=>s+c*w.normal[i],0)/(x*z);
 if(!(Math.abs(dot)<=1e-9))fail('CAD_PLANE_INVALID',path);
}

/** The feature part of a face reference <body>/<feature>/...; '' if it has none. */
export const referenceFeature=ref=>ref.split('/')[1]??'';

/** Whether a material name is 1-80 code points and not only white space (version 6 section 4). */
const materialName=name=>typeof name==='string'&&[...name].length>=1&&[...name].length<=80&&!/^\p{White_Space}*$/u.test(name);

/** Keys and types of a condition of `grammar`; its value fields by kind (version 6 section 6). */
function checkCondition(c,q,grammar,assembly=false){
 if(grammar<6){
  shape(c,q,['id','kind','kelvin','faces','unresolved']);text(c.id,q+'/id');
  if(c.kind!=='fixed_temperature')fail('CAD_SCHEMA',q+'/kind',`Unknown CAD condition ${JSON.stringify(c.kind)}.`);
 }else{
  if(!isObject(c))fail('CAD_SCHEMA',q);
  if(!Object.hasOwn(CAD_CONDITION_FIELDS,c.kind)||grammar<conditionSince(c.kind))
   fail('CAD_SCHEMA',q+'/kind',`Unknown CAD condition ${JSON.stringify(c.kind)}.`);
  shape(c,q,['id','kind',...CAD_CONDITION_FIELDS[c.kind],'faces','unresolved'],CAD_CONDITION_OPTIONAL[c.kind]??[]);text(c.id,q+'/id');
 }
 for(const key of conditionValueFields(c))number(c[key],q+'/'+key);
 if(c.kind==='displacement'&&!conditionValueFields(c).length)
  fail('CAD_SCHEMA',q,'A displacement condition prescribes at least one of dx, dy and dz.');
 list(c.faces,q+'/faces',128).forEach((f,j)=>{if(typeof f!=='string'||!f||f.length>300)fail('CAD_SCHEMA',`${q}/faces/${j}`);});
 if(new Set(c.faces).size!==c.faces.length)fail('CAD_SCHEMA',q+'/faces','A condition lists the same face twice.');
 list(c.unresolved,q+'/unresolved',128).forEach((u,j)=>{
  checkUnresolvedItem(u,`${q}/unresolved/${j}`,assembly);
 });
}

/**
 * An unresolved item {face, reason, candidates} (version 4 section 6); in an assembly also the reason
 * `replaced`, whose item holds `part`, the part definition replaced (version 13 section 6).
 */
function checkUnresolvedItem(u,p,assembly){
 shape(u,p,['face','reason','candidates'],assembly?['part']:[]);
 if(typeof u.face!=='string'||!u.face||u.face.length>300)fail('CAD_SCHEMA',p+'/face');
 if(!(assembly?[...REASONS,'replaced']:REASONS).includes(u.reason))fail('CAD_SCHEMA',p+'/reason');
 if(assembly&&Object.hasOwn(u,'part')!==(u.reason==='replaced'))
  fail('CAD_SCHEMA',p+'/part','An item replaced with its instance\'s part definition names that part definition, and only that item.');
 if(Object.hasOwn(u,'part'))text(u.part,p+'/part');
 list(u.candidates,p+'/candidates',128).forEach((x,k)=>{if(typeof x!=='string'||!x||x.length>300)fail('CAD_SCHEMA',`${p}/candidates/${k}`);});
}

/** The CAD_RANGE messages of the version 10 and 11 material properties. */
const PROPERTY_RANGES={density:'A density must be above 0 and at most 100000 kg/m³.',
 specific_heat:'A specific heat must be above 0 and at most 100000 J/(kg·K).',
 electrical_conductivity:'An electrical conductivity must be above 0 and at most 10^9 S/m.',
 young_modulus:"Young's modulus must be above 0 and at most 10^13 Pa.",
 poisson_ratio:"Poisson's ratio must be at least 0 and below 0.5.",
 thermal_expansion:'A thermal expansion coefficient must be between -10^-4 and 10^-3 1/K.',
 yield_strength:'A yield strength must be above 0 and at most 10^10 Pa.'};

/** Keys and types of a study (version 10 section 5, version 11 section 5): its kind first, then its
 * keys, then their types. */
function checkStudy(x,q,grammar,assembly=false){
 if(!isObject(x))fail('CAD_SCHEMA',q);
 if(!Object.hasOwn(CAD_STUDY_KEYS,x.kind)||grammar<studySince(x.kind))fail('CAD_SCHEMA',q+'/kind',`Unknown CAD study ${JSON.stringify(x.kind)}.`);
 const coupled=grammar>=14&&Object.hasOwn(CAD_COUPLING_KEYS,x.kind),meshes=grammar>=15?CAD_STUDY_MESH_KEYS[x.kind]:[];
 // a modes study takes `element_order` and `bodies` like the kinds of version 16, not `element_shape` or
 // `acceleration_m_s2` (version 17 section 2)
 const modes=x.kind==='modes'&&grammar>=CAD_MODES_SINCE;
 // a buckling study takes them too and `acceleration_m_s2`, whose weight is part of its prestress (version 17 section 16.2)
 const buckling=x.kind==='buckling'&&grammar>=CAD_BUCKLING_SINCE;
 const ordered=grammar>=CAD_ELEMENT_ORDER_SINCE&&CAD_ELEMENT_ORDER_KINDS.includes(x.kind)||modes||buckling;
 const shaped=ordered&&grammar>=CAD_ELEMENT_SHAPE_SINCE&&CAD_ELEMENT_ORDER_KINDS.includes(x.kind);
 const bodied=grammar>=CAD_STUDY_BODIES_SINCE&&CAD_ELEMENT_ORDER_KINDS.includes(x.kind)||modes||buckling;
 const weighed=grammar>=CAD_ACCELERATION_SINCE&&CAD_ELEMENT_ORDER_KINDS.includes(x.kind)||buckling;
 shape(x,q,CAD_STUDY_KEYS[x.kind],[...(CAD_STUDY_OPTIONAL[x.kind]??[]),...(ordered?['element_order']:[]),...(shaped?['element_shape']:[]),...(bodied?['bodies']:[]),...(weighed?['acceleration_m_s2']:[]),...meshes,...(coupled?['coupling']:[])]);text(x.id,q+'/id');
 if(x.kind==='modes'||x.kind==='buckling')checkModesCount(x,q);
 if(Object.hasOwn(x,'element_order'))checkElementOrder(x,q);
 if(Object.hasOwn(x,'element_shape'))checkElementShape(x,q);
 // version 16 section 19.1: the acceleration's own place is checked first, so a key out of order is named there
 if(Object.hasOwn(x,'acceleration_m_s2'))checkAcceleration(x,q);
 if(Object.hasOwn(x,'bodies'))checkStudyBodies(x,q);
 for(const key of meshes)if(Object.hasOwn(x,key)){
  if(key==='heat_mesh'&&Object.hasOwn(x,'heat'))
   fail('CAD_SCHEMA',q+'/heat_mesh','A thermo-structural study with a heat study meshes its heat with that study\'s mesh.');
  checkMeshSettings(x[key],`${q}/${key}`);
 }
 if(Object.hasOwn(x,'coupling'))checkCoupling(x.coupling,q+'/coupling',CAD_COUPLING_KEYS[x.kind]);
 if(!materialName(x.name))fail('CAD_SCHEMA',q+'/name','A study name is 1 to 80 characters, not only spaces.');
 if(x.kind==='joule'&&Object.hasOwn(x,'initial_kelvin')!==Object.hasOwn(x,'time'))
  fail('CAD_SCHEMA',q,'A Joule study has an initial temperature and a time grid together, or neither.');
 if(Object.hasOwn(x,'initial_kelvin'))number(x.initial_kelvin,q+'/initial_kelvin');
 if(Object.hasOwn(x,'reference_kelvin'))number(x.reference_kelvin,q+'/reference_kelvin');
 if(Object.hasOwn(x,'heat'))text(x.heat,q+'/heat');
 if(x.kind==='sweep'){
  if(Object.hasOwn(x,'study'))text(x.study,q+'/study');
  const r=x.parameter,p=q+'/parameter';
  if(!isObject(r)||!Object.hasOwn(CAD_SWEEP_PARAMETERS,r.kind))fail('CAD_SCHEMA',p+'/kind',`Unknown sweep parameter ${JSON.stringify(r?.kind)}.`);
  const keys=sweepKeys(r.kind,assembly);
  shape(r,p,['kind',...keys]);
  for(const key of keys)text(r[key],`${p}/${key}`);
  const v=x.values;
  if(!Array.isArray(v)||v.length<2||v.length>CAD_SWEEP_LIMIT)fail('CAD_SCHEMA',q+'/values',`A sweep has 2 to ${CAD_SWEEP_LIMIT} values.`);
  v.forEach((value,k)=>{number(value,`${q}/values/${k}`);
   if(k&&!(value>v[k-1]))fail('CAD_SCHEMA',`${q}/values/${k}`,'The values of a sweep increase, each different.');});
 }
 if(Object.hasOwn(x,'time')){
  const t=x.time,p=q+'/time';
  shape(t,p,['end_s','steps'],['save_every']);number(t.end_s,p+'/end_s');
  for(const key of ['steps','save_every'])if(Object.hasOwn(t,key)&&!Number.isInteger(number(t[key],`${p}/${key}`)))
   fail('CAD_SCHEMA',`${p}/${key}`,`A study's ${key} is a whole number.`);
 }
}

/**
 * A `modes` study's `count` (version 17 section 2), at S/count: right after the study's `id`, `name` and `kind` and
 * before its `element_order`, `bodies` and `mesh`, a whole number (CAD_SCHEMA, as `element_order` is judged), 1 to 40
 * (CAD_RANGE). Its presence is checked with the study's keys. A `buckling` study's `count` is the same, before its
 * `acceleration_m_s2` too (version 17 section 16.2).
 */
function checkModesCount(x,q){
 const buckling=x.kind==='buckling',after=['element_order','bodies',...(buckling?['acceleration_m_s2']:[]),'mesh'];
 const keys=Object.keys(x),at=keys.indexOf('count'),p=q+'/count';
 if(keys.slice(0,at).some(k=>!['id','name','kind'].includes(k))||keys.slice(at+1).some(k=>!after.includes(k)))
  fail('CAD_SCHEMA',p,buckling?'A buckling study\'s count follows its id, name and kind, and comes before its element order, bodies, acceleration and mesh.'
   :'A modes study\'s count follows its id, name and kind, and comes before its element order, bodies and mesh.');
 if(!Number.isSafeInteger(x.count))fail('CAD_SCHEMA',p,`A ${buckling?'buckling':'modes'} study's count is a whole number.`);
 const [least,most]=buckling?CAD_BUCKLING_COUNT:CAD_MODES_COUNT;
 if(x.count<least||x.count>most)fail('CAD_RANGE',p,buckling?`A buckling study finds ${least} to ${most} load factors.`:`A modes study finds ${least} to ${most} frequencies.`);
}

/**
 * A structural or thermo-structural study's `element_order` (version 16 section 15.1), at S/element_order:
 * after the study's other keys and before its mesh settings and coupling, a whole number (CAD_SCHEMA), 1
 * or 2 (CAD_RANGE). A whole number is judged as a coupling's iterations are.
 */
function checkElementOrder(x,q){
 const keys=Object.keys(x).filter(k=>k!=='element_shape'&&k!=='bodies'&&k!=='acceleration_m_s2'),at=keys.indexOf('element_order');
 if(keys.slice(0,at).some(k=>AFTER_ELEMENT_ORDER.includes(k))||keys.slice(at+1).some(k=>!AFTER_ELEMENT_ORDER.includes(k)))
  fail('CAD_SCHEMA',q+'/element_order','A study\'s element_order follows its other keys and comes before its acceleration, mesh settings and coupling.');
 if(!Number.isSafeInteger(x.element_order))fail('CAD_SCHEMA',q+'/element_order','A study\'s element_order is a whole number.');
 if(!CAD_ELEMENT_ORDERS.includes(x.element_order))fail('CAD_RANGE',q+'/element_order','A study\'s element_order is 1 or 2.');
}

/**
 * A structural or thermo-structural study's `element_shape` (version 16 section 17.1), at S/element_shape, all
 * CAD_SCHEMA: right after an `element_order` of 2, and "curved". Its `element_order` is checked first.
 */
function checkElementShape(x,q){
 const keys=Object.keys(x),p=q+'/element_shape';
 if(x.element_order!==2||keys[keys.indexOf('element_order')+1]!=='element_shape')
  fail('CAD_SCHEMA',p,'A study\'s element_shape comes right after an element_order of 2.');
 if(!CAD_ELEMENT_SHAPES.includes(x.element_shape))fail('CAD_SCHEMA',p,'A study\'s element_shape is "curved", or the key is left out.');
}

/**
 * A structural or thermo-structural study's `bodies` (version 16 section 18.1), all CAD_SCHEMA: after the study's
 * other keys, its `element_order` and `element_shape`, and before its mesh settings and coupling (at S/bodies); a
 * list of one or more (at S/bodies); each entry a string named once (at S/bodies/<j>). Whether each names a body of
 * the model is checked with the bodies (`checkStudyBodyNames`).
 */
function checkStudyBodies(x,q){
 const keys=Object.keys(x),at=keys.indexOf('bodies'),p=q+'/bodies';
 if(keys.slice(0,at).some(k=>AFTER_STUDY_BODIES.includes(k))||keys.slice(at+1).some(k=>!AFTER_STUDY_BODIES.includes(k)))
  fail('CAD_SCHEMA',p,'A study\'s bodies follow its other keys and its element order and shape, and come before its acceleration, mesh settings and coupling.');
 if(!Array.isArray(x.bodies)||!x.bodies.length)fail('CAD_SCHEMA',p,'A study\'s bodies are a list of one or more bodies, or the key is left out.');
 x.bodies.forEach((b,j)=>{
  if(typeof b!=='string')fail('CAD_SCHEMA',`${p}/${j}`,'A study\'s bodies are body IDs.');
  if(x.bodies.indexOf(b)<j)fail('CAD_SCHEMA',`${p}/${j}`,`A study names the body ${b} twice.`);
 });
}
/**
 * A structural or thermo-structural study's `acceleration_m_s2` (version 16 section 19.1), all CAD_SCHEMA at
 * S/acceleration_m_s2: after the study's other keys, its element order and shape and its `bodies`, and before its mesh
 * settings and coupling; a list of three finite numbers in m/s² (a boolean is not a number). `[0, 0, 0]` is read
 * as no key; writers leave it out.
 */
function checkAcceleration(x,q){
 const keys=Object.keys(x),at=keys.indexOf('acceleration_m_s2'),p=q+'/acceleration_m_s2';
 if(keys.slice(0,at).some(k=>AFTER_ACCELERATION.includes(k))||keys.slice(at+1).some(k=>!AFTER_ACCELERATION.includes(k)))
  fail('CAD_SCHEMA',p,'A study\'s acceleration_m_s2 follows its other keys, its element order and shape and its bodies, and comes before its mesh settings and coupling.');
 const a=x.acceleration_m_s2;
 if(!Array.isArray(a)||a.length!==3||!a.every(v=>typeof v==='number'&&Number.isFinite(v)))
  fail('CAD_SCHEMA',p,'A study\'s acceleration_m_s2 is three finite numbers in m/s², or the key is left out.');
}
/** Whether a study carries a nonzero acceleration (version 16 section 19.1): `[0, 0, 0]` and no key load nothing. */
export const cadStudyAccelerated=x=>Array.isArray(x?.acceleration_m_s2)&&x.acceleration_m_s2.some(v=>v!==0);
/** Each entry of every study's `bodies` names a body of the model, `live` the model's bodies (version 16 section
 * 18.1; in an assembly, `<instance>:<body>`), else CAD_SCHEMA at S/bodies/<j>. */
function checkStudyBodyNames(doc,live){
 doc.studies.forEach((x,i)=>(x.bodies??[]).forEach((b,j)=>{
  if(!live.has(b))fail('CAD_SCHEMA',`/studies/${i}/bodies/${j}`,`The study names ${JSON.stringify(b)}, which is no body of the model.`);
 }));
}

/**
 * A study's `coupling` at path C (version 14 section 5): an object whose keys the study's kind takes, in
 * the writers' order (CAD_SCHEMA at C); then each value's type, then its range, the first key in that
 * order (CAD_SCHEMA or CAD_RANGE at C/<key>).
 */
function checkCoupling(c,path,allowed){
 if(!isObject(c))fail('CAD_SCHEMA',path,'A coupling is an object.');
 const keys=Object.keys(c);
 if(!keys.every(k=>allowed.includes(k))||keys.some((k,i)=>i&&allowed.indexOf(k)<allowed.indexOf(keys[i-1])))
  fail('CAD_SCHEMA',path,`A coupling takes ${allowed.join(', ')}, in this order.`);
 const typed={thermoelastic:v=>typeof v==='boolean',tolerance_k:v=>typeof v==='number'&&Number.isFinite(v),
  iterations:Number.isSafeInteger,relaxation:v=>typeof v==='number'&&Number.isFinite(v)};
 for(const k of keys)if(!typed[k](c[k]))fail('CAD_SCHEMA',`${path}/${k}`,`The coupling's ${k} has the wrong type.`);
 const ranged={thermoelastic:()=>true,tolerance_k:v=>v>=1e-12&&v<=1,iterations:v=>v>=1&&v<=200,relaxation:v=>v>0&&v<=1};
 const words={tolerance_k:'A coupling tolerance lies between 10^-12 and 1 K.',iterations:'A coupling takes 1 to 200 iterations.',
  relaxation:'A relaxation lies above 0 and at most 1.'};
 for(const k of keys)if(!ranged[k](c[k]))fail('CAD_RANGE',`${path}/${k}`,words[k]);
}

/**
 * A study's mesh settings at path M (version 15 section 5): an object of `h_mm` and `curve_tolerance_mm`,
 * either optional, in this order (CAD_SCHEMA at M); then each value a finite number (CAD_SCHEMA at M/<key>);
 * then the run request's range for the same setting (CAD_RANGE at M/<key>): a target size above 0, a curve
 * tolerance above 0 and, beside a size, at most it.
 */
function checkMeshSettings(m,path){
 if(!isObject(m))fail('CAD_SCHEMA',path,'Mesh settings are an object.');
 const keys=Object.keys(m),at=k=>CAD_MESH_SETTING_KEYS.indexOf(k);
 if(!keys.every(k=>at(k)>=0)||keys.some((k,i)=>i&&at(k)<at(keys[i-1])))
  fail('CAD_SCHEMA',path,`Mesh settings take ${CAD_MESH_SETTING_KEYS.join(', ')}, in this order.`);
 for(const k of keys)number(m[k],`${path}/${k}`);
 if(Object.hasOwn(m,'h_mm')&&!(m.h_mm>0))fail('CAD_RANGE',path+'/h_mm','Provide a positive target size in mm.');
 const t=m.curve_tolerance_mm;
 if(Object.hasOwn(m,'curve_tolerance_mm')&&!(t>0&&(!Object.hasOwn(m,'h_mm')||t<=m.h_mm)))
  fail('CAD_RANGE',path+'/curve_tolerance_mm','Provide a curve tolerance in mm that is positive and at most the target size.');
}

/**
 * Where a sweep's parameter writes its value: the JSON pointer of the field and how to write it, or a
 * refusal at the parameter (version 12 section 5). `doc` is the document the sweep is in.
 */
function sweepTarget(doc,x,q){
 const r=x.parameter,p=q+'/parameter';
 const unknown=(key,what)=>fail('CAD_ID_UNKNOWN',`${p}/${key}`,`No ${what} ${JSON.stringify(r[key])}.`);
 const takes=ok=>{if(!ok)fail('CAD_SCHEMA',p+'/key',`The ${r.kind} cannot take a value for ${JSON.stringify(r.key)}.`);};
 if(r.kind==='dimension'||r.kind==='feature'){
  // in an assembly the commands are those of the named part definition (version 13 section 10)
  let holder=doc,base='',at=[];
  if(doc.kind==='assembly'){
   const k=doc.parts.findIndex(d=>d.id===r.part);
   if(k<0)unknown('part','part definition');
   holder=doc.parts[k];base=`/parts/${k}`;at=['parts',k];
  }
  const commands=holder.commands;
  if(r.kind==='dimension'){
   const i=commands.findIndex(c=>c.op==='sketch'&&c.id===r.sketch);
   if(i<0)unknown('sketch','sketch');
   const j=commands[i].constraints.findIndex(c=>c.id===r.constraint);
   if(j<0)unknown('constraint','constraint');
   if(!CAD_DIMENSION_KINDS.includes(commands[i].constraints[j].kind))
    fail('CAD_SCHEMA',p+'/constraint',`${r.constraint} is a ${commands[i].constraints[j].kind} constraint, not a dimension.`);
   return {path:`${base}/commands/${i}/constraints/${j}/value`,at:[...at,'commands',i,'constraints',j],key:'value',
    length:CAD_LENGTH_KINDS.includes(commands[i].constraints[j].kind)||commands[i].constraints[j].kind==='coordinate'};
  }
  const i=commands.findIndex(c=>c.id===r.feature);
  if(i<0)unknown('feature','feature');
  const c=commands[i],helix=(r.key==='pitch'||r.key==='turns')&&c.op==='sweep'&&isObject(c.path)&&Object.hasOwn(c.path,r.key);
  takes(CAD_SWEEP_FEATURE_KEYS.includes(r.key)&&(helix||(r.key!=='pitch'&&r.key!=='turns'&&typeof c[r.key]==='number')));
  return helix?{path:`${base}/commands/${i}/path/${r.key}`,at:[...at,'commands',i,'path'],key:r.key,length:r.key==='pitch'}
   :{path:`${base}/commands/${i}/${r.key}`,at:[...at,'commands',i],key:r.key,length:SWEEP_FEATURE_LENGTHS.includes(r.key)};
 }
 if(r.kind==='material'){
  const i=doc.materials.findIndex(m=>m.id===r.material);
  if(i<0)unknown('material','material');
  // yield_strength is not swept (version 17 section 17.6)
  takes(['thermal_conductivity',...propertiesOf(doc.version)].includes(r.key)&&r.key!=='yield_strength');
  // a property that holds a temperature table is not swept in version 14 (section 7)
  if(isObject(doc.materials[i][r.key]))fail('CAD_SCHEMA',p,`The ${r.key} of ${r.material} is a temperature table, which a sweep does not vary.`);
  return {path:`/materials/${i}/${r.key}`,at:['materials',i],key:r.key,length:false};
 }
 if(r.kind==='condition'){
  const i=doc.conditions.findIndex(c=>c.id===r.condition);
  if(i<0)unknown('condition','condition');
  // a mesh_size condition's size changes the mesh key, so it is not swept (version 12 section 5)
  takes(doc.conditions[i].kind!=='mesh_size'&&conditionValueFields(doc.conditions[i]).includes(r.key));
  return {path:`/conditions/${i}/${r.key}`,at:['conditions',i],key:r.key,length:['size','dx','dy','dz'].includes(r.key)};
 }
 const i=doc.bodies.findIndex(b=>b.body===r.body);
 if(i<0)unknown('body','body entry');
 takes(r.key==='heat_source_density');
 return {path:`/bodies/${i}/${r.key}`,at:['bodies',i],key:r.key,length:false};
}
/** The writers' key order of the objects a sweep writes into: a value that was absent is inserted in it. */
const WRITE_ORDER={materials:['id','name','thermal_conductivity',...CAD_ALL_MATERIAL_PROPERTIES],
 bodies:['body',...BODY_FIELDS]};
function writeValue(doc,target,value){
 let o=doc;for(const k of target.at)o=o[k];
 if(Object.hasOwn(o,target.key)||!WRITE_ORDER[target.at[0]]){o[target.key]=value;return;}
 const order=WRITE_ORDER[target.at[0]],entries=Object.entries(o);entries.push([target.key,value]);
 entries.sort((a,b)=>order.indexOf(a[0])-order.indexOf(b[0]));
 for(const k of Object.keys(o))delete o[k];
 for(const [k,v] of entries)o[k]=v;
}
/**
 * Point `k` of sweep `sweep` (an ID) of a version 12 document (version 12 section 5): a copy with the
 * value written to the parameter's field, every other key unchanged, the sweep entry included. A value
 * written where the field was absent (a material property, a body's heat source density) takes its place
 * in the writers' key order. The input is left unchanged; the point is not checked.
 */
export function cadSweepPoint(doc,sweep,k){
 const x=doc.studies.find(s=>s.id===sweep&&s.kind==='sweep');
 if(!x)fail('CAD_ID_UNKNOWN','',`No sweep ${JSON.stringify(sweep)}.`,{study:sweep});
 if(!Number.isInteger(k)||k<0||k>=x.values.length)fail('CAD_ID_UNKNOWN','',`Sweep ${sweep} has no point ${k}.`,{study:sweep,point:k});
 const out=structuredClone(doc);
 writeValue(out,sweepTarget(out,x,''),x.values[k]);
 return out;
}
/**
 * The sweeps of a document that name an item (version 12 section 7), in document order: `kind` `study`
 * (a sweep's study), `feature` (a feature parameter's command, or a dimension parameter's sketch),
 * `dimension` (`id` "<sketch>/<constraint>"), `material`, `condition` or `body`.
 */
export function cadSweepsNaming(doc,kind,id){
 return (doc.studies??[]).filter(x=>{
  if(x.kind!=='sweep')return false;
  const r=x.parameter;
  if(kind==='study')return x.study===id;
  if(kind==='feature')return (r.kind==='feature'&&r.feature===id)||(r.kind==='dimension'&&r.sketch===id);
  if(kind==='dimension')return r.kind==='dimension'&&`${r.sketch}/${r.constraint}`===id;
  return r.kind===kind&&r[kind]===id;
 }).map(x=>x.id);
}
/** Whether a sweep's parameter field is a length that a unit change scales (version 12 section 3). */
export function cadSweepIsLength(doc,x){return sweepTarget(doc,x,'').length;}
/**
 * The values of a sweep: its study, its parameter's target and each value against the range of the
 * field it is written to (version 12 section 5). Each value is written to a copy of the document without
 * its sweeps, which is checked; a refusal at the field itself is the value's, at /studies/<i>/values/<k>
 * with the field's code and words; any other refusal is the point's, decided when it runs.
 */
function sweepRanges(x,q,doc,grammar){
 if(Object.hasOwn(x,'study')){
  const base=doc.studies.find(s=>s.id===x.study);
  if(!base)fail('CAD_ID_UNKNOWN',q+'/study',`The study ${JSON.stringify(x.study)} does not exist.`);
  if(base.kind==='sweep')fail('CAD_SCHEMA',q+'/study','A sweep runs a study that is not a sweep.');
 }
 const target=sweepTarget(doc,x,q);
 const plain={...doc,studies:doc.studies.filter(s=>s.kind!=='sweep')};
 x.values.forEach((value,k)=>{
  if(x.parameter.kind==='feature'&&x.parameter.key==='count'&&!Number.isInteger(value))
   fail('CAD_SCHEMA',`${q}/values/${k}`,'A count is a whole number.');
  const copy=structuredClone(plain);writeValue(copy,target,value);
  try{validateCadDocument(copy,grammar);}
  catch(e){if(e instanceof CadDocumentError&&e.path===target.path)fail(e.code,`${q}/values/${k}`,e.message,e.params);}
 });
}

/** The values of a study (version 10 section 3, version 11 sections 3 and 5), after the conditions. */
function studyRanges(x,q,doc){
 if(Object.hasOwn(x,'reference_kelvin')&&!inBounds('reference_kelvin',x.reference_kelvin))
  fail('CAD_RANGE',q+'/reference_kelvin','A reference temperature must be between 1 and 2000 K.');
 if(Object.hasOwn(x,'heat')){
  const source=doc.studies.find(s=>s.id===x.heat);
  if(!source)fail('CAD_ID_UNKNOWN',q+'/heat',`The study ${JSON.stringify(x.heat)} does not exist.`);
  if(!CAD_HEAT_SOURCES.includes(source.kind))fail('CAD_SCHEMA',q+'/heat',`A thermo-structural study takes its temperature from a transient heat or Joule study, not ${source.kind}.`);
 }
 if(Object.hasOwn(x,'initial_kelvin')&&!inBounds('initial_kelvin',x.initial_kelvin))
  fail('CAD_RANGE',q+'/initial_kelvin','An initial temperature must be between 1 and 2000 K.');
 if(!Object.hasOwn(x,'time'))return;
 const t=x.time,p=q+'/time';
 if(!inBounds('end_s',t.end_s))fail('CAD_RANGE',p+'/end_s','A study ends between 10^-6 and 10^9 s.');
 if(!(t.steps>=1&&t.steps<=CAD_STEP_LIMIT))fail('CAD_RANGE',p+'/steps',`A study takes 1 to ${CAD_STEP_LIMIT} time steps.`);
 if(Object.hasOwn(t,'save_every')&&!(t.save_every>=1&&t.save_every<=t.steps))
  fail('CAD_RANGE',p+'/save_every','A study saves every 1 to its number of steps.');
 if(cadSavedTimes(t.steps,t.save_every??1)>CAD_SAVED_LIMIT)
  fail('CAD_RANGE',p+'/save_every',`A study saves at most ${CAD_SAVED_LIMIT} times; save less often.`);
}

/**
 * The shape and types of a temperature table at `path` (version 14 section 4, faults 1 and 2):
 * `{"kelvin", "values"}` in this order, lists of 2 to 64 entries, as many values as temperatures, then
 * each entry a finite number (the temperatures first, then the values).
 */
function checkTableShape(table,path){
 const keys=Object.keys(table),[lo,hi]=CAD_TABLE_LIMITS.points;
 if(keys.length!==2||keys[0]!=='kelvin'||keys[1]!=='values'||!Array.isArray(table.kelvin)||!Array.isArray(table.values)
    ||table.kelvin.length<lo||table.kelvin.length>hi||table.values.length!==table.kelvin.length)
  fail('CAD_SCHEMA',path,`A temperature table is {"kelvin": [...], "values": [...]} with ${lo} to ${hi} temperatures and as many values.`);
 table.kelvin.forEach((v,k)=>number(v,`${path}/kelvin/${k}`));
 table.values.forEach((v,k)=>number(v,`${path}/values/${k}`));
}
/** The ranges of a temperature table of property `key` (version 14 section 4, faults 3 to 5). */
function checkTableRanges(table,path,key){
 const [lo,hi]=CAD_TABLE_LIMITS.kelvin;
 table.kelvin.forEach((v,k)=>{if(!(v>=lo&&v<=hi))fail('CAD_RANGE',`${path}/kelvin/${k}`,`A table temperature lies between ${lo} and ${hi} K.`);});
 table.kelvin.forEach((v,k)=>{if(k&&!(v>table.kelvin[k-1]))fail('CAD_SCHEMA',`${path}/kelvin/${k}`,'The temperatures of a table increase, each different.');});
 table.values.forEach((v,k)=>{if(!inBounds(key,v))fail('CAD_RANGE',`${path}/values/${k}`,PROPERTY_RANGES[key]);});
}

/** Keys and types of the version 6 lists: materials, body entries and interfaces (sections 4-5); the
 * material properties of version 10 (section 4). */
function checkPhysics(doc,grammar){
 const properties=propertiesOf(grammar);
 list(doc.materials,'/materials',128).forEach((m,i)=>{
  const q='/materials/'+i;shape(m,q,['id','name','thermal_conductivity'],properties);text(m.id,q+'/id');
  if(!materialName(m.name))fail('CAD_SCHEMA',q+'/name','A material name is 1 to 80 characters, not only spaces.');
  number(m.thermal_conductivity,q+'/thermal_conductivity');
  for(const key of properties)if(Object.hasOwn(m,key)){
   if(cadIsTable(m[key],key,grammar))checkTableShape(m[key],q+'/'+key);else number(m[key],q+'/'+key);
  }
 });
 list(doc.bodies,'/bodies',cadListLimit(grammar)).forEach((b,i)=>{
  const q='/bodies/'+i;shape(b,q,['body'],BODY_FIELDS);text(b.body,q+'/body');
  if(Object.hasOwn(b,'material'))text(b.material,q+'/material');
  for(const key of ['heat_source_density','mesh_size'])if(Object.hasOwn(b,key))number(b[key],q+'/'+key);
 });
 list(doc.interfaces,'/interfaces',128).forEach((x,i)=>{
  const q='/interfaces/'+i;shape(x,q,['bodies','state']);pair(x.bodies,q+'/bodies');
  if(!cadInterfaceStates(grammar).includes(x.state))fail('CAD_SCHEMA',q+'/state',grammar>=CAD_CONTACT_SINCE
   ?'An interface entry records a separated pair or a pair in contact.':'An interface entry records a separated pair.');
 });
}

/**
 * Check a document of the current version (contract sections 1-7 and 10), or of version 4 or 5 with
 * `grammar` 4 or 5; throws a CadDocumentError with a code and a JSON pointer.
 */
export function validateCadDocument(doc,grammar=CAD_DOCUMENT_VERSION){
 if(!isObject(doc)||doc.format!=='openphysics-cad')fail('CAD_SCHEMA','/format');
 if(doc.version!==grammar)fail('CAD_VERSION','/version');
 // version 13 section 1: `kind` tells a part document (absent or "part") from an assembly
 if(grammar>=13&&doc.kind==='assembly')return validateAssembly(doc,grammar);
 if(grammar>=13&&Object.hasOwn(doc,'kind')&&doc.kind!=='part')fail('CAD_SCHEMA','/kind',`Unknown CAD document kind ${JSON.stringify(doc.kind)}.`);
 const v6=grammar>=6,v7=grammar>=7,v10=grammar>=10;
 shape(doc,'',v10?TOP10:v7?TOP7:v6?TOP6:TOP4,grammar>=13?['kind']:[]);
 if(typeof doc.name!=='string'||!doc.name||doc.name.length>256)fail('CAD_SCHEMA','/name');
 if(!Object.hasOwn(CAD_UNITS,doc.unit))fail('CAD_UNIT','/unit');
 if(!Number.isSafeInteger(doc.next_id)||doc.next_id<1)fail('CAD_SCHEMA','/next_id');
 const scale=CAD_UNITS[doc.unit];
 if(v7){checkFileKeys(doc.files);checkDocumentSize(doc);}
 list(doc.workplanes,'/workplanes',32).forEach((w,i)=>checkPlane(w,'/workplanes/'+i,scale,grammar));
 checkCommands(doc.commands,grammar);
 if(v6)checkPhysics(doc,grammar);
 list(doc.conditions,'/conditions',130).forEach((c,i)=>checkCondition(c,'/conditions/'+i,grammar));
 if(v10)list(doc.studies,'/studies',CAD_STUDY_LIMIT).forEach((x,i)=>checkStudy(x,'/studies/'+i,grammar));
 // identifiers: syntax, one namespace, no dangling reference
 const seen=new Map();
 for(const [id,path] of entityIds(doc)){
  if(!ID.test(id))fail('CAD_ID_INVALID',path);
  if(seen.has(id))fail('CAD_ID_DUPLICATE',path,`The CAD ID ${JSON.stringify(id)} is used twice.`);
  seen.set(id,path);
 }
 if(v7)checkFileTexts(doc.files);
 const consumed=checkFeatures(doc,scale,grammar);
 if(v6)checkBodies(doc,scale,consumed);
 if(grammar>=CAD_STUDY_BODIES_SINCE)checkStudyBodyNames(doc,new Set([...definitions(doc).bodies.keys()].filter(b=>!consumed.has(b))));
 checkConditions(doc,scale);
 if(v10)doc.studies.forEach((x,i)=>studyRanges(x,'/studies/'+i,doc));
 if(grammar>=12)doc.studies.forEach((x,i)=>{if(x.kind==='sweep')sweepRanges(x,'/studies/'+i,doc,grammar);});
 return doc;
}

// ---- assemblies (version 13) ------------------------------------------------------------------------
/** The keys of an assembly document, in the writers' order (version 13 section 1). */
const TOP_ASSEMBLY=['format','version','kind','name','unit','next_id','parts','instances','constraints','materials','bodies','interfaces','conditions','studies'];
/** The keys of a part definition (version 13 section 1). */
const PART_KEYS=['id','name','next_id','files','workplanes','commands'];
/** The limits of an assembly (version 13 section 9): instances (at least 1), part definitions and bodies. */
export const CAD_ASSEMBLY_LIMITS=Object.freeze({instances:64,parts:32,bodies:256});
/** The longest instance ID (version 13 section 2). */
export const CAD_INSTANCE_ID_LIMIT=32;
/** The keys of each kind of assembly constraint, and the optional ones (version 13 section 5). */
export const CAD_CONSTRAINT_KEYS=Object.freeze({fixed:Object.freeze(['id','kind','instance']),mate:Object.freeze(['id','kind','faces']),concentric:Object.freeze(['id','kind','faces'])});
const CONSTRAINT_OPTIONAL={mate:['offset','unresolved'],concentric:['unresolved']};
const ANY=Number.MAX_SAFE_INTEGER;

/**
 * An instance-qualified ID or reference split at its first `:` (version 13 section 2): [owner, rest],
 * owner the instance (or, in a body entry, the part definition) ID; [null, text] without a `:`.
 */
export function cadQualified(text){
 const k=typeof text==='string'?text.indexOf(':'):-1;
 return k>0?[text.slice(0,k),text.slice(k+1)]:[null,text];
}
/**
 * The part document of a part definition (version 13 section 1): the version 12 shape with the
 * assembly's version and unit and empty physics, as the worker replays it.
 */
export function cadPartDocument(assembly,part){
 return {format:'openphysics-cad',version:assembly.version,name:part.name,unit:assembly.unit,next_id:part.next_id,
  files:partFiles(assembly,part),workplanes:part.workplanes,commands:part.commands,materials:[],bodies:[],interfaces:[],conditions:[],studies:[]};
}
/** A part definition's files, then the assembly's files its imports name (version 16 section 4.2.4), in the
 * assembly's order: the files its replay reads. */
function partFiles(assembly,part){
 const shared=Array.isArray(assembly.files)?assembly.files:[];
 if(!shared.length||!Array.isArray(part.files)||!Array.isArray(part.commands))return part.files;
 const own=new Set(part.files.map(f=>f?.id)),named=new Set(part.commands.filter(c=>c?.op==='import').map(c=>c.file));
 return [...part.files,...shared.filter(f=>named.has(f?.id)&&!own.has(f?.id))];
}
/** The bodies a part document makes and does not consume, in the order of their new features; and
 * which are made and which consumed. The document is checked first. */
function bodyFacts(doc,grammar){
 const made=definitions(doc).bodies,consumed=checkFeatures(doc,CAD_UNITS[doc.unit],grammar);
 return {made,consumed,live:[...made.keys()].filter(b=>!consumed.has(b))};
}
/** The bodies of a valid part document (made by a new feature or an import, not consumed by a boolean),
 * in the order of their new features. */
export function cadPartBodies(doc){return bodyFacts(doc,doc.version).live;}
/** The bodies of a valid assembly, qualified (`<instance>:<body>`), in instance order and within an
 * instance in its part definition's body order (version 13 section 7). */
export function cadAssemblyBodies(doc){
 const parts=new Map(doc.parts.map(p=>[p.id,p]));
 return doc.instances.flatMap(x=>cadPartBodies(cadPartDocument(doc,parts.get(x.part))).map(b=>`${x.id}:${b}`));
}

/** A placement (version 13 section 4): the translation's range, the rotation's axis and angle. */
function checkPlacement(pl,q,scale){
 shape(pl,q,[],['translation','rotation']);
 if(Object.hasOwn(pl,'translation')){
  vector(pl.translation,q+'/translation',3);
  pl.translation.forEach((v,k)=>{if(!(Math.abs(v*scale)<=1e6))fail('CAD_RANGE',`${q}/translation/${k}`,'A translation component is at most 10^6 mm in magnitude.');});
 }
 if(Object.hasOwn(pl,'rotation')){
  const r=pl.rotation,p=q+'/rotation';
  shape(r,p,['axis','angle']);vector(r.axis,p+'/axis',3);
  if(r.axis.every(v=>v===0))fail('CAD_SCHEMA',p+'/axis','A rotation axis is not zero.');
  if(typeof r.angle!=='number'||!(r.angle>0&&r.angle<=180))fail('CAD_SCHEMA',p+'/angle','A rotation angle is above 0 and at most 180 degrees.');
  if(r.angle===180&&!(r.axis.find(v=>v!==0)>0))fail('CAD_SCHEMA',p+'/axis','At 180 degrees the first nonzero component of the axis is positive.');
 }
}
/** An instance's `source` (version 16 section 4.2.4): a file of the assembly and an occurrence of 1 to 32
 * integers from 0; CAD_SCHEMA at the key otherwise, CAD_ID_UNKNOWN at its file for a file the assembly lacks. */
function checkSource(source,q,files){
 const ok=isObject(source)&&Object.keys(source).length===2&&typeof source.file==='string'&&Array.isArray(source.occurrence)
  &&source.occurrence.length>=1&&source.occurrence.length<=32&&source.occurrence.every(x=>Number.isSafeInteger(x)&&x>=0);
 if(!ok)fail('CAD_SCHEMA',q,'An instance\'s source is {file, occurrence}: a file of the assembly and 1 to 32 integers from 0.');
 if(!files.has(source.file))fail('CAD_ID_UNKNOWN',q+'/file',`The assembly has no file ${JSON.stringify(source.file)}.`);
}
/** Keys and types of an assembly constraint (version 13 section 5). */
function checkConstraint(c,q){
 if(!isObject(c))fail('CAD_SCHEMA',q);
 if(!Object.hasOwn(CAD_CONSTRAINT_KEYS,c.kind))fail('CAD_SCHEMA',q+'/kind',`Unknown assembly constraint ${JSON.stringify(c.kind)}.`);
 shape(c,q,CAD_CONSTRAINT_KEYS[c.kind],CONSTRAINT_OPTIONAL[c.kind]??[]);text(c.id,q+'/id');
 if(c.kind==='fixed'){text(c.instance,q+'/instance');return;}
 pair(c.faces,q+'/faces');
 c.faces.forEach((f,k)=>{if(!f||f.length>300)fail('CAD_SCHEMA',`${q}/faces/${k}`);});
 if(Object.hasOwn(c,'offset'))number(c.offset,q+'/offset');
 if(Object.hasOwn(c,'unresolved'))list(c.unresolved,q+'/unresolved',2).forEach((u,j)=>{
  const p=`${q}/unresolved/${j}`;checkUnresolvedItem(u,p,true);
  // a constraint keeps its two faces in place; an item names the one that no longer resolves
  if(!c.faces.includes(u.face))fail('CAD_SCHEMA',p+'/face','An unresolved item of a constraint names one of its faces.');
 });
}

/**
 * Check an assembly document of version 13 (sections 1 to 11): the grammar, each part definition as a
 * part document (its refusal at its path under /parts/<i>), the ID namespace, the references, the ranges
 * and, last, the limits of section 9.
 */
function validateAssembly(doc,grammar){
 const sharing=grammar>=CAD_STEP_ASSEMBLY_SINCE;
 shape(doc,'',TOP_ASSEMBLY,sharing?['files']:[]);
 if(typeof doc.name!=='string'||!doc.name||doc.name.length>256)fail('CAD_SCHEMA','/name');
 if(!Object.hasOwn(CAD_UNITS,doc.unit))fail('CAD_UNIT','/unit');
 if(!Number.isSafeInteger(doc.next_id)||doc.next_id<1)fail('CAD_SCHEMA','/next_id');
 const scale=CAD_UNITS[doc.unit];
 checkDocumentSize(doc);
 // version 16 section 4.2.4: the assembly's own files, checked at their paths before a part definition reads one
 const shared=Object.hasOwn(doc,'files')?doc.files:[];
 if(Object.hasOwn(doc,'files')){checkFileKeys(shared);checkFileTexts(shared);}
 const sharedIds=new Set(shared.map(f=>f.id));
 const facts=new Map();
 list(doc.parts,'/parts',ANY).forEach((part,i)=>{
  const q='/parts/'+i;shape(part,q,PART_KEYS);text(part.id,q+'/id');
  if(Array.isArray(part.files))part.files.forEach((f,j)=>{if(isObject(f)&&sharedIds.has(f.id))
   fail('CAD_SCHEMA',`${q}/files/${j}/id`,`The file ID ${JSON.stringify(f.id)} is a file of the assembly.`);});
  const syn=cadPartDocument(doc,part);
  try{validateCadDocument(syn,grammar);}
  catch(e){if(e instanceof CadDocumentError)fail(e.code,q+e.path,e.message,e.params);throw e;}
  if(!facts.has(part.id))facts.set(part.id,bodyFacts(syn,grammar));
 });
 // version 7 section 3's 10 MiB, each file once: the assembly's and every part definition's own
 const texts=[...shared,...doc.parts.flatMap(p=>p.files)].reduce((sum,f)=>sum+f.bytes,0);
 if(texts>CAD_FILE_LIMIT)fail('CAD_IMPORT','/files',`The STEP files hold ${texts} bytes, more than ${CAD_FILE_LIMIT}.`,{reason:'size',bytes:texts,limit:CAD_FILE_LIMIT});
 list(doc.instances,'/instances',ANY).forEach((x,i)=>{
  const q='/instances/'+i;shape(x,q,['id','part'],sharing?['name','placement','source']:['name','placement']);text(x.id,q+'/id');
  if(x.id.length>CAD_INSTANCE_ID_LIMIT)fail('CAD_SCHEMA',q+'/id',`An instance ID is 1 to ${CAD_INSTANCE_ID_LIMIT} characters.`);
  if(Object.hasOwn(x,'name')&&!materialName(x.name))fail('CAD_SCHEMA',q+'/name','An instance name is 1 to 80 characters, not only spaces.');
  text(x.part,q+'/part');
  if(Object.hasOwn(x,'placement'))checkPlacement(x.placement,q+'/placement',scale);
  if(Object.hasOwn(x,'source'))checkSource(x.source,q+'/source',sharedIds);
 });
 list(doc.constraints,'/constraints',ANY).forEach((c,i)=>checkConstraint(c,'/constraints/'+i));
 checkPhysics(doc,grammar);
 list(doc.conditions,'/conditions',130).forEach((c,i)=>checkCondition(c,'/conditions/'+i,grammar,true));
 list(doc.studies,'/studies',CAD_STUDY_LIMIT).forEach((x,i)=>checkStudy(x,'/studies/'+i,grammar,true));
 // identifiers: the assembly's own namespace (section 2)
 const seen=new Map();
 const ids=[...doc.parts.map((x,i)=>[x.id,`/parts/${i}/id`]),...doc.instances.map((x,i)=>[x.id,`/instances/${i}/id`]),
  ...doc.constraints.map((x,i)=>[x.id,`/constraints/${i}/id`]),...doc.materials.map((x,i)=>[x.id,`/materials/${i}/id`]),
  ...doc.conditions.map((x,i)=>[x.id,`/conditions/${i}/id`]),...doc.studies.map((x,i)=>[x.id,`/studies/${i}/id`]),
  ...shared.map((x,i)=>[x.id,`/files/${i}/id`])];
 for(const [id,path] of ids){
  if(!ID.test(id))fail('CAD_ID_INVALID',path);
  if(seen.has(id))fail('CAD_ID_DUPLICATE',path,`The CAD ID ${JSON.stringify(id)} is used twice.`);
  seen.set(id,path);
 }
 // references (sections 4 to 7)
 const partOf=new Map();
 doc.instances.forEach((x,i)=>{
  if(!facts.has(x.part))fail('CAD_ID_UNKNOWN',`/instances/${i}/part`,`No part definition ${JSON.stringify(x.part)}.`);
  partOf.set(x.id,x.part);
 });
 const instanceOf=(ref,path)=>{
  const [owner]=cadQualified(ref);
  if(!partOf.has(owner))fail('CAD_ID_UNKNOWN',path,`${JSON.stringify(ref)} names no instance.`);
  return owner;
 };
 doc.constraints.forEach((c,i)=>{
  const q='/constraints/'+i;
  if(c.kind==='fixed'){if(!partOf.has(c.instance))fail('CAD_ID_UNKNOWN',q+'/instance',`No instance ${JSON.stringify(c.instance)}.`);return;}
  const owners=c.faces.map((f,k)=>instanceOf(f,`${q}/faces/${k}`));
  if(owners[0]===owners[1])fail('CAD_SCHEMA',q+'/faces','A constraint ties faces of two different instances.');
  (c.unresolved??[]).forEach((u,j)=>u.candidates.forEach((x,k)=>instanceOf(x,`${q}/unresolved/${j}/candidates/${k}`)));
  if(Object.hasOwn(c,'offset')&&!(Math.abs(c.offset*scale)<=1e6))fail('CAD_RANGE',q+'/offset','A mate offset is at most 10^6 mm in magnitude.');
 });
 checkAssemblyBodies(doc,scale,facts,partOf);
 if(grammar>=CAD_STUDY_BODIES_SINCE)checkStudyBodyNames(doc,new Set(doc.instances.flatMap(x=>facts.get(x.part).live.map(b=>`${x.id}:${b}`))));
 doc.conditions.forEach((c,i)=>{
  const q='/conditions/'+i;
  c.faces.forEach((f,j)=>instanceOf(f,`${q}/faces/${j}`));
  c.unresolved.forEach((u,j)=>{instanceOf(u.face,`${q}/unresolved/${j}/face`);u.candidates.forEach((x,k)=>instanceOf(x,`${q}/unresolved/${j}/candidates/${k}`));});
 });
 checkConditions(doc,scale);
 doc.studies.forEach((x,i)=>studyRanges(x,'/studies/'+i,doc));
 doc.studies.forEach((x,i)=>{if(x.kind==='sweep')sweepRanges(x,'/studies/'+i,doc,grammar);});
 // limits, after the grammar (section 9)
 const n=doc.instances.length,L=CAD_ASSEMBLY_LIMITS;
 if(n<1||n>L.instances)fail('CAD_ASSEMBLY_LIMIT','/instances',`An assembly has 1 to ${L.instances} instances.`,{reason:'instances',count:n,limit:L.instances});
 if(doc.parts.length>L.parts)fail('CAD_ASSEMBLY_LIMIT','/parts',`An assembly has at most ${L.parts} part definitions.`,{reason:'parts',count:doc.parts.length,limit:L.parts});
 const bodies=doc.instances.reduce((sum,x)=>sum+facts.get(x.part).live.length,0);
 if(bodies>L.bodies)fail('CAD_ASSEMBLY_LIMIT','/instances',`An assembly has at most ${L.bodies} bodies over all instances.`,{reason:'bodies',count:bodies,limit:L.bodies});
 return doc;
}

/**
 * The body entries and interfaces of an assembly (version 13 section 7): a body entry names
 * `<instance>:<body>` or `<part definition>:<body>`, told apart by the list that holds the ID; an
 * interface names two instance bodies. The checks of version 6 section 4 follow, in their order.
 */
function checkAssemblyBodies(doc,scale,facts,partOf){
 doc.materials.forEach((m,i)=>{if(!inBounds('thermal_conductivity',m.thermal_conductivity))
  fail('CAD_RANGE',`/materials/${i}/thermal_conductivity`,'Thermal conductivity must be above 0 and at most 100000 W/(m·K).');
  for(const key of CAD_ALL_MATERIAL_PROPERTIES)if(Object.hasOwn(m,key)){
   if(isObject(m[key]))checkTableRanges(m[key],`/materials/${i}/${key}`,key);
   else if(!inBounds(key,m[key]))fail('CAD_RANGE',`/materials/${i}/${key}`,PROPERTY_RANGES[key]);
  }});
 const materials=new Set(doc.materials.map(m=>m.id));
 const live=(text,q,field,instancesOnly)=>{
  const [owner,body]=cadQualified(text);
  const part=partOf.get(owner)??(!instancesOnly&&facts.has(owner)?owner:undefined);
  if(part===undefined)fail('CAD_ID_UNKNOWN',q+field,`${JSON.stringify(text)} names no instance${instancesOnly?'':' or part definition'}.`);
  const f=facts.get(part);
  if(!f.made.has(body))fail('CAD_ID_UNKNOWN',q+field,`No feature of ${part} makes the body ${JSON.stringify(body)}.`);
  if(f.consumed.has(body))fail('CAD_FEATURE_ORDER',q,`The body ${text} was consumed by ${f.consumed.get(body)}.`,{body:text,consumed_by:f.consumed.get(body)});
 };
 const entries=new Set();
 doc.bodies.forEach((b,i)=>{
  const q='/bodies/'+i;
  live(b.body,q,'/body',false);
  if(entries.has(b.body))fail('CAD_SCHEMA',q,`The body ${b.body} has two entries.`);
  if(!BODY_FIELDS.some(k=>Object.hasOwn(b,k)))fail('CAD_SCHEMA',q,'A body entry sets a material, a heat source density or a mesh size.');
  entries.add(b.body);
  if(Object.hasOwn(b,'material')&&!materials.has(b.material))fail('CAD_ID_UNKNOWN',q+'/material',`The material ${JSON.stringify(b.material)} does not exist.`);
  if(Object.hasOwn(b,'heat_source_density')&&!inBounds('heat_source_density',b.heat_source_density))
   fail('CAD_RANGE',q+'/heat_source_density','A heat source density must be between 0 and 10^12 W/m³.');
  if(Object.hasOwn(b,'mesh_size'))length(b.mesh_size,scale,q+'/mesh_size');
 });
 const pairs=new Set();
 doc.interfaces.forEach((x,i)=>{
  const q='/interfaces/'+i;
  x.bodies.forEach((body,k)=>live(body,q,`/bodies/${k}`,true));
  const key=[...x.bodies].sort().join('|');
  if(x.bodies[0]===x.bodies[1]||pairs.has(key))fail('CAD_SCHEMA',q,'An interface names two different bodies, and a pair once.');
  pairs.add(key);
 });
}

/** The body references of the version 6 lists (sections 4-5), in document order. */
function checkBodies(doc,scale,consumed){
 const made=definitions(doc).bodies,materials=new Set(doc.materials.map(m=>m.id));
 doc.materials.forEach((m,i)=>{if(!inBounds('thermal_conductivity',m.thermal_conductivity))
  fail('CAD_RANGE',`/materials/${i}/thermal_conductivity`,'Thermal conductivity must be above 0 and at most 100000 W/(m·K).');
  for(const key of CAD_ALL_MATERIAL_PROPERTIES)if(Object.hasOwn(m,key)){
   if(isObject(m[key]))checkTableRanges(m[key],`/materials/${i}/${key}`,key);
   else if(!inBounds(key,m[key]))fail('CAD_RANGE',`/materials/${i}/${key}`,PROPERTY_RANGES[key]);
  }});
 // steps 1 and 2: made by a new feature, and not consumed by a boolean
 const live=(body,q,field)=>{
  if(!made.has(body))fail('CAD_ID_UNKNOWN',q+field,`No feature makes the body ${JSON.stringify(body)}.`);
  if(consumed.has(body))fail('CAD_FEATURE_ORDER',q,`The body ${body} was consumed by ${consumed.get(body)}.`,{body,consumed_by:consumed.get(body)});
 };
 const entries=new Set();
 doc.bodies.forEach((b,i)=>{
  const q='/bodies/'+i;
  live(b.body,q,'/body');
  if(entries.has(b.body))fail('CAD_SCHEMA',q,`The body ${b.body} has two entries.`);
  if(!BODY_FIELDS.some(k=>Object.hasOwn(b,k)))fail('CAD_SCHEMA',q,'A body entry sets a material, a heat source density or a mesh size.');
  entries.add(b.body);
  if(Object.hasOwn(b,'material')&&!materials.has(b.material))fail('CAD_ID_UNKNOWN',q+'/material',`The material ${JSON.stringify(b.material)} does not exist.`);
  if(Object.hasOwn(b,'heat_source_density')&&!inBounds('heat_source_density',b.heat_source_density))
   fail('CAD_RANGE',q+'/heat_source_density','A heat source density must be between 0 and 10^12 W/m³.');
  if(Object.hasOwn(b,'mesh_size'))length(b.mesh_size,scale,q+'/mesh_size');
 });
 const pairs=new Set();
 doc.interfaces.forEach((x,i)=>{
  const q='/interfaces/'+i;
  x.bodies.forEach((body,k)=>live(body,q,`/bodies/${k}`));
  const key=[...x.bodies].sort().join('|');
  if(x.bodies[0]===x.bodies[1]||pairs.has(key))fail('CAD_SCHEMA',q,'An interface names two different bodies, and a pair once.');
  pairs.add(key);
 });
}

/** Condition values and overlap per category (version 6 sections 3 and 6), in document order. */
function checkConditions(doc,scale){
 const owner={thermal:new Map(),electric:new Map(),structural:new Map(),mesh_size:new Map()};
 doc.conditions.forEach((c,i)=>{
  const q='/conditions/'+i;
  for(const key of conditionValueFields(c)){
   if(key==='size')length(c.size,scale,q+'/size');
   else if(key==='dx'||key==='dy'||key==='dz'){
    if(!(Math.abs(c[key]*scale)<=1e6))fail('CAD_RANGE',`${q}/${key}`,'A prescribed displacement is at most 10^6 mm in magnitude.');
   }
   else if(!inBounds(key,c[key]))fail('CAD_RANGE',`${q}/${key}`,key==='kelvin'?'Fixed temperature must be between 1 and 2000 K':key==='ambient_kelvin'?'Ambient temperature must be between 1 and 2000 K':key==='volts'?'A potential must be between -1000000 and 1000000 V.':key==='pa'?'A pressure must be between -10^10 and 10^10 Pa.'
    :['fx','fy','fz'].includes(key)?'A force component must be between -10^9 and 10^9 N.':`The value of ${key} is outside its bounds.`);
  }
  const seen=owner[conditionCategory(c.kind)];
  c.faces.forEach((f,j)=>{
   if(seen.has(f)){const first=seen.get(f);fail('CAD_CONDITION_OVERLAP',`${q}/faces/${j}`,
    `Face ${f} is already in condition ${first.id}.`,{face:f,condition:first.id,kind:first.kind});}
   seen.set(f,c);
  });
 });
}
/** A length of version 7 and 8 features: 10^-3 to 10^3 mm after conversion. */
function size(value,scale,path,message){
 const mm=value*scale;
 if(!(mm>=1e-3&&mm<=1e3))fail('CAD_RANGE',path,message);
}
/** A fillet radius, a chamfer distance or the size of an offset (version 7 section 7). */
const blend=(value,scale,path)=>size(value,scale,path,'A fillet, chamfer or offset size must be between 0.001 and 1000 mm.');

// ---- files (version 7 section 3) -------------------------------------------------------------------
/** Keys and types of the file entries. */
function checkFileKeys(files){
 list(files,'/files',64).forEach((f,i)=>{
  const q='/files/'+i;shape(f,q,['id','name','sha256','bytes','text']);text(f.id,q+'/id');
  if(typeof f.name!=='string'||[...f.name].length<1||[...f.name].length>255)fail('CAD_SCHEMA',q+'/name','A file name is 1 to 255 characters.');
  if(typeof f.sha256!=='string'||!/^[0-9a-f]{64}$/.test(f.sha256))fail('CAD_SCHEMA',q+'/sha256');
  if(!Number.isSafeInteger(f.bytes)||f.bytes<0)fail('CAD_SCHEMA',q+'/bytes');
  text(f.text,q+'/text');
 });
}
/** A control character U+0000-U+001F other than TAB, LF and CR (the characters that JavaScript's and
 * Python's JSON writers escape differently), or a lone surrogate (no UTF-8 encoding). */
const BAD_TEXT=/[\u0000-\u0008\u000B\u000C\u000E-\u001F]|[\uD800-\uDBFF](?![\uDC00-\uDFFF])|(?<![\uD800-\uDBFF])[\uDC00-\uDFFF]/;
/** Digests of texts checked before, so that an operation that keeps a file entry does not hash it again. */
const digests=new Map();
function digestOf(text){
 let d=digests.get(text);
 if(!d){d=textDigest(text);digests.set(text,d);if(digests.size>8)digests.delete(digests.keys().next().value);}
 return d;
}
/** Whether a file text can be kept (version 7 section 3): UTF-8 without a character U+0000-U+001F
 * other than TAB, LF and CR. DEL and U+0080-U+009F are allowed. */
export const isFileText=text=>typeof text==='string'&&!BAD_TEXT.test(text);
/** The text, size and hash of each file, then their total (version 7 section 3). */
function checkFileTexts(files){
 let total=0;
 files.forEach((f,i)=>{
  const q='/files/'+i;
  if(!isFileText(f.text))fail('CAD_IMPORT',q,'A STEP file holds a control character or is not UTF-8.',{reason:'encoding'});
  const d=digestOf(f.text);
  if(d.bytes!==f.bytes)fail('CAD_IMPORT',q,'The size of a STEP file does not match its text.',{reason:'hash',field:'bytes'});
  if(d.sha256!==f.sha256)fail('CAD_IMPORT',q,'The SHA-256 of a STEP file does not match its text.',{reason:'hash',field:'sha256'});
  total+=f.bytes;
 });
 if(total>CAD_FILE_LIMIT)fail('CAD_IMPORT','/files',`The STEP files hold ${total} bytes, more than ${CAD_FILE_LIMIT}.`,{reason:'size',bytes:total,limit:CAD_FILE_LIMIT});
}
/** The largest document without its file texts, in bytes of compact JSON (version 7 section 10). */
export const CAD_DOCUMENT_LIMIT=131072;
/**
 * The bytes of a document without the `text` of its files, serialized as it is sent to the worker:
 * compact JSON, non-ASCII characters as UTF-8. The server (cad_replay) counts the same way and has the
 * last word: number spellings can differ by a few bytes between JavaScript and Python.
 */
export function documentBytes(doc){
 const bare=files=>Array.isArray(files)?files.map(f=>{if(f===null||typeof f!=='object')return f;const {text,...rest}=f;return rest;}):files;
 let textless=Array.isArray(doc.files)?{...doc,files:bare(doc.files)}:doc;
 // an assembly's part definitions hold files of their own (version 13 section 1)
 if(Array.isArray(doc.parts))textless={...textless,parts:doc.parts.map(p=>p!==null&&typeof p==='object'&&Array.isArray(p.files)?{...p,files:bare(p.files)}:p)};
 return new TextEncoder().encode(JSON.stringify(textless)).length;
}
function checkDocumentSize(doc){
 const bytes=documentBytes(doc);
 if(bytes>CAD_DOCUMENT_LIMIT)fail('CAD_SIZE','','The CAD document exceeds 128 KiB.');
}
/** {bytes, sha256} of a file text, as the reader checks it. */
export const fileDigest=text=>({...digestOf(text)});

function length(value,scale,path){
 const mm=value*scale;
 if(!(mm>=1e-5&&mm<=1e6))fail('CAD_RANGE',path,'Dimension must be between 0.00001 and 1000000 mm');
}

/**
 * Where each command-level entity is defined: sketches, features, the bodies that features create
 * and sketch lines, each by command index. Workplanes and conditions are not in the command order.
 */
function definitions(doc){
 const sketches=new Map(),features=new Map(),bodies=new Map(),lines=new Map();
 doc.commands.forEach((c,i)=>{
  if(c.op==='sketch'){if(!sketches.has(c.id))sketches.set(c.id,i);for(const l of c.lines)if(!lines.has(l.id))lines.set(l.id,i);}
  else if(c.op!=='split_side'&&c.op!=='set_dimension'){
   if(!features.has(c.id))features.set(c.id,i);
   if(createsBody(c)&&!bodies.has(c.body))bodies.set(c.body,i);
  }
 });
 return {sketches,features,bodies,lines};
}

/** The references between commands, and the sketch contents (version 5 sections 4-6). Returns the
 * consumed bodies, each with the boolean that consumed it. */
function checkFeatures(doc,scale,grammar){
 const v5=grammar>=5,defs=definitions(doc),planes=new Map(doc.workplanes.map(w=>[w.id,w]));
 const used=new Set(),consumed=new Map(),files=new Set((doc.files??[]).map(f=>f.id));
 // a name defined by a later command is out of order; a name defined nowhere is unknown
 const earlier=(table,id,i,path,field)=>{
  const at=table.get(id);
  if(at!==undefined&&at<i)return;
  if(at!==undefined&&v5)fail('CAD_FEATURE_ORDER',path,`Command ${i} refers to ${JSON.stringify(id)}, which a later command defines.`);
  fail('CAD_ID_UNKNOWN',path+field);
 };
 // a body that an earlier boolean consumed no longer exists (contract section 6)
 const alive=(body,i,path)=>{
  if(consumed.has(body))fail('CAD_FEATURE_ORDER',path,`Command ${i} names ${JSON.stringify(body)}, which ${consumed.get(body)} consumed.`,
   {body,consumed_by:consumed.get(body)});
 };
 // a named face belongs to an earlier feature; whether it resolves is the worker's (version 7 section 6)
 const faceOrder=(ref,i,path)=>{
  const at=defs.features.get(referenceFeature(ref));
  if(at!==undefined&&at>=i)fail('CAD_FEATURE_ORDER',path,`Command ${i} names a face of ${referenceFeature(ref)}, which a later command makes.`);
 };
 // a plane: built in, or a workplane whose face belongs to an earlier feature (version 8 section 3)
 const planeOrder=(name,i,path,field)=>{
  if(Object.hasOwn(CAD_PLANES,name))return;
  if(!planes.has(name))fail('CAD_ID_UNKNOWN',path+field,`The plane ${JSON.stringify(name)} does not exist.`);
  if(Object.hasOwn(planes.get(name),'on_face'))faceOrder(planes.get(name).on_face,i,path);
 };
 const directionOrder=(d,i,path,field)=>{if(Object.hasOwn(d,'face'))faceOrder(d.face,i,path);else planeOrder(d.plane,i,path,field+'/plane');};
 let applications=0;
 // the sketches whose sides make a sweep's or loft's walls (version 9 section 4: no split side)
 const profiles=new Map();
 for(const c of doc.commands){
  if(c.op==='sweep'&&typeof c.sketch==='string')profiles.set(c.sketch,c.id);
  if(c.op==='loft'&&typeof c.sections?.[0]?.sketch==='string')profiles.set(c.sections[0].sketch,c.id);
 }
 const commandAt=new Map();
 doc.commands.forEach((c,i)=>{if(typeof c.id==='string'&&!commandAt.has(c.id))commandAt.set(c.id,i);});
 doc.commands.forEach((c,i)=>{
  const path='/commands/'+i;
  if(c.op==='sketch'){
   if(Object.hasOwn(CAD_PLANES,c.plane)){/* a built-in plane */}
   else if(!planes.has(c.plane))fail('CAD_ID_UNKNOWN',path+'/plane',`The sketch plane ${JSON.stringify(c.plane)} does not exist.`);
   else if(v5&&Object.hasOwn(planes.get(c.plane),'on_face')){
    const feature=referenceFeature(planes.get(c.plane).on_face),at=defs.features.get(feature);
    if(at!==undefined&&at>=i)fail('CAD_FEATURE_ORDER',path,`Sketch ${c.id} lies on a face of ${feature}, which a later command makes.`);
   }
   checkSketch(c,path,scale);
  }else if(c.op==='extrude'||c.op==='revolve'||c.op==='hole'){
   earlier(defs.sketches,c.sketch,i,path,'/sketch');
   if(v5&&used.has(c.sketch))fail('CAD_SKETCH_REUSED',path,`Sketch ${c.sketch} is used by two features.`);
   used.add(c.sketch);
   if(!createsBody(c)){earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);}
   if(c.op==='extrude')length(c.depth,scale,path+'/depth');
   if(c.op==='revolve'){
    const sketch=doc.commands[defs.sketches.get(c.sketch)];
    if(!['x','y'].includes(c.axis)&&!sketch.lines.some(l=>l.id===c.axis))fail('CAD_ID_UNKNOWN',path+'/axis');
    if(!(c.angle>0&&c.angle<=360))fail('CAD_RANGE',path+'/angle','A revolve angle must be above 0 and at most 360 degrees.');
   }
   if(c.op==='hole'){length(c.diameter,scale,path+'/diameter');if(c.depth!=='through')length(c.depth,scale,path+'/depth');}
  }else if(c.op==='boolean'){
   earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);
   c.tools.forEach((t,k)=>{earlier(defs.bodies,t,i,path,`/tools/${k}`);alive(t,i,path);});
   for(const t of c.tools)consumed.set(t,c.id);
  }else if(c.op==='split_side'){
   earlier(defs.lines,c.line,i,path,'/line');
   // a sweep's profile or a loft's first section has no split side in this version (version 9 section 4)
   const of=doc.commands[defs.lines.get(c.line)]?.id;
   if(profiles.has(of))fail('CAD_SCHEMA',path,`The side ${c.line} lies on ${of}, the profile of ${profiles.get(of)}, which this version does not split.`);
  }
  else if(c.op==='sweep'||c.op==='loft'){
   // every sketch a sweep or loft names is before it and used by this feature only (version 9 section 3)
   const sketchOf=(id,field)=>{
    earlier(defs.sketches,id,i,path,field);
    if(used.has(id))fail('CAD_SKETCH_REUSED',path,`Sketch ${id} is used by two features.`);
    used.add(id);return doc.commands[defs.sketches.get(id)];
   };
   if(c.op==='sweep')sketchOf(c.sketch,'/sketch');
   if(!createsBody(c)){earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);}
   if(c.op==='sweep'&&Object.hasOwn(c.path,'sketch')){
    const problem=pathChain(sketchOf(c.path.sketch,'/path/sketch'));
    if(problem)fail('CAD_SWEEP',path+'/path',`The path sketch ${c.path.sketch} is not one open chain of lines and arcs (${problem.cause}).`,{reason:'path',...problem});
   }else if(c.op==='sweep'){
    directionOrder(c.path.axis,i,path,'/path/axis');
    size(c.path.pitch,scale,path+'/path/pitch','A helix pitch must be between 0.001 and 1000 mm.');
    if(!(c.path.turns>=0.1&&c.path.turns<=20))fail('CAD_RANGE',path+'/path/turns','A helix makes 0.1 to 20 turns.');
   }
   if(c.op==='loft')c.sections.forEach((x,j)=>{
    const loops=closedLoops(sketchOf(x.sketch,`/sections/${j}/sketch`));
    if(loops!==1)fail('CAD_LOFT',`${path}/sections/${j}`,`The section ${x.sketch} has ${loops||'no'} closed loop${loops===1?'':'s'}; a section has one.`,
     {reason:'section',sketch:x.sketch,cause:loops?'several':'none'});
   });
  }
  else if(c.op==='import'){if(!files.has(c.file))fail('CAD_ID_UNKNOWN',path+'/file',`The file ${JSON.stringify(c.file)} does not exist.`);}
  else if(CAD_FACE_EDITS.includes(c.op)){
   earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);
   // a named face belongs to an earlier feature; whether it resolves is the worker's (version 7 section 6)
   const refs=c.op==='fillet'||c.op==='chamfer'?c.edges.flatMap(e=>e.faces):c.faces;
   for(const ref of refs)faceOrder(ref,i,path);
   if(c.op==='fillet')blend(c.radius,scale,path+'/radius');
   if(c.op==='chamfer'||c.op==='offset_faces')blend(Math.abs(c.distance),scale,path+'/distance');
  }else if(CAD_BODY_EDITS.includes(c.op)){
   earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);
   for(const ref of c.op==='shell'?c.open:c.faces)faceOrder(ref,i,path);
   if(c.op==='shell')size(c.thickness,scale,path+'/thickness','A shell thickness must be between 0.001 and 1000 mm.');
   else{
    planeOrder(c.neutral,i,path,'/neutral');
    if(!(c.angle>=0.1&&c.angle<=45))fail('CAD_RANGE',path+'/angle','A draft angle must be between 0.1 and 45 degrees.');
   }
  }else if(c.op==='pattern'){
   earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);
   c.features.forEach((id,k)=>{
    // any command may be named; one that a pattern cannot repeat is refused by its kind
    earlier(commandAt,id,i,path,`/features/${k}`);
    const f=doc.commands[commandAt.get(id)];
    const cause=!PATTERNABLE.includes(f.op)?'kind':createsBody(f)?'new':f.body!==c.body?'body':null;
    if(cause)fail('CAD_PATTERN',path,`The pattern ${c.id} cannot repeat ${id} (${cause}).`,{reason:'feature',feature:id,cause});
   });
   if(c.kind==='linear'){directionOrder(c.direction,i,path,'/direction');size(c.spacing,scale,path+'/spacing','A pattern spacing must be between 0.001 and 1000 mm.');}
   if(c.kind==='circular'){
    directionOrder(c.axis,i,path,'/axis');
    if(!(c.angle>=1&&c.angle<=360))fail('CAD_RANGE',path+'/angle','A circular pattern angle must be between 1 and 360 degrees.');
   }
   if(c.kind==='mirror')planeOrder(c.plane,i,path,'/plane');
   if(c.kind!=='mirror'&&!(Number.isInteger(c.count)&&c.count>=2&&c.count<=64))
    fail('CAD_RANGE',path+'/count','A pattern count must be a whole number from 2 to 64.');
   applications+=((c.kind==='mirror'?2:c.count)-1)*c.features.length;
   if(applications>CAD_PATTERN_LIMIT)fail('CAD_PATTERN',path,
    `The patterns make ${applications} feature applications, more than ${CAD_PATTERN_LIMIT}.`,{reason:'limit',applications,limit:CAD_PATTERN_LIMIT});
  }else if(c.op==='repair'||c.op==='defeature'){
   // version 16 section 5: an edit of an earlier body in place
   earlier(defs.bodies,c.body,i,path,'/body');alive(c.body,i,path);
   if(c.op==='repair'){
    if(!(c.gap_mm>0&&c.gap_mm<=CAD_V16_LIMITS.gap_mm))fail('CAD_RANGE',path+'/gap_mm','A repair gap must be above 0 and at most 1 mm.');
    for(const k of ['short_edge_mm','sliver_mm'])if(Object.hasOwn(c,k)&&!(c[k]>=0))fail('CAD_RANGE',`${path}/${k}`,`A repair's ${k} must be at least 0 mm.`);
   }else{
    for(const k of CAD_DEFEATURE_SIZES)if(Object.hasOwn(c,k)&&!(c[k]>0))fail('CAD_RANGE',`${path}/${k}`,`A defeature's ${k} must be above 0 mm.`);
    for(const ref of c.keep??[])faceOrder(ref,i,path);
   }
  }else if(c.op==='enclosure'){
   // version 16 section 6.1: the bodies before it that it is built around, and its margin's lengths
   if(c.around==='all'){
    if(![...defs.bodies].some(([b,at])=>at<i&&!consumed.has(b)))fail('CAD_ENCLOSURE',path,'There is no body before the enclosure to build it around.',{reason:'empty'});
   }else{
    c.around.forEach((b,k)=>{earlier(defs.bodies,b,i,path,`/around/${k}`);alive(b,i,path);});
    if(!c.around.length)fail('CAD_ENCLOSURE',path,'An enclosure is built around at least one body.',{reason:'empty'});
   }
   for(const [value,q] of cadMarginLengths(c.margin,path+'/margin')){
    const mm=value*scale;
    if(!(value>=0&&mm<=CAD_V16_LIMITS.margin_mm))fail('CAD_RANGE',q,'An enclosure margin must be between 0 and 1000000 mm.',
     {value,value_mm:mm,limit_mm:value<0?0:CAD_V16_LIMITS.margin_mm});
   }
  }else if(c.op==='cavity'){
   // version 16 section 6.2: the void of an earlier body
   earlier(defs.bodies,c.from,i,path,'/from');alive(c.from,i,path);
  }
 });
 return consumed;
}

// ---- paths and sections by topology (version 9 section 3) -----------------------------------------
/** The sketch's non-construction lines and arcs as edges between nodes: point IDs, with the points of
 * a `coincident` constraint as one node. Returns {node, edges, circles}. */
function curveGraph(sketch){
 const parent=new Map(sketch.points.map(p=>[p.id,p.id]));
 const node=id=>{let x=id;while(parent.get(x)!==x){parent.set(x,parent.get(parent.get(x)));x=parent.get(x);}return x;};
 for(const r of sketch.constraints)if(r.kind==='coincident'){const [a,b]=r.points.map(node);if(a!==b)parent.set(a,b);}
 const solid=x=>!x.construction;
 const edges=[...sketch.lines,...(sketch.arcs??[])].filter(solid).map(x=>[node(x.start),node(x.end),x.id]);
 return {node,edges,circles:(sketch.circles??[]).filter(solid)};
}
/** The connected pieces of a curve graph, as sets of nodes. */
function pieces(edges){
 const parent=new Map(),find=x=>{while(parent.get(x)!==x){parent.set(x,parent.get(parent.get(x)));x=parent.get(x);}return x;};
 for(const [a,b] of edges){if(!parent.has(a))parent.set(a,a);if(!parent.has(b))parent.set(b,b);parent.set(find(a),find(b));}
 return new Set([...parent.keys()].map(find)).size;
}
/**
 * Why a path sketch is not one open chain of lines and arcs, or null (version 9 section 3): in the
 * order circle (the first non-construction circle), empty, branch (the first point, in the sketch's
 * point order, on three or more curves), several (more than one connected piece), closed (no end).
 * An arc's centre is not a node of the chain.
 */
export function pathChain(sketch){
 const {node,edges,circles}=curveGraph(sketch);
 if(circles.length)return {cause:'circle',curve:circles[0].id};
 if(!edges.length)return {cause:'empty'};
 const degree=new Map();
 for(const [a,b] of edges){degree.set(a,(degree.get(a)??0)+1);degree.set(b,(degree.get(b)??0)+1);}
 const branch=sketch.points.find(p=>(degree.get(node(p.id))??0)>=3);
 if(branch)return {cause:'branch',point:branch.id};
 if(pieces(edges)>1)return {cause:'several'};
 if(![...degree.values()].includes(1))return {cause:'closed'};
 return null;
}
/** The closed loops of a sketch by topology: independent cycles of its non-construction lines and arcs
 * (edges − nodes + pieces) and its non-construction circles (version 9 section 3). */
export function closedLoops(sketch){
 const {edges,circles}=curveGraph(sketch);
 const nodes=new Set(edges.flatMap(([a,b])=>[a,b]));
 return edges.length-nodes.size+(edges.length?pieces(edges):0)+circles.length;
}

/** A sketch refers only to its own entities; values within their bounds. */
function checkSketch(c,path,scale){
 const points=new Set(c.points.map(p=>p.id)),lines=new Set(c.lines.map(l=>l.id));
 const round=new Set([...(c.arcs??[]),...(c.circles??[])].map(x=>x.id)),curves=new Set([...lines,...round]);
 const own=(set,id,at)=>{if(!set.has(id))fail('CAD_ID_UNKNOWN',at);};
 c.points.forEach((p,j)=>{if(p.xy.some(v=>Math.abs(v*scale)>1e6))fail('CAD_RANGE',`${path}/points/${j}/xy`);});
 c.lines.forEach((l,j)=>{for(const k of ['start','end'])own(points,l[k],`${path}/lines/${j}/${k}`);});
 (c.arcs??[]).forEach((a,j)=>{for(const k of ['center','start','end'])own(points,a[k],`${path}/arcs/${j}/${k}`);});
 (c.circles??[]).forEach((o,j)=>{own(points,o.center,`${path}/circles/${j}/center`);length(o.r,scale,`${path}/circles/${j}/r`);});
 c.constraints.forEach((r,j)=>{
  const q=`${path}/constraints/${j}`;
  if(r.point!==undefined)own(points,r.point,q+'/point');
  if(r.from!==undefined)own(points,r.from,q+'/from');
  if(r.to!==undefined)own(new Set([...points,...lines]),r.to,q+'/to');
  if(r.line!==undefined)own(lines,r.line,q+'/line');
  if(r.curve!==undefined)own(r.kind==='point_on'?curves:round,r.curve,q+'/curve');
  r.points?.forEach((x,k)=>own(points,x,`${q}/points/${k}`));
  r.lines?.forEach((x,k)=>own(lines,x,`${q}/lines/${k}`));
  if(r.curves){
   r.curves.forEach((x,k)=>own(r.kind==='concentric'?round:curves,x,`${q}/curves/${k}`));
   const straight=r.curves.filter(x=>lines.has(x)).length;
   if((r.kind==='equal'&&straight===1)||(r.kind==='tangent'&&straight===2))
    fail('CAD_SCHEMA',q+'/curves',`A ${r.kind} constraint cannot join these two curves.`);
  }
  if(CAD_LENGTH_KINDS.includes(r.kind))length(r.value,scale,q+'/value');
  if(r.kind==='coordinate'&&Math.abs(r.value*scale)>1e6)fail('CAD_RANGE',q+'/value');
  if(r.kind==='angle'&&!(r.value>0&&r.value<180))fail('CAD_RANGE',q+'/value','An angle constraint must lie strictly between 0 and 180 degrees.');
 });
}

/** A CAD document of any supported version as a validated version 9 copy. */
export function readCadDocument(doc){
 if(!isObject(doc)||doc.format!=='openphysics-cad')fail('CAD_SCHEMA','/format');
 if(Number.isInteger(doc.version)&&doc.version>CAD_DOCUMENT_VERSION)fail('CAD_VERSION_NEWER','/version',
  `This CAD document is version ${doc.version}, newer than this Studio reads (version ${CAD_DOCUMENT_VERSION}). Open it in a newer Studio.`);
 if([1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16].includes(doc.version))return validateCadDocument(upgradeCadDocument(doc));
 if(doc.version!==CAD_DOCUMENT_VERSION)fail('CAD_VERSION','/version');
 return validateCadDocument(structuredClone(doc));
}

/**
 * The document with next_id past the integer suffix of each given ID (version 4 contract section 2,
 * the rule an upgrade applies): an operation that adds an entity under an ID it was given calls
 * this, so no later <prefix><n> from next_id can equal that ID. Returns a new object.
 */
export function reserveIds(doc,ids){
 let next=doc.next_id;
 for(const id of ids)if(typeof id==='string')next=Math.max(next,suffix(id)+1);
 return next===doc.next_id?{...doc}:{...doc,next_id:next};
}

/** New entity IDs <prefix><n> from next_id, never reusing an earlier one (contract section 2). */
export function allocateIds(doc,prefixes){
 const next={...doc},taken=new Set(entityIds(doc).map(([id])=>id));
 const ids=prefixes.map(prefix=>claim(next,prefix,taken));
 return {doc:next,ids};
}

/**
 * The conditions of a document of any version, one item per face: fixed {id, face, kelvin} and
 * pending {id, face, kelvin, reason, candidates}. Transitional view for the version 3 editing
 * functions; version 1-3 items carry no id.
 */
export function conditionItems(doc){
 if(!Array.isArray(doc?.conditions))return {fixed:(doc?.fixed_temperatures??[]).map(c=>({...c})),
  pending:(doc?.pending_temperatures??[]).map(c=>({...c,candidates:[...c.candidates]}))};
 const fixed=[],pending=[];
 for(const c of doc.conditions){
  for(const face of c.faces)fixed.push({id:c.id,face,kelvin:c.kelvin});
  for(const u of c.unresolved)pending.push({id:c.id,face:u.face,kelvin:c.kelvin,reason:u.reason,candidates:[...u.candidates]});
 }
 return {fixed,pending};
}

/**
 * A version 4 document whose conditions are the given items, grouped by condition id and value.
 * Items without an id, or whose value differs from the rest of their condition, get a new
 * condition. Conditions keep their order; a condition with neither faces nor unresolved items is
 * kept as it was.
 */
export function withConditionItems(doc,fixed,pending){
 let next={...doc};
 const groups=new Map(),order=[];
 const previous=new Map((doc.conditions??[]).map((c,i)=>[c.id,i]));
 const group=item=>{
  let id=item.id;
  if(id===undefined||(groups.has(id)&&groups.get(id).kelvin!==item.kelvin)){
   const made=allocateIds(next,['bc']);next=made.doc;id=made.ids[0];
  }
  if(!groups.has(id)){groups.set(id,{id,kind:'fixed_temperature',kelvin:item.kelvin,faces:[],unresolved:[]});order.push(id);}
  return groups.get(id);
 };
 for(const f of fixed){const g=group(f);if(!g.faces.includes(f.face))g.faces.push(f.face);}
 for(const p of pending)group(p).unresolved.push({face:p.face,reason:p.reason,candidates:[...p.candidates]});
 const kept=(doc.conditions??[]).filter(c=>!c.faces.length&&!c.unresolved.length&&!groups.has(c.id));
 for(const c of kept){groups.set(c.id,structuredClone(c));order.push(c.id);}
 const rank=id=>previous.has(id)?previous.get(id):Infinity;
 const sorted=order.map((id,i)=>[id,i]).sort((a,b)=>rank(a[0])-rank(b[0])||a[1]-b[1]).map(([id])=>groups.get(id));
 return {...next,conditions:sorted};
}
