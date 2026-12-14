// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Public, JSON-only thermal views. No solver, private API or model mutation.
(function(root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  else root.ThermalStudio = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function() {
  'use strict';
  const TYPE = 'thermal.steady2d';
  // Rectangle documents are format 0.3: arrays under registry names, SI values. A structural
  // array (connectivity, node indices) has no unit.
  const PAIRS = {
    'thermal.steady2d-result-v3': 'thermal2d-p1-node-cell-v2',
    'thermal.steady2d-result-v4': 'thermal2d-p1-node-cell-boundary-v3',
    'thermal.steady2d-result-v5': 'thermal2d-p1-node-cell-boundary-v4'
  };
  const BASE = {
    node_coordinates: ['m','nodes',2], triangles: [null,'triangle_connectivity',3],
    temperature: ['K','nodes',0], heat_flux: ['W/m^2','triangle_centroids',2],
    generated_heat_rate_per_depth: ['W/m','nodes',0], reaction_heat_rate_per_depth: ['W/m','nodes',0],
    residual_heat_rate_per_depth: ['W/m','nodes',0], prescribed_node_ids: [null,'prescribed_nodes',0],
    prescribed_temperature: ['K','prescribed_nodes',0]
  };
  const ADDED = ['outward_prescribed_heat_rate_per_depth','ambient_convective_heat_rate_per_depth',
    'outward_convective_heat_rate_per_depth','applied_heat_rate_per_depth'];
  // A result whose document gives radiation or natural_convection: the boundary arrays plus one array
  // per nonempty key, in its own payload format.
  const NONLINEAR = ['outward_radiative_heat_rate_per_depth','outward_natural_convective_heat_rate_per_depth'];
  const LAYOUT = {payload_format:'studio-thermal-steady-v2', pairs:PAIRS, base:BASE, added:ADDED,
    boundary:'thermal.steady2d-result-v4', nodes:'node_coordinates', fixed:'prescribed_node_ids',
    flux:'heat_flux', format:'0.3', nonlinear_result:'thermal.steady2d-result-v5', nonlinear:NONLINEAR,
    payloads:{'thermal.steady2d-result-v5':'studio-thermal-steady-v3'}};
  // The arrays of a view under the names the views use.
  function named(a) {
    return {nodes:a.node_coordinates, triangles:a.triangles, temperature:a.temperature, flux:a.heat_flux};
  }
  // Region documents (format 0.3 too): their own pair and payload format, advertised in a
  // nested capability block so that a rectangle-only client never sees them.
  const REGION = {result_format:'thermal.steady2d-regions-result-v2',
    field_layout:'thermal2d-p1-node-cell-regions-v2', payload_format:'studio-thermal-steady-regions-v2'};
  // A planar region result whose document gives radiation or natural_convection.
  const REGION_V3 = {result_format:'thermal.steady2d-regions-result-v3',
    field_layout:'thermal2d-p1-node-cell-regions-v3', payload_format:'studio-thermal-steady-regions-v3'};
  const REGIONS = [REGION, REGION_V3];
  const REGION_CAPABILITY = {result_formats:REGIONS.map(r=>r.result_format),
    field_layouts:REGIONS.map(r=>r.field_layout), payload_formats:REGIONS.map(r=>r.payload_format)};
  const REGION_LIMITS = ['max_shapes','max_circles','max_polygon_points','max_boundary_crossings','max_input_vertices'];
  // Okabe-Ito colours, cycled by region index; names, legend and hover tell regions apart.
  const PALETTE = ['#E69F00','#56B4E9','#009E73','#F0E442','#0072B2','#D55E00','#CC79A7','#999999'];
  function fail(message) { throw new Error('Thermal view: '+message); }
  const object = x => x !== null && typeof x === 'object' && !Array.isArray(x);
  const finite = x => typeof x === 'number' && Number.isFinite(x);
  const integer = x => Number.isSafeInteger(x) && x >= 0;
  const clone = x => JSON.parse(JSON.stringify(x));
  function soleType(doc) {
    if (!object(doc?.physics)) return null;
    const values = Object.values(doc.physics);
    return values.length === 1 && object(values[0]) ? values[0].type : null;
  }
  function route(s) { return typeof s === 'string' && /^\/api\/[a-zA-Z0-9_/-]+$/.test(s) && !s.includes('..'); }
  // The server's rule (simcase.has_region_geometry): shapes or background, or a version 1
  // geometry block whose one component has features or a background material (a homogeneous
  // rectangle written as version 1 is compiled to the rectangle form at load; a 3D component is
  // not a region document; any other block shape is left to the server to refuse as a region one).
  function versionOneHasRegions(geometry) {
    const components=geometry.components;
    if (!object(components) || Object.keys(components).length!==1) return true;
    const component=Object.values(components)[0];
    if (!object(component)) return true;
    if (component.dimension==='3d') return false;
    const features=component.features, background=component.background;
    return (Array.isArray(features) && features.length>0) || (object(background) && Object.hasOwn(background,'material'));
  }
  function hasRegionGeometry(doc, type=TYPE) {
    return soleType(doc)===type && object(doc.geometry)
      && (Object.hasOwn(doc.geometry,'shapes') || Object.hasOwn(doc.geometry,'background')
          || (Object.hasOwn(doc.geometry,'version') && versionOneHasRegions(doc.geometry)));
  }
  function freeze(x) {
    if (x!==null && typeof x==='object') { Object.values(x).forEach(freeze); Object.freeze(x); }
    return x;
  }
  const sameList = (a,b) => Array.isArray(a) && a.length===b.length && a.every((v,i)=>v===b[i]);
  // A malformed or absent block disables region documents only; capability() is unchanged.
  function regionCapability(r, expected=REGION_CAPABILITY) {
    const keys=['supported','run_enabled','result_formats','field_layouts','payload_formats','limits'];
    if (!object(r) || Object.keys(r).length!==keys.length || !keys.every(k=>Object.hasOwn(r,k))
        || r.supported!==true || typeof r.run_enabled!=='boolean'
        || !['result_formats','field_layouts','payload_formats'].every(k=>sameList(r[k],expected[k]))
        || !object(r.limits) || Object.keys(r.limits).length!==REGION_LIMITS.length
        || !REGION_LIMITS.every(k=>Object.hasOwn(r.limits,k) && Number.isSafeInteger(r.limits[k]) && r.limits[k]>0))
      return null;
    return freeze(clone(r));
  }
  function capability(data) {
    const c = data?.[TYPE];
    if (data?.capability_format !== 'studio-capabilities-v1' || !object(c) || c.supported!==true
        || c.input !== 'json' || c.mesh_preview !== false || c.mesh_from_result !== true
        || c.time_navigation !== false || !route(c.validate) || !route(c.run)
        || !Array.isArray(c.result_formats) || !c.result_formats.length || !Array.isArray(c.field_layouts)
        || c.field_layouts.length!==c.result_formats.length
        || new Set(c.result_formats).size!==c.result_formats.length
        || !c.result_formats.every((f,i)=>PAIRS[f]===c.field_layouts[i])
        || !Array.isArray(c.fields) || c.fields.length!==2
        || !['temperature','heat_flux'].every(f=>c.fields.includes(f))
        || !object(c.limits)) return null;
    const integerLimits=['request_bytes','max_nodes','max_triangles','payload_bytes','active_jobs',
      'terminal_jobs','terminal_bytes','log_bytes','error_bytes','metadata_bytes','status_bytes'];
    if(integerLimits.some(k=>!Number.isSafeInteger(c.limits[k])||c.limits[k]<=0)
        || !finite(c.limits.ttl_seconds)||c.limits.ttl_seconds<=0
        || c.limits.max_nodes<3 || c.limits.max_triangles<1
        ||c.limits.active_jobs>c.limits.terminal_jobs
        ||!Number.isSafeInteger(c.limits.payload_bytes+c.limits.status_bytes)
        ||c.limits.payload_bytes+c.limits.status_bytes>c.limits.terminal_bytes) return null;
    return clone(c);
  }
  function strictParse(text) {
    if (typeof text!=='string') fail('raw JSON text required');
    JSON.parse(text);
    let i=0;
    const space=()=>{while(i<text.length&&/\s/.test(text[i]))i++;};
    function string() {
      const start=i++;let escaped=false;
      while(i<text.length){const c=text[i++];if(!escaped&&c==='"')return JSON.parse(text.slice(start,i));
        if(!escaped&&c==='\\')escaped=true;else escaped=false;}
      fail('unterminated string');
    }
    function value() {
      space();const c=text[i];
      if(c==='{'){i++;space();const out={},seen=new Set();if(text[i]==='}'){i++;return out;}
        while(true){space();const k=string();if(seen.has(k))fail('duplicate JSON key '+k);seen.add(k);
          space();i++;const v=value();Object.defineProperty(out,k,{value:v,enumerable:true,writable:true,configurable:true});
          space();if(text[i++]==='}')return out;}}
      if(c==='['){i++;space();const out=[];if(text[i]===']'){i++;return out;}
        while(true){out.push(value());space();if(text[i++]===']')return out;}}
      if(c==='"')return string();
      for(const [word,v]of [['true',true],['false',false],['null',null]])
        if(text.slice(i,i+word.length)===word){i+=word.length;return v;}
      const token=text.slice(i).match(/^-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?/);
      if(!token)fail('invalid JSON value');i+=token[0].length;const number=Number(token[0]);
      if(!finite(number))fail('nonfinite JSON number');return number;
    }
    const result=value();space();if(i!==text.length)fail('trailing JSON content');return result;
  }
  function identity(x) {
    return object(x) && typeof x.job === 'string' && x.job.length > 0
      && typeof x.result_id === 'string' && x.result_id.length > 0
      && integer(x.client_revision) && integer(x.request_seq);
  }
  function finiteJSON(value, seen=new Set()) {
    if(value===null||typeof value==='string'||typeof value==='boolean')return;
    if(typeof value==='number'){if(!finite(value))fail('nonfinite JSON metadata');return;}
    if(!object(value)&&!Array.isArray(value))fail('unsupported JSON metadata value');
    if(seen.has(value))fail('cyclic JSON metadata');seen.add(value);
    Object.values(value).forEach(v=>finiteJSON(v,seen));seen.delete(value);
  }
  // The length_unit the summary's inputs give the geometry's domain: a flat block, or the one
  // component of a version 1 block.
  function domainUnit(s) {
    const inputs=s?.resolved_inputs;
    if (!object(inputs)) return undefined;
    const found=Object.keys(inputs).filter(k=>/^geometry(\.components\.[A-Za-z_][A-Za-z0-9_-]*)?\.domain\.xmin$/.test(k));
    return found.length===1 ? inputs[found[0]]?.length_unit : undefined;
  }
  function validatePayload(input, expected) { return checkPayload(input, expected, LAYOUT); }
  function checkPayload(input, expected, L) {
    finiteJSON(input);
    const allowed=['payload_format','kind','job','result_id','client_revision','request_seq',
      'result_format','field_layout','arrays','summary','display_length_in_m','length_unit'];
    if(!object(input)||Object.keys(input).some(k=>!allowed.includes(k)))fail('unknown wire field');
    if(['neff','group_index','wavelength','modes','parameter','time_s','time'].some(k=>k in (input.summary||{})))
      fail('optical/transient summary keys are unsupported');

    const form = (L.payloads && Object.hasOwn(L.payloads, input?.result_format)) ? L.payloads[input.result_format]
      : L.payload_format;
    if (!object(input) || input.payload_format !== form
        || input.kind !== TYPE || L.pairs[input.result_format] !== input.field_layout || !identity(input))
      fail('unsupported payload, result/layout pair or identity');
    if (expected && ['job','result_id','client_revision','request_seq'].some(k=>input[k]!==expected[k]))
      fail('response ownership mismatch');
    const a = input.arrays, s = input.summary;
    if (!object(a) || !object(s) || s.physics_type !== TYPE
        || s.result_format !== input.result_format || s.field_layout !== input.field_layout)
      fail('summary and arrays do not match the typed result');
    const nonlinear = !!L.nonlinear_result && input.result_format === L.nonlinear_result;
    const spec = {...L.base}, boundary = input.result_format === L.boundary || nonlinear;
    if (boundary) L.added.forEach(k=>spec[k]=['W/m','nodes',0]);
    if (nonlinear) {
      const given = L.nonlinear.filter(k=>Object.hasOwn(a,k));
      if (!given.length) fail('a radiation or natural convection result needs its heat rate array');
      given.forEach(k=>spec[k]=['W/m','nodes',0]);
    }
    if (Object.keys(a).length !== Object.keys(spec).length || Object.keys(a).some(k=>!spec[k]))
      fail('unexpected or missing physical arrays');
    const N = a[L.nodes]?.length, M = a.triangles?.length, D = a[L.fixed]?.length;
    if (!integer(N) || N<3 || !integer(M) || M<1 || !integer(D) || D>N
        || (!boundary && D===0)) fail('invalid N/M/D');
    const unitKeys=Object.keys(spec).filter(k=>spec[k][0]!==null);
    for(const [meta,keys] of [['field_units',unitKeys],['field_locations',Object.keys(spec)],['field_shapes',Object.keys(spec)]])
      if(!object(s[meta])||Object.keys(s[meta]).length!==keys.length
          ||Object.keys(s[meta]).some(k=>!keys.includes(k)))fail('metadata field set '+meta);
    if(s.mesh?.nodes!==N||s.mesh?.triangles!==M)fail('summary mesh counts');
    const arrays = {};
    for (const [key,[unit,location,cols]] of Object.entries(spec)) {
      const rows = key==='triangles'||key===L.flux ? M : spec[key][1].endsWith('_nodes') && key!==L.nodes ? D : N;
      const shape = cols ? [rows,cols] : [rows];
      const values = a[key];
      if (!Array.isArray(values) || values.length!==rows
          || JSON.stringify(s.field_shapes?.[key])!==JSON.stringify(shape)
          || (unit===null ? Object.hasOwn(s.field_units,key) : s.field_units?.[key]!==unit)
          || s.field_locations?.[key]!==location)
        fail('shape/unit/location for '+key);
      arrays[key] = values.map(row=>{
        if (cols) {
          if (!Array.isArray(row) || row.length!==cols || row.some(v=>!finite(v))) fail('numeric row for '+key);
          return row.slice();
        }
        if (!finite(row)) fail('finite number for '+key);
        return row;
      });
    }
    const nodes = arrays[L.nodes], tris = arrays.triangles, ids = arrays[L.fixed];
    for (const tri of tris) {
      if (tri.some(i=>!integer(i)||i>=N) || new Set(tri).size!==3) fail('connectivity');
      const [p,q,r]=tri.map(i=>nodes[i]);
      const det=(q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]);
      if (!finite(det)||det<=0) fail('CCW nondegenerate geometry');
    }
    if (ids.some((v,i)=>!integer(v)||v>=N||(i&&v<=ids[i-1]))) fail('unique sorted fixed IDs');
    if(!finite(input.display_length_in_m)||input.display_length_in_m<=0)
      fail('display length conversion');
    // The geometry's length_unit names the display unit; the summary's inputs agree with it.
    const label=input.length_unit;
    if (typeof label!=='string' || !label || domainUnit(s)!==label) fail('geometry length_unit');
    // Copy the validated finite summary; no backend text is interpreted as HTML.
    const summary = clone(s);
    return Object.freeze({...input, arrays, summary, lengthLabel:label});
  }

  // The region table mirrors the server's checks without recomputing areas. Region
  // names are only ever looked up with Object.hasOwn and stored in arrays, never used
  // as keys of a plain object, so names such as __proto__ stay inert.
  function regionTable(summary, ids, M, transient=false, limits=null) {
    const names=summary?.region_names;
    if (!Array.isArray(names) || !names.length || (limits && names.length>limits.max_shapes+1)
        || names.some(n=>typeof n!=='string'||!n) || new Set(names).size!==names.length) fail('region names');
    const R=names.length;
    if (!Array.isArray(ids) || ids.length!==M || ids.some(v=>!integer(v)||v>=R)) fail('triangle region indices');
    // value objects {value, unit}: a source is absent (none), one value, or one per region
    const regions=summary.regions, materials=summary.materials, source=summary.heat_source_density;
    const vo=(x,unit)=>object(x)&&Object.keys(x).length===2&&finite(x.value)&&x.unit===unit;
    if (!object(regions) || Object.keys(regions).length!==R || !names.every(n=>Object.hasOwn(regions,n)))
      fail('summary regions and names disagree');
    if (!object(materials)) fail('summary materials');
    const uniform=vo(source,'W/m^3');
    if (source!==undefined && !uniform && !(object(source) && Object.values(source).every(v=>vo(v,'W/m^3'))))
      fail('summary heat source');
    const cells=new Array(R).fill(0);
    for (const v of ids) cells[v]++;
    const rows=names.map((name,index)=>{
      const entry=regions[name];
      if (!object(entry) || Object.keys(entry).length!==3
          || !['material','triangles','area'].every(k=>Object.hasOwn(entry,k))) fail('region entry keys');
      if (!integer(entry.triangles) || entry.triangles!==cells[index]) fail('region cell count');
      if (!vo(entry.area,'m^2') || entry.area.value<0) fail('region area');
      const material=entry.material;
      if (typeof material!=='string' || !Object.hasOwn(materials,material) || !object(materials[material]))
        fail('region material is not in the materials table');
      const spec=materials[material];
      if (!vo(spec.thermal_conductivity,'W/(m K)') || spec.thermal_conductivity.value<=0) fail('region conductivity');
      let q=0;
      if (uniform) q=source.value;
      else if (source!==undefined && Object.hasOwn(source,name)) q=source[name].value;
      const row={index, name, color:PALETTE[index%PALETTE.length], material, k:spec.thermal_conductivity.value, q,
        cells:entry.triangles, area:entry.area.value, source:typeof spec.source==='string'?spec.source:''};
      if (transient) {
        const c=spec.volumetric_heat_capacity;
        if (!vo(c,'J/(m^3 K)') || c.value<=0) fail('region heat capacity');
        row.rhoC=c.value;
      }
      return Object.freeze(row);
    });
    return Object.freeze({names:Object.freeze(names.slice()), ids:Object.freeze(ids.slice()), rows:Object.freeze(rows)});
  }
  // Node pairs whose two triangles carry different region indices.
  function regionEdges(triangles, ids, N) {
    const first=new Map(), edges=[];
    triangles.forEach((tri,t)=>{
      for (let j=0;j<3;j++) {
        const a=tri[j], b=tri[(j+1)%3], lo=Math.min(a,b), hi=Math.max(a,b), key=lo*N+hi;
        const other=first.get(key);
        if (other===undefined) first.set(key,t);
        else if (ids[other]!==ids[t]) edges.push(Object.freeze([lo,hi]));
      }
    });
    return Object.freeze(edges);
  }
  const METADATA = ['field_units','field_locations','field_shapes'];
  function validateRegionPayload(input, expected, limits=null) {
    finiteJSON(input);
    const R = object(input) ? REGIONS.find(r=>input.payload_format===r.payload_format
      && input.result_format===r.result_format && input.field_layout===r.field_layout) : undefined;
    if (!R) fail('unsupported region payload or result/layout pair');
    const s=input.summary, a=input.arrays;
    if (!object(s) || !object(a) || s.result_format!==R.result_format || s.field_layout!==R.field_layout)
      fail('region summary and payload pairs disagree');
    if (!Object.hasOwn(a,'triangle_regions')
        || ['field_locations','field_shapes'].some(m=>!object(s[m])||!Object.hasOwn(s[m],'triangle_regions')))
      fail('missing triangle_regions');
    // Relabel a copy as a boundary rectangle payload, top-level and summary pair alike, and
    // reuse every unchanged check (D=0, connectivity, CCW, units, ownership). The region ids
    // are structural: no unit.
    const rect=clone(input), V4=R===REGION_V3 ? LAYOUT.nonlinear_result : LAYOUT.boundary;
    rect.payload_format=LAYOUT.payloads[V4] || LAYOUT.payload_format;
    rect.result_format=rect.summary.result_format=V4;
    rect.field_layout=rect.summary.field_layout=LAYOUT.pairs[V4];
    delete rect.arrays.triangle_regions;
    for (const m of METADATA) delete rect.summary[m].triangle_regions;
    const accepted=checkPayload(rect, expected, LAYOUT);
    const M=accepted.arrays.triangles.length;
    if (Object.hasOwn(s.field_units,'triangle_regions') || s.field_locations.triangle_regions!=='triangles'
        || JSON.stringify(s.field_shapes.triangle_regions)!==JSON.stringify([M])) fail('triangle_regions metadata');
    const table=regionTable(s, a.triangle_regions, M, false, limits);
    const edges=regionEdges(accepted.arrays.triangles, table.ids, accepted.arrays.node_coordinates.length);
    return Object.freeze({...accepted, payload_format:input.payload_format, result_format:input.result_format,
      field_layout:input.field_layout, summary:clone(s), regions:Object.freeze({...table, edges})});
  }

  class Ownership {
    constructor() {
      this.revision=0; this.sequence=0; this.renderSeq=0; this.capSeq=0;
      this.job=null; this.resultId=null; this.validated=null; this.dirty=true; this.busy=false;
      this.family=null;
    }
    invalidate() {
      this.revision++; this.sequence++; this.renderSeq++;
      this.job=this.resultId=null; this.validated=null; this.dirty=true; this.busy=false;
      this.family=null;
    }
    begin(kind) {
      this.sequence++; this.busy=true;
      if (kind==='run') { this.job=this.resultId=null; this.renderSeq++; }
      return Object.freeze({revision:this.revision, sequence:this.sequence, job:this.job,
        resultId:this.resultId, kind});
    }
    current(t) {
      return !!t && t.revision===this.revision && t.sequence===this.sequence
        && t.job===this.job && t.resultId===this.resultId;
    }
    finish(t) { if (!this.current(t)) return false; this.busy=false; return true; }
    acceptValidation(t, doc) {
      if (!this.current(t)) return false;
      this.validated=clone(doc); this.dirty=false; return true;
    }
    bind(t, reply) {
      if (!this.current(t)) return null;
      if (!identity(reply)||reply.client_revision!==t.revision||reply.request_seq!==t.sequence)
        fail('job response ownership mismatch');
      this.job=reply.job; this.resultId=reply.result_id;
      return Object.freeze({...t,job:this.job,resultId:this.resultId});
    }
    renderToken(field) {
      this.renderSeq++;
      return {revision:this.revision,sequence:this.sequence,job:this.job,
        resultId:this.resultId,renderSeq:this.renderSeq,field};
    }
    renderCurrent(t) { return this.current(t)&&t.renderSeq===this.renderSeq; }
    beginCapability() { return ++this.capSeq; }
    capabilityCurrent(seq) { return seq===this.capSeq; }
  }

  // View fields: 'temperature' (nodal), or the heat flux 'qx', 'qy', 'magnitude' (per cell).
  function viewModel(payload, field='temperature') {
    const a=named(payload.arrays), scale=payload.display_length_in_m;
    const nodes=a.nodes.map(p=>p.map(x=>x/scale));
    if (nodes.some(p=>p.some(x=>!finite(x)))) fail('display coordinates overflow');
    let values,unit,markers=null;
    if (field==='temperature') { values=a.temperature.slice(); unit='K'; }
    else if (Object.hasOwn(RATE_FIELDS,field)) {
      if (!Array.isArray(payload.arrays[field])) fail('this result has no '+field);
      values=payload.arrays[field].slice(); unit='W/m'; markers=boundaryNodes(a.triangles);
    }
    else if (['qx','qy','magnitude'].includes(field)) {
      values=a.flux.map(q=>field==='qx'?q[0]:field==='qy'?q[1]:Math.hypot(q[0],q[1])); unit='W/m²';
    } else fail('unsupported steady field; no time/history selection');
    if (values.some(v=>!finite(v))) fail('derived field magnitude overflow');
    let min=Infinity,max=-Infinity,xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
    for (const v of markers ? markers.map(n=>values[n]) : values) { min=Math.min(min,v);max=Math.max(max,v); }
    for (const [x,y] of nodes) { xmin=Math.min(xmin,x);xmax=Math.max(xmax,x);ymin=Math.min(ymin,y);ymax=Math.max(ymax,y); }
    if (![max-min,xmax-xmin,ymax-ymin].every(finite)||xmax<=xmin||ymax<=ymin)
      fail('display range overflow or degeneracy');
    const model={nodes,triangles:a.triangles,values,min,max,unit,field,
      nodal:field==='temperature',domain:{xmin,xmax,ymin,ymax},lengthLabel:payload.lengthLabel,
      flux:a.flux};
    if (markers) model.markers=markers;   // a rate field: drawn on these nodes only
    if (payload.regions) model.regions=payload.regions;   // rectangle models keep their exact keys
    return model;
  }
  // The radiation and natural convection rates are each node's share of the boundary heat rate (W/m, out of
  // the body): drawn as markers on the boundary nodes only, never interpolated into the body.
  const RATE_FIELDS = {
    outward_radiative_heat_rate_per_depth:'Outward radiative heat rate (W/m, boundary nodes)',
    outward_natural_convective_heat_rate_per_depth:'Outward natural convective heat rate (W/m, boundary nodes)'};
  // The rate fields a payload holds, in RATE_FIELDS order: [key, label].
  function rateFields(payload) {
    const a=payload?.arrays||{};
    return Object.entries(RATE_FIELDS).filter(([k])=>Array.isArray(a[k]));
  }
  // The nodes of the edges that belong to exactly one triangle, ascending.
  function boundaryNodes(triangles) {
    const count=new Map();
    for (const t of triangles) for (let j=0;j<3;j++) {
      const a=t[j],b=t[(j+1)%3],key=a<b?a+','+b:b+','+a;
      count.set(key,(count.get(key)||0)+1);
    }
    const nodes=new Set();
    for (const [key,n] of count) if (n===1) for (const v of key.split(',')) nodes.add(Number(v));
    return [...nodes].sort((x,y)=>x-y);
  }
  // The boundary node nearest the canvas pixel (px, py) within radius pixels, or null.
  function nearestMarker(model,T,px,py,radius=8) {
    let best=null,dist=radius*radius;
    for (const n of model.markers) {
      const dx=T.X(model.nodes[n][0])-px,dy=T.Y(model.nodes[n][1])-py,d=dx*dx+dy*dy;
      if (d<=dist) { dist=d; best=n; }
    }
    return best;
  }
  function barycentric(p,a,b,c) {
    const det=(b[1]-c[1])*(a[0]-c[0])+(c[0]-b[0])*(a[1]-c[1]);
    const u=((b[1]-c[1])*(p[0]-c[0])+(c[0]-b[0])*(p[1]-c[1]))/det;
    const v=((c[1]-a[1])*(p[0]-c[0])+(a[0]-c[0])*(p[1]-c[1]))/det;
    return [u,v,1-u-v];
  }
  function interpolate(model,tri,w) {
    const base=model.values[tri[0]];
    const value=base+w[1]*(model.values[tri[1]]-base)+w[2]*(model.values[tri[2]]-base);
    if(!finite(value))fail('P1 view interpolation overflow');
    return value;
  }
  function sample(model, point) {
    for (let i=0;i<model.triangles.length;i++) {
      const tri=model.triangles[i], w=barycentric(point,...tri.map(n=>model.nodes[n]));
      if (w.every(v=>v>=-1e-10&&v<=1+1e-10))
        return model.nodal ? interpolate(model,tri,w) : model.values[i];
    }
    return null;
  }
  function locate(model, point) {
    for (let i=0;i<model.triangles.length;i++) {
      const w=barycentric(point,...model.triangles[i].map(n=>model.nodes[n]));
      if (w.every(v=>v>=-1e-10&&v<=1+1e-10)) return i;
    }
    return -1;
  }
  function transform(model,W,H) {
    const d=model.domain, s=Math.min((W-100)/(d.xmax-d.xmin),(H-85)/(d.ymax-d.ymin));
    if (!finite(s)||s<=0) fail('canvas too small');
    const cx=d.xmin+(d.xmax-d.xmin)/2,cy=d.ymin+(d.ymax-d.ymin)/2;
    return {s,X:x=>W/2+(x-cx)*s,Y:y=>H/2-(y-cy)*s,
      inverse:(x,y)=>[cx+(x-W/2)/s,cy-(y-H/2)/s]};
  }
  function color(v,min,max) {
    const t=max===min?.5:(v-min)/(max-min);
    return [Math.round(35+210*t),Math.round(90+65*(1-Math.abs(2*t-1))),Math.round(235-200*t)];
  }
  function draw(canvas,model,{meshOnly=false,arrows=true,current=()=>true}={}) {
    const rect=canvas.getBoundingClientRect(),W=Math.round(rect.width),H=Math.round(rect.height);
    if (!integer(W)||!integer(H)||W*H>4000000) fail('canvas pixel budget exceeded');
    const T=transform(model,W,H),ctx=canvas.getContext('2d'),image=ctx.createImageData(W,H);
    if (!meshOnly && !model.markers) {
      for (let i=0;i<model.triangles.length;i++) {
        const tri=model.triangles[i],pts=tri.map(n=>model.nodes[n]);
        const px=pts.map(p=>[T.X(p[0]),T.Y(p[1])]);
        const x0=Math.max(0,Math.floor(Math.min(...px.map(p=>p[0])))),x1=Math.min(W-1,Math.ceil(Math.max(...px.map(p=>p[0]))));
        const y0=Math.max(0,Math.floor(Math.min(...px.map(p=>p[1])))),y1=Math.min(H-1,Math.ceil(Math.max(...px.map(p=>p[1]))));
        for (let y=y0;y<=y1;y++) for (let x=x0;x<=x1;x++) {
          const w=barycentric(T.inverse(x+.5,y+.5),...pts);
          if (w.some(v=>v < -1e-10)) continue;
          const value=model.nodal?interpolate(model,tri,w):model.values[i];
          const rgb=color(value,model.min,model.max),k=4*(y*W+x);
          image.data.set([...rgb,255],k);
        }
      }
    }
    let maxQ=0;
    if(!meshOnly&&arrows&&!model.nodal&&!model.markers)for(const q of model.flux)maxQ=Math.max(maxQ,Math.hypot(...q));
    if(!finite(maxQ))fail('arrow magnitude overflow');
    if (!current()) return false; // Deferred views must not commit stale pixels or labels.
    canvas.width=W;canvas.height=H;ctx.setTransform(1,0,0,1,0,0);ctx.clearRect(0,0,W,H);
    if (!meshOnly) ctx.putImageData(image,0,0);
    const regions=model.regions;
    if (meshOnly&&regions) {
      ctx.globalAlpha=.55;
      model.triangles.forEach((tri,i)=>{
        ctx.fillStyle=PALETTE[regions.ids[i]%PALETTE.length];ctx.beginPath();
        tri.forEach((n,j)=>j?ctx.lineTo(T.X(model.nodes[n][0]),T.Y(model.nodes[n][1])):ctx.moveTo(T.X(model.nodes[n][0]),T.Y(model.nodes[n][1])));
        ctx.closePath();ctx.fill();
      });
      ctx.globalAlpha=1;
    }
    ctx.strokeStyle='rgba(40,45,60,.45)';ctx.lineWidth=.6;
    if (meshOnly || model.markers) for (const tri of model.triangles) {
      ctx.beginPath();tri.forEach((n,j)=>j?ctx.lineTo(T.X(model.nodes[n][0]),T.Y(model.nodes[n][1])):ctx.moveTo(T.X(model.nodes[n][0]),T.Y(model.nodes[n][1])));
      ctx.closePath();ctx.stroke();
    }
    if (regions) {
      ctx.strokeStyle='#17212b';ctx.lineWidth=meshOnly?1.6:1.2;
      for (const [a,b] of regions.edges) {
        ctx.beginPath();ctx.moveTo(T.X(model.nodes[a][0]),T.Y(model.nodes[a][1]));
        ctx.lineTo(T.X(model.nodes[b][0]),T.Y(model.nodes[b][1]));ctx.stroke();
      }
    }
    if (!meshOnly && model.markers) {
      ctx.strokeStyle='#17212b';ctx.lineWidth=.8;
      for (const n of model.markers) {
        ctx.fillStyle='rgb('+color(model.values[n],model.min,model.max).join(',')+')';
        ctx.beginPath();ctx.arc(T.X(model.nodes[n][0]),T.Y(model.nodes[n][1]),4,0,2*Math.PI);ctx.fill();ctx.stroke();
      }
    }
    if (!meshOnly&&arrows&&!model.nodal&&!model.markers&&maxQ>0) {
      ctx.strokeStyle='#17212b';ctx.lineWidth=1;
      const stride=Math.max(1,Math.ceil(model.triangles.length/180));
      for(let i=0;i<model.triangles.length;i+=stride) {
        const pts=model.triangles[i].map(n=>model.nodes[n]);
        const x=pts.reduce((s,p)=>s+p[0]/3,0),y=pts.reduce((s,p)=>s+p[1]/3,0);
        const [qx,qy]=model.flux[i],dx=22*(qx/maxQ),dy=-22*(qy/maxQ);
        const X=T.X(x),Y=T.Y(y),angle=Math.atan2(dy,dx);
        ctx.beginPath();ctx.moveTo(X,Y);ctx.lineTo(X+dx,Y+dy);
        ctx.moveTo(X+dx-5*Math.cos(angle-.5),Y+dy-5*Math.sin(angle-.5));ctx.lineTo(X+dx,Y+dy);
        ctx.lineTo(X+dx-5*Math.cos(angle+.5),Y+dy-5*Math.sin(angle+.5));ctx.stroke();
      }
    }
    ctx.fillStyle='#17212b';ctx.font='12px system-ui';ctx.textAlign='center';
    ctx.fillText('x / y ('+model.lengthLabel+'); +y upward',W/2,H-12);
    // Labels show six significant digits; colours still use the exact range.
    const label=v=>String(Number(v.toPrecision(6)));
    ctx.textAlign='left';ctx.fillText(meshOnly?'Actual result mesh':model.field+' ['+model.unit+'] '+label(model.min)+' … '+label(model.max),12,18);
    if (!meshOnly) {
      for(let i=0;i<100;i++){ctx.fillStyle='rgb('+color(model.min+(model.max-model.min)*(i/99),model.min,model.max).join(',')+')';ctx.fillRect(12+i*1.5,27,2,10);}
      ctx.fillStyle='#17212b';ctx.fillText(model.max===model.min?'constant field':label(model.min)+' … '+label(model.max)+' '+model.unit,12,51);
      if(model.markers)ctx.fillText('Boundary nodes only; each node\'s share of the boundary heat rate, not interpolated',12,H-31);
      else if(!model.nodal)ctx.fillText('Cell flux; arrows max 22 px (view only), global +y upward',12,H-31);
    }
    return true;
  }

  function createController({request,wait=ms=>new Promise(r=>setTimeout(r,ms)),onState=()=>{},onResult=()=>{}}) {
    const gate=new Ownership();let cap=null,result=null,error=null;
    const regionCap=()=>cap?regionCapability(cap.regions):null;
    const familyRuns=()=>gate.family!=='regions'||regionCap()?.run_enabled===true;
    function emit() { onState({supported:!!cap,busy:gate.busy,dirty:gate.dirty,validated:!!gate.validated,
      canRun:!!cap&&cap.run_enabled===true&&!gate.dirty&&!!gate.validated&&!gate.busy&&familyRuns(),result,error}); }
    function invalidate() { gate.invalidate();result=null;error=null;emit(); }
    async function loadCapability() {
      const seq=gate.beginCapability();
      try { const value=capability(await request('GET','/api/capabilities'));
        if(!gate.capabilityCurrent(seq))return;if(JSON.stringify(cap)!==JSON.stringify(value))invalidate();cap=value;
      } catch(e) { if(!gate.capabilityCurrent(seq))return;if(cap)invalidate();cap=null; }
      emit();
    }
    async function validate(doc, rawText) {
      if(!cap||soleType(doc)!==TYPE) { invalidate();return false; }
      const token=gate.begin('validate');result=null;error=null;gate.validated=null;gate.dirty=true;gate.family=null;emit();
      try {
        const raw=rawText===undefined?JSON.stringify(doc):rawText;
        const parsed=strictParse(raw);if(soleType(parsed)!==TYPE)fail('unsupported raw document type');
        // The document family is pinned here, before any request; its payload must match.
        const family=hasRegionGeometry(parsed)?'regions':'rectangle';
        if(family==='regions'&&!regionCap())fail('this Studio server does not advertise region documents');
        gate.family=family;
        const reply=await request('POST',cap.validate,{doc:parsed,client_revision:token.revision,request_seq:token.sequence},raw);
        if(!gate.current(token))return false;
        if(reply?.ok!==true)fail(reply?.error?.message||'invalid document');
        if(reply.client_revision!==token.revision||reply.request_seq!==token.sequence||soleType(reply.doc)!==TYPE
            ||(hasRegionGeometry(reply.doc)?'regions':'rectangle')!==family)
          fail('validation response ownership/type');
        gate.acceptValidation(token,reply.doc);return true;
      } catch(e) { if(gate.current(token)){error=String(e.message||e);gate.validated=null;gate.dirty=true;}return false; }
      finally { if(gate.finish(token))emit(); }
    }
    async function run() {
      if(!cap||cap.run_enabled!==true||gate.dirty||!gate.validated||gate.busy||!familyRuns())return false;
      const family=gate.family;
      let token=gate.begin('run');result=null;error=null;emit();
      try {
        const reply=await request('POST',cap.run,{doc:clone(gate.validated),client_revision:token.revision,request_seq:token.sequence});
        if(!gate.current(token))return false;
        token=gate.bind(token,reply);
        while(gate.current(token)) {
          await wait(500);if(!gate.current(token))return false;
          const state=await request('GET','/api/jobs/'+encodeURIComponent(token.job));
          if(!gate.current(token))return false;
          if(!identity(state)||state.job!==token.job||state.result_id!==token.resultId
              ||state.client_revision!==token.revision||state.request_seq!==token.sequence)fail('status identity');
          if(state.status==='error')fail(state.error?.message||'thermal job failed');
          if(state.status==='done') {
            const raw=await request('GET','/api/jobs/'+encodeURIComponent(token.job)+'/result');
            if(!gate.current(token))return false;
            const owner={job:token.job,result_id:token.resultId,client_revision:token.revision,request_seq:token.sequence};
            // A payload of the other family is refused by the other parser.
            const accepted=family==='regions'?validateRegionPayload(raw,owner,regionCap()?.limits)
              :validatePayload(raw,owner);
            result=accepted;onResult(accepted);return true;
          }
          if(!['running','reserved'].includes(state.status))fail('unknown job status');
        }
        return false;
      } catch(e) { if(gate.current(token)){error=String(e.message||e);result=null;}return false; }
      finally { if(gate.finish(token))emit(); }
    }
    return {gate,invalidate,loadCapability,validate,run,supports:doc=>!!cap&&soleType(doc)===TYPE,
      result:()=>result,state:()=>({cap,result,error}),renderToken:field=>gate.renderToken(field),
      renderCurrent:t=>gate.renderCurrent(t)};
  }
  return {TYPE,PAIRS,BASE,ADDED,LAYOUT,domainUnit,named,soleType,capability,validatePayload,Ownership,
    strictParse,viewModel,barycentric,sample,transform,color,draw,createController,
    REGION,REGION_V3,REGIONS,PALETTE,hasRegionGeometry,RATE_FIELDS,rateFields,boundaryNodes,nearestMarker,regionCapability,validateRegionPayload,regionTable,regionEdges,locate};
});
