// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
export const BLANK3D = Object.freeze({id: 'blank-3d', title: 'Blank 3D model'});

export function blankDocument() {
  return {
    openphysics: '0.3', name: BLANK3D.title,
    materials: {Solid: {thermal_conductivity: '1 W/(m K)'}},
    geometry: {version: 1, components: {model: {
      dimension: '3d', length_unit: 'mm',
      domain: {xmin: -50, xmax: 50, ymin: -50, ymax: 50, zmin: -50, zmax: 50},
      background: {material: null}, features: [],
    }}},
    physics: {heat: {type: 'thermal.steady3d', prescribed_temperature: {}}},
    mesh: {element_size: '4 mm'},
  };
}

const sub = (a, b) => [a[0] - b[0], a[1] - b[1]];
const cross = (a, b) => a[0] * b[1] - a[1] * b[0];
const turn = (a, b, c) => cross(sub(b, a), sub(c, a));
const area2 = p => p.reduce((sum, a, i) => sum + turn(p[0], a, p[(i + 1) % p.length]), 0);
const invalid = () => { throw new Error('Use a closed outline with distinct corners and no crossing edges.'); };
const rounded = v => Number(v.toPrecision(12));

function validateOutline(points) {
  if (points.length < 3 || points.some(p => p.length !== 2 || !p.every(Number.isFinite))) invalid();
  const n = points.length;
  const size = Math.max(...points.map(p => Math.hypot(...sub(p, points[0]))));
  const tol = size * 1e-10, epsilon = size * tol;
  if (Math.abs(area2(points)) <= epsilon) invalid();
  const sign = value => Math.abs(value) <= epsilon ? 0 : Math.sign(value);
  for (let i = 0; i < n; i++) {
    const a = points[i], b = points[(i + 1) % n];
    if (!sign(turn(a, b, points[(i + 2) % n]))) invalid();
    for (let j = i + 2; j < n; j++) {
      if (i === 0 && j === n - 1) continue;
      const c = points[j], d = points[(j + 1) % n];
      if ([0, 1].some(k => Math.max(a[k], b[k]) < Math.min(c[k], d[k]) - tol ||
                            Math.max(c[k], d[k]) < Math.min(a[k], b[k]) - tol)) continue;
      if (sign(turn(a,b,c)) * sign(turn(a,b,d)) <= 0 && sign(turn(c,d,a)) * sign(turn(c,d,b)) <= 0) invalid();
    }
  }
}

function validateSolid(solid, domain) {
  validateOutline(solid.profile.points);
  if (![solid.zmin, solid.zmax].every(Number.isFinite) || solid.zmin >= solid.zmax)
    throw new Error('The extrusion must have a nonzero height.');
  if (solid.zmin < domain.zmin || solid.zmax > domain.zmax ||
      solid.profile.points.some(([x,y]) => x < domain.xmin || x > domain.xmax || y < domain.ymin || y > domain.ymax))
    throw new Error('Keep the solid inside the model domain, or enlarge the domain first.');
  return solid;
}

export function extrudeOutline(features, points, base, height, material, domain) {
  let n = 1;
  while (features.some(f => f.name === 'solid' + n)) n++;
  const end = rounded(base + height);
  validateOutline(points);
  // Create a consistent winding regardless of how the user traced the outline.
  const profile = {type: 'polygon', points: (area2(points) < 0 ? [...points].reverse() : points).map(p => [...p])};
  return validateSolid({name: 'solid' + n, type: 'extrude', profile, material,
    zmin: Math.min(base,end), zmax: Math.max(base,end)}, domain);
}

export function editableFace(features, face) {
  if (face?.names?.length !== 1 || !face.exterior) return null;
  const name = face.names[0];
  const i = features.findIndex(f => f.type === 'extrude' && f.profile?.type === 'polygon' &&
    name.startsWith(f.name + '.') && [f.zmin,f.zmax,...f.profile.points.flat()].every(Number.isFinite));
  if (i < 0) return null;
  const solid = features[i], suffix = name.slice(solid.name.length + 1);
  if (suffix === 'top' || suffix === 'bottom')
    return {i, cap: suffix === 'top' ? 'zmax' : 'zmin', normal: [0,0,suffix === 'top' ? 1 : -1]};
  const points = solid.profile.points;
  const edge = solid.profile.edges ? solid.profile.edges.indexOf(suffix) :
    /^e[1-9]\d*$/.test(suffix) ? Number(suffix.slice(1)) - 1 : -1;
  if (edge < 0 || edge >= points.length) return null;
  const [dx,dy] = sub(points[(edge+1)%points.length], points[edge]);
  const scale = Math.sign(area2(points)) / Math.hypot(dx,dy);
  return {i, edge, normal: [dy*scale,-dx*scale,0]};
}

export function offsetFace(solid, face, delta, domain) {
  if (!Number.isFinite(delta)) throw new Error('Enter a finite distance.');
  if (face.cap) return validateSolid({...solid, [face.cap]: rounded(solid[face.cap] + delta * face.normal[2])}, domain);
  const pts = solid.profile.points, n = pts.length, i = face.edge, j = (i+1)%n;
  const direction = sub(pts[j],pts[i]);
  const moved = [pts[i][0]+delta*face.normal[0],pts[i][1]+delta*face.normal[1]];
  function intersection(at, toward) {
    const ray = sub(toward,at);
    const t = cross(sub(moved,at),direction) / cross(ray,direction);
    return at.map((v,k) => rounded(v + t*ray[k]));
  }
  const next = pts.slice();
  next[i] = intersection(pts[i],pts[(i+n-1)%n]);
  next[j] = intersection(pts[j],pts[(j+1)%n]);
  // Each edge must retain its direction, including the two shortened neighbours.
  for (let k=0; k<n; k++) {
    const h=(k+1)%n, before=sub(pts[h],pts[k]), after=sub(next[h],next[k]);
    if (before[0]*after[0]+before[1]*after[1] <= 0) invalid();
  }
  return validateSolid({...solid, profile:{...solid.profile,points:next}}, domain);
}
