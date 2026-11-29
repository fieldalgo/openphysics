// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The displayed field is constant on each triangle, sampled at its centroid.
// At shared edges, prefer the last drawn triangle, matching canvas paint order.
export function triangleAt(field,x,y){
 if(!Number.isFinite(x)||!Number.isFinite(y))throw new Error('Probe coordinates must be finite.');
 for(let i=field.triangles.length-1;i>=0;i--){
  const [a,b,c]=field.triangles[i].map(n=>field.nodes[n]);
  const det=(b[1]-c[1])*(a[0]-c[0])+(c[0]-b[0])*(a[1]-c[1]);
  if(!Number.isFinite(det)||det===0)continue;
  const u=((b[1]-c[1])*(x-c[0])+(c[0]-b[0])*(y-c[1]))/det;
  const v=((c[1]-a[1])*(x-c[0])+(a[0]-c[0])*(y-c[1]))/det,w=1-u-v;
  if([u,v,w].every(n=>Number.isFinite(n)&&n>=-1e-12&&n<=1+1e-12))return {index:i,centroid:[(a[0]+b[0]+c[0])/3,(a[1]+b[1]+c[1])/3]};
 }
 return null;
}
export function probeField(field,values,x,y){
 if(!Array.isArray(values)||values.length!==field.triangles.length)throw new Error('Probe values must match triangles.');
 const triangle=triangleAt(field,x,y);if(!triangle)return null;
 const value=values[triangle.index];if(!Number.isFinite(value))throw new Error('Invalid probe sample.');
 return {...triangle,value,x,y};
}
// A coordinate typed in nm, as the µm the field view stores, or null when it is not a finite
// number. The decimal exponent is shifted, not divided, so "150" is exactly 0.15 and an input
// written with its own exponent ("1.5e2") keeps it: appending "e-3" to the text made it NaN.
export function nmInputMicrometres(text){
 const value=String(text).trim();if(!/^[+-]?(\d+\.?\d*|\.\d+)(e[+-]?\d+)?$/i.test(value))return null;
 const [digits,power='0']=value.split(/e/i);const um=Number(`${digits}e${Number(power)-3}`);
 return Number.isFinite(um)?um:null;
}
