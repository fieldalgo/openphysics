# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Normalized corner-density Green matrices above one grounded line.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).
"""
from dataclasses import dataclass
from .laplace_corner_geometry import (
    CornerPanelGeometry,
    prepare_two_ground_corner_panels,
    immutable as _immutable)

import math
import numpy as np
from numpy.polynomial.legendre import leggauss
from galerkin import _laplace_panels as kernel
from galerkin.core import threads as _parallel
from galerkin.laplace_corner import (power_panel_self_log,power_panel_shared_vertex_log,
    power_panel_separated_log,power_panel_constant_log)

# Rows of a half-space matrix formed together: few, so that the work arrays stay in the processor's cache.
ROWS=8

def _offsets(g,ii,jj,image=False):
    ii,jj=np.atleast_1d(ii),np.atleast_1d(jj);ii,jj=np.broadcast_arrays(ii,jj)
    sign=np.array([1.,-1.]) if image else np.ones(2)
    # Correctly rounded per component; the operands go to fsum as Python floats.
    terms=zip((sign*g['anchor'][jj]).tolist(),(-g['anchor'][ii]).tolist(),(sign*g['local'][jj]).tolist(),(-g['local'][ii]).tolist())
    values=np.array([[math.fsum((x[k],y[k],z[k],w[k])) for k in range(2)] for x,y,z,w in terms])
    if not image:
        ai,bi=g['starts'][ii],g['ends'][ii];aj,bj=g['starts'][jj],g['ends'][jj]
        values[ai==aj]=0.
        mask=bi==aj;values[mask]=g['direction'][ii[mask]]
        mask=ai==bj;values[mask]=-g['direction'][jj[mask]]
        mask=bi==bj;values[mask]=g['direction'][ii[mask]]-g['direction'][jj[mask]]
    return values

def _relative_displacements(g,sl):
    # Neumaier compensation keeps the four binary coordinate components.
    # No platform-specific extended floating-point type is required.
    anchor,local=g['anchor'],g['local']
    total=np.zeros((len(anchor[sl]),len(anchor),2));correction=np.zeros_like(total)
    for value in (anchor[None],-anchor[sl,None],local[None],-local[sl,None]):
        updated=total+value
        correction+=np.where(abs(total)>=abs(value),(total-updated)+value,(value-updated)+total)
        total=updated
    return total+correction

def _constant_halves(a,g,orders,near_pairs=True):
    """Constant-panel half-space matrices for several Gauss orders in one pass.

    The orders share the compensated relative displacements and the near-pair mask. The Gauss
    points come in mirrored pairs of equal weight, so the four points (u, t), (1-u, t), (u, 1-t),
    (1-u, 1-t) take one logarithm: log1p(x) + log1p(y) = log1p(x + y + x y), whose argument
    adds positive terms only and so keeps the relative precision of a small one.
    With ``near_pairs=False`` the near entries keep the far-field formula's placeholder
    (distance 1); only callers that overwrite every near entry may ask for that.
    """
    v=g['direction'];length=np.linalg.norm(v,axis=1);mid=a+.5*v;image_mid=mid*[1.,-1.]
    limit=8*np.maximum(length[:,None],length[None])
    near=(np.linalg.norm(mid[:,None]-mid[None],axis=-1)<=limit)|(np.linalg.norm(mid[:,None]-image_mid[None],axis=-1)<=limit)
    values=[np.zeros((len(a),len(a))) for _ in orders];rules=[leggauss(order) for order in orders]
    # Form compensated relative displacements before quadrature motion.
    # Binary input coordinates are retained without snapping.
    def rows(first):
        # One fixed block of ROWS rows for every order; blocks are independent (worker threads).
        last=min(first+ROWS,len(a));sl=slice(first,last)
        relative=_relative_displacements(g,sl);mask=near[sl]
        dx,dy,term,joined=(np.empty((last-first,len(a))) for _ in range(4))
        blocks=[]
        for nodes,weights in rules:
            block=np.zeros((last-first,len(a)));points=(nodes+1)/2
            # (relative + t*v_source) - u*v_target, as the expression it replaces.
            moved_x=[relative[:,:,0]+t*v[None,:,0] for t in points]
            moved_y=[relative[:,:,1]+t*v[None,:,1] for t in points]
            source_y=[a[:,1]+t*v[:,1] for t in points]
            targets=[(4*(a[sl,1]+u*v[sl,1])[:,None],u*v[sl,None,0],u*v[sl,None,1]) for u in points]
            count=len(points)
            for i in range((count+1)//2):
                for k in range((count+1)//2):
                    joined.fill(0.)
                    for m in {i,count-1-i}:
                        scaled,ux,uy=targets[m]
                        for n in {k,count-1-k}:
                            np.subtract(moved_x[n],ux,out=dx);np.subtract(moved_y[n],uy,out=dy)
                            np.multiply(dx,dx,out=dx);np.multiply(dy,dy,out=dy);np.add(dx,dy,out=dx)
                            dx[mask]=1.
                            np.multiply(scaled,source_y[n][None,:],out=term);np.divide(term,dx,out=term)
                            np.multiply(joined,term,out=dx);joined+=term;joined+=dx
                    np.log1p(joined,out=joined);joined*=weights[i]*weights[k]/8;block+=joined
            blocks.append(block)
        return sl,blocks
    for sl,blocks in _parallel.ordered_map(rows,range(0,len(a),ROWS)):
        for value,block in zip(values,blocks):
            value[sl]=block
    if near_pairs:
        i,j=np.nonzero(near);origin=np.zeros((len(i),2));real=_offsets(g,i,j);image=_offsets(g,i,j,True)
        for value,order in zip(values,orders):
            value[i,j]=kernel.mean_log_pairs(origin,v[i],image,image+v[j]*[1.,-1.],order=order)-kernel.mean_log_pairs(origin,v[i],real,real+v[j],order=order)
    return values

def _constant_half(a,g,order):
    return _constant_halves(a,g,(order,))[0]

def _weighted_pair(g,i,j,p,q,image=False):
    a=g['direction'][i];b=g['direction'][j].copy();o=_offsets(g,i,j,image)[0]
    if image:b*=np.array([1.,-1.])
    if q==1:
        if not image and g['ends'][j] in (g['starts'][i],g['ends'][i]):
            b=-b;o=np.zeros(2) if g['ends'][j]==g['starts'][i] else a.copy()
        result=power_panel_constant_log(a,b,o,p)
    elif not image and i==j:
        x=power_panel_self_log(math.hypot(*a),p);return x,x
    elif not image and g['starts'][i]==g['starts'][j]:result=power_panel_shared_vertex_log(a,b,p,q)
    else:result=power_panel_separated_log(a,b,o,p,q)
    return result.coarse_mean_log_distance,result.mean_log_distance

def _half(a,b,p,g):
    coarse,fine=_constant_halves(a,g,(6,8))
    selected=set(map(int,np.flatnonzero(p<1)))
    for i in sorted(selected):
        for j in range(len(a)):
            try:real=_weighted_pair(g,i,j,p[i],p[j]);image=_weighted_pair(g,i,j,p[i],p[j],True)
            except ValueError as exc:raise ValueError(f'parametric pair {i}/{j}: {exc}') from exc
            coarse[i,j]=image[0]-real[0];fine[i,j]=image[1]-real[1]
            if j not in selected:coarse[j,i]=coarse[i,j];fine[j,i]=fine[i,j]
    return coarse,fine


@dataclass(frozen=True)
class CornerHalfSpaceMatrix:
    """Raw source/target averaged, dimensionless half-space Green matrices.

    The rectangle bounds admit and normalize the geometry; this primitive
    contains the y=0 image only, not upper-plane or side-wall corrections.
    Raw reciprocity is checked before any caller's symmetry averaging.
    """
    geometry: CornerPanelGeometry
    coarse_matrix: np.ndarray
    matrix: np.ndarray
    quadrature_error: float
    reciprocity_error: float

    def __post_init__(self):
        for name in ('coarse_matrix','matrix'):
            object.__setattr__(self,name,_immutable(getattr(self,name)))


def assemble_corner_half_space(polygons, *, width, height, panels_per_edge=32):
    """Assemble normalized power/constant panels above a grounded line.

    Reuse the explicit convex two-ground geometry admission and its 8192
    panel budget. The upper plane and side walls are not in this matrix.
    Integrate each source and target density, using local compensated
    relative coordinates for constant far pairs. Fixed 6/8 Gauss rules and
    the power primitives' independent refinement rules produce coarse/fine
    matrices. Both normalized refinement and raw reciprocity must be at
    most 1e-10; otherwise raise ValueError, without a numerical fallback.
    These checks are not panel, outer-domain or field accuracy estimates.
    """
    geometry=prepare_two_ground_corner_panels(polygons,width=width,height=height,
        panels_per_edge=panels_per_edge)
    a,b=geometry.normalized_starts,geometry.normalized_ends
    g={'anchor': geometry.normalized_anchors,'local': geometry.normalized_local_starts,
        'direction': geometry.normalized_directions,'starts': geometry.endpoint_ids[:,0],
        'ends': geometry.endpoint_ids[:,1]}
    coarse,fine=_half(a,b,geometry.exponents,g)
    if not np.isfinite(coarse).all() or not np.isfinite(fine).all():
        raise ValueError('corner half-space matrix must be finite')
    scale=float(np.max(abs(fine)))
    if not scale>0:raise ValueError('corner half-space matrix scale must be positive')
    error=float(np.max(abs(fine-coarse))/scale)
    reciprocity=max(float(np.max(abs(m-m.T))/np.max(abs(m))) for m in (coarse,fine))
    if max(error,reciprocity)>1e-10:
        raise ValueError('corner half-space quadrature or reciprocity failed')
    return CornerHalfSpaceMatrix(geometry,coarse,fine,error,reciprocity)


__all__=['CornerHalfSpaceMatrix','assemble_corner_half_space']


# Public names of helpers shared with other galerkin panel modules (tests/galerkin/test_layers.py).
constant_half = _constant_half
constant_halves = _constant_halves
offsets = _offsets
weighted_pair = _weighted_pair
