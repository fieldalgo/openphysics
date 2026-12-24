# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The parts of ``galerkin.richards`` that ``galerkin.richards_solute`` reuses, set by ``richards`` when it is imported.

solve (the transient solve with a recorder of its accepted steps), common (the discrete problem from the boundary
keywords), flux_mean (the step mean of a flux), mapping and tags (keyword checks), required_positionals, theta (the
water content of a soil at h) and GAUSS_TIME (3-point Gauss-Legendre on [0, 1]). Nothing here is public API.
"""
solve = common = flux_mean = mapping = tags = required_positionals = theta = None
GAUSS_TIME = ()
