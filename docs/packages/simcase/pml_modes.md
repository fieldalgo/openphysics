# PML, leaky and constant-radius modes

[한국어](../../locales/ko/pages/packages/simcase/pml_modes.md) · [Complex material modes](lossy_modes.md) · [Coordinate formulation](../galerkin/modal_coordinates.md)

`em.modes2d` supports scalar and full-vector complex-coordinate PML on a
rectangular domain, including constant-radius bends. PML truncates an open
exterior; its eigenvalues include artificial modes. Returned modes are
**candidates**, not certified physical resonances. A run says when its
[mesh is too coarse for the loss](#is-the-mesh-fine-enough-for-the-loss). Refine the mesh and vary
physical window, PML thickness and strength independently before interpreting
attenuation. A single run always reports `stability: "not_checked"`.

## Input and units

Add these settings to an existing `physics.em1` entry:

```json
{
  "target_effective_index": 2.85,
  "pml": {
    "pml_thickness": {"bottom": "0.5 um", "top": "0.5 um"},
    "pml_strength": 3.0,
    "pml_order": 2,
    "pml_minimum_physical_fraction": 0.1,
    "pml_search_mode_count": 16
  },
  "bend": {"bend_radius": "5 um", "axis": "y", "bend_origin": "0 um"}
}
```

Omit `bend` for a straight guide. Thickness, radius and origin are lengths with their unit.
`pml_strength` and the fraction are dimensionless; `pml_order` is the integer 2, 3 or 4.
Missing face thicknesses are zero. At least one is positive (a face written as `"0 um"` is
refused), and the strips must leave a nonempty physical window resolved by the mesh.
`pml_strength` (default 3), `pml_order` (default 2), the fraction (default 0.1, in (0, 1]) and
`bend.axis` (default `x`) are echoed in `defaults_applied` when omitted.
The declared geometry includes the PML; extend materials through it. PML
outer faces must be PEC; other faces retain PEC/PMC behavior. Refinement must
resolve material interfaces, PML and the transverse field, in both directions.
A face or physical-window boundary cutting elements is represented by centroid
coefficients/membership; include this error in refinement checks.

`target_effective_index` must be explicitly positive. Search near that value replaces the
closed-guide dielectric interval. `effective_index_threshold` remains descriptive for vector
input; it does not classify open candidates. Metal/absorbing materials retain
the complex material contract. The bend axis points outward; `bend_radius` is the
positive radius at `bend_origin`, and every point in the domain must have positive
radius. Propagation distance is reference arc length `z=R theta`.

## API and results

```python
from simcase import Document, run
result = run(Document.load("model.json"), verbose=False)
print(result.effective_index)            # complex, point x mode; Im > 0 is attenuation
print(result.propagation_loss())         # dB/m, signed total power attenuation
print(result.bend_loss())                # dB per 90 degrees; None for a straight guide
print(result.open_boundary)              # all searched candidates per point
result.save("results")
```

`solve_point` and `run` report in SI under exp(−iωt). The kernel-frame
`simcase.physics_em_modes2d.solve(..., n_target=2.85, pml=..., bend=...)` (micrometres,
exp(+iωt), the kernel's own names) is internal. The JSON summary records
`mode_result_schema="openphysics.modes2d/3"`, `effective_index` as `re`/`im` value objects with
`time_convention`, `propagation_loss` (dB/m), `open_boundary` and, for a bend, `bend_loss`
(dB per 90 degrees). NPZ retains complex arrays and `open_boundary_json` without pickles. No
releases are implied by a feature-branch implementation. PML results save none of the
`unnormalized_mode_power`/`confinement_factor`/`unnormalized_field_overlap`/`coupling_efficiency` arrays of
[closed-window results](overview.md#mode-post-processing): the transverse
coefficients are covariant integrals in the stretched coordinates, so the
lossless Poynting formula over the whole window is not the physical power and
a physical-window variant is not offered. A `results.mode_overlap` block is
validated but ignored for them.

A vector PML result without a bend saves `te_polarization_fraction` and `effective_area`
(`fields.npz` and `summary.json`), computed over its **physical window**. That window is the set of
triangles whose centroid (p0 + p1 + p2)/3 lies inside `physical_bounds`, bounds included,
evaluated on `node_coordinates` and `physical_bounds` in metres. It is the solver's own physical
mask. The formulas are the closed-window ones on the saved centroid field, which is the physical E
there. `mode_postprocessing` then holds those two keys and `integration_region:
"physical_window"`. For a strongly leaking mode the effective area depends on the window. A closed
result gains no key. Bend and scalar PML results gain none either. `results.group_index` is
accepted with `pml` (not with `bend`) and gives a complex n_g ([group index](group_index.md)).
Validation: [open-boundary mode identity](workspace.md#mode-identity-with-an-open-boundary), checks V9, V10, V12 and V13 of
`tests/simcase/test_open_boundary_mode_identity.py` and V11 of
`tests/simcase/test_open_boundary_group_index.py`.

Each `openphysics.pml-candidates/2` point records all searched candidates,
one-based candidate numbers, the complex `effective_index`, the original-pencil
`relative_residual`, positive physical/PML L2 fractions, selected numbers, reasons and
`physical_bounds` in metres. Without `pml_search_mode_count` the search uses
at least six candidates, otherwise twice the requested count; with it, exactly that many
(an integer from 1 to 64 and at least `mode_count`; in a sweep, at least the tracker's
`study.tracking.search_mode_count`, else `E-CONTRACT`). Either way it is limited by free
DOFs. A wider search finds physical modes that a narrow one misses near the target; the
key is never recorded in `defaults_applied`, so documents without it give the results they
gave before it existed. Eligible candidates have positive real index, residual <=1e-8 (`relative_residual_threshold`), physical
fraction >= `pml_minimum_physical_fraction` (default 0.1, in (0, 1]), and imaginary
index >= −b (a gain-like candidate is rejected as `negative_imaginary_index`; the
[gain bound](#the-gain-bound) b is below). The nearest eligible candidates to the target are
returned, ordered by descending real index at the seed point. Rejected and
unselected candidates remain in diagnostics. A nonfinite propagation root
stops the low-level solve; it is not silently discarded. The vector formulation's
static `beta^2 = 0` family is never searched: galerkin projects it out of the search
and keeps the roots nearer the target than that family, so the candidates of a search
are the roots inside the disk `|lambda - sigma| < |sigma|` (`lambda = -beta^2`,
`sigma = -(k0 n_target)^2`), at most `pml_search_mode_count`. A search with no such
root is refused like any search without an eligible candidate. Near a TM cutoff of the
PEC box (`k0^2` within a relative `1e-5` of an eigenvalue of the nodal block) the search
is not projected, as before, with galerkin's `StaticFamilyNearCutoffWarning`; there
roots of the family with `|beta^2| <= 1e-10 |sigma|` are not candidates
([waveguide formulation](../galerkin/waveguide_formulation.md#3-full-vector-mixed-nédélecnodal-formulation)).

### Further searches

One search near one target can miss a physical mode far from it: a strip over a substrate has a
mode near the cladding index (n ≈ 1.486 + 7.9e-3i) that a search of 32 near 2.46 does not find.
`pml.pml_additional_searches` lists 1 to 3 further searches beside the primary one
(`target_effective_index` with `pml_search_mode_count`):

```json
"pml": {"pml_thickness": {"bottom": "1 um", "top": "1 um"}, "pml_search_mode_count": 32,
        "pml_additional_searches": [{"target_effective_index": 1.95, "pml_search_mode_count": 16}]}
```

- Each entry gives both keys. Each target is finite, positive and differs, as written (exact
  decimals: `1.95` and `1.950` are the same target), from the primary target and from every other
  entry. Each count is an integer from 1 to 64 (the registry domain of `pml_search_mode_count`, as for
  the primary count), limited by the free DOFs like the primary count; it
  need not hold `mode_count`. Errors are `E-CONTRACT` or `E-DOMAIN` at the key's path.
- The key is read with the vector formulation and a single study (a bend is allowed). A sweep is
  refused (`E-CONTRACT`): "pml_additional_searches is not read with a study sweep in this release;
  give one target".
- The searches run in order on the same mesh and pencil, one factorization per target. The
  matrices are identical, but each search assembles them again (1 + k assemblies). Candidates are numbered in that order and each is judged
  eligible as above.
- A candidate b of a later search is a **duplicate** of an earlier candidate a (one of an earlier
  search that is itself no duplicate, eligible or not) when |n_b − n_a| ≤ 1e-9 max(1, |n_a|) and
  η_w(a, b) = |⟨a, b⟩| / (‖a‖ ‖b‖) ≥ 0.99, with the transverse edge coefficients and the edge mass
  matrix of the whole computational mesh. When several earlier candidates lie within the index
  tolerance, b is a duplicate when its projection on their span holds at least 0.99 of its squared
  norm. A duplicate keeps its record and is never selected: its reasons add `duplicate_candidate`
  to its own, with `duplicate_of`, `duplicate_effective_index_distance`,
  `duplicate_field_overlap` (the square root of the span fraction in the degenerate case) and, in
  that case only, `duplicate_span`.
- The `mode_count` eligible non-duplicate candidates with the **highest Re n_eff** are returned
  in descending Re (`selected_descending_real_index`; the others `outside_requested_count`), not
  the nearest to a target. None eligible raises `ModeSelectionError` with the merged diagnostics.
- The record is `openphysics.pml-candidates/3`: every /2 key, plus `searches` (`search`,
  `target_effective_index`, `search_mode_count`, `candidate_count`), `selection:
  "descending_real_index"`, `duplicate_rule` and each candidate's `search` (1-based). The
  summary's `selection` is `pml_heuristic_descending_real_index`; `mode_result_schema` and the
  field layout do not change, and `resolved_inputs` echoes the searches. Without the key nothing
  changes (schema /2, `selected_near_target`). A simcase older than the key refuses it by name
  (`E-KEY-UNKNOWN`).
- Limitation: with additional searches the ranking is by descending Re, so it relies on
  `pml_minimum_physical_fraction` to exclude PML-dominated candidates. With a low fraction such
  as 0.1, a lossy candidate can be ranked first (`examples/simcase/pml_leaky_slab.json` with a
  further search 2.0/8 returns 3.4396 + 0.0513i instead of 2.8521). Studio's documents use 0.5.
- Limitation: with additional searches, modes are ranked by descending Re. A request for fewer
  modes than lie above a wanted lower-Re mode (another polarization branch, for example) does not
  return it: ask for more modes, or use a single target near it. The leaky slab with PMC side walls
  and 1 mode returns the TE-polarized slab mode 2.833018 + 1.915e-5i, not the TM pole
  2.0555 + 6.82e-4i; the TM candidate (2.054060 + 6.724e-4i) is the 8th by Re and returned with
  `mode_count` 8.

With `run(doc, on_event=...)` each search is one progress step: the primary search is
`search` 1 and each further search the next, of `searches` = 1 + the number of entries, in the
order above (see the [simcase overview](overview.md#from-python)).

### The gain bound

A lossless guided mode has Im n_eff = 0. On a PML mesh its computed Im n_eff is noise of either
sign, and the noise grows with the part of the mode's field inside the PML. A candidate is
gain-like, and rejected as `negative_imaginary_index`, only when

    Im n_eff < −b,   b = max(1e-10, K f_pml) max(1, |Re n_eff|),   K = 1e-2,

with f_pml its recorded `pml_l2_fraction`. A lossless mode's noise is |Im n_eff| ≤ b; on the
gain side within b, it is eligible.

- **Measured** (Linux, 27 solves: the template, the strip over a substrate, the leaky slab, a
  700 × 300 nm core and P1's V5 template at 1.5 and 2 µm PML, at element length × 1, ½, ¼, and
  ten wider searches including PML strength 1.5 and 6, order 3 and the bent slab, vector and
  scalar). Ratio r = |Im n_eff| / (f_pml max(1, |Re n_eff|)):
  - lossless guided modes with Im < 0: r from 7.6e-6 to 2.57e-3 (the largest: the template's bound
    1.4924 mode at PML strength 1.5, Im −5.4e-5, about 19 dB/cm of noise);
  - gain-like candidates (PML modes of the bend, f_pml ≥ 0.956): r from 5.67e-2 to 0.68;
  - real leaky modes (Im > 0), for scale: r ≥ 8.6e-2 (the slab's 1.87e-5 at f_pml 7.6e-5).
- **K** is chosen from those 27 solves: 3.9 × above the largest lossless ratio and 5.7 × below
  the smallest gain-like one. It is empirical, not a proof: a gain-like candidate with r below K
  would be accepted, and a lossless mode with r above K rejected; neither was seen.
- **Record.** A candidate with −b ≤ Im n_eff < −1e-10 max(1, |Re n_eff|) is labelled
  `attenuation_status: "negative_within_pml_bound"`; `numerically_unresolved` and `resolved_sign`
  keep their meaning, and no key or schema name changed. Before the bound, the limit was
  −1e-10 max(1, |Re n|), 1e2 to 1e5 below the measured noise: on refined meshes the Studio
  template's TM-like mode (Re 1.7712, Im −2.4e-9 at × ½) was rejected, and at × 1 its bound
  1.4923 mode (Im −2.67e-7) was. Both are returned now. On P1's single-search template document,
  with 2 modes the × 1 selection is unchanged, with 4 or 8 it returns the 1.4923 mode as a third
  (`tests/simcase/test_pml_gain_bound.py`).
- **Noise size.** The noise of a returned lossless mode is |Im n_eff| ≤ b, in either sign: the
  template's 1.4923 mode at PML strength 3 carries Im −2.67e-7, about 0.094 dB/cm, and a positive
  Im of that size is reported as loss. A loss below b is not resolved. The sign of such a mode
  follows the mesh: another mesh of the same density gives that mode Im +1.09e-7, labelled
  `resolved_sign`. The × 1 check of the test therefore requires |Im n_eff| ≤ b under either label.

`abs(Im n)<=1e-10 max(1,|Re n|)` is labelled `numerically_unresolved`; its signed
value and attenuation are preserved, never clamped to zero. This threshold is
a numerical sign diagnostic, not an accuracy claim. Fewer eligible candidates
are reported explicitly; zero raises `ModeSelectionError` with `.diagnostics`.
The finite search does not guarantee completeness. The fraction threshold
alone cannot separate every PML mode from a physical pole.

## Is the mesh fine enough for the loss?

The loss is the small imaginary part of n_eff. A mesh that gives n_eff to a thousandth can miss the loss by a tenth. A run therefore
estimates what its mesh does to the propagation loss, or to the bend loss with `bend`, of every mode it returns, and warns with
`W-WAVELENGTH-MESH` (at `mesh.element_size`; `--strict` ends with 3) when that is more than 4 %. The message gives the size of the
error, the region that brings the largest part and an element size to try. `physics.<name>.accept` with the code and a reason
acknowledges it. A closed guide can get the same code for its [index](waveguide_tutorial.md#what-the-run-estimates) as well: one `accept` then
acknowledges both, so read both messages first. The estimate holds for absorbing guides too, without a PML, and for both formulations. The answers do not change.

**How.** The solved mode is tested with the functions that the next order of elements would add. What it leaves there, without complex
conjugation, gives the error of the complex β², and its imaginary part is the error of the loss. Two parts are added: the PML and
the bend inside a triangle, where the solve takes one coefficient, and the area between a circle and its polygon.

**Not seen.** The estimate speaks of the mesh only. A thin PML, or walls near the field, change the loss as well: two of the 21 bends that
started this work, with radii of 2.3 and 4.6 µm, were off by 4 and 7 % for that reason alone. Vary the PML and the window yourself.
Two modes whose indices differ by about 3e-3 or less, such as the two polarizations of a round core, mix differently on every mesh. Each
mode is estimated by itself, so the error can then be far larger than the message says, or go unsaid: a review found a round core told
4.9 % and off by 28 %. Ask for both modes and compare them on two meshes. Losses below 0.001 dB/cm (with `bend`, 0.001 dB per 90 degrees) are not judged, nor are sweeps with `electric-l2-subspace-v1`.
When the estimate itself fails, the run keeps its answer and warns with `W-CHECK-FAILED`.

| Judged on new random guides, the same document with all elements 2.5 to 4 times smaller as the reference | Judged | Off by over 5 %, of these not warned | Within 1 %, of these warned | Extra time, median |
|---|---|---|---|---|
| Vector, absorbing | 43 | 1, 0 | 25, 0 | 5 % |
| Vector, open and straight | 39 | 16, 0 | 9, 0 | 4 % |
| Vector, bent | 31 | 11, 0 | 5, 0 | 4 % |
| Scalar, absorbing | 43 | 2, 0 | 18, 0 | 7 % |
| Scalar, open and straight | 31 | 18, 0 | 7, 0 | 7 % |
| Scalar, bent | 31 | 7, 0 | 11, 0 | 8 % |
| Registered | ≥ 30 | not warned ≤ 5 % | warned ≤ 10 % | ≤ 10 % |

Of the 88 guides between 1 and 5 %, 12 were warned. For errors above 2 %, the middle of the estimates is 1.05 to 1.32 times the true error for each kind. After all elements
were made smaller by the factor in the message, once, all 67 warned guides were within 5 %. Only three absorbing guides were off by more than 5 %, so for those the
first column says little; the rule was chosen on 40 others, eight of them off, and missed none. Left out of the table: 28 guides whose reference was too large, ten bends refused for their window, two whose
loss was too small, and 16 scalar ones, where the two meshes returned modes more than 0.03 apart in n_eff. An independent review drew 227 more, most of them on
coarse meshes, with round and polygonal cores: 175 were off by more than 5 %, and four of these were not warned; all 48 absorbing ones were.

**Changed after the judgement.** The rule took any polygon with small turns for a circle. Since the review it counts the area of an arc only in a document that draws a
circle or an arc. The table and the review's 227 guides are of the rule before. The estimates of all 264 documents drawn for the table that ran stayed the same to the bit.
On 124 new documents of the reviewer, with polygons of 8 to 32 corners and circles, 88 were off by more than 5 % and one of them was missed (none before): a bent guide
with a core of 21 corners, estimated at 2.8 % and off by 8.8 %. No guide within 1 % was warned (one before). In a document with both a circle and a polygon the polygon still counts as round.

**The PML and the window, for comparison.** On the open guides of the same sample a PML 1.5 times as thick, with the box larger by as much, moved the loss by more than
5 % in 2 of the 145 where both runs returned the same mode: vector bends with radii of 3.6 and 5.4 µm, by 5 and 10 %, with layers of 0.27 and 0.29 µm. No warning
speaks of this.

## Fields, normalization and tracking

Scalar fields have unit peak over physical nodes. Vector fields have unit
maximum centroid |E| over physical elements. Both have relative amplitude,
not unit power. Physical membership is determined at element centroids.
Vector representation is `pml-vector-edge-nodal-v2`: transverse edge integrals
are computational covariant coefficients (physical Et in the unstretched
window), longitudinal nodal values are physical Ez after division by h, and
centroid electric components are divided by their Jacobian factors. Fields
inside PML are artificial. Scalar representation is `pml-scalar-nodal-v2`.
Both save the file layout `em-modes2d-p1-node-centroid-v2`, so `simcase.export`
writes them like any mode result: the VTU holds the whole computational mesh,
and its arrays cover the absorbing layer too, where they are artificial.
`physical_bounds` in `open_boundary` marks the physical window and is not copied
to VTU; clip to it in the viewer.

The positive L2 diagnostic uses the transverse computational edge mass and
nodal interpolation of physical Ez; on the physical window sx=sy=1. The PML
contribution is a diagnostic extension of this metric, not electromagnetic
energy. It is neither a biorthogonal product nor a mode orthogonality claim.
The physical subset of this same positive metric controls wavelength tracking.
Only wavelength may be swept, with fixed geometry/PML/bend. Scalar and vector
sweeps require at least three positive strictly monotone wavelengths; missing,
ambiguous or nearly degenerate matches stop the run. Resolved assignment
preserves each eigenfield, updates candidate selections and does not mix
nondegenerate eigenvectors. `electric-l2-subspace-v1` is unsupported for these
complex spectra. Complex group index is a spectral derivative, not energy
velocity. Refine wavelength spacing and candidate budget too.

## Signs, attenuation and limitations

The convention is `exp(-i omega t+i beta z)`, `beta=k0 n_eff`. Passive material
has Im epsilon>=0 and passive forward attenuation has Im n_eff>0. Power loss
is `40 pi Im(n_eff)/(ln(10) wavelength)` dB/m with the vacuum wavelength in metres. For bends,
`bend_loss = propagation_loss pi R/2` (dB per 90 degrees, R in metres) at the specified
reference radius. The kernel works under exp(+iωt); simcase conjugates every complex value
once at its boundary.
These are **total** absorption plus radiation losses. Subtracting unrelated
runs does not uniquely separate material, leakage and bending losses.

Studio exposes PML faces, strength/order/fraction, target and bend settings (lengths as
quantity strings).
Results show all candidate reasons and residuals; artificial PML fields are
grey. Scalar is exact for the invariant-axis TE slab polarization, an
approximation for general 2D high-contrast guides. Variable curvature, 3D open
modes, automatic PML convergence certification and non-Hermitian degenerate
subspace tracking are outside this contract. The [gain bound](#the-gain-bound) that separates
PML noise from gain is empirical. From SciPy 1.17, ARPACK's restart vector is seeded with a
fixed value, so results are reproducible on one build; with older SciPy, a search that reaches
the static cluster can differ from run to run.

Validation uses independent outgoing slab transfer roots, complex-order
cylindrical J/Y/Hankel matching, three meshes, independent PML/window variation,
bound lossless and large-radius limits, and separate scikit-fem assembly with
dense QZ. `tests/galerkin/test_pml_modes.py`,
`tests/galerkin/test_crosscheck_skfem_pml_modes.py` and
`tests/simcase/test_pml_contract.py` contain the relevant checks; no existing
lossless numerical gate or golden is changed.

Runnable examples: [substrate-leaky slab](../../../examples/simcase/pml_leaky_slab.json), [constant-radius slab](../../../examples/simcase/pml_bent_slab.json).
