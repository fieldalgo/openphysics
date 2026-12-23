# Static wedge harmonic half-space assembly

`assemble_harmonic_corner_half_space` in `galerkin.laplace_corner_harmonic_assembly`
returns `HarmonicCornerHalfSpaceMatrix`. It assembles the logarithmic Green
function above the infinite grounded line y=0 for convex disjoint polygons
strictly inside the supplied SI rectangle. Width and height admit and normalize
geometry; this kernel has no upper or side boundary. It does not solve charges.

Each physical panel uses rho_p=p/h*u^(p−1) and
sqrt(3)*(rho_2p−rho_p), with integrated masses1 and0. These are static spatial
wedge modes. Indices2*i and2*i+1 identify those modes. The unchanged geometry
preparation merges four cubic intervals at each edge end. Subdivisions are
even16–512; total physical panels must be at most512, before dense allocation.
There are at most1024 density unknowns. No resource failure selects a fallback.

Exact self, explicitly admitted far/shared-origin/separated and partitioned
unit-source primitives retain their physical measure and budgets. Both pair
orientations are assembled. Fine/coarse difference and raw reciprocity must
be at most1e-10 relative to matrix magnitude before any caller's symmetry
averaging. Coarse/fine matrices and geometry arrays are detached and immutable.
An unresolved interaction reports its panel indices and stops assembly.

Checks preserve the constant-mode subspace, positive energy, reflection,
translation, orientation, conductor permutation and exact common scale.
Circular conductor comparisons use C/epsilon=2*pi/acosh(h/a), signal squared
unit-current integral h/(2*pi*a*sqrt(h²−a²)) and infinite-ground integral
1/(2*pi*sqrt(h²−a²)). The ground value is evaluated separately by a converged
Fourier integral. Circumscribed polygons approach the circular limit; a finite
polygon is not the exact circle. These checks do not establish a finite
upper-boundary solver, fixed-guard accuracy, physical measurement agreement,
an arbitrary dielectric-interface corner model or other-platform support.

## Reuse of identical assemblies

An assembly is a pure function of the panel geometry, and its panel-pair loop
is the cost of every solver built on it (140–180 s for 312 panels, measured on
one core). The process therefore keeps the most recent assemblies: when the same
geometry is assembled again, by this function, by the compact assembler or by a
field solver that calls them, the kept matrices are copied instead of recomputed
(3 ms for 312 panels). Results are bit-identical with reuse on, on a
reused call and with reuse off.

- **Key.** The dtype, shape and exact bytes of the five geometry arrays the loop
  reads (`normalized_anchors`, `normalized_local_starts`,
  `normalized_directions`, `endpoint_ids`, `exponents`) and the identity of the
  block functions it calls. A coordinate one unit in the last place away, or a
  signed zero, is another geometry and is assembled afresh. Nothing else enters
  the loop: no other geometry field, module setting or environment variable.
- **What is kept.** Only an assembly whose pair loop returned; an unresolved
  pair keeps nothing. The finite-value, refinement and reciprocity gates above
  run on every call, reused or not, and every caller receives arrays of its own.
- **Memory.** One entry holds the coarse and the fine matrix and its key:
  2·(2n)²·8 + 72n bytes for n panels, that is 0.1 MB for 40 panels, 6.3 MB for
  312 and 16.8 MB at the 512-panel limit. The process keeps at most
  `HARMONIC_ASSEMBLY_CACHE_ENTRIES` (4) entries and
  `HARMONIC_ASSEMBLY_CACHE_BYTES` (67 256 320 bytes, four 512-panel entries),
  dropping the least recently used first, so at most 67.3 MB stay allocated
  from the first assembly until the process ends or the cache is cleared. An
  entry larger than the byte limit is not kept.
- **Panel pairs.** While reuse is on, the integrated blocks of single panel pairs
  are kept as well. A geometry that repeats pairs, with its conductors in another
  order or as mirror images in the coordinate axes, does not integrate them again.
  They are at most 2**16 blocks, 58 MB, beside the matrices above. They are not
  in `nbytes`; after an assembly they stay only if they are below the byte limit
  on their own. Turning reuse off or clearing the cache releases them.
  With reuse off, repeated pairs are still integrated once within one assembly, and
  nothing stays for the next.
- **Control.** In `galerkin.laplace_corner_harmonic_assembly`:

  ```python
  set_harmonic_assembly_cache_limits(entries=0)             # off: nothing stays, every call assembles
  set_harmonic_assembly_cache_limits(max_bytes=16 * 2**20)  # keep at most 16 MiB
  clear_harmonic_assembly_cache()                           # release the entries, keep the limits
  harmonic_assembly_cache_info()                            # entries, nbytes, both limits, hits, misses
  ```

  A limit of zero turns reuse off and releases what was kept; lowering a limit
  drops entries at once.
- **Limits.** The key names the functions the loop calls directly. After
  replacing a function below them at run time, call
  `clear_harmonic_assembly_cache()`. Threads may assemble concurrently; two
  threads that first meet the same geometry at the same time both assemble it.

See [primitive interaction contracts](laplace_corner_harmonic_interactions.md)
and [self/Gram contracts](laplace_corner_harmonic.md).

[한국어](../../locales/ko/pages/packages/galerkin/laplace_corner_harmonic_assembly.md)
