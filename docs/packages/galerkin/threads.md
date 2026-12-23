# Worker threads

**English** | [한국어](../../locales/ko/pages/packages/galerkin/threads.md)

`OPENPHYSICS_GALERKIN_THREADS` sets how many worker threads galerkin may use: an integer from 1 to 64,
or `auto` for the CPUs the process may use. Unset means 1, which is the default. An invalid value raises
`ValueError`. Where a thread cannot start (WebAssembly builds such as Pyodide, or a refused thread), the
work runs serially. Every result is bit-for-bit the same at any thread count.

```bash
OPENPHYSICS_GALERKIN_THREADS=4 python my_heat_model.py
```

The BLAS library under NumPy and SciPy has threads of its own, set by other variables:
[BLAS threads](../../guide/execution-paths.md#blas-threads).

## What runs on threads

- **3D P1 assembly on large meshes.** Above 131,072 tetrahedra, the 3D heat stiffness and mass matrices and
  the 3D elasticity stiffness are assembled into CSR a chunk of tetrahedra at a time. Each chunk's element
  matrices, entry positions and edge keys are computed on worker threads, at most one chunk per thread ahead.
  The additions into the matrix and the merges of edge keys stay in chunk order on the calling thread, so
  every entry is summed in the same order as with one thread. With T threads a chunk holds 65,536 / T
  tetrahedra, so the chunks in flight take about the memory of one chunk with one thread. The chunk size
  does not change the order of the additions.
- **The conjugate-gradient iterations of the 3D heat and elasticity solves.** Above 10,000 free unknowns
  these solves use `galerkin._spd_solve`. In its iterations the CSR matrix-vector product is split into one
  contiguous block of rows per thread. The blocks share the matrix's arrays (no copy), and each row's sum is
  the one SciPy's serial product computes.
- **The matrix of [exterior 3D acoustics](acoustics3d_boundary.md).** Its blocks are computed on worker threads and added
  in block order on the calling thread. [A solid vibrating in an unbounded fluid](vibroacoustics3d_exterior.md) uses the
  same matrix.
- **The corner solves of [panel electrostatics](panel_electrostatics.md#worker-threads)** (since before this
  page).

Not threaded:
- the COO assembly route at or below 131,072 tetrahedra;
- 2D assembly;
- PyAMG's own smoothers and products (`preconditioner="amg"`);
- the direct SuperLU solves;
- every other solver.

NumPy's 3×3 `inv` and `det` hold the global interpreter lock, which limits how much the element matrices
gain.

## Measured

The cases and gates were registered before the code. The machine is a Linux x86_64 container with 4 vCPUs,
Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1 and one BLAS thread. Each time is the median of three fresh
processes, on `box_mesh(1, 1, 1, n, n, n)` (6 n³ tetrahedra).

| Case | 1 thread | 2 threads | 4 threads | Speedup at 4 |
|---|---|---|---|---|
| heat stiffness assembly, n = 80 (3,072,000 tetrahedra) | 7.79 s | 6.02 s | 5.15 s | 1.51 |
| `solve_steady_heat_3d`, n = 80, default preconditioner | 44.2 s | 37.8 s | 29.7 s | 1.49 |
| `solve_elasticity_3d`, n = 40 (201,720 free unknowns), default | 42.0 s | 25.8 s | 15.3 s | 2.75 |
| one CG matrix-vector product, n = 40 elasticity | 12.7 ms | 6.7 ms | 3.4 ms | 3.7 |

**Weak scaling of the assembly**, with the tetrahedra growing with the threads:
- 2 threads on n = 63 (2.0 times the tetrahedra of n = 50) take 2.80 s;
- 4 threads on n = 80 (4.1 times) take 5.15 s;
- 1 thread on n = 50 takes 1.67 s.

The efficiencies are 0.60 and 0.33.

**Peak memory at 4 threads against 1:**
- heat n = 80: 1.19 GiB against 1.11 GiB;
- elasticity n = 40: 0.75 GiB against 0.79 GiB.

The registered first run, with 65,536-tetrahedron chunks at every thread count, gave an assembly speedup of
1.37: **registered, not met**, against a gate of 1.4. The element matrices gained little there, because
NumPy's 3×3 `inv` and `det` hold the global interpreter lock. Its elasticity peak at 4 threads was 1.6 GiB. Dividing
the chunk among the threads afterwards (post hoc) gave the numbers above, at the same results bit for bit.

## Limits

- Measured on 4 cores. More cores, macOS and Windows are not measured here.
- Free-threaded CPython builds are not tested.
- The solves that are not listed above do not use threads.
