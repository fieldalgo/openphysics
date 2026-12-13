# Changed

## English

- `meshine`: **`generate` now defaults to `candidate_order="stable"`, so a mesh no longer depends on the CPU's SIMD level.** The former default `"legacy"` ordered refinement candidates of equal circumradius with NumPy's quicksort, whose order of equal values follows the SIMD level NumPy sorts with (AVX-512, AVX2 only, neither); the same input could mesh differently on two machines, or on one machine with `NPY_DISABLE_CPU_FEATURES`. Stable ordering keeps equal radii in input order. Default meshes with tied candidates change (simcase region meshes, `galerkin.interop`, the examples); pass `candidate_order="legacy"` to reproduce an earlier default mesh on a CPU with the same SIMD level. Over the package's tests, the meshes of all 812 tests that call `generate` were bit for bit the same at the three SIMD levels, and meshing took 2 % longer in total. Identical meshes across Qhull builds, operating systems or native and WebAssembly are not promised; `"canonical"` stays opt-in. [Mesh generation](docs/packages/meshine/overview.md).

## 한국어

- `meshine`: **`generate`의 기본값이 `candidate_order="stable"`이 되어, 메시가 더는 CPU의 SIMD 수준에 따라 달라지지 않습니다.** 이전 기본값 `"legacy"`는 외접 반지름이 같은 세분 후보를 NumPy quicksort로 정렬했고, 같은 값의 순서가 NumPy가 정렬에 쓰는 SIMD 수준(AVX-512, AVX2만, 둘 다 없음)을 따랐습니다. 그래서 같은 입력이 두 기계에서, 또는 한 기계에서 `NPY_DISABLE_CPU_FEATURES`에 따라 다르게 메시될 수 있었습니다. stable은 같은 반지름을 입력 순서대로 둡니다. 동률 후보가 있는 기본 메시(simcase 영역 메시, `galerkin.interop`, 예제)는 바뀝니다. 예전 기본 메시를 같은 SIMD 수준의 CPU에서 다시 만들려면 `candidate_order="legacy"`를 넘기십시오. 패키지 시험에서 `generate`를 부르는 시험 812개의 메시가 세 SIMD 수준에서 모두 비트 단위로 같았고, 메시 생성 시간은 합계 2 % 늘었습니다. Qhull 빌드·운영체제·네이티브와 WebAssembly 사이의 동일 메시는 약속하지 않습니다. `"canonical"`은 그대로 선택 사항입니다. [메시 생성](packages/meshine/overview.md).
