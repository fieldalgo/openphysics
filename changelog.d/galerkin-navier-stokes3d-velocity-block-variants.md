# Changed

## English

- `galerkin`: **internal only:** two stronger velocity-block preconditioners for `solve_navier_stokes_3d(..., solver="gmres")` were registered, tried and kept as internal test hooks. One is an inner GMRES with flexible GMRES outside; the other is a P2 → P1 two-level cycle. Neither met the registered mesh-independence gate: from n = 4 to 8 the iteration counts grew 2.90× (inner) and 1.304× (two-level) against 1.3. So `solver="gmres"` keeps the single V-cycle, with results unchanged bit for bit. The two-level cycle cut the n = 16 solve to 2.7 min and 2.2 GiB, and at n = 8 it showed the least-squares commutator ahead of the pressure-mass approximation at Re 400 (46 against 146 iterations). [Contract and validation](docs/packages/galerkin/navier_stokes3d.md#velocity-block-variants-tried-after-the-single-v-cycle).

## 한국어

- `galerkin`: **내부 정리만:** `solve_navier_stokes_3d(..., solver="gmres")`용으로 더 강한 속도 블록 전처리 두 가지를 등록하고 시도했으며, 내부 시험 훅으로 남겼습니다. 하나는 바깥이 flexible GMRES인 내부 GMRES이고, 다른 하나는 P2 → P1 두 수준 cycle입니다. 둘 다 등록한 메시 독립성 문턱을 넘지 못했습니다. n = 4에서 8로 갈 때 반복 수가 2.90배(내부), 1.304배(두 수준) 늘었고 문턱은 1.3이었습니다. 따라서 `solver="gmres"`는 단일 V-cycle을 그대로 쓰며 결과는 비트 단위로 같습니다. 두 수준 cycle로는 n = 16 풀이가 2.7분, 2.2 GiB로 줄었습니다. 또 n = 8, Re 400에서 least-squares commutator가 압력 질량 근사보다 앞섰습니다(46 대 146회). [계약과 검증](packages/galerkin/navier_stokes3d.md#단일-v-cycle-다음에-시도한-속도-블록).
