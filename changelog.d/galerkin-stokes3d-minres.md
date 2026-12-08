# Added

## English

- `galerkin`: **MINRES for 3D Stokes.** `solve_stokes_3d(..., solver="minres", relative_tolerance=1e-10)` solves the Taylor–Hood saddle-point system by block-preconditioned MINRES (an incomplete `L D L^T` of the scalar P2 stiffness per velocity component and the lumped pressure mass), up to 3,000,000 unknowns; the direct solve stays the default. The result is accepted on the true residual, with restarts up to 5,000 iterations. The restart rule was set after the first result (the single-call method left the extruded case at 7.9e-9 > 1e-9) and was judged on five new cases, which agree with the direct solve to 4.9e-9 (1-norm) and 7.6e-8 (pressure). Scaling the pressure block by 100 raised the iteration count only 1.59 times (registered ≥ 2, not met). SLOW-PENDING [3D Stokes flow](docs/packages/galerkin/stokes3d.md).

## 한국어

- `galerkin`: **3D Stokes용 MINRES.** `solve_stokes_3d(..., solver="minres", relative_tolerance=1e-10)`는 Taylor–Hood 안장점 계를 블록 전처리 MINRES(속도 성분별 스칼라 P2 강성의 불완전 `L D L^T`와 집중 압력 질량)로 풀며, 미지수 3,000,000개까지 받습니다. 기본값은 여전히 직접 풀이입니다. 결과는 진짜 잔차로 수용하고, 총 5,000회까지 재시작합니다. 재시작 규칙은 첫 결과 뒤에 정했고(한 번 호출 방법은 압출 사례에서 7.9e-9 > 1e-9), 새 사례 다섯 개로 판정했습니다. 직접 풀이와 4.9e-9(1-노름), 7.6e-8(압력)까지 맞습니다. 압력 블록을 100배 해도 반복은 1.59배만 늘었습니다(등록 기준 2배 이상, 미충족). SLOW-PENDING [3D Stokes 유동](packages/galerkin/stokes3d.md).
