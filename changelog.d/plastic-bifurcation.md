# Added

## English

- `galerkin`, `simcase`: **a finite-strain plastic path past a load at which the body can turn aside is told.** A straight column pressed into yielding stays straight in the solve, although a real one can bend from its tangent-modulus load on. `solve_finite_strain_j2_plasticity_3d` now gives `PlasticBifurcationWarning`, and `mechanics.finite_strain_plasticity3d` gives `W-PLASTIC-BIFURCATION`, for one more factorization at the end; results do not change. Only the last load factor is judged. [What it means](docs/packages/galerkin/finite_strain_plasticity3d.md#a-path-past-a-bifurcation).

## 한국어

- `galerkin`, `simcase`: **물체가 벗어날 수 있는 하중을 지난 대변형 소성 경로를 알립니다.** 항복하도록 누른 곧은 기둥은 풀이에서 곧은 채로 남지만, 실제 기둥은 접선계수 하중부터 휠 수 있습니다. 이제 `solve_finite_strain_j2_plasticity_3d`는 `PlasticBifurcationWarning`을, `mechanics.finite_strain_plasticity3d`는 `W-PLASTIC-BIFURCATION`을 냅니다. 마지막에 분해를 한 번 더 하며, 결과는 바뀌지 않습니다. 마지막 하중 계수만 봅니다. [뜻](packages/galerkin/finite_strain_plasticity3d.md#갈림점을-지난-경로).
