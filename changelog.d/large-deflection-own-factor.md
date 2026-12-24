# Changed

## English

- `galerkin`, `simcase`: **the large-deflection check of a `mechanics.elasticity3d` document no longer factors the system a second time.** It doubled the time of a slender body that bends: 7.9 s for a 10:1 bar of 66,990 unknowns, now 0.8 s, with the same result and the same warning. `solve_elasticity_3d(..., estimate_large_deflection=True)` does the same for any caller and returns `result.large_deflection`. Bodies solved by iteration still take a second iteration. [Details](docs/packages/galerkin/large_deflection.md#inside-the-solve).

## 한국어

- `galerkin`, `simcase`: **`mechanics.elasticity3d` 문서의 큰 처짐 확인이 같은 문제를 다시 분해하지 않습니다.** 휘는 가는 물체에서 시간이 두 배가 되었습니다. 미지수 66,990개인 10:1 막대에서 7.9초이던 것이 0.8초이며, 결과와 경고는 같습니다. `solve_elasticity_3d(..., estimate_large_deflection=True)`로 누구나 쓸 수 있고 `result.large_deflection`으로 돌려받습니다. 반복으로 푸는 물체는 전처럼 한 번 더 반복합니다. [자세히](packages/galerkin/large_deflection.md#풀이-안에서-추정하기).
