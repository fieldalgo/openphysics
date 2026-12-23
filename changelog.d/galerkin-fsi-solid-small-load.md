# Fixed

## English

- `galerkin`: **the 2D St. Venant–Kirchhoff dynamics no longer ignore a small load.** A time step whose residual at the start guess was already below the rounding floor (about 1e3 eps (λ + 2μ) ∫|∇N|, some 0.05 Pa for steel) was accepted without a Newton update, so a light load left the solid exactly at rest. A steel strip 100 × 0.1 mm under 0.03 Pa did not move with Newmark's rule or ρ∞ = 1. The floor now applies only after one update. This affects `solve_st_venant_kirchhoff_dynamic_2d` and the solid of `solve_transient_fsi_2d`. [2D FSI](docs/packages/galerkin/fsi.md#solid-dynamics).

## 한국어

- `galerkin`: **2D St. Venant–Kirchhoff 동역학이 작은 하중을 더는 무시하지 않습니다.** 시작 추정에서 잔차가 이미 반올림 바닥값(약 1e3 eps (λ + 2μ) ∫|∇N|, 강철에서 약 0.05 Pa)보다 작은 시간 걸음은 Newton 갱신 없이 받아들여졌습니다. 그래서 가벼운 하중에서는 고체가 정확히 정지한 채로 남았습니다. 0.03 Pa를 받는 100 × 0.1 mm 강철 띠가 Newmark 규칙이나 ρ∞ = 1에서 움직이지 않았습니다. 이제 바닥값은 갱신을 한 번 한 뒤에만 적용됩니다. 이 수정은 `solve_st_venant_kirchhoff_dynamic_2d`와 `solve_transient_fsi_2d`의 고체에 해당합니다. [2D FSI](packages/galerkin/fsi.md#고체-동역학).
