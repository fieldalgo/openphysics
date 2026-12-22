# Added

## English

- `galerkin`: **generalized-α for the 2D St. Venant–Kirchhoff solid.** `solve_st_venant_kirchhoff_dynamic_2d` and `solve_transient_fsi_2d` take `spectral_radius`: None (the default) keeps Newmark's average acceleration bit for bit, and ρ∞ ∈ [0, 1] selects generalized-α (Chung and Hulbert 1993). It is second order at every ρ∞ (measured orders 1.86 to 2.01 on a manufactured nonlinear motion) and damps the step-to-step oscillation a stiff mode or a wrong start leaves, by about ρ∞ per step for ωΔt → ∞. Its modal history follows the scheme's exact recurrence. The registered check that the per-step ratio lies within 0.03 of −ρ∞ over 20 steps is not met: the scheme's three nearly equal roots make that ratio vary even in exact arithmetic. physmat registers `spectral_radius`. [Generalized-α](docs/packages/galerkin/fsi.md#generalized-α).

## 한국어

- `galerkin`: **2D St. Venant–Kirchhoff 고체의 일반화 알파.** `solve_st_venant_kirchhoff_dynamic_2d`와 `solve_transient_fsi_2d`가 `spectral_radius`를 받습니다. None(기본값)은 Newmark 평균 가속도를 비트까지 그대로 유지하고, ρ∞ ∈ [0, 1]이면 일반화 알파(Chung과 Hulbert 1993)를 씁니다. 모든 ρ∞에서 2차이며(비선형 제작 운동에서 측정한 차수 1.86–2.01), 강성 모드나 틀린 시작이 남기는 단계 간 진동을 ωΔt → ∞에서 단계마다 약 ρ∞배로 감쇠합니다. 모드 이력은 방식의 정확한 점화식을 따릅니다. 20단계 동안 단계별 비가 −ρ∞의 0.03 안에 있어야 한다는 등록 검사는 충족하지 못했습니다. 방식의 세 근이 거의 같아서 정확한 연산에서도 그 비가 변하기 때문입니다. physmat에 `spectral_radius`를 등록합니다. [일반화 알파](packages/galerkin/fsi.md#일반화-알파).
