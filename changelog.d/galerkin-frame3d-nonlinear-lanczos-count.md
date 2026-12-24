# Fixed

## English

- galerkin: **above 3000 free unknowns the negative-eigenvalue count of a large-displacement frame is taken by Lanczos down to λ_min, not from the 12 eigenvalues nearest zero.** That count was wrong whenever the symmetric tangent had a negative eigenvalue farther from zero than the 12th nearest one. The count is now taken by Lanczos: λ_min, then the eigenvalues nearest zero in growing sets until the most negative one reaches λ_min. It is not a proof: ARPACK can miss a copy of a repeated eigenvalue. When that stopping test does not hold the solve stops with `FrameNonlinearError` naming the state, and a tangent singular to rounding (‖K_s v‖ ≤ 1e-10 ‖K_s‖∞) is critical, with no count. The result gains `inertia_method` and `near_singular` (S,). [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **자유 미지수 3000개 위에서 큰 변위 골조의 음의 고유값 수를 0에 가장 가까운 고유값 12개에서 가져오지 않고 λ_min까지 Lanczos로 셉니다.** 대칭 접선에 12번째로 가까운 것보다 0에서 먼 음의 고유값이 있으면 그 개수는 틀렸습니다. 이제 개수를 Lanczos로 셉니다: λ_min을 구한 뒤, 가장 작은 음의 고유값이 λ_min에 닿을 때까지 0에 가장 가까운 고유값을 늘려 가며 구합니다. 증명은 아닙니다: ARPACK은 겹친 고유값의 한 벌을 놓칠 수 있습니다. 그 멈춤 판정이 서지 않는 개수는 그 상태를 밝힌 `FrameNonlinearError`로 풀이를 멈추고, 반올림 수준에서 특이한 접선(‖K_s v‖ ≤ 1e-10 ‖K_s‖∞)은 개수 없이 임계입니다. 결과에 `inertia_method`와 `near_singular` (S,)가 더해집니다. [3D 골조](packages/galerkin/frame3d.md).
