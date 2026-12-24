# Fixed

## English

- galerkin: **above 3000 free unknowns the negative-eigenvalue count of a large-displacement frame is verified, not taken from the 12 eigenvalues nearest zero.** That count was wrong whenever the symmetric tangent had a negative eigenvalue farther from zero than the 12th nearest one. The count is now verified by Lanczos: λ_min, then the eigenvalues nearest zero in growing sets until the most negative one reaches λ_min. A count that cannot be verified stops the solve with `FrameNonlinearError` naming the state, and a tangent singular to rounding (‖K_s v‖ ≤ 1e-10 ‖K_s‖∞) is critical, with no count. The result gains `inertia_method` and `near_singular` (S,). [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **자유 미지수 3000개 위에서 큰 변위 골조의 음의 고유값 수를 0에 가장 가까운 고유값 12개에서 가져오지 않고 확인합니다.** 대칭 접선에 12번째로 가까운 것보다 0에서 먼 음의 고유값이 있으면 그 개수는 틀렸습니다. 이제 개수를 Lanczos로 확인합니다: λ_min을 구한 뒤, 가장 작은 음의 고유값이 λ_min에 닿을 때까지 0에 가장 가까운 고유값을 늘려 가며 구합니다. 확인할 수 없는 개수는 그 상태를 밝힌 `FrameNonlinearError`로 풀이를 멈추고, 반올림 수준에서 특이한 접선(‖K_s v‖ ≤ 1e-10 ‖K_s‖∞)은 개수 없이 임계입니다. 결과에 `inertia_method`와 `near_singular` (S,)가 더해집니다. [3D 골조](packages/galerkin/frame3d.md).
