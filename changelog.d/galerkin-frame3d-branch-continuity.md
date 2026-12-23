# Added

## English

- galerkin: **every arc-length step of `solve_frame_3d_nonlinear` that turns sharply is tested for branch continuity.** A converged step whose increment turns by more than 30° from the previous step's, or whose corrector moved the predictor by more than 0.5 Δs, must have a state near the middle of its chord (within 0.25 of the chord); otherwise it is repeated at half the arc length, and at `minimum` it warns ("the branch-continuity test failed"). The values were chosen on 72 shallow arches, where the test changed no path; it is a sign, not a proof. `mechanics.frame_large_displacement3d` raises the warning as `W-PATH-BRANCH-UNSURE`. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **`solve_frame_3d_nonlinear`에서 크게 도는 호장법 걸음은 모두 가지 연속성을 검사합니다.** 수렴한 걸음의 증분이 앞 걸음에서 30°보다 많이 돌았거나 수정자가 예측자를 0.5 Δs보다 많이 옮겼으면, 현의 가운데 가까이(현 길이의 0.25 안)에 상태가 있어야 합니다. 없으면 호장 절반으로 다시 풀고, `minimum`에서는 경고합니다("the branch-continuity test failed"). 값은 얕은 아치 72개에서 골랐으며 그곳에서 이 검사는 어떤 경로도 바꾸지 않았습니다. 신호일 뿐 증명이 아닙니다. `mechanics.frame_large_displacement3d`는 이 경고를 `W-PATH-BRANCH-UNSURE`로 냅니다. [3D 골조](packages/galerkin/frame3d.md).
