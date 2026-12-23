# Added

## English

- galerkin: **`solve_frame_3d_nonlinear` warns when an arc-length path comes back to one of its own earlier states.** After each converged arc-length state the engine looks for the earliest earlier state, at least 3 states back, within 0.25 of the step's arc length of it, after the path went at least 5 arc lengths away from it in between (distances in the scaled norm of (u, λ ‖K₀⁻¹q‖)). It warns once per path ("arc-length state i came back within … of state j …"): the path may have doubled back onto a branch it already followed, or the equilibrium path may be a closed loop. The test reads the converged states only and factors nothing; load control does not run it. On the tests' arch with the default steps it warns at state 84. `mechanics.frame_large_displacement3d` raises it as `W-PATH-DOUBLED-BACK`. [3D frames](docs/packages/galerkin/frame3d.md).

## 한국어

- galerkin: **`solve_frame_3d_nonlinear`는 호장법 경로가 자기 앞 상태로 돌아오면 경고합니다.** 엔진은 수렴한 호장법 상태마다, 3 상태 이상 앞이면서 걸음 호장의 0.25 안에 있고, 그 사이에 경로가 호장의 5배 이상 떠났던 가장 이른 앞 상태를 찾습니다((u, λ ‖K₀⁻¹q‖)의 척도 노름). 경로마다 한 번 경고합니다("arc-length state i came back within … of state j …"): 경로가 이미 따라간 가지로 되돌아갔거나 평형 경로가 닫힌 고리일 수 있습니다. 검사는 수렴한 상태만 읽고 아무것도 분해하지 않으며, 하중 제어에서는 하지 않습니다. 기본 걸음의 시험 아치에서 상태 84에서 경고합니다. `mechanics.frame_large_displacement3d`는 이를 `W-PATH-DOUBLED-BACK`으로 냅니다. [3D 골조](packages/galerkin/frame3d.md).
