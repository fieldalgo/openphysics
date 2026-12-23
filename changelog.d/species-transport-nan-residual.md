# Fixed

## English

- galerkin: **a NaN or inf in one species' residual is no longer taken for convergence** in `solve_species_transport`. Python's `max` skipped a NaN that followed a number, so a NaN source on a second species counted as converged. A non-finite residual or error estimate is now a `SpeciesTransportConvergenceError`.

## 한국어

- galerkin: `solve_species_transport`가 **한 화학종 잔차의 NaN이나 inf를 더 이상 수렴으로 보지 않습니다.** Python의 `max`는 수 뒤에 오는 NaN을 건너뛰어, 두 번째 화학종의 NaN 원천을 수렴으로 셌습니다. 유한하지 않은 잔차나 오차 추정은 이제 `SpeciesTransportConvergenceError`입니다.
