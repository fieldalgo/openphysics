# Fixed

## English

- `simcase` tests: **the R2 coupled-bar oracle accepts SciPy's "no further improvement" stop at the same root.** `cad_coupling_oracle` solves R2's two first-integral equations with `hybr` at `xtol = 1e-15`, about 4.5 machine epsilons. On macOS and Windows the last bits of `log1p` and `quad` made `hybr` stop with status 3 at residuals of 2.2e-16 instead of status 1, and `test_r2_first_integral_against_finite_differences` failed there. Status 1 or 3 is now accepted; the residual gate below 1e-13 and every tolerance against finite differences are unchanged. With each quadrature perturbed by one unit in the last place, 30 of 40 seeds stopped with status 3 before, at residuals of at most 5.6e-16; all 40 are now accepted, within 8.9e-16 of the unperturbed root.

## 한국어

- `simcase` 시험: **R2 결합 막대 오라클이 같은 근에서 SciPy의 "더 개선할 수 없음" 정지를 받아들입니다.** `cad_coupling_oracle`는 R2의 두 제1적분 방정식을 `xtol = 1e-15`(기계 엡실론의 약 4.5배)로 `hybr`에 풉니다. macOS와 Windows에서는 `log1p`와 `quad`의 마지막 비트 차이로 `hybr`가 잔차 2.2e-16에서 상태 1 대신 상태 3으로 멈춰 `test_r2_first_integral_against_finite_differences`가 실패했습니다. 이제 상태 1과 3을 모두 받고, 1e-13 미만의 잔차 게이트와 유한 차분에 대한 모든 허용치는 그대로입니다. 각 적분을 마지막 자리 한 단위만큼 흔들면 전에는 40개 시드 중 30개가 잔차 5.6e-16 이하에서 상태 3으로 멈췄고, 이제 40개 모두 흔들지 않은 근과 8.9e-16 이내로 받아들여집니다.
