# Fixed

## English

- `galerkin`: **a transient buoyant flow step is no longer ended at rounding by running out of solves while it still falls.** In `galerkin.transient_buoyant_flow`, a step whose 10th Newton solve left the floored residual at `newton_tolerance` was a rounding stop even while its residual in the rows' own scale still fell fast: with Ra 1e5 without SUPG and 2e-7 K at 300 K, step 1 was 2.6e-4 off the same run at 0 K, without a warning. Such a step now gets up to 5 more solves (`ROUNDING_EXTRA_STEPS`) while it falls by more than half per solve: 12 solves, 1.2e-7 off. A step still falling after them is refused as unconverged, as at 0 K, and the error says why. Other steps are bit-identical. [Transient buoyant flow in 2D](docs/packages/galerkin/transient_buoyant_flow.md).

## 한국어

- `galerkin`: **과도 부력 유동의 단계가 아직 떨어지는 중에 풀이가 바닥났다는 이유로 반올림에서 끝나지 않습니다.** `galerkin.transient_buoyant_flow`에서 10번째 Newton 풀이 뒤 하한을 둔 잔차가 `newton_tolerance`에 있으면, 행 자신의 척도로 잰 잔차가 아직 빠르게 떨어져도 반올림 멈춤이었습니다: SUPG 없는 Ra 1e5, 300 K의 2e-7 K에서 1단계가 경고 없이 0 K의 같은 풀이와 2.6e-4 달랐습니다. 이제 그런 단계는 풀이마다 절반 넘게 줄어드는 동안 5번까지 더 풉니다(`ROUNDING_EXTRA_STEPS`): 12번, 1.2e-7 차이. 그 뒤에도 떨어지고 있는 단계는 0 K에서처럼 수렴하지 않은 것으로 거부하고, 오류가 이유를 알립니다. 다른 단계는 비트 단위로 같습니다. [2D 과도 부력 유동](packages/galerkin/transient_buoyant_flow.md).
