# Fixed

## English

- `galerkin`: **a steady buoyant flow whose Newton iterations run out while it still falls is no longer accepted at rounding.** In `galerkin.buoyant_flow`, "no iteration left" made the last state a rounding stop whatever its own residual still did: with `newton_iterations` cut to a few, states 1e-5 to 0.88 off the same case at 0 K were accepted (water heated from the side, Ra 1e3, 1e-6 K, 3 iterations: 7.2e-6 off, against 6.2e-9 converged, without a warning). The last state now needs the same stall as any other rounding stop, else the solve is unconverged. The rows' rounding is also taken as 1 eps of their terms instead of 4 (a stalled residual is 0.1 to 0.25 eps): oil heated through a wall flux at Ra 1e5 and 1e-10 K stopped at 3.9 eps, 0.23 off, and now stops 2.0e-3 off. The resolution warning says the velocity can be wrong by "at least about" its number, which was measured on a side-heated air square. Normal cases are bit-identical. [Buoyant flow in 2D](docs/packages/galerkin/buoyant_flow.md).

## 한국어

- `galerkin`: **Newton 반복이 아직 떨어지는 중에 바닥난 정상 부력 유동을 더는 반올림에서 받아들이지 않습니다.** `galerkin.buoyant_flow`에서 "남은 반복 없음"은 자신의 잔차가 어떻든 마지막 상태를 반올림 멈춤으로 만들었습니다: `newton_iterations`를 몇 번으로 줄이면 0 K의 같은 경우와 1e-5~0.88 다른 상태를 받아들였습니다(옆에서 데운 물, Ra 1e3, 1e-6 K, 3번: 수렴하면 6.2e-9인데 경고 없이 7.2e-6). 이제 마지막 상태도 다른 반올림 멈춤과 같은 멈춤이 있어야 하며, 아니면 풀이는 수렴하지 않은 것입니다. 행의 반올림도 그 항들의 4 eps가 아니라 1 eps로 잡습니다(멈춘 잔차는 0.1~0.25 eps): 벽 열유속으로 데운 오일, Ra 1e5, 1e-10 K는 3.9 eps에서 멈춰 0.23 틀렸고, 이제 2.0e-3 다른 데서 멈춥니다. 분해능 경고는 속도가 그 수만큼 "적어도 대략" 틀릴 수 있다고 쓰며, 그 수는 옆에서 데운 공기 정사각형에서 잰 것입니다. 보통의 경우는 비트 단위로 같습니다. [2D 부력 유동](packages/galerkin/buoyant_flow.md).
