# Fixed

## English

- `galerkin`: **an isothermal transient buoyant flow run no longer warns of its heat balance.** In `galerkin.transient_buoyant_flow`, the "heat balance" and "Newton's residual" warnings compared the step's balance with its largest heat term only. An isothermal room at 300 K, every heat rate about 1e-30 W/m, warned that its balance missed 1 of the largest term and that Newton's residual left 0.04 of it. The largest term is now taken as at least the heat rows' rounding over 1e-3 (eps times their terms at the absolute level, summed over the rows), so such a run stays quiet; a real defect at 1e-8 K at 300 K is still warned. The results' arrays are unchanged. [Transient buoyant flow in 2D](docs/packages/galerkin/transient_buoyant_flow.md).

## 한국어

- `galerkin`: **등온 과도 부력 유동 풀이가 더는 열 수지를 경고하지 않습니다.** `galerkin.transient_buoyant_flow`의 "heat balance"와 "Newton's residual" 경고는 단계의 수지를 가장 큰 열 항하고만 견주었습니다. 모든 열률이 대략 1e-30 W/m인 300 K의 등온 방은 수지가 가장 큰 항의 1을 놓치고 Newton 잔차가 그 0.04를 남긴다고 경고했습니다. 이제 가장 큰 항을 적어도 열 행의 반올림을 1e-3으로 나눈 값(절대 수준의 행 항들에 eps를 곱해 모든 행에 걸쳐 더한 것)으로 보아 그런 풀이는 조용하고, 300 K의 1e-8 K에서 실제 결함은 여전히 경고됩니다. 결과 배열은 바뀌지 않습니다. [2D 과도 부력 유동](packages/galerkin/transient_buoyant_flow.md).
