# Added

## English

- `galerkin`: **the ten-node heat iteration is checked against the exact solution's heat balance (G3').** The iterated result's balance error stays within max(1e-11, 2 B_ex) of the exact solution's on the harmonic field and on two solids with conductivity ratio 1e8 (every registered row with `OPENPHYSICS_P2_G3PRIME_ALL=1`). The registered fault injection is caught on the harmonic field; registered, not met: on two solids (ratio 1e8, n = 14) it is not caught (the injected run's balance 5.15e-15 is not above the threshold 1e-11), and that is not asserted. [Iteration for the ten-node solve](docs/packages/galerkin/thermal3d.md#iteration-for-the-ten-node-solve).

## 한국어

- `galerkin`: **10절점 열 반복을 정확한 해의 열수지와 비교합니다(G3′).** 반복 결과의 열수지 오차가 조화 함수 장과 전도도 비 1e8의 두 고체에서 정확한 해의 max(1e-11, 2 B_ex) 안에 있습니다(등록한 모든 행은 `OPENPHYSICS_P2_G3PRIME_ALL=1`). 등록한 결함 주입은 조화 함수 장에서 잡힙니다. 등록 미달(registered, not met): 두 고체(비 1e8, n = 14)에서는 잡히지 않으며(주입한 실행의 열수지 5.15e-15가 문턱 1e-11을 넘지 않음), 단언하지 않습니다. [10절점 풀이의 반복](packages/galerkin/thermal3d.md#10절점-풀이의-반복).
