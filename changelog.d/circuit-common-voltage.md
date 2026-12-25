# Fixed

## English

- `galerkin`: **a circuit that drives conductors by opposite currents gets defined voltages in 3D eddy currents.** Between flux walls that nothing joins, two posts on current sources of ±I have only a voltage difference; `solve_circuit_eddy_current_3d` gave their common part as rounding, −222 V beside a difference of 0.003 V in one document, or refused the circuit as singular. The common part is now 0, as in `solve_transient_eddy_current_3d`. Differences, currents and fields were right and stay so. [Rules](docs/packages/galerkin/circuit_eddy_current_3d.md).

## 한국어

- `galerkin`: **3D 와전류에서 도체들을 반대 전류로 구동하는 회로의 전압이 정해집니다.** 서로 이어지지 않은 자속 벽 사이에서 ±I의 전류원에 연결한 두 기둥은 전압의 차이만 뜻이 있습니다. `solve_circuit_eddy_current_3d`는 공통 부분을 반올림으로 냈고(한 문서에서 차이가 0.003 V인데 −222 V), 회로가 특이하다고 거부하기도 했습니다. 이제 `solve_transient_eddy_current_3d`처럼 공통 부분이 0입니다. 차이, 전류, 장은 전에도 맞았고 그대로입니다. [규칙](packages/galerkin/circuit_eddy_current_3d.md).
