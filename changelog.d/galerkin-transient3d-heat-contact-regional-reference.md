# Fixed

## English

- `galerkin.solve_transient_heat_3d` with thermal contact gives each region of equal conductivity its own reference temperature inside its solid, as it does without contact. Two solids of k = 1 and 1e8 joined by a contact conductance, 300 K and 340 K on the ends and started at 300 K inside, had the last hot-face reaction 3.1e-7 of the series heat rate off, accepted by the per-solid contact balance; the reactions and the contact rate are now within 8.3e-15 at every step. A hidden heat sink is still refused. [Transient 3D heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- 열접촉이 있는 `galerkin.solve_transient_heat_3d`도 열접촉이 없을 때처럼 각 고체 안에서 열전도율이 같은 영역마다 자기 기준 온도를 씁니다. 접촉 열전달 계수로 이어진 k = 1과 1e8 두 고체(양 끝 300 K·340 K, 내부 300 K 출발)는 마지막 고온면 반력이 직렬 열류에서 3.1e-7 벗어났는데도 고체별 열접촉 수지가 수락했으나, 이제 모든 단계의 반력과 접촉 열량이 8.3e-15 이내입니다. 숨은 열 손실은 여전히 거부합니다. [3D 과도 열](packages/galerkin/transient_heat3d.md).
