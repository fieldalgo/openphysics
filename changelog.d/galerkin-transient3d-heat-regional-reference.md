# Fixed

## English

- `galerkin.solve_transient_heat_3d` without thermal contact now gives each region of equal conductivity its own reference temperature on a body of several conductivities, as the steady solver does, and the terms between regions enter the load. Two solids of k = 1 and 1e8, 300 K and 340 K on the ends, had the hot-face reaction 4.9e-7 of the series heat rate off at every step, with no gate to refuse it; it is now within 8.2e-15. A body of one conductivity, or with thermal contact, gives the same bits as before. [Transient 3D heat](docs/packages/galerkin/transient_heat3d.md).

## 한국어

- 열접촉이 없는 `galerkin.solve_transient_heat_3d`가 열전도율이 여러 개인 물체에서 정상 솔버처럼 열전도율이 같은 영역마다 자기 기준 온도를 쓰고, 영역 사이 항을 하중에 넣습니다. k = 1과 1e8인 두 고체(양 끝 300 K·340 K)는 모든 단계에서 고온면 반력이 직렬 열류에서 4.9e-7 벗어났고 이를 거부할 검사도 없었으나, 이제 8.2e-15 이내입니다. 열전도율이 하나이거나 열접촉이 있는 물체는 이전과 같은 비트입니다. [3D 과도 열](packages/galerkin/transient_heat3d.md).
