# Fixed

## English

- `galerkin.solve_steady_heat_3d` on a body of several conductivities held only by convection: a region of equal conductivity now takes the ambient of its own first convection as reference, and every region without a prescribed temperature is re-estimated from a refused first solve. Two solids of k = 1 and 1e8 between (100 W/(m² K), 300 K) and (100 W/(m² K), 340 K) were refused at the heat balance (4 elements per edge) or returned with the flux 4.7e-7 of the series value off (8); the faces are now within 1.2e-12 and the flux 1.2e-8 (8 elements, a documented limit). The gates (1e-10) are unchanged. [Steady 3D heat](docs/packages/galerkin/thermal3d.md#limits).

## 한국어

- 대류만으로 잡힌 열전도율이 여러 개인 물체의 `galerkin.solve_steady_heat_3d`: 열전도율이 같은 영역이 자기 첫 대류의 주변 온도를 기준으로 쓰고, 고정 온도가 없는 모든 영역은 거부된 첫 풀이에서 다시 추정합니다. k = 1과 1e8인 두 고체를 (100 W/(m² K), 300 K)와 (100 W/(m² K), 340 K) 사이에 두면 열수지 검사에서 거부되거나(변당 요소 4개) 열류가 직렬 값에서 4.7e-7 벗어난 채 반환되었고(8개), 이제 면은 1.2e-12, 열류는 1.2e-8 이내입니다(요소 8개, 문서의 한계). 검사 문턱(1e-10)은 그대로입니다. [3D 정상 열](packages/galerkin/thermal3d.md#한계).
