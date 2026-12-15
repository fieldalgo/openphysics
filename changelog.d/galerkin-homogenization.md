# Added

## English

- `galerkin.homogenization`: periodic unit cells on P1 triangles. `periodic_node_map` ties opposite cell edges node to node, `mirror_quarter_cell` builds a matching cell from any quarter-cell mesh, and `homogenize_conductivity` and `homogenize_elasticity` return the effective conductivity tensor and plane stiffness with the periodic fluctuations. Judged against criteria fixed before the first result: laminates exact to 1.2e-14, the checkerboard √(k1 k2) with the corner-singular rate h^0.79, Rayleigh's square array of circles at slope 2 (finest error ≤ 4.3e-5), Hill's equal-shear result, Voigt/Reuss bounds and stored scikit-fem 12.0.2 values within 8.7e-14; the Hashin–Shtrikman bounds are not met on coarse meshes at area fraction 0.2. [Periodic unit cells](docs/packages/galerkin/homogenization.md).

## 한국어

- `galerkin.homogenization`: P1 삼각형 주기 단위 셀. `periodic_node_map`은 셀 맞은편 변을 노드끼리 묶고, `mirror_quarter_cell`은 아무 4분의 1 셀 메시에서 짝이 맞는 셀을 만들며, `homogenize_conductivity`·`homogenize_elasticity`는 유효 전도도 텐서와 평면 강성을 주기 요동과 함께 돌려줍니다. 첫 결과 전에 정한 기준으로 판정: 적층 정확(1.2e-14), 체커보드 √(k1 k2)와 모서리 특이 차수 h^0.79, Rayleigh 원 정사각 배열 기울기 2(최세 오차 ≤ 4.3e-5), Hill 동일 전단 결과, Voigt/Reuss 경계, scikit-fem 12.0.2 저장값과 8.7e-14 안; 넓이 비 0.2의 거친 메시에서는 Hashin–Shtrikman 경계를 충족하지 못함. [주기 단위 셀](packages/galerkin/homogenization.md).
