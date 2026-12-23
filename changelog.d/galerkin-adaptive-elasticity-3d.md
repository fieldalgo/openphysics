# Added

## English

- `galerkin`: adaptive 3D linear elasticity. `galerkin.adaptive_elasticity3d.solve_elasticity_adaptive_3d` estimates the energy error of each P1 tetrahedron and bisects the ones that carry it, on boxes and unions of grid cells, with several materials, tractions and body forces. At a re-entrant edge the error falls as N^-0.31 against N^-0.18 for uniform meshes. The solve and estimator match scikit-fem to 1e-10. [Adaptive 3D elasticity](docs/packages/galerkin/adaptive_elasticity3d.md).

## 한국어

- `galerkin`: 3D 적응 선형 탄성. `galerkin.adaptive_elasticity3d.solve_elasticity_adaptive_3d`가 P1 사면체마다 에너지 오차를 추정하고 오차가 있는 사면체를 이분한다. 상자와 격자 셀의 합집합에서 여러 재료, 표면 하중, 체적력을 받는다. 오목한 모서리에서 오차가 균일 메시의 N^-0.18 대신 N^-0.31로 준다. 풀이와 추정기는 scikit-fem과 1e-10으로 맞는다. [적응 3D 탄성](packages/galerkin/adaptive_elasticity3d.md).
