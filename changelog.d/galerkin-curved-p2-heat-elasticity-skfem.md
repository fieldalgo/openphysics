# Added

## English

- `galerkin`: **Independent cross-check of curved P2 heat and elasticity.** Stored scikit-fem 12.0.2 `MeshTri2` isoparametric P2 solves, produced before the galerkin values, of steady heat on an annulus (inward flux and convection) and the plane-strain Lamé cylinder, curved and straight-sided, n = 2 to 16, on the same meshes and quadrature: vertex values, energies and boundary functionals agree within the registered `1e-10` at every level (at most 3.9e-13). [P2 steady heat](docs/packages/galerkin/thermal_p2.md#independent-cross-check), [P2 plane elasticity](docs/packages/galerkin/elasticity_p2.md#independent-cross-check).

## 한국어

- `galerkin`: **곡선 P2 열·탄성의 독립 대조.** galerkin 값보다 먼저 만든 scikit-fem 12.0.2 `MeshTri2` 등매개 P2 저장값(원환 정상 열: 유입 열유속과 대류, 평면변형률 Lamé 원통; 곡선과 직선 변, n = 2–16, 같은 메시와 적분)과 꼭짓점 값·에너지·경계 범함수가 모든 단계에서 등록한 `1e-10` 이내로 맞습니다(최대 3.9e-13). [P2 정상 열](packages/galerkin/thermal_p2.md#독립-대조), [P2 평면 탄성](packages/galerkin/elasticity_p2.md#독립-대조).
