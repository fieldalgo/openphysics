# Added

## English

- `galerkin`: **hexahedral meshes for steady heat and isotropic linear elasticity.** The new module `galerkin.hexahedra` has `HexMesh3D` (8 nodes a cell), `QuadraticHexMesh3D` (27), the builders `box_hex_mesh` and `extrude_quads`, and the solvers `solve_steady_heat_hex_3d` and `solve_elasticity_hex_3d`. The tetrahedral meshes and solvers are unchanged. The elastic elements bend without shear locking and take Poisson ratios up to 0.49999. Registered before the code:
  - linear fields are exact on warped cells, and quadratic fields with 27 nodes; the same discrete problems in scikit-fem agree to 1e-10;
  - one cell through a plate 50 times as long as thick is within 0.46 % (8 nodes) and 0.12 % (27 nodes);
  - 27-node cells converge at orders of at least 2.79 (displacement, temperature) and 1.91 (stress, flux) on warped meshes.

  **Registered, not met:** the orders of 8-node cells on warped layered plates (1.76 and 0.88, 1.41 and 0.59), the stress order on a regular one (0.899 against 0.9) and the flux order on a warped slab (0.84). On tapered cells in bending the 8-node element is far too stiff (3 % to 5 % of the deflection of a slender bar) and issues a `HexDistortionWarning`.

  [Hexahedral meshes](docs/packages/galerkin/hexahedra.md).

## 한국어

- `galerkin`: **육면체 메시에서 정상 열과 등방성 선형 탄성을 풉니다.** 새 모듈 `galerkin.hexahedra`에 `HexMesh3D`(셀마다 8절점), `QuadraticHexMesh3D`(27절점), 메시를 만드는 `box_hex_mesh`와 `extrude_quads`, 솔버 `solve_steady_heat_hex_3d`와 `solve_elasticity_hex_3d`가 있습니다. 사면체 메시와 솔버는 바뀌지 않았습니다. 탄성 요소는 굽힘에서 전단 잠김이 없고 푸아송비 0.49999까지 받습니다. 코드보다 먼저 등록한 기준대로:
  - 찌그러진 셀에서 1차 장이, 27절점은 2차 장까지 정확하고, 같은 이산 문제를 푼 scikit-fem과 1e-10 안에서 일치합니다;
  - 길이가 두께의 50배인 판을 두께 방향 셀 하나로 풀면 오차가 0.46 %(8절점), 0.12 %(27절점)입니다;
  - 27절점 셀은 찌그러진 메시에서 변위·온도 차수 2.79 이상, 응력·열유속 차수 1.91 이상으로 수렴합니다.

  **등록, 미충족:** 찌그러진 적층판에서 8절점 셀의 차수(1.76과 0.88, 1.41과 0.59), 곧은 적층판의 응력 차수(0.899, 문턱 0.9), 찌그러진 슬래브의 열유속 차수(0.84)입니다. 기운 셀로 굽힘을 풀면 8절점 요소가 지나치게 뻣뻣하며(가는 보 처짐의 3–5 %), `HexDistortionWarning`을 냅니다.

  [육면체 메시](packages/galerkin/hexahedra.md).
