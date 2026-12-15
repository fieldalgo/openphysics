# Added

## English

- `galerkin-refsol`: **`refsol.laminated_plate`, laminate stiffness and exact laminated-plate fields.** A, B, D and A_s of isotropic and orthotropic stacks, the simply supported cross-ply first-order shear deformation (and classical) Navier solutions under pressure and temperature, and the free-plate thermal bending of any stack. Checked against a printed [0/90] stiffness example, by central differences of the plate equations, against `refsol.mindlin_plate` and Timoshenko's bimetal curvature. physmat gains the outputs `extensional_stiffness`, `coupling_stiffness`, `bending_stiffness`, `transverse_shear_stiffness` and `membrane_force_per_width`. [refsol.laminated_plate](docs/packages/galerkin-refsol/laminated_plate.md).

## 한국어

- `galerkin-refsol`: **적층 강성과 적층 판 정확장 `refsol.laminated_plate`.** 등방·직교 이방 적층의 A, B, D, A_s, 압력·온도 아래 단순지지 직교 적층의 1차 전단 변형(및 고전) Navier 해, 임의 적층 자유 판의 열 굽힘. 인쇄된 [0/90] 강성 예제, 판 방정식의 중앙 차분, `refsol.mindlin_plate`, Timoshenko 바이메탈 곡률로 확인합니다. physmat에 출력 `extensional_stiffness`, `coupling_stiffness`, `bending_stiffness`, `transverse_shear_stiffness`, `membrane_force_per_width`가 더해집니다. [refsol.laminated_plate](packages/galerkin-refsol/laminated_plate.md).
