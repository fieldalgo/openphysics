# Added

## English

- `galerkin-refsol`: **rectangular magnets in `refsol.permanent_magnet_3d`.** `cuboid`, `two_cuboids` and `two_cuboids_fields` give the fields of uniformly magnetized axis-aligned blocks and the forces and torques between two blocks (closed forms from face charges, with the energy antiderivatives derived for this module). The corner sums are evaluated in mpmath at 32 digits (an optional dependency), because in double precision they cancel to about (distance/size)^3 of their terms. Checked in 50-digit arithmetic by field identities, the face-charge Coulomb integral, the far-field dipole limit, Newton's third law, mirror symmetry, the co-energy derivative and surface quadrature of the force and the torque. [Blocks](docs/packages/galerkin-refsol/permanent_magnet_3d.md#blocks).

## 한국어

- `galerkin-refsol`: **`refsol.permanent_magnet_3d`의 직육면체 자석.** `cuboid`, `two_cuboids`, `two_cuboids_fields`가 균일하게 자화된 축 정렬 직육면체의 장과 두 직육면체 사이의 힘과 토크를 줍니다(면전하 닫힌 꼴, 에너지 부정적분은 이 모듈에서 유도). 모서리 합은 배정밀도에서 항 크기의 약 (거리/크기)^3까지 상쇄되므로 mpmath 32자리(선택 의존성)로 계산합니다. 50자리 산술로 장의 항등식, 면전하 쿨롱 적분, 원거리 쌍극자 극한, 뉴턴 3법칙, 거울 대칭, 공에너지 미분, 힘과 토크의 면 구적을 확인했습니다. [직육면체](packages/galerkin-refsol/permanent_magnet_3d.md#직육면체).
