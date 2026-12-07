# Added

## English

- `galerkin-refsol`: **`refsol.permanent_magnet_3d`, closed-form 3D permanent-magnet fields, forces and torques.** A uniformly magnetized sphere with a linear recoil line (optionally in a uniform applied field) with its fields, moment and energy; the sphere centred in a spherical flux wall; force and torque between two rigidly magnetized spheres; a rigid sphere above an infinitely permeable plane (image dipole); the torque in a uniform field. Checked in 50-digit arithmetic by differences of div B, curl H and curl A, interface conditions, forces and torques against co-energy derivatives and the Maxwell stress, and energies against volume quadrature. physmat gains `remanent_flux_density`, `recoil_relative_permeability` and `magnetic_moment`. [refsol.permanent_magnet_3d](docs/packages/galerkin-refsol/permanent_magnet_3d.md).

## 한국어

- `galerkin-refsol`: **3D 영구 자석 장·힘·토크 닫힌 꼴 `refsol.permanent_magnet_3d`.** 선형 되튐 직선을 가진 균일 자화 구(선택적으로 균일 외부장 속)의 장·모멘트·에너지, 구형 자속벽 중심의 구, 단단히 자화된 두 구 사이의 힘과 토크, 투자율 무한 평면 위의 단단한 구(영상 쌍극자), 균일장 속 토크. 50자리 산술로 div B·curl H·curl A 차분, 계면 조건, 공에너지 미분·맥스웰 응력으로 본 힘과 토크, 체적 구적으로 본 에너지를 확인합니다. physmat에 `remanent_flux_density`, `recoil_relative_permeability`, `magnetic_moment`가 더해집니다. [refsol.permanent_magnet_3d](packages/galerkin-refsol/permanent_magnet_3d.md).
