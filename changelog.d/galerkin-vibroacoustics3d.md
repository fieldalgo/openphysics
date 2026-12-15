# Added

## English

- `galerkin`: **time-harmonic 3D vibro-acoustics, `galerkin.vibroacoustics3d`.** `solve_vibroacoustic_3d` couples a linear elastic solid and an acoustic fluid on one conforming tetrahedral mesh (P1 or P2 for both fields): the regions in `solid_region_names` are solid, the rest fluid, and the shared faces carry the interface coupling. Structural supports, body force, traction and Rayleigh damping act on the solid; prescribed pressure, normal velocity and impedance on the fluid's faces. `solve_vibroacoustic_modes_3d` returns the undamped coupled modes. Validated against a rod–fluid column (response and coupled frequencies) and a spherical shell in water (closed forms), an independent scikit-fem assembly, the power balance and the uncoupled limits; unmet registered criteria are listed with their numbers. [3D vibro-acoustics](docs/packages/galerkin/vibroacoustics3d.md).

## 한국어

- `galerkin`: **시간 조화 3D 음향–구조 연성 `galerkin.vibroacoustics3d`.** `solve_vibroacoustic_3d`는 하나의 일치 사면체 메시(두 장 모두 P1 또는 P2)에서 선형 탄성 고체와 음향 유체를 결합합니다. `solid_region_names`의 영역은 고체, 나머지는 유체이며 함께 가진 면이 접촉면 결합을 맡습니다. 고체에는 지지, 체적력, 견인력, Rayleigh 감쇠가, 유체 면에는 지정 압력, 법선 속도, 임피던스가 작용합니다. `solve_vibroacoustic_modes_3d`는 감쇠 없는 연성 모드를 돌려줍니다. 막대–물기둥(응답과 연성 진동수)과 물속 구각(닫힌 해), 독립 scikit-fem 조립, 일률 수지, 비연성 극한으로 검증했고, 충족하지 못한 등록 기준은 숫자와 함께 적었습니다. [3D 음향–구조 연성](packages/galerkin/vibroacoustics3d.md).
