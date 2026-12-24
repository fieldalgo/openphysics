# Changed

## English

- `galerkin`: the 3D phase-field engine now uses the planar closing and locking rule and its constants.
  - The band normal of a broken tetrahedron is the principal direction of the damage-gradient structure tensor over
    2 l; a tetrahedron is closed where the undamaged normal stress across the band is negative.
  - `PhaseFieldCrackClosureWarning` (splits "none" and "volumetric-deviatoric") measures the lost contact,
    max(s²/(2M) − ψ⁻_split, 0), against the strain energy within 3 l of each broken piece.
  - New in 3D: `PhaseFieldBandLockingWarning` (every split) when the kept undegraded stress puts on the band a shear,
    a tension across a closed band, or any traction across an open band. Split "spectral" locks under sliding, up to
    12 times the intact normal force on a sheared through crack.
  - The rule was set on planar cases, post hoc for 3D. On the tests' coarse block, spectral on a pressed edge crack
    also warns locking at 0.92 of the intact reaction (registered, not met).
  [Phase-field fracture of 3D bodies](docs/packages/galerkin/phase_field_fracture3d.md#limits).

## 한국어

- `galerkin`: 3D 상장 엔진이 이제 평면 엔진의 닫힘·잠김 규칙과 그 상수를 씁니다.
  - 부서진 사면체의 띠 법선은 2 l 안 손상 기울기 구조 텐서의 주방향입니다. 띠를 가로지르는 손상되지 않은 법선 응력이 음이면
    그 사면체는 닫혀 있습니다.
  - `PhaseFieldCrackClosureWarning`(분할 "none"과 "volumetric-deviatoric")은 잃은 접촉 max(s²/(2M) − ψ⁻_split, 0)을 부서진
    조각마다 그 3 l 안 변형 에너지와 비교합니다.
  - 3D에 새로: `PhaseFieldBandLockingWarning`(모든 분할). 남는 열화되지 않은 응력이 띠에 전단, 닫힌 띠를 가로지르는 인장, 또는
    열린 띠를 가로지르는 견인력을 걸 때 경고합니다. 분할 "spectral"은 미끄러질 때 잠기며, 전단한 관통 균열에서 온전한 법선 힘의
    12배까지 됩니다.
  - 규칙은 평면 사례로 정했고, 3D에는 사후입니다. 시험의 거친 블록에서 눌린 가장자리 균열의 spectral은 반력이 온전의 0.92인데
    잠김도 경고합니다(등록했으나 충족하지 못함).
  [3D 물체의 상장 파괴](packages/galerkin/phase_field_fracture3d.md#한계).
