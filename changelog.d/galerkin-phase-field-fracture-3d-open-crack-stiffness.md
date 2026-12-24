# Changed

## English

- `galerkin`, `simcase`: 3D phase-field fracture checks the reaction of an open crack, as the planar engine does.
  Where no crack is closed, a step with split "volumetric-deviatoric" or "spectral" makes one more displacement solve
  with the same damage and split "none", and warns `PhaseFieldBandLockingWarning` (`W-BAND-LOCKING` in a
  `mechanics.phase_field_fracture3d` document) when the reaction differs by more than 5 %: spectral 5.3 % on the
  example slab at l = 0.36 mm, silent until now. The extra solve costs 1 to 5 % of a step. A through crack pulled open
  with spectral warns too, a false alarm (registered, not met). The closing warning's advice says that spectral is
  itself 5 to 27 % too stiff where a crack is open and oblique or sheared.
  [3D phase-field fracture](docs/packages/galerkin/phase_field_fracture3d.md#limits).

## 한국어

- `galerkin`, `simcase`: 3D 상장 파괴가 평면 엔진처럼 열린 균열의 반력을 확인합니다. 닫힌 균열이 없는 곳에서 분할
  "volumetric-deviatoric"이나 "spectral"의 걸음은 같은 손상과 분할 "none"으로 변위를 한 번 더 풀고, 반력이 5 % 넘게 다르면
  `PhaseFieldBandLockingWarning`(`mechanics.phase_field_fracture3d` 문서에서는 `W-BAND-LOCKING`)을 냅니다: 예제 판에서
  l = 0.36 mm일 때 spectral 5.3 %로, 지금까지는 경고 없이 그랬습니다. 덧붙인 풀이는 걸음의 1~5 %가 듭니다. spectral로 당겨 연
  관통 균열도 경고하며, 이는 거짓 경보입니다(등록했으나 충족하지 못함). 닫힘 경고의 권고는 spectral 자체도 균열이 열리고
  비스듬하거나 전단된 곳에서 5~27 % 너무 뻣뻣하다고 말합니다. [3D 상장 파괴](packages/galerkin/phase_field_fracture3d.md#한계).
