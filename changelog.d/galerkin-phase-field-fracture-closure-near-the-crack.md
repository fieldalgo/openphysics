# Changed

## English

- `galerkin`, `simcase`, `physmat`: the phase-field closing-crack warning after a re-review.
  - "Closed" is read from the undamaged normal stress across the band, along the damage-gradient normal.
  - The lost contact is the normal compression a frictionless face keeps, s²/(2M), less what the split keeps. Each
    broken piece is measured against the strain energy within 3 l of it, so energy elsewhere no longer hides a
    closing crack.
  - New `PhaseFieldBandLockingWarning` (`W-BAND-LOCKING` in documents, refused by `--strict`, listed for `accept`):
    the broken band carries a shear, or a traction across an open band, that a frictionless crack cannot. Split
    "spectral" locks this way under sliding, up to 9 times the intact normal force.
  - The closing warning's advice of split "spectral" holds only when that run does not warn locking.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals).

## 한국어

- `galerkin`, `simcase`, `physmat`: 재검토를 반영한 상장 균열 닫힘 경고.
  - "닫힘"은 띠를 가로지르는 손상되지 않은 법선 응력으로 읽습니다. 법선은 손상 기울기에서 얻습니다.
  - 잃은 접촉은 마찰 없는 면이 지니는 법선 압축 s²/(2M)에서 분할이 남기는 것을 뺀 값입니다. 부서진 조각마다 그 3 l 안 변형
    에너지와 비교하므로, 다른 곳의 에너지가 더는 닫히는 균열을 가리지 못합니다.
  - 새 `PhaseFieldBandLockingWarning`(문서에서 `W-BAND-LOCKING`, `--strict`가 거부, `accept` 대상): 부서진 띠가 마찰 없는 균열이
    견딜 수 없는 전단이나 열린 띠를 가로지르는 견인력을 지닙니다. 분할 "spectral"은 미끄러질 때 이렇게 잠기며, 온전한 법선 힘의
    9배까지 됩니다.
  - 닫힘 경고의 "spectral" 권고는 그 실행이 잠김을 경고하지 않을 때만 성립합니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부).
