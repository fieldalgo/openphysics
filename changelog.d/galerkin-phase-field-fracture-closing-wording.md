# Changed

## English

- `galerkin`, `simcase`: the phase-field closing-crack warning (`PhaseFieldCrackClosureWarning`, `W-CRACK-CLOSING`) says
  "pressed shut or sheared". With split "none" it also comes where the crack is sheared, not pressed (a flat edge crack
  with the top moved along it, an opened and slid crack, a through crack slid along itself), and there it no longer
  claims that the reaction is too low: a band that slides can trip it, and the reaction may then be right. 2D and 3D,
  the engines, the document kinds and the code's description.
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals).

## 한국어

- `galerkin`, `simcase`: 상장 균열 닫힘 경고(`PhaseFieldCrackClosureWarning`, `W-CRACK-CLOSING`)가 "눌려 닫히거나 전단됨"이라고
  말합니다. 분할 "none"에서는 균열이 눌리지 않고 전단된 곳(윗면을 균열을 따라 옮긴 평평한 모서리 균열, 열고 미끄러뜨린 균열,
  제 면을 따라 미끄러진 관통 균열)에서도 나오며, 그곳에서는 더 이상 반력이 너무 낮다고 하지 않습니다: 미끄러지는 띠가 이를
  일으킬 수 있으며 그때 반력은 맞을 수 있습니다. 2D와 3D, 엔진과 문서 종류, 코드 설명 모두.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부).
