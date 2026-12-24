# Changed

## English

- `galerkin`, `simcase`: phase-field fracture checks the reaction of an open crack. Where no crack is closed, a step with
  split "volumetric-deviatoric" or "spectral" makes one more displacement solve, with the same damage and split
  "none" (an open crack's faces carry nothing). It warns `W-BAND-LOCKING` when the reaction differs by more than 5 %.
  Spectral is 6 to 42 % too stiff, silently until now, on open oblique or sheared cracks. The closing warning's
  advice says so, the document page names the cases still silent, and the engine page gives the size of the error
  against a sharp crack. [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals).

## 한국어

- `galerkin`, `simcase`: 상장 파괴가 열린 균열의 반력을 확인합니다. 닫힌 균열이 없는 곳에서 분할 "volumetric-deviatoric"이나
  "spectral"의 단계는 같은 손상과 분할 "none"으로 변위를 한 번 더 풉니다(열린 균열의 면은 아무것도 지니지 않음). 반력이 5 % 넘게
  다르면 `W-BAND-LOCKING`을 냅니다. 스펙트럼은 열린 비스듬하거나 전단된 균열에서 6–42 % 너무 뻣뻣했고, 지금까지는 경고 없이
  그랬습니다. 닫힘 경고의 권고가 이를 말하고, 문서 페이지가 아직 조용한 경우들을 밝히며, 엔진 페이지가 날카로운 균열에 대한 오차
  크기를 줍니다. [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부).
