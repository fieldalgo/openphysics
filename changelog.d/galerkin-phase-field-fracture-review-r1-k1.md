# Changed

## English

- `galerkin`, `simcase`: phase-field fracture 2D after a second review.
  - A cut-off piece stops only when its traction does work on a rigid motion its supports leave free. A piece on
    rollers loaded across them is in equilibrium. With `residual_stiffness` 0 a crack pressed shut converges.
  - `PhaseFieldLoadStepWarning` measures crack growth by the area with d ≥ 0.5 over the band width, so the diffuse
    AT2 damage before the peak no longer counts as a crack.
  - New `PhaseFieldCrackClosureWarning` (`W-CRACK-CLOSING` in documents): a crack closes under compression with
    split "none" or "volumetric-deviatoric", which lose that contact.
  - The document kind keeps the engine's warnings when the path stops at its first factor. `simcase run --strict`
    refuses the kind's run warnings (`W-RESOLUTION`, `W-LOAD-STEP`, `W-LENGTH-SCALE`, `W-CRACK-CLOSING`).
  - The page states that thin bent arms need about 60 l with split "none".
  [Phase-field fracture](docs/packages/galerkin/phase_field_fracture2d.md#inputs-and-refusals).

## 한국어

- `galerkin`, `simcase`: 두 번째 검토를 반영한 상장 파괴 2D.
  - 잘린 조각은 견인력이 지지가 남긴 강체 운동에 일을 할 때만 멈춥니다. 롤러를 가로질러 하중을 받는 롤러 위 조각은 평형입니다.
    `residual_stiffness` 0에서 눌려 닫힌 균열은 수렴합니다.
  - `PhaseFieldLoadStepWarning`은 균열 성장을 d ≥ 0.5 넓이를 띠 폭으로 나눈 값으로 재므로, 최고점 전 AT2의 퍼진 손상은 더 이상
    균열로 세지 않습니다.
  - 새 `PhaseFieldCrackClosureWarning`(문서에서는 `W-CRACK-CLOSING`): 분할 "none"이나 "volumetric-deviatoric"에서 균열이
    압축으로 닫히면 그 접촉을 잃습니다.
  - 문서 종류는 경로가 첫 계수에서 멈춰도 엔진 경고를 남깁니다. `simcase run --strict`는 이 종류의 실행 경고(`W-RESOLUTION`,
    `W-LOAD-STEP`, `W-LENGTH-SCALE`, `W-CRACK-CLOSING`)를 거부합니다.
  - 페이지에 분할 "none"에서 굽는 얇은 팔은 약 60 l이 필요하다고 적었습니다.
  [상장 파괴](packages/galerkin/phase_field_fracture2d.md#입력과-거부).
