# Added

## English

- `simcase`: `mechanics.phase_field_fracture2d` takes `physics.<n>.accept`, `{code: reason}`, which acknowledges its
  warnings (`W-RESOLUTION`, `W-LOAD-STEP`, `W-LENGTH-SCALE`, `W-CRACK-CLOSING`), so `simcase run --strict` passes a
  run whose warnings are accepted on purpose.
  [Phase-field fracture documents](docs/packages/simcase/mechanics_phase_field_fracture2d.md).

## 한국어

- `simcase`: `mechanics.phase_field_fracture2d`가 `physics.<n>.accept`(`{코드: 이유}`)를 받아 그 경고(`W-RESOLUTION`,
  `W-LOAD-STEP`, `W-LENGTH-SCALE`, `W-CRACK-CLOSING`)를 승인하므로, 경고를 일부러 받아들인 실행은 `simcase run --strict`를
  통과합니다. [상장 파괴 문서](packages/simcase/mechanics_phase_field_fracture2d.md).
