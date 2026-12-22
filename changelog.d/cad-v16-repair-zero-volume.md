# Changed

## English

- The CAD document version 16 draft refuses a `repair` whose result is closed and valid but encloses no volume (not measurable, or at most 1e-9 of the cube of its bounding-box diagonal) with `CAD_REPAIR` `invalid`, `checks` holding `"volume"` and `volume_mm3`, and keeps the import-to-repair hand-over for open solids only: a surface model's import stays refused.

## 한국어

- CAD 문서 16판 초안은 결과가 닫히고 유효하지만 부피를 감싸지 않는(잴 수 없거나 경계 상자 대각선 세제곱의 1e-9 이하) `repair`를 `CAD_REPAIR` `invalid`로 거부하며 `checks`에 `"volume"`과 `volume_mm3`를 줍니다. 가져오기에서 수리로의 넘기기는 열린 솔리드에만 두어, 표면 모델의 가져오기는 거부로 남습니다.
