# Added

## English

- `simcase`: **galerkin's temperature bound warning has its own code, `W-HEAT-BOUNDS`, in the heat documents.** It is reported with the engine's text where no simcase heat check answers for the same finding, and left out where one ran on that document: `W-CONVECTION-CORNER` for the heat through a convective tag beside a fixed temperature, `W-TRANSIENT-OVERSHOOT` for the range of a transient heat document. `run --strict` counts it and the physics entry's `accept` acknowledges it; before, it was a `W-ENGINE`. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **열 문서에서 galerkin의 온도 범위 경고가 자기 코드 `W-HEAT-BOUNDS`를 가집니다.** 같은 발견을 다루는 simcase 열 검사가 없는 곳에서는 해석기의 문구로 알리고, 그 문서에서 그런 검사가 돌았던 곳에서는 뺍니다(고정 온도 옆 대류 태그의 열은 `W-CONVECTION-CORNER`, 과도 열 문서의 범위는 `W-TRANSIENT-OVERSHOOT`). `run --strict`가 세고 물리 항목의 `accept`로 확인합니다. 전에는 `W-ENGINE`이었습니다. [문서 형식](packages/simcase/document_format.md).
