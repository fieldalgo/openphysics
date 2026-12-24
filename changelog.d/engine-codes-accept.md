# Changed

## English

- `simcase`: **`accept` names each warning of `W-BUOYANT-ENGINE`, `W-LAMINATE-ENGINE`, `W-MHD-ENGINE`, `W-MOVING-ENGINE` and `W-RADIATION-ENGINE`, as it does for `W-ENGINE`.** One reason used to accept every present and future warning of the engine: in the two laminate damage examples it also hid a second one. Write `"accept": {"W-LAMINATE-ENGINE": {"<class, or at least 12 characters of the text>": "<reason>"}}`. A document that gives one plain reason is refused with `E-VALUE-FORM`. [Diagnostics](docs/packages/simcase/document_format.md#diagnostics).

## 한국어

- `simcase`: **`accept`가 `W-BUOYANT-ENGINE`, `W-LAMINATE-ENGINE`, `W-MHD-ENGINE`, `W-MOVING-ENGINE`, `W-RADIATION-ENGINE`의 경고도 `W-ENGINE`처럼 하나씩 지정합니다.** 전에는 이유 하나로 그 엔진이 지금과 앞으로 내는 경고를 모두 인정했고, 적층 손상 예제 두 개에서는 다른 경고 하나도 함께 가렸습니다. `"accept": {"W-LAMINATE-ENGINE": {"<클래스, 또는 글의 12자 이상>": "<이유>"}}`로 쓰십시오. 이유 하나만 쓴 문서는 `E-VALUE-FORM`으로 거부합니다. [진단](packages/simcase/document_format.md#진단).
