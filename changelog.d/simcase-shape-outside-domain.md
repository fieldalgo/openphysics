# Added

## English

- `simcase`: **a warning when a 2D shape larger than the domain covers all of it (`W-REGION-COVERED`).** With a layer of the wall tutorial written 60 mm wide in a 40 mm domain, the other material was gone from the answer without a word. The warning names what is lost; `accept` on the geometry or the component acknowledges it. A rectangle of just the domain's size is listed as `I-REGION-COVERED`. A rectangle or trapezoid that the domain only cuts is listed as `I-SHAPE-CLIPPED`. The answer does not change. [Diagnostics](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **도메인보다 큰 2D 모양이 도메인을 모두 덮으면 경고합니다(`W-REGION-COVERED`).** 벽 튜토리얼의 층을 40 mm 도메인에 60 mm로 적으면 다른 재료가 말없이 답에서 사라졌습니다. 경고는 무엇이 사라졌는지 이름을 대며, 형상이나 구성 요소의 `accept`로 인정할 수 있습니다. 도메인과 꼭 같은 크기의 사각형은 `I-REGION-COVERED`로 알립니다. 도메인이 자르기만 하는 사각형과 사다리꼴은 `I-SHAPE-CLIPPED`로 알립니다. 답은 바뀌지 않습니다. [진단](packages/simcase/document_format.md).
