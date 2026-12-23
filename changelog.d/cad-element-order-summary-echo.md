# Changed

## English

- `simcase` Studio: **a CAD run's summary gives the study's `element_order` first when the document gives it** (CAD document version 16 section 15.5). `cad_sweep.record_summary` and Studio's `cadRecordSummary` add the pair `["element_order", n]` before the other pairs, with no unit. A written 1 is echoed as 1. A study without the key gives the summary as before, so existing summaries and tables do not change.

## 한국어

- `simcase` Studio: **문서에 `element_order`가 있으면 CAD 실행 요약이 그 값을 맨 앞에 줍니다**(CAD 문서 버전 16 15.5절). `cad_sweep.record_summary`와 Studio의 `cadRecordSummary`는 다른 쌍들 앞에 단위 없는 `["element_order", n]` 쌍을 붙입니다. 적힌 1은 1로 나옵니다. 이 키가 없는 해석은 요약이 전과 같으므로, 기존 요약과 표는 바뀌지 않습니다.
