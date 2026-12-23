# Changed

## English

- simcase: **CAD document version 16 describes the apex step of `repair`** (sections 4.4 and 5.1). A closed solid refused only for SMLib's pole test `SmSurface #5` and generating-curve test `SmSurfOfRevolution #10` on cones is handed over to a following `repair` with `hand_over_gap_mm`. The repair sets each cone row lying within `gap_mm` of its apex onto the apex, before extension and the kernel's repair. Its entry has `method` `"apex"` and gives `apex_rows` and `largest_apex_move_mm`, keys no other entry has. NIST STC-07 (AP242 edition 3) is the measured case.

## 한국어

- simcase: **CAD 문서 버전 16이 `repair`의 꼭짓점 단계를 설명합니다**(4.4절과 5.1절). 원뿔에서 SMLib의 극 시험 `SmSurface #5`와 생성 곡선 시험 `SmSurfOfRevolution #10`으로만 거부된 닫힌 솔리드는 `hand_over_gap_mm`과 함께 뒤따르는 `repair`로 넘깁니다. 수리는 늘이기와 커널의 수리보다 먼저, 꼭짓점에서 `gap_mm` 안에 있는 원뿔 줄을 꼭짓점에 맞춥니다. 그 항목은 `method` `"apex"`이고, 다른 항목에 없는 키인 `apex_rows`와 `largest_apex_move_mm`를 줍니다. 잰 사례는 NIST STC-07(AP242 3판)입니다.
