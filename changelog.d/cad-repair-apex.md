# Added

## English

- CAD worker: **a `repair` sets a cone's apex rows onto its apex** (contract version 16 section 5.1, method `apex`). The fix applies to a closed body that the kernel's check fails only for SMLib's surface pole test (`SmSurface #5`) and generating-curve test (`SmSurfOfRevolution #10`), on cones only, matched by class, number and name. Each cone face's NURBS row that should meet at the apex, and lies within the repair's `gap_mm` of it, is set to the apex exactly. The result is kept when it passes the whole check. Faces stay in place. The entry's `repaired` gives `apex_rows` and `largest_apex_move_mm`, in an `apex` entry only. The listing hands such a solid over (`hand_over` `"tolerance"`) with `hand_over_gap_mm`, the largest move rounded up to the next 1e-6 mm. This is judged only after the import is refused, so files that open now give the same bytes in the same time. NIST STC-07 (AP242 edition 3), 16 cone rows up to 5.78e-6 mm off, now opens with a repair at 0.000006 mm or more.

## 한국어

- CAD 작업기: **`repair`가 원뿔 꼭짓점의 줄을 apex에 맞춥니다**(계약 버전 16 5.1절, method `apex`). 커널 검사가 원뿔에서의 SMLib 곡면 극 시험(`SmSurface #5`)과 생성 곡선 시험(`SmSurfOfRevolution #10`)으로만 실패하는 닫힌 몸체가 대상이며, 시험은 부류·번호·이름으로 맞춥니다. apex에 모여야 하고 repair의 `gap_mm` 안에 있는 원뿔 면의 NURBS 줄을 apex로 정확히 맞추고, 결과가 검사 전체를 통과하면 둡니다. 면은 제자리에 있습니다. 항목의 `repaired`는 `apex` 항목에서만 `apex_rows`와 `largest_apex_move_mm`를 줍니다. 목록은 이런 솔리드를 넘김으로 보이며(`hand_over` `"tolerance"`), `hand_over_gap_mm`은 가장 큰 이동을 1e-6 mm 단위로 올린 값입니다. 가져오기가 거부된 뒤에만 판정하므로 지금 열리는 파일은 같은 시간에 같은 바이트를 줍니다. 원뿔 줄 16개가 최대 5.78e-6 mm 벗어난 NIST STC-07(AP242 3판)이 0.000006 mm 이상의 수리로 열립니다.
