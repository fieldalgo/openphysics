# Fixed

## English

- CAD worker: **the repair's tolerance excuse (contract version 16 section 5.1, Q14) counts only the kernel check's SmBrep tests 5, 6, 59 and 82.** It compared test numbers alone, so another class's test with one of those numbers (`SmSurface::Test #5`, a surface close to singular at its boundary) would have been excused as SmBrep's face tolerance test.

## 한국어

- CAD 작업기: **수리의 허용오차 면제(계약 버전 16 5.1절, Q14)가 커널 검사의 SmBrep 시험 5, 6, 59, 82만 셉니다.** 전에는 시험 번호만 비교했으므로, 같은 번호를 가진 다른 부류의 시험(`SmSurface::Test #5`, 경계에서 특이점에 가까운 곡면)도 SmBrep의 면 허용오차 시험으로 면제될 수 있었습니다.
