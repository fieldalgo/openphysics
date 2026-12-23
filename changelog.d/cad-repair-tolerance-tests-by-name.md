# Fixed

## English

- CAD repair: **the tolerance excuse of a `repair` (CAD document version 16 section 5.1, Q14) counts a failed kernel test only by its class, number and name together.** SmBrep numbers the tests of its gap table from 0 as it does its tolerance tests, so a gap test (`SmBrep::Test #5 Bad Gap: ...`) counted as the face tolerance test #5. Now only SmBrep's tests named `Tolerance` (#5, #6, #59, #82) are excused; a repaired body that fails a gap test is refused `invalid`.

## 한국어

- CAD 수리: **`repair`의 허용오차 면제(CAD 문서 버전 16 5.1절, Q14)는 통과하지 못한 커널 시험을 클래스, 번호, 이름을 함께 맞춰서만 셉니다.** SmBrep은 간격 표의 시험도 허용오차 시험처럼 0부터 번호를 매기므로, 간격 시험(`SmBrep::Test #5 Bad Gap: ...`)이 면 허용오차 시험 #5로 세어졌습니다. 이제 이름이 `Tolerance`인 SmBrep 시험(#5, #6, #59, #82)만 면제합니다. 간격 시험을 통과하지 못하는 수리된 바디는 `invalid`로 거부됩니다.
