# Fixed

## English

- CAD repair and import: **the tolerance excuse of a `repair` (CAD document version 16 section 5.1, Q14) and the hand-over of a closed solid to a `repair` (section 4.4) count a failed kernel test only by its class, number and name together.** SmBrep numbers the tests of its gap table from 0 as it does its tolerance tests, so a gap test (`SmBrep::Test #5 Bad Gap: ...`) counted as the face tolerance test #5. Now the excuse counts only SmBrep's tests named `Tolerance` (#5, #6, #59, #82), and the hand-over counts those and SmBrep's tests #0 to #3 named `Bad Gap`; a solid that fails another test is refused `invalid` as before. This narrows both: a solid that was handed over, or a `repair` result that was excused, only because a test of another table carried one of these numbers is now refused `invalid`.

## 한국어

- CAD 수리와 가져오기: **`repair`의 허용오차 면제(CAD 문서 버전 16 5.1절, Q14)와 닫힌 솔리드를 `repair`에 넘기는 일(4.4절)은 통과하지 못한 커널 시험을 클래스, 번호, 이름을 함께 맞춰서만 셉니다.** SmBrep은 간격 표의 시험도 허용오차 시험처럼 0부터 번호를 매기므로, 간격 시험(`SmBrep::Test #5 Bad Gap: ...`)이 면 허용오차 시험 #5로 세어졌습니다. 이제 면제는 이름이 `Tolerance`인 SmBrep 시험(#5, #6, #59, #82)만 세고, 넘김은 그것들과 이름이 `Bad Gap`인 SmBrep 시험 #0~#3을 셉니다. 다른 시험을 통과하지 못하는 솔리드는 전처럼 `invalid`로 거부됩니다. 이로써 둘 다 좁아집니다: 다른 표의 시험이 이 번호를 가졌다는 이유만으로 넘겨지던 솔리드나 면제되던 `repair` 결과는 이제 `invalid`로 거부됩니다.
