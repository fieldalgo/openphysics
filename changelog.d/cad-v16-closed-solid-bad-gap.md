# Changed

## English

- `simcase`: **The CAD document version 16 contract hands a closed solid with bad gaps to its `repair`.** The qualifying tests now include the kernel's Bad Gap tests (`SmBrep` #0 to #3) beside its tolerance tests. The solid's record must be valid, and its largest gap certified by the kernel, which the listing gives as `hand_over_gap_mm` so Studio can propose a repair above it. A solid whose import repair fails in the kernel is handed over as read.

## 한국어

- `simcase`: **CAD 문서 버전 16 계약은 틈이 나쁜 닫힌 솔리드를 그 `repair`에 넘깁니다.** 넘기는 시험에 커널의 공차 시험 곁에 Bad Gap 시험(`SmBrep` #0에서 #3)이 더해졌습니다. 솔리드의 레코드는 유효해야 하고 가장 큰 틈은 커널이 확인해야 하며, 목록은 그것을 `hand_over_gap_mm`로 주어 Studio가 그보다 큰 수리를 권할 수 있게 합니다. 가져오기의 수리가 커널에서 실패한 솔리드는 읽은 그대로 넘깁니다.
