# Changed

## English

- CAD document v16 records the user's answer to Q14: a `repair`'s validity check excuses the kernel's tolerance tests #5, #6, #59 and #82 where they fail only on the edges it sewed and their end vertices, with a tolerance at most 4.1 times the gap closed there, and each `bodies[i].repairs` entry reports `tolerance_excused` and `largest_tolerance_mm`.

## 한국어

- CAD 문서 v16에 Q14에 대한 사용자 답을 적었습니다. `repair`의 유효성 검사는 커널의 허용 오차 시험 #5, #6, #59, #82가 꿰맨 모서리와 그 끝 꼭짓점에서만, 그 자리에서 닫은 틈의 4.1배 이하인 허용 오차로 실패할 때 면제하며, `bodies[i].repairs`의 각 항목이 `tolerance_excused`와 `largest_tolerance_mm`을 알립니다.
