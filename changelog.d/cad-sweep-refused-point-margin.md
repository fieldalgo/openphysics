# Fixed

## English

- Tests: **the sweep test whose last point is refused runs at a 300 MB limit with a 30000 mm bar instead of 150 MB with a 2000 mm bar, so that the two points that solve are no longer near the watchdog.** At 150 MB the watchdog threshold is 142.5 MB, below the model's 145 MB base. The two small points' solve children sit at about 120 MB locally but within a few MB of that threshold on CI's runners. On main 3fff6776f one CI run refused the first point (CAD_RESULT_LIMIT) while the model passes it. At 300 MB the threshold is 285 MB, and the bar's estimate before meshing, about 374 MB, still refuses it. The expectations are unchanged: done, done, then the bar refused before meshing for memory (CAD_MESH_LIMIT). The change was approved by the user.

## 한국어

- 시험: **마지막 점이 거부되는 스윕 시험이 150 MB 한도·2000 mm 막대 대신 300 MB 한도·30000 mm 막대로 돌아, 풀이하는 두 점이 더 이상 워치독 가까이에 있지 않습니다.** 150 MB에서 워치독 문턱은 142.5 MB로 모델 기준선 145 MB보다 낮습니다. 작은 두 점의 풀이 자식은 로컬에서 약 120 MB이지만 CI 러너에서는 이 문턱과 몇 MB 차이입니다. main 3fff6776f의 CI 실행 하나에서 모델이 통과시키는 첫 점이 거부되었습니다(CAD_RESULT_LIMIT). 300 MB에서 문턱은 285 MB이고, 막대는 메시 전 추정 약 374 MB로 여전히 거부됩니다. 기대는 그대로입니다: done, done, 그리고 막대는 메시 전에 메모리 사유로 거부(CAD_MESH_LIMIT). 사용자가 승인한 변경입니다.
