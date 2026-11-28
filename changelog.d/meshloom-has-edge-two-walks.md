# Changed

## English

- meshloom: **segment recovery asks whether two points are joined by an edge with a walk around each point in turn**, stopping when either walk answers, so the cost follows the smaller star whichever end is passed first. On the synthetic fan input at 3e5 faces segment recovery falls from 42.7 to 40.1 s (one profiled run). Meshes are unchanged.

## 한국어

- meshloom: **선분 복원은 두 점이 변으로 이어졌는지 두 점 둘레를 번갈아 걸어서 묻습니다.** 어느 한쪽이 답하면 멈추므로, 어느 끝을 먼저 넘기든 비용은 작은 star를 따릅니다. 면 3e5개 합성 fan 입력에서 선분 복원이 42.7 s에서 40.1 s로 줄었습니다(프로파일 한 번). 메시는 같습니다.
