# Changed

## English

- Tests: **`--h-list`'s time refusals are tested under the sampling that now stops at the limit.** A sampling now stops when it reaches the limit, so a test limit of 0 s refuses every size by name. That test now expects so. A new worker switch for tests, `OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING`, leaves no time for a second sampling while a first one runs as ever. Under it, a request for 1, 0.3 and 20.3 mm on the cone band answers the first two and refuses 20.3 for time, each line byte for byte the single-size reply. The server never passes the switch on.

## 한국어

- 테스트: **표본이 이제 한도에 닿으면 멈추므로, `--h-list`의 시간 거부를 그에 맞춰 시험합니다.** 표본이 한도에 닿으면 멈추기 때문에, 시험 한도가 0초이면 모든 크기가 이름을 단 거부를 받습니다. 그 시험은 이제 그렇게 기대합니다. 새 시험 전용 작업기 스위치 `OPENPHYSICS_CAD_TEST_NO_SECOND_SAMPLING`은 첫 표본은 그대로 두고 두 번째 표본에 쓸 시간만 없앱니다. 이 스위치 아래에서 원뿔 띠에 1, 0.3, 20.3 mm를 물으면 앞의 둘은 답하고 20.3은 시간으로 거부하며, 각 줄은 크기 하나만 물었을 때의 답과 바이트까지 같습니다. 서버는 이 스위치를 넘기지 않습니다.
