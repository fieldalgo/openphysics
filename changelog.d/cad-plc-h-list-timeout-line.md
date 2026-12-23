# Added

## English

- Tests: **a size of `--plc --h-list` that runs out of time for a sampling it needs is refused on its own line.** With the request's one time limit, such a size is refused `CAD_WORKER` `{"reason": "timeout", "during": "sampling"}` and the other sizes are answered, each line byte for byte the single-size reply. The test runs the worker under a sampling limit of its own (`OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S`, read by the worker for its samplings only and never set by Studio).

## 한국어

- 테스트: **`--plc --h-list`에서 필요한 재표본의 시간이 모자란 크기는 자기 줄에서 거부됩니다.** 요청의 시간 한도는 하나이고, 그런 크기는 `CAD_WORKER` `{"reason": "timeout", "during": "sampling"}`으로 거부되며 다른 크기는 답합니다. 각 줄은 크기 하나만 물었을 때의 답과 바이트까지 같습니다. 시험은 작업기에 자기 표본 시간 한도(`OPENPHYSICS_CAD_TEST_SAMPLING_LIMIT_S`)를 줍니다. 작업기는 이 값을 표본에만 쓰고, Studio는 이 값을 정하지 않습니다.
