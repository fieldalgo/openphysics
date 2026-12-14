# Added

## English

- `simcase.studio`: **a coupled run whose expected time on its mesh exceeds the study time limit is refused before solving.** After meshing, a run whose estimate has `coupling` takes the time model on its own tetrahedra with the typical iteration count. Over 900 s it is refused with `CAD_RESULT_LIMIT` `reason` `time` (`estimate`, `limit`, `iterations`), without a path and without a record. In a sweep the point is refused and the next point runs. Runs without coupling, and the estimate route, are not checked this way.

## 한국어

- `simcase.studio`: **메시에서 예상 시간이 스터디 시간 한도를 넘는 연성 실행은 풀기 전에 거부합니다.** 메시를 만든 뒤, 추정에 `coupling`이 있는 실행은 자기 사면체 수와 대표 반복 수로 시간 모델을 계산합니다. 900 s를 넘으면 경로 없이 `CAD_RESULT_LIMIT` `reason` `time`(`estimate`, `limit`, `iterations`)으로 거부하고 기록은 남기지 않습니다. 스윕에서는 그 점을 거부하고 다음 점을 실행합니다. 연성이 없는 실행과 추정 경로는 이렇게 검사하지 않습니다.
