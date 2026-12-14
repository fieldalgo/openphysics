# Changed

## English

- `simcase`: **CAD document version 14 refuses a coupled run whose expected time exceeds the limit, before solving.** After meshing, a coupled run's expected time (the time model with its mesh and the typical iteration count) is compared with the study time limit of 900 s; above it, the run is refused with `CAD_RESULT_LIMIT` `reason` `time` and saves no record, instead of being admitted and timing out. Uncoupled runs are checked as before.

## 한국어

- `simcase`: **CAD 문서 버전 14가 예상 시간이 한도를 넘는 연성 실행을 풀기 전에 거부합니다.** 메시 뒤에 연성 실행의 예상 시간(그 메시와 보통 반복 수로 셈한 시간 모형)을 스터디 시간 한도 900 s와 비교하고, 넘으면 받아들인 뒤 시간 초과가 나는 대신 `CAD_RESULT_LIMIT` `reason` `time`으로 거부하며 기록을 저장하지 않습니다. 연성이 아닌 실행은 전처럼 검사합니다.
