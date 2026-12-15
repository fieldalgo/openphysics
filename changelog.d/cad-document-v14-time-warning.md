# Changed

## English

- `simcase`: **Studio warns, without refusing, when a CAD run's estimated time exceeds the study time limit.** Beside the estimate shown before a run, a typical time above 900 s (or, in a sweep, any point's) gives the warning `time_over_limit` with the time, the limit and, for a coupled study, the typical iteration count; the run can still be started and is stopped by the time limit as before.

## 한국어

- `simcase`: **CAD 실행의 예상 시간이 스터디 시간 한도를 넘으면 Studio가 거부 없이 경고합니다.** 실행 전에 보여 주는 추정 옆에서, 보통의 시간이 900 s를 넘으면(훑기에서는 어느 점이든) 시간, 한도, 연성 스터디의 보통 반복 수와 함께 `time_over_limit` 경고를 줍니다. 실행은 여전히 시작할 수 있고, 전처럼 시간 한도가 멈춥니다.
