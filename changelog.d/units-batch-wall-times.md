# Fixed

## English

- The units batch comparison leaves out two wall times it compared by mistake,
  `time_step_check.seconds` and `estimates.measured_seconds_per_iteration`, as it
  already left out the others; a `seconds` anywhere else is a time of the model
  and is still compared.

## 한국어

- 단위 배치 비교가 잘못 비교하던 잰 시간 둘, `time_step_check.seconds`와
  `estimates.measured_seconds_per_iteration`을 다른 잰 시간처럼 뺍니다. 그 밖의
  `seconds`는 모델의 시간이므로 계속 비교합니다.
