# Added

## English

- `simcase.studio`: **the estimate of a coupled CAD study.** A study that iterates (a `joule` study with a conductivity table, or a `thermo_structural` study over one or with `coupling.thermoelastic` over a transient heat study) estimates `time_s` with the time model's solve part done 5 times, steady, or 3 times per interval, transient. After `time_s` comes `coupling`, `{"iterations", "iterations_worst", "time_worst_s"}`, the worst case at the study's `iterations`. A sweep adds `time_worst_s` beside its `time_s` when any point is coupled. A study that solves once, tables of E or α alone included, keeps the version 13 estimate.

## 한국어

- `simcase.studio`: **연성 CAD 스터디의 추정.** 반복하는 스터디(전도도 표가 있는 `joule` 스터디, 그런 스터디 위의 `thermo_structural` 스터디, 또는 과도 열 스터디 위에서 `coupling.thermoelastic`을 켠 스터디)는 시간 모델의 풀이 부분을 정상이면 5번, 과도이면 구간마다 3번 한 것으로 `time_s`를 추정합니다. `time_s` 뒤에는 스터디의 `iterations`에서의 최악 경우인 `coupling` `{"iterations", "iterations_worst", "time_worst_s"}`가 옵니다. 스윕은 연성 점이 하나라도 있으면 `time_s` 옆에 `time_worst_s`를 둡니다. 한 번만 푸는 스터디는, E나 α 표만 있는 경우를 포함해 버전 13의 추정을 그대로 냅니다.
