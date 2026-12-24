# Fixed

## English

- `galerkin`, `simcase`: **the step after a doubtful transient electrochemistry step is judged too.** In a graded run at ratio 1.3, steps wrong by 10 to 73 % were never judged: they were shorter than the first step, so the growth rule did not fire. A judged step whose estimate is above half the 2 % threshold, or that disagrees, now makes the next step judged, until a judged step is quiet. `W-STEP-ERROR-ESTIMATE` gives the number of judged steps above the threshold and names each by time and estimate; beyond 10 it names the 10 largest and says how many more are counted and not named. The gates were registered before the runs. Three new graded runs at ratios 1.2, 1.3 and 1.6 each named their worst step, and left 0, 0 and 1 of their steps above 10 % unnamed (the one warned and was counted, but was beyond the 10 named). The shipped porous transient keeps its 6 solves, and the ten quiet held-out runs stay silent. [2D electrochemistry](docs/packages/simcase/electrochemistry2d.md#a-time-step-against-two-half-steps).

## 한국어

- `galerkin`, `simcase`: **의심스러운 과도 전기화학 단계의 다음 단계도 판정합니다.** 비 1.3으로 등급화한 실행에서 10–73 % 틀린 단계를 한 번도 판정하지 않았습니다. 그 단계들이 첫 단계보다 짧아서 증가 규칙이 걸리지 않았기 때문입니다. 이제 추정값이 2 % 문턱의 절반을 넘거나 어긋난 판정 단계는 다음 단계도 판정하게 하며, 판정한 단계가 조용해질 때까지 이어집니다. `W-STEP-ERROR-ESTIMATE`는 문턱을 넘은 판정 단계의 수를 적고 단계마다 시각과 추정값을 적습니다. 10개를 넘으면 가장 큰 10개를 적고 나머지 몇 개는 세었으나 적지 않았다고 말합니다. 기준은 실행 전에 등록했습니다. 비 1.2, 1.3, 1.6으로 등급화한 새 실행 셋은 저마다 가장 나쁜 단계를 적었고, 10 %를 넘은 단계 가운데 0, 0, 1개를 적지 않았습니다(그 하나도 경고하고 세었지만 적는 10개 밖이었음). 배포한 다공 과도 예제는 풀이 6번을 유지하고, 조용한 보류 실행 10개는 계속 조용합니다. [2D 전기화학](packages/simcase/electrochemistry2d.md#한-단계와-반-단계-둘).
