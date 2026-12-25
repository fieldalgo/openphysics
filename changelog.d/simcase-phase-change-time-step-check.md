# Added

## English

- `simcase`: **a time-step check for the phase-change kinds.** Every `thermal.phase_change3d` and `thermal.phase_change2d` run with more than one step is solved a second time with other steps on the same mesh, and the volume (in 2D the area) that changed phase is compared ([details](docs/packages/simcase/thermal_phase_change3d.md#the-time-step-check)).
  - Every two neighbouring steps are joined when their number is even and each pair is within 1.5 times; otherwise (an odd number, uneven pairs, or a prescribed list that would have a value skipped) every step is split in two, the middle holding the step's end value, and the summary says why. The estimate e is the largest difference over the largest changed volume.
  - `W-TIME-STEP` warns at `study.time` when e exceeds 2 %, naming e, its time and a number of uniform steps. The new note `I-TIME-STEP-NO-VERDICT` gives the reason when there is no verdict: one step, nothing changed phase, less than 1 % changed, a changed region fewer than 25 cells deep, or, below the limit, fewer than three compared times while it changes. A note without a verdict still gives an estimate above 2 % and says not to trust the steps. After a sudden wall the estimate runs low: a pass at 2 % can mean about 3 %.
  - The physics entry's `time_step_check: false` turns it off, with the new note `I-TIME-STEP-CHECK-OFF`. A sweep, fit, optimization or uncertainty point skips it unless its document gives `time_step_check: true`. Before the second solve the log says about how long it adds.
  - The summary gains `time_step_check`: the method, e, the depth in cells, the verdict or its reason, the advised steps, the table per time and the cost of both solves.
  - Validation, rescored after an independent reader found passes up to 30 % wrong with uneven steps: no miss on the held-out runs that were bad (only two), 3 false alarms in 90 good runs, the depth estimate within 4 % of the closed-form front, and both OpenBLAS kernels alike. Recorded as registered, not met: the advice (no bad run in its cases), the joined solve's cost (0.877 against 0.75), and the estimate's rise with more steps on a cycling wall at one mesh.
- `physmat`: the codes `I-TIME-STEP-NO-VERDICT` and `I-TIME-STEP-CHECK-OFF`; `W-TIME-STEP`'s description names the phase-change check.

## 한국어

- `simcase`: **상변화 종류의 시간 단계 점검.** 걸음이 둘 이상인 모든 `thermal.phase_change3d`와 `thermal.phase_change2d` 실행을 같은 메시에서 다른 걸음으로 한 번 더 풀고, 상이 바뀐 부피(2D에서는 넓이)를 견줍니다([자세히](packages/simcase/thermal_phase_change3d.md#시간-단계-점검)).
  - 걸음 수가 짝수이고 짝마다 1.5배 안이면 이웃한 두 걸음씩 잇습니다. 그 밖에는(홀수, 고르지 않은 짝, 값을 건너뛰게 되는 처방 목록) 모든 걸음을 반으로 나누고, 가운데는 걸음의 끝 값을 지키며, 요약이 까닭을 알립니다. 어림값 e는 가장 큰 차를 가장 큰 바뀐 부피로 나눈 값입니다.
  - e가 2 %를 넘으면 `study.time`에서 `W-TIME-STEP`이 e, 그 시각, 균일 걸음 수를 들어 경고합니다. 판정이 없으면 새 알림 `I-TIME-STEP-NO-VERDICT`가 까닭을 줍니다: 걸음 하나, 상이 바뀐 곳 없음, 1 % 미만 바뀜, 바뀐 영역이 셀 25개보다 얕음, 또는 한계 아래에서 바뀌는 동안 견준 시각이 셋보다 적음. 판정이 없는 알림도 2 %를 넘는 어림값은 주고 걸음을 믿지 말라고 합니다. 갑작스러운 벽 뒤에는 어림값이 낮아 2 %에서의 통과가 3 %쯤일 수 있습니다.
  - 물리 항목의 `time_step_check: false`가 새 알림 `I-TIME-STEP-CHECK-OFF`와 함께 끕니다. 스윕·맞춤·최적화·불확도 점은 문서가 `time_step_check: true`를 주지 않으면 건너뜁니다. 두 번째 풀이 전에 로그가 더하는 시간을 알립니다.
  - 요약에 `time_step_check`가 생깁니다: 방법, e, 셀 깊이, 판정이나 그 까닭, 권한 걸음, 시각별 표, 두 풀이의 비용.
  - 검증, 독립적인 읽기가 고르지 않은 걸음에서 30 %까지 틀린 통과를 찾은 뒤 다시 채점: 남겨 둔 나쁜 실행(둘뿐)에서 놓침 없음, 좋은 실행 90개 중 헛경고 3개, 깊이 어림이 닫힌 꼴 경계와 4 % 이내, 두 OpenBLAS 커널이 같음. 등록, 미충족으로 기록: 조언(그 경우들에 나쁜 실행이 없음), 이은 풀이의 비용(0.877 대 0.75), 한 메시의 주기 벽에서 걸음을 늘릴 때 어림값이 오른 것.
- `physmat`: 코드 `I-TIME-STEP-NO-VERDICT`, `I-TIME-STEP-CHECK-OFF`; `W-TIME-STEP` 설명에 상변화 점검을 더함.
