# Changed

## English

- `galerkin.electrochemistry`: a line-search trial whose porous kinetics are not finite is rejected without assembling its residual. The cause is the Butler-Volmer exponent α f η above exp's range, or a concentration below zero where its order makes the current non-finite. The step is halved, as the trial's non-finite merit did before, so Newton's iterates are unchanged. Before, such trials summed inf and nan and printed numpy's "invalid value encountered in at". A stop that follows names the last such trial ("...; the last trial ..." after a line search, "...; a trial ..." after the iteration limit). The restart's note (`first_attempt`, `I-FIRST-STEP-RESTARTED`) states it. The converged calls of the tests and the shipped examples are bit-identical.

## 한국어

- `galerkin.electrochemistry`: 선 탐색의 시험 상태에서 다공 반응 속도가 유한하지 않으면, 잔차를 모으지 않고 그 시험 상태를 버립니다. 원인은 Butler-Volmer 지수 α f η가 exp의 범위를 넘은 것, 또는 차수 때문에 전류가 유한하지 않게 되는 0 아래 농도입니다. 걸음은 전에 유한하지 않은 merit가 그랬듯 반으로 줄어들므로, Newton의 반복 상태는 그대로입니다. 전에는 그런 시험 상태가 inf와 nan을 더해 numpy의 "invalid value encountered in at"을 출력했습니다. 뒤따르는 멈춤은 마지막 그런 시험 상태를 밝힙니다(선 탐색 뒤에는 "...; the last trial ...", 반복 한도 뒤에는 "...; a trial ..."). 다시 시작의 메모(`first_attempt`, `I-FIRST-STEP-RESTARTED`)가 그것을 적습니다. 시험과 배포 예제의 수렴한 호출은 비트까지 같습니다.
