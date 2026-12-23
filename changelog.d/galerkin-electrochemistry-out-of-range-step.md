# Changed

## English

- `galerkin.electrochemistry`: a line-search trial whose porous kinetics are not finite stops the Newton solve with its reason, before its residual is assembled. The reason is the Butler-Volmer exponent α f η above exp's range, or a concentration below zero where its order makes the current non-finite. Before, such trials summed inf and nan and printed numpy's "invalid value encountered in at" before the restart succeeded. The restart's note (`first_attempt`, `I-FIRST-STEP-RESTARTED`) now states the reason. No run that converged had such a trial, and every one is unchanged bit for bit.

## 한국어

- `galerkin.electrochemistry`: 선 탐색의 시험 상태에서 다공 반응 속도가 유한하지 않으면, 잔차를 모으기 전에 그 까닭과 함께 Newton 풀이를 멈춥니다. 까닭은 Butler-Volmer 지수 α f η가 exp의 범위를 넘은 것, 또는 차수 때문에 전류가 유한하지 않게 되는 0 아래 농도입니다. 전에는 그런 시험 상태가 inf와 nan을 더해, 다시 시작이 성공하기 전에 numpy의 "invalid value encountered in at"을 출력했습니다. 다시 시작의 메모(`first_attempt`, `I-FIRST-STEP-RESTARTED`)가 이제 그 까닭을 적습니다. 수렴한 실행에는 그런 시험 상태가 없었고, 모두 비트까지 그대로입니다.
