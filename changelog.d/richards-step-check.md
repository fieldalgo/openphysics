# Added

## English

- `galerkin`, `simcase`: an opt-in estimate of the time-step error of a 2D Richards run. `solve_richards(..., step_check=True)` and the `flow.richards2d` key `step_check: true` (transient only) solve the run at the asked-for steps and again with every step halved, return the halved run, and estimate the error of the stored water of each region, the cumulative inflow of each tag and the depth of the added water. An estimate above 3 % adds a warning sentence in the engine and `W-RICHARDS-STEP-ERROR` in the document, with an advised number of steps; it is an estimate, not a proof that the answer is wrong, and on the development runs it fired on about 16 % of good runs. The check takes about three times the work of the run, and with it the results are those of the halved run, so the same document without the key gives a different answer. Without the key nothing changes but one info on a transient document, `I-RICHARDS-STEP-NOT-JUDGED`: the engine's results are the same bit for bit. Heads are not judged. 3D and solute runs refuse the key. See [the step check](docs/packages/galerkin/richards.md#step-check-step_check).

## 한국어

- `galerkin`, `simcase`: 2D Richards 해석의 시간 단계 오차를 고르면 추정합니다. `solve_richards(..., step_check=True)`와 `flow.richards2d`의 키 `step_check: true`(과도 해석만)는 요청한 단계로 한 번, 모든 단계를 반으로 나눠 한 번 더 풀고, 반분한 해석을 돌려주며, 영역마다의 저장 수량, 태그마다의 누적 유입량, 더해진 물의 깊이의 오차를 추정합니다. 추정이 3 %를 넘으면 엔진은 경고 문장을, 문서는 `W-RICHARDS-STEP-ERROR`를 내고 권하는 단계 수를 말합니다. 이것은 추정이지 답이 틀렸다는 증명이 아니며, 개발 해석에서는 좋은 해석의 16 %쯤에서 울렸습니다. 점검은 해석 작업의 세 배쯤 걸리고, 점검하면 결과는 반분한 해석의 것이므로 키 없는 같은 문서는 다른 답을 냅니다. 키가 없으면 과도 문서에 정보 `I-RICHARDS-STEP-NOT-JUDGED` 하나가 더해질 뿐 바뀌는 것이 없습니다: 엔진의 결과는 비트까지 같습니다. 수두는 판정하지 않습니다. 3D와 용질 해석은 이 키를 거부합니다. [단계 점검](packages/galerkin/richards.md#단계-점검step_check)을 보십시오.
