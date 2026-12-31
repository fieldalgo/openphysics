# Added

## English

- `galerkin`, `simcase`: **fixed steps that are too long in a transient conjugate heat run are told.** A fixed TR-BDF2 run takes one step per output interval and nothing controls its error: a plate stepped by 100 s rose by 23.97 K for 21.44 K. The engine now returns each step's embedded error estimate (`step_error_estimate`), and when their sum passes 2.5 % of the temperature range the document warns `W-TIME-STEP` and advises the adaptive steps. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `galerkin`, `simcase`: **과도 공액 열전달 실행의 너무 긴 고정 단계를 알립니다.** 고정 TR-BDF2 실행은 출력 구간마다 한 단계를 가고 그 오차를 아무것도 조절하지 않아서, 100 s 단계로 푼 판이 21.44 K 대신 23.97 K 올랐습니다. 이제 엔진이 단계마다의 내장 오차 어림(`step_error_estimate`)을 돌려주고, 그 합이 온도 폭의 2.5 %를 넘으면 문서가 `W-TIME-STEP`을 내고 적응 단계를 권합니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
