# Fixed

## English

- `galerkin`: **transient conjugate heat no longer skips a load pulse without a word.** Near equilibrium the adaptive steps grew past a pulse that fell between two stages; a 20 s source pulse delivered 0 J/m instead of 5000. `time_step` now bounds every step. A load given as a function of time is sampled inside every accepted step, and `LoadResolutionWarning` names the load and the step when it changes there by more than the step saw. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md#inputs).
- `galerkin`: **conjugate heat transfer warns when one velocity moves a solid too.** A constant velocity moved every region with `rho_c > 0`. A plastic wall beside water was carried with the flow, which gave a 36.3 K wall rise where the resting wall rises 42.6 K. `AdvectedRegionsWarning` (steady and transient) now names the regions one velocity moves; give the fluid its own velocity (`{region: velocity}`, transient) or the solid `rho_c = 0` (steady). [2D conjugate heat transfer](docs/packages/galerkin/conjugate_heat.md#inputs).
- `galerkin`: **transient conjugate heat steps every output interval.** An interval shorter than 1e-14 of the run's span was skipped, so with output times 0, 1e-3 s, 1 s, 1e12 s the state at 1e-3 s was the initial one. The end of an interval is now judged against the float spacing there. A step that ends an interval lands on its time exactly.
- `galerkin`: **a defaulted time parameter receives the time.** In transient conjugate heat, `u(x, y, t=0.0)` and `Q(p, t=0.0)` were taken as frozen and evaluated at t = 0. A positional parameter named `t` or `time` after the required ones now receives the time.
- `galerkin`: **the excursion check of transient conjugate heat errs neither way.** An explicit zero source or zero flux no longer turns the warning off. The data's range now spans the prescribed temperatures and ambients at every stage time, so a wall that oscillates between the output times is no longer taken for an overshoot.

## 한국어

- `galerkin`: **과도 공액 열전달이 하중 펄스를 말없이 건너뛰지 않습니다.** 평형 근처에서 적응 단계가 두 소단계 사이에 든 펄스를 넘어 커졌고, 20 s의 열원 펄스가 5000 J/m 대신 0 J/m를 냈습니다. 이제 `time_step`이 모든 단계의 길이를 제한합니다. 시간의 함수로 준 하중은 받아들인 단계마다 그 안에서 계산되고, 그 단계가 본 것보다 크게 바뀌면 `LoadResolutionWarning`이 하중과 단계를 알립니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md#입력).
- `galerkin`: **공액 열전달이 고체까지 움직이는 속도를 경고합니다.** 상수 속도는 `rho_c > 0`인 모든 영역을 움직였습니다. 물 옆의 플라스틱 벽이 유동에 실려 가서, 정지한 벽이면 42.6 K인 벽 상승이 36.3 K로 나왔습니다. 이제 `AdvectedRegionsWarning`(정상, 과도)이 속도 하나가 움직이는 영역을 알립니다. 유체에 따로 속도를 주거나(과도의 `{영역: 속도}`) 고체에 `rho_c = 0`을 주십시오(정상). [2D 공액 열전달](packages/galerkin/conjugate_heat.md#입력).
- `galerkin`: **과도 공액 열전달이 모든 출력 구간을 계산합니다.** 실행 길이의 1e-14보다 짧은 구간은 건너뛰었으므로, 출력 시각이 0, 1e-3 s, 1 s, 1e12 s이면 1e-3 s의 상태가 초기 상태였습니다. 이제 구간의 끝은 그곳의 부동소수 간격으로 판단합니다. 구간을 끝내는 단계는 그 시각에 정확히 닿습니다.
- `galerkin`: **기본값이 있는 시간 매개변수도 시간을 받습니다.** 과도 공액 열전달에서 `u(x, y, t=0.0)`와 `Q(p, t=0.0)`는 고정된 것으로 보고 t = 0에서 계산했습니다. 이제 필수 매개변수 다음의 `t` 또는 `time`이라는 위치 매개변수는 시간을 받습니다.
- `galerkin`: **과도 공액 열전달의 벗어남 검사가 어느 쪽으로도 틀리지 않습니다.** 0으로 준 열원이나 열유속은 더 이상 경고를 끄지 않습니다. 자료 범위는 이제 모든 소단계 시각의 지정 온도와 주위 온도를 포함하므로, 출력 시각 사이에서 진동하는 벽을 넘침으로 보지 않습니다.
