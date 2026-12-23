# Fixed

## English

- `galerkin`: **transient conjugate heat no longer skips a load pulse without a word.** Near equilibrium the adaptive steps grew past a pulse that fell between two stages; a 20 s source pulse delivered 0 J/m instead of 5000. `time_step` now bounds every step. A load given as a function of time is sampled inside every accepted step, and `LoadResolutionWarning` names the load and the step when it changes there by more than the step saw. [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md#inputs).

## 한국어

- `galerkin`: **과도 공액 열전달이 하중 펄스를 말없이 건너뛰지 않습니다.** 평형 근처에서 적응 단계가 두 소단계 사이에 든 펄스를 넘어 커졌고, 20 s의 열원 펄스가 5000 J/m 대신 0 J/m를 냈습니다. 이제 `time_step`이 모든 단계의 길이를 제한합니다. 시간의 함수로 준 하중은 받아들인 단계마다 그 안에서 계산되고, 그 단계가 본 것보다 크게 바뀌면 `LoadResolutionWarning`이 하중과 단계를 알립니다. [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md#입력).
