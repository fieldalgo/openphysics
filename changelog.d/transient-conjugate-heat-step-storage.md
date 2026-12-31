# Changed

## English

- `galerkin`, `simcase`: **a transient conjugate heat result gives the start state and size of the step that ends at each output, and an inlet's solid part takes its stored heat from it.** `step_start_temperature_at_output` and `step_size_at_output` give, with a part's mass, the heat it stores in that step, which is the storage in `reaction_heat_rate_at_output`. At an inlet's points shared by a wall and the fluid the document kind now takes the walls' stored heat over that step rather than over the time since the previous output, so the inlet's two parts no longer depend on how far apart the outputs are (sparse and dense outputs agree to 7e-5 of the scale). The temperatures are unchanged. [Transient conjugate heat](docs/packages/galerkin/transient_conjugate_heat.md).

## 한국어

- `galerkin`, `simcase`: **과도 공액 열전달 결과가 각 출력에서 끝나는 단계의 시작 상태와 크기를 주고, 입구의 고체 몫이 저장 열을 거기서 셉니다.** `step_start_temperature_at_output`과 `step_size_at_output`에 부분의 질량을 곱하면 그 단계에 저장하는 열, 곧 `reaction_heat_rate_at_output` 속의 저장이 됩니다. 문서 종류는 벽과 유체가 함께 닿는 입구 점에서 벽의 저장 열을 앞 출력 뒤의 시간 대신 그 단계로 세므로, 입구의 두 몫이 더 이상 출력 간격에 달려 있지 않습니다(성긴 출력과 촘촘한 출력이 척도의 7e-5 안에서 같음). 온도는 그대로입니다. [과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md).
