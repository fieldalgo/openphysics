# Changed

## English

- `galerkin`: **transient conjugate heat bounds its steps by `time_step_limit` and takes `breakpoint_times`.** The parameter `time_step` of the unreleased first version is renamed `time_step_limit` (no alias), and its default is no longer unbounded: an adaptive step is at most `MAX_STEP_SHARE` (1/8) of the output interval it lies in, as in the 2D species engine. A fixed run still takes one step per output interval by default. No step crosses a time of `breakpoint_times`, and the data at a breakpoint are evaluated one-sided (`1e-9` of the step inside it); a transient flow result's stored times are breakpoints. The result reports `time_step_limit` (per output interval) and `probe_cut_steps`. Runs with data constant in time are the same to the bit as with `time_step` = 1/8 of the interval before (13 runs). [2D transient conjugate heat transfer](docs/packages/galerkin/transient_conjugate_heat.md#inputs).

## 한국어

- `galerkin`: **과도 공액 열전달이 `time_step_limit`으로 단계를 제한하고 `breakpoint_times`를 받습니다.** 출시되지 않은 첫 판의 `time_step`은 `time_step_limit`으로 이름이 바뀌었고(별칭 없음), 기본값은 더 이상 제한이 없지 않습니다. 2D 화학종 엔진처럼 적응 단계는 그 단계가 든 출력 구간의 `MAX_STEP_SHARE`(1/8) 이하입니다. 고정 실행은 여전히 기본으로 출력 구간마다 한 단계를 씁니다. 어떤 단계도 `breakpoint_times`의 시각을 건너지 않고, 중단점의 자료는 한쪽 극한(단계의 `1e-9` 안쪽)에서 계산합니다. 과도 유동 결과의 저장 시각은 중단점입니다. 결과는 `time_step_limit`(출력 구간마다)과 `probe_cut_steps`를 보고합니다. 시간에 따라 바뀌지 않는 자료의 실행은 전에 `time_step`을 구간의 1/8로 준 것과 비트까지 같습니다(실행 13개). [2D 과도 공액 열전달](packages/galerkin/transient_conjugate_heat.md#입력).
