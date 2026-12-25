# Fixed

## English

- `galerkin`: **the 3D species engine has the 2D engine's refinements, and no longer returns wrong answers without a word.** A steady reaction A + B → 2B returned a negative root (B down to −0.254) with no warning; a source pulse from 5 to 5.4 s in outputs 0 and 10 s added nothing; a flux pulse likewise; a velocity switched on for 0.02 s of every second gave 0.632 where the 2D engine gives 0.902; and the run's balance left out what the held nodes take up at the first instant. Now a clearly negative steady root is solved again from the batch composition, a negative concentration warns (`NegativeConcentrationWarning`), the time data are sampled within every step, an adaptive step is at most `MAX_STEP_SHARE` of its output interval, `time_step_limit` and `breakpoint_times` are taken, and the balance has `first_instant_inflow`, as in 2D. [3D species transport](docs/packages/galerkin/species_transport3d.md).

## 한국어

- `galerkin`: **3D 화학종 엔진이 2D 엔진의 보완을 갖추어, 더 이상 아무 말 없이 틀린 답을 내지 않습니다.** 정상 반응 A + B → 2B가 음의 근(B가 −0.254까지)을 경고 없이 돌려주었고, 출력 0과 10 s 사이 5~5.4 s의 원천 펄스는 아무것도 더하지 않았으며, 플럭스 펄스도 그랬고, 매초 0.02 s 켜지는 속도는 2D 엔진의 0.902 대신 0.632를 냈고, 계산의 수지는 처음 순간에 지정 절점이 받아들이는 양을 빠뜨렸습니다. 이제 뚜렷이 음인 정상 근은 회분 조성에서 다시 풀고, 음의 농도는 경고하며(`NegativeConcentrationWarning`), 시간 자료를 스텝마다 표본하고, 적응 스텝은 출력 구간의 `MAX_STEP_SHARE` 이하이며, `time_step_limit`과 `breakpoint_times`를 받고, 수지에 `first_instant_inflow`가 있습니다(2D와 같음). [3D 화학종 수송](packages/galerkin/species_transport3d.md).
