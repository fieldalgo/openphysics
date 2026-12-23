# Fixed

## English

- `galerkin`: **a 2D species rate of even order no longer consumes a negative concentration.** A power `c^a` is continued oddly, `c |c|^(a-1)`, and a result that falls below zero by more than 1e-3 of its largest concentration warns with `NegativeConcentrationWarning`. [2D species transport](docs/packages/galerkin/species_transport.md).
- `galerkin`: **a 2D steady species solve no longer returns a root with clearly negative concentrations when a positive one is found.** It restarts Newton from the composition a closed batch of the volume reactions reaches and keeps the less negative root; A + B → 2B now gives B up to 1.007 instead of between −0.014 and 0.014. [2D species transport](docs/packages/galerkin/species_transport.md).
- `galerkin`, `simcase`: **a 2D steady species solve refuses a consumption of order 0 as the only sink of a species by name.** It runs at a fixed rate whatever the level, so balanced against a source or a flux it returned its start; `undetermined_levels` takes the reaction orders. [2D species transport](docs/packages/galerkin/species_transport.md).
- `galerkin`: **a 2D species flux, mass transfer or surface reaction on a boundary whose concentration is prescribed is refused by name, the same tag included.** It was ignored: a flux 5 on a prescribed side left the field unchanged. [2D species transport](docs/packages/galerkin/species_transport.md).
- `galerkin`: **a 2D steady species fed only by a source or by the volume reactions starts at its well-mixed level, not at zero.** 2A → 0 with a source and A → B, 2B → 0 were refused with "the line search found no decrease"; they now converge to the reference. [2D species transport](docs/packages/galerkin/species_transport.md).
- `galerkin`: **a 2D transient species run bounds its adaptive steps and takes `breakpoint_times`.** `time_step_limit` defaults to `MAX_STEP_SHARE` (1/8) of each output interval, and no step crosses a breakpoint; a 1 s source pulse in outputs [0, 10] added nothing and is now added (exactly with its breakpoints). [2D species transport](docs/packages/galerkin/species_transport.md).
- `simcase`: **species.transport2d reports a negative concentration as `W-NEGATIVE-CONCENTRATION`.** galerkin's `NegativeConcentrationWarning` reached a document run only as a Python warning, without a code, so `simcase run --strict` did not refuse it. It is now `W-NEGATIVE-CONCENTRATION` at `physics.<name>.species.<species>`. [species.transport2d](docs/packages/simcase/species_transport2d.md).

## 한국어

- `galerkin`: **2D 화학종의 짝수 차수 속도가 더는 음의 농도를 소비하지 않습니다.** 거듭제곱 `c^a`를 홀함수 `c |c|^(a-1)`로 이어 계산하고, 결과가 가장 큰 농도의 1e-3보다 더 0 아래로 내려가면 `NegativeConcentrationWarning`으로 경고합니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
- `galerkin`: **2D 정상 화학종 해석이 양의 근을 찾으면 더는 뚜렷이 음인 농도의 근을 돌려주지 않습니다.** 체적 반응의 닫힌 회분 반응기가 도달하는 조성에서 Newton을 다시 시작하고 덜 음인 근을 남깁니다. A + B → 2B는 이제 −0.014에서 0.014 사이가 아니라 1.007까지의 B를 줍니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
- `galerkin`, `simcase`: **2D 정상 화학종 해석은 차수 0인 소비가 화학종의 유일한 빠져나갈 곳이면 이름을 대며 거부합니다.** 수준과 상관없이 고정된 속도로 진행하므로, 원천이나 플럭스와 균형을 이루면 해석이 시작값을 돌려주었습니다. `undetermined_levels`는 반응 차수를 받습니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
- `galerkin`: **농도를 지정한 경계에 준 2D 화학종의 플럭스, 물질 전달, 표면 반응은 같은 태그라도 이름을 대며 거부합니다.** 전에는 무시되어, 지정한 변에 준 플럭스 5가 장을 바꾸지 않았습니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
- `galerkin`: **원천이나 체적 반응으로만 공급되는 2D 정상 화학종은 0이 아니라 완전 혼합 수준에서 시작합니다.** 원천이 있는 2A → 0과 A → B, 2B → 0은 "the line search found no decrease"로 거부되었으나, 이제 기준해로 수렴합니다. [2D 화학종 수송](packages/galerkin/species_transport.md).
- `galerkin`: **2D 과도 화학종 해석은 적응 스텝에 한도를 두고 `breakpoint_times`를 받습니다.** `time_step_limit`의 기본값은 출력 구간마다 `MAX_STEP_SHARE`(1/8)이고, 어떤 스텝도 중단점을 넘지 않습니다. 출력 [0, 10] 안의 1 s 원천 펄스는 아무것도 더하지 않았으나 이제 더해집니다(중단점을 주면 정확히). [2D 화학종 수송](packages/galerkin/species_transport.md).
- `simcase`: **species.transport2d가 음의 농도를 `W-NEGATIVE-CONCENTRATION`으로 알립니다.** galerkin의 `NegativeConcentrationWarning`은 문서 실행에 코드 없는 Python 경고로만 전해졌으므로 `simcase run --strict`가 거부하지 않았습니다. 이제 `physics.<이름>.species.<화학종>`의 `W-NEGATIVE-CONCENTRATION`입니다. [species.transport2d](packages/simcase/species_transport2d.md).
