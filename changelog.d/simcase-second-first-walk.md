# Changed

## English

- `simcase` 2D flow: **the pressure loss of a pipe or channel is printed and saved** (`duct_flow.pressure_loss`), and `flow_pipe_pressure_loss` is a new example of water in a pipe. The only pipe among the examples was creeping flow, which leaves out inertia: with tap water at 1.5 m/s in a 25 mm pipe it gave 82 Pa/m, about a twelfth of the real loss, without a word. A `flow.stokes2d` document whose material gives a `mass_density` now gets `W-LAMINAR-LIMIT` as well, and every creeping run says that it leaves inertia out. [Reynolds number of a pipe or channel](docs/packages/simcase/flow2d.md#reynolds-number-of-a-pipe-or-channel).
- `simcase` `mechanics.plate2d` and `mechanics.shell3d`: the summary and the run's report give the largest von Mises stress of an isotropic section, `maximum_von_mises_stress`. [Results](docs/packages/simcase/mechanics_shell.md#results).
- `simcase` steady heat: a run whose document writes a temperature in `degC` prints the range in degrees Celsius too.
- `physmat`: a power given for a `heat_source_density`, and a mass or a force given for a `gauge_pressure`, are refused with the way to convert them; "Did you mean heat_rate?" named a quantity that no such place takes.

## 한국어

- `simcase` 2D 유동: **관과 채널의 압력 손실을 찍고 저장합니다**(`duct_flow.pressure_loss`). 관 속의 물을 다루는 새 예제 `flow_pipe_pressure_loss`도 있습니다. 예제에 있던 관은 관성을 빼는 느린 유동 하나뿐이어서, 25 mm 관의 수돗물 1.5 m/s로 고치면 실제 손실의 약 12분의 1인 82 Pa/m가 말없이 나왔습니다. 이제 재료에 `mass_density`가 있는 `flow.stokes2d` 문서도 `W-LAMINAR-LIMIT`을 받고, 느린 유동의 실행은 모두 관성을 뺀다고 말합니다. [관이나 채널의 레이놀즈 수](packages/simcase/flow2d.md).
- `simcase` `mechanics.plate2d`와 `mechanics.shell3d`: 등방성 단면의 가장 큰 폰 미제스 응력 `maximum_von_mises_stress`를 요약과 실행 글에 냅니다. [결과](packages/simcase/mechanics_shell.md#결과).
- `simcase` 정상 열: 온도를 `degC`로 적은 문서의 실행은 온도 범위를 섭씨로도 찍습니다.
- `physmat`: `heat_source_density`에 전력을, `gauge_pressure`에 질량이나 힘을 적으면 바꾸는 법을 말하며 거부합니다. 전에는 그 자리가 받지 않는 양을 가리켜 «Did you mean heat_rate?»라고 했습니다.
