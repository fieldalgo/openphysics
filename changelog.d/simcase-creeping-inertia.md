# Added

## English

- `simcase`: **`flow.stokes2d` and `flow.stokes3d` say when the inertia they leave out matters.** In a step, an orifice or a sudden widening a creeping flow misses 6 to 10 % of the pressure drop at a Reynolds number of 10 and 19 to 29 % at 30, and nothing said so. If the material gives a `mass_density`, the run now judges it from the solved field and warns with `W-CREEPING-INERTIA`; the summary's `inertia_check` gives the number, or why a flow is not judged. A long straight duct stays silent at any Reynolds number. Tested on 12 shapes after the limit was fixed: none of 183 flows was more than 5 % off in silence, none less than 1 % off was warned about. No result changes. [What creeping flow leaves out](docs/packages/simcase/flow2d.md#inertia-that-creeping-flow-leaves-out).

## 한국어

- `simcase`: **`flow.stokes2d`와 `flow.stokes3d`가 뺀 관성이 중요할 때 알립니다.** 계단, 오리피스, 갑자기 넓어지는 관에서 느린 흐름은 레이놀즈 수 10에서 압력 강하의 6–10 %, 30에서 19–29 %를 놓치는데 아무 말이 없었습니다. 이제 재료에 `mass_density`가 있으면 풀린 장에서 판단해 `W-CREEPING-INERTIA`로 경고하고, 요약의 `inertia_check`에 그 숫자나 판단하지 않은 까닭을 적습니다. 긴 곧은 덕트는 레이놀즈 수와 상관없이 조용합니다. 한계를 정한 뒤 다른 모양 12가지로 시험했습니다. 흐름 183개 가운데 5 % 넘게 틀리고도 조용한 것은 없었고, 1 % 미만으로 틀린 것에 경고한 것도 없었습니다. 결과는 바뀌지 않습니다. [느린 흐름이 빼는 관성](packages/simcase/flow2d.md#느린-흐름이-빼는-관성).
