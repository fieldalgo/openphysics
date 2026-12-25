# Fixed

## English

- `galerkin`, `simcase`: **large-strain plasticity says when its load steps may be too large.** Where a body turns while it yields, a path of `mechanics.finite_strain_plasticity3d` with few load factors could end tens of per cent off, with hardening too, and nothing said so; the page named perfect plasticity only. When a yielding point turns by more than 5 degrees within one step, or by more than 2 where the solver halved increments, documents now report `W-LOAD-STEPS` and the engine a `LoadStepWarning`. The new `load_step_check: true` solves the path again with every step halved and says how far the end moves. No result changes. On 358 new random paths the warning told 60 of the 62 that were more than 10 % off, the check 61. [Rule and table](docs/packages/simcase/mechanics_finite_plasticity3d.md#the-load-step-warning).

## 한국어

- `galerkin`, `simcase`: **큰 변형 소성이 하중 단계가 너무 클 수 있음을 알립니다.** 물체가 항복하면서 도는 곳이 있으면, 하중 계수가 적은 `mechanics.finite_strain_plasticity3d` 경로의 끝은 경화가 있어도 수십 % 틀릴 수 있었는데 아무 말이 없었고, 문서는 완전 소성만 말했습니다. 이제 항복하는 점이 한 단계에 5도 넘게, 풀이가 증분을 반으로 나눈 경로에서는 2도 넘게 돌면 문서는 `W-LOAD-STEPS`를, 엔진은 `LoadStepWarning`을 냅니다. 새 `load_step_check: true`는 모든 단계를 반으로 나눠 다시 풀어 끝이 얼마나 움직이는지 알립니다. 결과는 바뀌지 않습니다. 새 무작위 경로 358개에서 10 % 넘게 틀린 62개 중 경고가 60개, 확인이 61개를 알렸습니다. [규칙과 표](packages/simcase/mechanics_finite_plasticity3d.md#하중-단계-경고).
