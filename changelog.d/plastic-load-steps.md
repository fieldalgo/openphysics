# Added

## English

- `galerkin`, `simcase`: **a plastic path with too few load factors says so.** A steel bar pulled in one go, or a cube pulled and then sheared in a few steps, came out 10 to 27 % off without a sign of it. `galerkin.plastic_steps.estimate_load_step_error` estimates the error at the end by solving the path again with other steps, and `mechanics.plasticity3d` documents report `W-LOAD-STEPS` above 5 %. Saved arrays do not change; a run takes about half as long again, except J2 plasticity under loads that only grow over four or more plastic steps, which is not checked. [Method and limits](docs/packages/galerkin/plastic_steps.md).

## 한국어

- `galerkin`, `simcase`: **하중 계수가 너무 적은 소성 경로는 그렇다고 알립니다.** 한 번에 당긴 강철 막대나 몇 단계로 당긴 뒤 전단한 정육면체가 아무 표시 없이 10~27 % 틀렸습니다. `galerkin.plastic_steps.estimate_load_step_error`가 경로를 다른 단계로 한 번 더 풀어 끝에서의 오차를 추정하고, `mechanics.plasticity3d` 문서는 5 %를 넘으면 `W-LOAD-STEPS`를 냅니다. 저장되는 배열은 바뀌지 않으며, 실행 시간은 절반쯤 늘어나는데, 하중이 네 단계 이상의 소성 단계에 걸쳐 커지기만 하는 J2 소성은 확인하지 않으므로 그대로입니다. [방법과 한계](packages/galerkin/plastic_steps.md).
