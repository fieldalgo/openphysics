# Added

## English

- `galerkin`: **2D viscoelastic flow says when the flow leaves through an edge with no condition.** Such an edge is the stress-free end, `sigma n = 0`, which no fully developed viscoelastic flow has: on one channel the velocity in the last channel height moved by 22 % of the peak speed. `solve_viscoelastic_flow` now issues a `ViscoelasticOutletWarning` naming the tags (`tags`). Giving `traction=(0, 0)` on that tag gives the same flow and states the free end on purpose, without the warning. A fluid at rest does not warn. Results are unchanged. [2D viscoelastic flow](docs/packages/galerkin/viscoelastic_flow2d.md#inputs).

## 한국어

- `galerkin`: **2D 점탄성 유동이 조건 없는 변으로 유동이 나갈 때 알립니다.** 그런 변은 응력 없는 끝 `sigma n = 0`이며, 완전 발달 점탄성 유동은 이 조건을 만족하지 않습니다. 한 채널에서 마지막 채널 높이 안의 속도가 최대 속력의 22 %만큼 벗어났습니다. `solve_viscoelastic_flow`가 이제 그 태그(`tags`)를 밝힌 `ViscoelasticOutletWarning`을 냅니다. 그 태그에 `traction=(0, 0)`을 주면 같은 유동이 나오고 응력 없는 끝을 일부러 정한 것이 되어 경고하지 않습니다. 정지한 유체는 경고하지 않습니다. 결과는 바뀌지 않습니다. [2D 점탄성 유동](packages/galerkin/viscoelastic_flow2d.md#입력).
