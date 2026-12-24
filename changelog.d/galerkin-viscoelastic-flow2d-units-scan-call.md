# Changed

## English

- `galerkin`: **The units scan calls the viscoelastic flow solver on a channel it can solve.** The scan's string-refusal case for `solve_viscoelastic_flow` held no wall and prescribed no velocity, so it judged the refusals of a call that could not converge. It is now a short channel with a prescribed inflow. No number changed. [Viscoelastic flow](docs/packages/galerkin/viscoelastic_flow2d.md).

## 한국어

- `galerkin`: **단위 검사가 점탄성 유동 해석기를 풀 수 있는 채널로 부릅니다.** 검사의 `solve_viscoelastic_flow` 문자열 거부 경우는 벽도 주어진 속도도 없어서, 수렴할 수 없는 호출의 거부를 판정했습니다. 이제 유입을 지정한 짧은 채널입니다. 바뀐 수는 없습니다. [점탄성 유동](packages/galerkin/viscoelastic_flow2d.md).
