# Added

## English

- `simcase`: **`flow.navier_stokes2d` documents: steady Navier–Stokes flow** on the same 2D and axisymmetric region documents as `flow.stokes2d`, with a `mass_density` for every fluid material, solved with galerkin's Picard-then-Newton iteration from the Stokes flow. The summary adds `newton_residuals` and `iteration_count`; an iteration that does not converge is refused at the physics entry with its steps. Example `flow_lid_cavity.json`: the lid-driven cavity at Re 100, whose centre-line minimum velocity −0.214 U is within 1.5 % of Ghia, Ghia & Shin (1982) ([details](docs/packages/simcase/flow2d.md#navierstokes-flownavier_stokes2d)).

## 한국어

- `simcase`: **`flow.navier_stokes2d` 문서: 정상 Navier–Stokes 유동**을 `flow.stokes2d`와 같은 2D·축대칭 영역 문서에 유체 재료마다 `mass_density`를 더해, Stokes 유동에서 시작하는 galerkin의 Picard→Newton 반복으로 풉니다. 요약에 `newton_residuals`와 `iteration_count`가 더해지고, 수렴하지 않는 반복은 단계 수를 밝혀 물리 항목에서 거부합니다. 예제 `flow_lid_cavity.json`: Re 100 뚜껑 구동 공동이며, 중심선 최소 속도 −0.214 U는 Ghia, Ghia & Shin(1982)과 1.5 % 안입니다([자세히](packages/simcase/flow2d.md#navierstokesflownavier_stokes2d)).
