# Added

## English

- Studio: the 2D physics page runs **Navier–Stokes flow in time** (`flow.transient_navier_stokes2d`): the type switch keeps the conditions; the initial velocity and the study times (start, step, steps) set on screen, time tables kept as written; a time slider over up to 101 kept instants with |u|, u_x, u_y, p, the velocity's arrows and instantaneous streamlines, each name's flow rate and wall force, the step's residuals; the flow rates over time; the record bounded before the solve. The start-up example names its study step. [Studio: flow in time on the 2D page](docs/packages/simcase/workspace.md#flow-in-time-on-the-2d-page).

- Studio: the shipped example `published_square_cylinder_shedding` does not run on this page: its record (101 instants on 2470 triangles, about 8.99 MB) is above the page's 8 MB, so the run is refused after meshing with the words that it runs from Python (`simcase.run`).

## 한국어

- Studio: 2D 물리 화면이 **시간에 따른 나비에–스토크스 유동**(`flow.transient_navier_stokes2d`)을 실행합니다. 종류를 바꿔도 조건이 남고, 초기 속도와 연구 시각(시작, 간격, 단계 수)을 화면에서 정하며 시간 표는 적힌 그대로 둡니다. 남긴 순간 101개까지의 시간 슬라이더에 |u|, u_x, u_y, p, 속도 화살표와 순간 유선, 이름마다 유량과 벽 힘, 단계의 잔차를 보이고, 시간에 따른 유량을 그리며, 기록은 풀기 전에 한도를 봅니다. 출발 예제는 그 연구 간격을 제목에 적습니다. [Studio: 2D 화면의 시간에 따른 유동](packages/simcase/workspace.md#2d-화면의-시간에-따른-유동).

- Studio: 함께 실린 예제 `published_square_cylinder_shedding`은 이 화면에서 돌지 않습니다. 기록(삼각형 2470개에 순간 101개, 약 8.99 MB)이 화면의 8 MB를 넘어 메싱 뒤에 거부되며, Python(`simcase.run`)에서 돈다고 말합니다.
