# Added

## English

- `simcase` Studio: **Darcy flow in time on the 2D physics page.** `flow.darcy_transient2d` documents open, are edited and run on the 2D physics page (the drained layer with a falling top pressure ships as an example; **Problem types → Darcy flow in time (storage)** opens it). The tree adds the storage coefficient, the initial pore pressure, the time integration and even study times. A **Time** slider shows the fields, arrows, boundary rows and values at an instant, and **Over time** draws each named boundary's outward flow rate against time; a transient run's record (`time` and per-instant `steps`, a field computed from the vector with `of_vector`) keeps the fields of at most 101 instants and every instant of the history and values, and a run whose record would exceed 8 MB is refused before solving with its estimated size. Every number is `simcase.run`'s. The kind is no longer refused as headless. [Workspace: porous media on the 2D page](docs/packages/simcase/workspace.md#porous-media-on-the-2d-page).

## 한국어

- `simcase` Studio: **2D 물리 화면의 시간에 따른 다르시 유동.** `flow.darcy_transient2d` 문서를 2D 물리 화면에서 열고 고치고 실행합니다(위쪽 압력이 떨어지는 배수층을 예제로 배포; **Problem types → Darcy flow in time (storage)**로 엽니다). 트리에 저류 계수, 초기 간극 수압, 시간 적분, 고른 해석 시간이 더해집니다. **Time** 슬라이더는 한 순간의 장, 화살표, 경계 행, 값을 보이고, **Over time**은 이름이 있는 경계마다 바깥 방향 유량을 시간에 따라 그립니다. 시간에 따른 실행의 기록(`time`과 순간별 `steps`, `of_vector`로 벡터에서 계산하는 장)은 장을 많아야 101개 순간까지, 이력과 값은 모든 순간을 남기며, 기록이 8 MB를 넘을 실행은 풀기 전에 추정 크기와 함께 거부합니다. 모든 수는 `simcase.run`의 것입니다. 이 종류는 더 이상 헤드리스로 거부되지 않습니다. [작업 공간: 2D 화면의 다공성 매질](packages/simcase/workspace.md#2d-화면의-다공성-매질).
