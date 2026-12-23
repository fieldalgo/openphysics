# Added

## English

- Studio: the 2D physics page runs species transport (`species.transport2d`), steady or in time: it edits each species' diffusion coefficient, each reaction's rate constants (a unit that does not match the reaction's order is refused at its row), the advection velocity, the temperature, one condition per boundary and species, the stabilization, the element size and, in time, the initial concentrations, the study times and the time stepping, and keeps Arrhenius records, a flow block and per-region values as written. It colours by each species, lists every boundary with every species, draws each species' amount over time, opens the shipped tube and channel and a tube filling up, and asks before a run whose estimate (in time its fast end) is above 120 s. [Studio: 2D physics](docs/packages/simcase/workspace.md#species-transport-on-the-2d-page).

## 한국어

- Studio: 2D 물리 화면이 화학종 수송(`species.transport2d`)을 정상 또는 시간에 따라 돌립니다. 화학종마다 확산 계수, 반응마다 속도 상수(반응 차수와 맞지 않는 단위는 그 행에서 거절), 이류 속도, 온도, 경계와 화학종마다 조건 하나, 안정화, 요소 크기, 시간 해석에서는 초기 농도, 해석 시각, 시간 걸음을 고치고, 아레니우스 기록, 유동 블록, 영역별 값은 적힌 그대로 둡니다. 화학종마다 색을 칠하고, 모든 경계와 모든 화학종을 나열하며, 시간에 따른 화학종 총량을 그리고, 배포된 관과 채널, 채워지는 관을 열며, 추정(시간 해석에서는 가장 빠른 경우)이 120초를 넘는 실행은 먼저 묻습니다. [Studio: 2D 물리](packages/simcase/workspace.md#2d-화면의-화학종-수송).
