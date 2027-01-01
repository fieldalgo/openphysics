# Fixed

## English

- Studio: the species transport page's time estimate in time counts the least steps the engine takes, from the new `simcase.species_transport2d_least_steps` (8 per study interval with adaptive steps, galerkin's `MAX_STEP_SHARE`; one with fixed steps), at 3e-5 s per triangle and step, at or below every run measured: 8,000 triangles and 100 intervals now estimate 192 s (205 s real, 64 s before), so Run asks first. The `mmol/cm^3` factor of the page's unit table is 1000 mol/m^3 (it was 1; no setter used the factor), and a test compares the table with physmat's units. The temperature's sign is judged on the absolute temperature, as the reader judges it: 0 degC and -10 degC are taken, -300 degC is refused as -26.85 K, below 0 K. [Studio: 2D physics](docs/packages/simcase/workspace.md#species-transport-on-the-2d-page), [species transport](docs/packages/simcase/species_transport2d.md#mesh-once-solve-on-it-python).

## 한국어

- Studio: 화학종 수송 화면의 시간 해석 추정이 엔진이 적어도 밟는 걸음 수를 셉니다. 새 `simcase.species_transport2d_least_steps`에서 얻으며(적응 걸음이면 galerkin의 `MAX_STEP_SHARE`로 시각 간격마다 8걸음, 고정 걸음이면 한 걸음), 삼각형과 걸음마다 3e-5초로 잰 모든 실행 이하입니다. 삼각형 8,000개, 간격 100개는 이제 192초로 추정하므로(실제 205초, 전에는 64초) Run이 먼저 묻습니다. 화면 단위 표의 `mmol/cm^3` 배율은 1000 mol/m^3입니다(1이었음; 그 배율을 쓰는 설정은 없었음). 표를 physmat 단위와 비교하는 시험을 더했습니다. 온도의 부호는 읽는 쪽처럼 절대 온도로 판단합니다: 0 degC와 -10 degC를 받고, -300 degC는 -26.85 K로 0 K 아래라 거절합니다. [Studio: 2D 물리](packages/simcase/workspace.md#2d-화면의-화학종-수송), [화학종 수송](packages/simcase/species_transport2d.md#격자를-한-번-만들고-그-위에서-풀기python).
