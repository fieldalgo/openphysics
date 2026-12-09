# Added

## English

- galerkin: **the grounded bottom of the grounded-rectangle panel solvers can be split into x bands.** `panel_electrostatics.solve_grounded_rectangle_ground_bands` and `solve_grounded_corner_rectangle_ground_bands` return the edges result of `solve_grounded_rectangle_edges` and `solve_grounded_corner_rectangle_edges` bit for bit, plus each bottom band's current Gram and signed current for 1–64 `ground_breaks` in m. The bands integrate the solver's own cosine series of the bottom density in closed form and sum to the whole bottom within 1e-12. Against a volume reference on a microstrip and a coupled microstrip, every band entry is within the reference's uncertainty (largest 3.4e-4 of the band scale); the pre-registered verdict is withheld because the reference missed its own 1e-6 self-checks (band sum 1.6e-5, mirror 1.1e-5). Existing solvers and results are unchanged. [Panel electrostatics, ground-plane bands](docs/packages/galerkin/panel_electrostatics.md#ground-plane-bands).

## 한국어

- galerkin: **아래 접지 직사각형 패널 계산기의 아래 접지면을 x 구간으로 나눌 수 있습니다.** `panel_electrostatics.solve_grounded_rectangle_ground_bands`와 `solve_grounded_corner_rectangle_ground_bands`는 `solve_grounded_rectangle_edges`, `solve_grounded_corner_rectangle_edges`의 변 전류 결과를 비트 단위로 그대로 돌려주고, `ground_breaks`(m, 1–64개)로 나눈 아래 접지면 구간마다 전류 Gram과 부호 있는 전류를 더합니다. 구간 값은 계산기 자신의 아래 접지면 밀도 코사인 급수를 닫힌 꼴로 적분한 것이며 구간 합은 전체와 1e-12 안에서 같습니다. 마이크로스트립과 결합 마이크로스트립의 체적 기준과 비교하면 모든 구간 항목이 기준의 불확도 안에 있습니다(최대 구간 척도의 3.4e-4). 다만 기준이 자체 검사 1e-6을 맞추지 못해(구간 합 1.6e-5, 좌우 대칭 1.1e-5) 사전 기준의 판정은 보류했습니다. 기존 계산기와 결과는 바뀌지 않습니다. [패널 정전기, 접지면 구간](packages/galerkin/panel_electrostatics.md#접지면-구간).
