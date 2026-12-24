# Added

## English

- `galerkin`, `simcase`: **an end of impedance ρc that sends sound back is reported.** It takes in plane waves only: above the cut-on of a duct 53, 29 and 15 % of the first cross shape came back at 1.05, 1.2 and 1.5 times that frequency, in silence. `solve_acoustic_pressure_3d` raises `AcousticEndWarning` from 5 %, also when the end is in the near field of a step; `acoustics.pressure3d` reports `W-ABSORBING-GUIDE`. No result changes. [Rule and limits](docs/packages/galerkin/wave_cells.md#the-impedance-ρc-at-the-end-of-a-duct).

## 한국어

- `galerkin`, `simcase`: **소리를 돌려보내는 임피던스 ρc의 끝을 알립니다.** 이런 끝은 평면파만 흡수합니다. 덕트의 차단 주파수 위에서는 첫 가로 모양의 53, 29, 15 %가 그 주파수의 1.05, 1.2, 1.5배에서 말없이 돌아왔습니다. `solve_acoustic_pressure_3d`는 5 %부터 `AcousticEndWarning`을 내며, 끝이 단차의 근접장 안에 있을 때도 알립니다. `acoustics.pressure3d`는 `W-ABSORBING-GUIDE`를 냅니다. 결과는 바뀌지 않습니다. [규칙과 한계](packages/galerkin/wave_cells.md#덕트-끝의-임피던스-ρc).
