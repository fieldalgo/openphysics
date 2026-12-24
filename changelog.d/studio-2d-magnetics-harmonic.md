# Added

## English

- `simcase` Studio: **the 2D magnetics page (until now Transient magnetics) also runs `em.eddy_current2d` and `em.induction_heating_axisymmetric`, and shows the core loss.** It edits the frequency, peak currents and phases, and material values, and draws |A|, |J| and the largest |B| in a period at each frequency, the core loss density, the temperature, and the loss, resistance and inductance against frequency. A transient run with a `core_loss` block shows its loss, window and settling. Loss laws, flux walls of the two types and thermal conditions are read only. With `?lang=ko` the page is in Korean. Records of the existing types are unchanged. [2D magnetics](docs/packages/simcase/workspace.md#2d-magnetics).
- `simcase`: `eddy_current2d_mesh`, `solve_eddy_current2d`, `induction_heating_axisymmetric_mesh` and `solve_induction_heating_axisymmetric`, the mesh and the solve of the two types apart.

## 한국어

- `simcase` Studio: **2D 자기 화면(지금까지의 과도 자기)이 `em.eddy_current2d`와 `em.induction_heating_axisymmetric`도 실행하고 철손을 보여 줍니다.** 주파수, 전류의 최댓값과 위상, 재료 값을 고치고, 주파수마다 |A|, |J|, 한 주기의 |B| 최댓값과 철손 밀도, 온도, 그리고 주파수에 대한 손실·저항·인덕턴스를 그립니다. `core_loss` 블록이 있는 시간 영역 실행은 손실과 쓴 구간, 정착 정도를 보여 줍니다. 손실 법칙, 두 형식의 자속 벽과 열 조건은 읽기만 합니다. `?lang=ko`이면 화면이 한국어로 나옵니다. 기존 형식의 기록은 바뀌지 않습니다. [2D 자기](packages/simcase/workspace.md#2d-자기).
- `simcase`: 두 형식의 메시와 풀이를 따로 부르는 `eddy_current2d_mesh`, `solve_eddy_current2d`, `induction_heating_axisymmetric_mesh`, `solve_induction_heating_axisymmetric`.
