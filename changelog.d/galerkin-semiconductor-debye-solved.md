# Added

## English

- `galerkin`, `simcase`: **A mesh warning from the solved carrier density.** After each converged point, `solve_drift_diffusion` compares, where the bias has made an inversion or accumulation layer (`n + p > 2 |N_D − N_A|`), the cell width along the potential gradient with the local Debye length of the solved density, reports the largest ratio in `solver["debye_cell_ratio"]`, and warns once per sweep above 0.25 with the first such point and a cell size that would do; `semiconductor.steady2d` reports it as `W-DEBYE-MESH`. A MOS capacitor on 0.5 nm cells was up to 16 mV off at 2 V with no warning. The threshold was chosen from the engine's MOS table and confirmed on three MOS cases held out before they ran. The shipped MOS example was warned (20.6 mV off at −1 V): it now has a 20 nm surface layer of 0.5 nm cells and is 0.025 µm wide (per-depth quantities belong to that width), within 0.33 mV at every point. [Resolution check](docs/packages/galerkin/semiconductor.md#resolution-check).

## 한국어

- `galerkin`, `simcase`: **해의 운반자 밀도로 내는 메시 경고.** `solve_drift_diffusion`은 수렴한 점마다, 바이어스가 반전층이나 축적층을 만든 곳(`n + p > 2 |N_D − N_A|`)에서 전위 기울기 방향의 셀 폭을 해의 밀도로 정한 국소 Debye 길이와 비교해, 가장 큰 비를 `solver["debye_cell_ratio"]`로 알리고, 0.25를 넘으면 스윕마다 한 번 그 첫 점과 맞는 셀 크기와 함께 경고합니다. `semiconductor.steady2d`는 이를 `W-DEBYE-MESH`로 알립니다. 0.5 nm 셀의 MOS 커패시터는 2 V에서 경고 없이 16 mV까지 틀렸습니다. 임계값은 엔진의 MOS 표에서 골랐고, 돌리기 전에 따로 둔 MOS 세 경우로 확인했습니다. 제공되는 MOS 예제가 경고되었고(−1 V에서 20.6 mV 틀림), 이제 0.5 nm 셀의 20 nm 표면 층과 0.025 µm 폭(깊이당 양은 그 폭의 값)으로 모든 점에서 0.33 mV 안입니다. [해상도 검사](packages/galerkin/semiconductor.md#해상도-검사).
