# Fixed

## English

- `galerkin`: **`solve_mhd_flow` and `solve_mhd_flow_3d` refuse a flow that nothing holds.** Where the velocity conditions left the liquid free to move as a whole, and the current that such a motion drives was zero (along a uniform field, or across it between insulating walls), they returned an arbitrary velocity, up to 1e21 m/s, without a word. They now raise a `ValueError` that names the motion, and also where the current is so weak that the solve loses the velocity in rounding. A motion that the field does hold, through electrodes or conducting walls, is solved as before with the same bits. [MHD flow](docs/packages/galerkin/mhd.md).

## 한국어

- `galerkin`: **`solve_mhd_flow`와 `solve_mhd_flow_3d`가 아무것도 막지 않는 유동을 거부합니다.** 속도 조건이 액체가 통째로 움직이게 남겨 두고 그 운동이 일으키는 전류도 0이면(고른 자기장을 따르거나, 절연 벽 사이에서 가로지를 때) 임의의 속도를, 많게는 1e21 m/s까지 말없이 돌려줬습니다. 이제 그 운동의 이름을 알리는 `ValueError`를 내고, 전류가 너무 약해 풀이가 속도를 반올림으로 잃을 때도 거부합니다. 전극이나 전도 벽을 거쳐 자기장이 실제로 막는 운동은 전과 같은 비트로 풉니다. [자기 유체 유동](packages/galerkin/mhd.md).
