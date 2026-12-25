# Fixed

## English

- `galerkin`, `simcase`: **3D transient eddy currents get the electric field of poor conductors right.** `solve_transient_eddy_current_3d` left the gradient part of the vector potential in a conductor to rounding when its conductivity was very small or the step very long. The electric field and the losses there could be wrong by a factor of 300 without a word, and so could the voltage of a conductor driven by a current. That part is now checked by itself after every step and solved for alone where needed, in the direct solve, with saturable iron and with `hx-pcg`. Direct solves that were right are unchanged to the last bit. Conductors that touch with conductivities more than 1e12 apart give a `ConductorPotentialWarning`, also in the circuit-coupled solve. [Formulation](docs/packages/galerkin/transient_eddy_current_3d.md#formulation).

## 한국어

- `galerkin`, `simcase`: **3D 과도 와전류가 전도율이 낮은 도체의 전기장을 바르게 구합니다.** `solve_transient_eddy_current_3d`는 전도율이 아주 낮거나 걸음이 아주 길면 도체 안 벡터 퍼텐셜의 기울기 성분을 반올림에 맡겼습니다. 그곳의 전기장과 손실이 아무 말 없이 300배까지 틀릴 수 있었고, 전류로 구동하는 도체의 전압도 그랬습니다. 이제 걸음마다 이 성분을 따로 검사하고 필요하면 따로 풉니다. 직접 풀이, 포화 철심, `hx-pcg`에 모두 적용합니다. 전에 맞던 직접 풀이는 마지막 비트까지 같습니다. 맞닿은 도체의 전도율이 1e12배 넘게 다르면 회로에 연결한 풀이에서도 `ConductorPotentialWarning`이 알립니다. [정식화](packages/galerkin/transient_eddy_current_3d.md#정식화).
