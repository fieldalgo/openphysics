# Added

## English

- galerkin: **modal (TEM) ports for the driven 3D Maxwell solver.** `galerkin.maxwell3d.solve_modal_ports_3d` drives each port in turn with a caller-supplied TEM mode (edge line integrals on any tagged port face, not only axis-perpendicular rectangles), takes the port medium from the touching tetrahedra (vacuum not required, β = k0 √ε_r), returns power-normalized S, the fields of every drive and the relative residuals over a frequency sweep, and assembles the curl-curl and mass matrices once for all frequencies. `tangential_face_mass_3d` exposes the exact tangential Whitney face mass. Whitney edges only; exp(−iωt). Checked against the analytic coax line and stored independent scikit-fem values (max |ΔS| 3.5e-13). The TE10 solvers are unchanged. [Driven 3D field](docs/packages/galerkin/maxwell3d.md).

## 한국어

- galerkin: **구동 3D Maxwell 풀이의 모드(TEM) 포트.** `galerkin.maxwell3d.solve_modal_ports_3d`는 호출자가 준 TEM 모드(축에 수직인 직사각형만이 아니라 태그가 붙은 어떤 포트 면에서든 변 선적분)로 포트를 하나씩 구동하고, 포트 매질을 닿은 사면체에서 정하며(진공 불필요, β = k0 √ε_r), 주파수 스윕의 전력 정규화 S·모든 구동의 장·상대 잔차를 돌려주고, 회전-회전·질량 행렬을 모든 주파수에 한 번만 조립합니다. `tangential_face_mass_3d`는 정확한 접선 Whitney 면 질량을 공개합니다. Whitney 변만, exp(−iωt). 동축 선로 해석해와 독립 scikit-fem 저장값(최대 |ΔS| 3.5e-13)으로 확인했습니다. TE10 풀이는 바뀌지 않았습니다. [구동 3D 장](packages/galerkin/maxwell3d.md).
