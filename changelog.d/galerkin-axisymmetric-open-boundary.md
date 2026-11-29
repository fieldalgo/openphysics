# Added

## English

- `galerkin`: **Axisymmetric electrostatics in open space.** `solve_electrostatics` and `capacitance_matrix` take `open_boundary=<edge tag>` with `coordinate_system="axisymmetric"`. The tagged arc on a sphere centred on the axis, or on a hemisphere ending on an insulated or grounded plane, is closed by the exact Dirichlet-to-Neumann map of the homogeneous exterior (a Legendre series), with `V -> 0` at infinity. No ground is needed, and the charge at infinity is reported as `charge["infinity"]`. Compared with a first-order Robin condition, which errs by 2e-2 for an off-centre sphere at R = 2.5 a, it leaves only the discretisation error. Validated against the isolated sphere, the sphere above a ground plane (image series) and the isolated disk 8 eps0 a. Without `open_boundary` nothing changes. [Open space](docs/packages/galerkin/electrostatics_open_boundary.md).

## 한국어

- `galerkin`: **개방 공간의 축대칭 정전기.** `solve_electrostatics`와 `capacitance_matrix`가 `coordinate_system="axisymmetric"`과 함께 `open_boundary=<변 태그>`를 받습니다. 축에 중심을 둔 구면, 또는 절연·접지 평면에서 끝나는 반구면 위의 그 호를, 균질한 바깥의 정확한 Dirichlet-to-Neumann 사상(Legendre 급수)으로 닫으며 무한대에서 `V -> 0`입니다. 접지가 필요 없고, 무한대의 전하는 `charge["infinity"]`로 보고합니다. 1차 Robin 조건은 R = 2.5 a에서 중심을 벗어난 구에 2e-2의 오차를 내지만, 이 방법에는 이산화 오차만 남습니다. 고립 구, 접지 평면 위의 구(영상 급수), 고립 원판 8 eps0 a로 검증했습니다. `open_boundary`가 없으면 아무것도 바뀌지 않습니다. [개방 공간](packages/galerkin/electrostatics_open_boundary.md).
