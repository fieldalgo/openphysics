# Fixed

## English

- `galerkin`: **3D Navier–Stokes with `solver="gmres"` converges on a fluid at rest.** The continuity residual is measured against |B| (|u| + the momentum's velocity scale) instead of |B| |u| alone, which at rest is only the linear solve's error: a fluid at rest under a traction stagnated near a normalized residual of 1e-2 and was refused. [3D Navier–Stokes](docs/packages/galerkin/navier_stokes3d.md).

## 한국어

- `galerkin`: **`solver="gmres"`의 3D Navier–Stokes가 정지한 유체에서 수렴합니다.** 연속 방정식 잔차를 |B| |u|만이 아니라 |B| (|u| + 운동량의 속도 척도)에 대해 잽니다. 정지 상태에서 |B| |u|는 선형 풀이의 오차일 뿐이어서, 견인력을 받는 정지 유체가 정규화 잔차 1e-2 근처에서 정체해 거부되었습니다. [3D Navier–Stokes](packages/galerkin/navier_stokes3d.md).
