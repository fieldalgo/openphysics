# Added

## English

- Studio: the 3D view runs **Stokes and Navier–Stokes flow** (`flow.stokes3d`, `flow.navier_stokes3d`): velocities and tractions per boundary, the body force and the fluid values set on screen; a solve process that Cancel ends, at most 10,000 tetrahedra (the Python API and the command line have no such bound) with an estimate of memory and a time range shown first, and one confirmation for a solve estimated above 2 minutes; |u|, u_x, u_y, u_z and p on the surface; a cut with the P2 velocity and arrows of the in-plane velocity; per-boundary flow rates and forces, the mass and force balances. [Studio: steady flow](docs/packages/simcase/studio_3d.md#steady-flow-stokes-and-navierstokes).
- Studio: a 3D cut's legend gives its quantity's unit (it said K for every quantity).

## 한국어

- Studio: 3D 보기가 **스토크스와 나비에–스토크스 유동**(`flow.stokes3d`, `flow.navier_stokes3d`)을 실행합니다. 경계마다 속도와 표면력, 체적력, 유체 값을 화면에서 정하고, 취소로 끝낼 수 있는 풀이 프로세스에서 사면체 10,000개까지 풀며(Python API와 명령줄에는 이런 한도가 없음) 먼저 메모리 추정과 시간 범위를 보여 주고, 2분을 넘을 것으로 추정되는 풀이는 한 번 확인을 받습니다. 표면의 |u|, u_x, u_y, u_z, p, P2 속도와 면 안 속도 화살표가 있는 단면, 경계별 유량과 힘, 질량과 힘의 수지를 줍니다. [Studio: 정상 유동](packages/simcase/studio_3d.md#정상-유동스토크스와-나비에스토크스).
- Studio: 3D 단면의 범례가 그 양의 단위를 씁니다(모든 양에 K라고 썼습니다).
