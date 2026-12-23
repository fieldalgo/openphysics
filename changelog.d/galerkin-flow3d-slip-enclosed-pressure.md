# Fixed

## English

- `galerkin`: **3D flow with slip walls on every face has a zero-mean pressure.** `solve_stokes_3d`, `solve_navier_stokes_3d` and `solve_transient_navier_stokes_3d` added the zero-mean pressure gauge only when every velocity component was prescribed on the whole boundary. A box with slip walls on every face (the normal component held, the tangential ones free) has no traction that fixes the pressure either, and its pressure came out at an arbitrary level: under a uniform force the mean was −0.16 in Stokes flow and 0.26 in Navier–Stokes flow, where the answer x − 1/2 has mean 0. The gauge is now added whenever the normal velocity is held on every exterior face (a free component counts as lying in the face when its part along the face normal is at most 1e-3), and the three solvers give x − 1/2 to 1e-9. [3D Stokes flow](docs/packages/galerkin/stokes3d.md).

## 한국어

- `galerkin`: **모든 면이 미끄럼 벽인 3D 유동의 압력이 평균 0이 됩니다.** `solve_stokes_3d`, `solve_navier_stokes_3d`, `solve_transient_navier_stokes_3d`는 전 경계에서 속도의 모든 성분을 지정했을 때만 평균 0 압력 게이지를 더했습니다. 모든 면이 미끄럼 벽(법선 성분 고정, 접선 성분 자유)인 상자도 압력을 정하는 견인력이 없는데, 그 압력은 임의의 수준으로 나왔습니다. 균일한 힘 아래 평균이 Stokes 유동에서 −0.16, Navier–Stokes 유동에서 0.26이었습니다. 답 x − 1/2의 평균은 0입니다. 이제 모든 외곽 면에서 법선 속도를 고정하면 게이지를 더하며(자유 성분은 면 법선 방향 부분이 1e-3 이하이면 면 안에 있다고 봄), 세 풀이 모두 x − 1/2을 1e-9 안으로 줍니다. [3D Stokes 유동](packages/galerkin/stokes3d.md).
