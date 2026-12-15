# Added

## English

- `galerkin`: `galerkin.navier_stokes3d.solve_navier_stokes_3d`, steady incompressible Navier–Stokes flow on Taylor–Hood (P2–P1) tetrahedra. It takes the inputs, boundary conditions, pressure gauge and refusals of `solve_stokes_3d` plus `mass_density` and `initial_velocity`. The solver runs Picard (Oseen) steps, then Newton with the exact Jacobian to a normalized residual of 1e-10, with sparse LU up to 300,000 unknowns. It returns `NavierStokes3DResult`: the 3D Stokes fields plus `newton_residuals` and `iteration_count`. Validated against a manufactured flow and a steady Beltrami (Ethier–Steinman) flow (orders 3/2/2), against Stokes at zero density (identical), and against an exact extruded Poiseuille flow (2.4e-15). The Jacobian matches central differences (2.5e-16), and Newton converges quadratically. [Contract and validation](docs/packages/galerkin/navier_stokes3d.md).

## 한국어

- `galerkin`: Taylor–Hood(P2–P1) 사면체 위 3D 정상 비압축성 Navier–Stokes 유동 `galerkin.navier_stokes3d.solve_navier_stokes_3d`를 더했습니다. 입력, 경계 조건, 압력 게이지, 거부는 `solve_stokes_3d`와 같고, `mass_density`와 `initial_velocity`를 더 받습니다. 풀이는 Picard(Oseen) 단계를 밟은 뒤 정확 Jacobian Newton으로 정규화 잔차 1e-10까지 갑니다. 선형계는 희소 LU로 풀며 미지수 300,000까지 받습니다. 결과 `NavierStokes3DResult`에는 3D Stokes 필드와 `newton_residuals`, `iteration_count`가 담깁니다. 검증은 다음과 같습니다. 제조해와 정상 Beltrami(Ethier–Steinman) 유동에서 차수 3/2/2를 얻었습니다. 밀도 0에서는 Stokes와 같고, 압출 Poiseuille 정확해와는 2.4e-15 안에서 맞습니다. Jacobian은 중앙 차분과 2.5e-16 안에서 맞고, Newton은 2차로 수렴합니다. [계약과 검증](packages/galerkin/navier_stokes3d.md).
