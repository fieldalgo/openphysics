# Changed

## English

- `galerkin`: `velocity_block="two_level"` of the 3D Navier–Stokes GMRES solvers is advised only up to a cell Reynolds number `rho U h / mu` of about 12.5. On a duct it needed fewer iterations than the single V-cycle on all 7 rows up to 12.5 and more on 9 of 11 rows above, up to 6.1 times at 25; in time, started at 18.8, it stopped at step 2 where the V-cycle converged. After a two-level solve, a GMRES stall now also suggests `velocity_block=None`. With `mass_density` 0 (Stokes flow) neither the stall nor the no-convergence message of `solve_navier_stokes_3d` advises raising the Reynolds number, and the transient stall does not advise a smaller time step. The docs add the duct timings (the direct solve is the faster up to 9,363 unknowns there; on the manufactured case the crossing lies between 2,984 and 16,908) and a viscosity-contrast study (`schur_complement="pressure_mass"` up to 1e3, `solver="direct"` at 1e6). [Inertia and which solver to pick](docs/packages/galerkin/navier_stokes3d.md#velocity-block-two_level).

## 한국어

- `galerkin`: 3D Navier–Stokes GMRES 풀이의 `velocity_block="two_level"`은 셀 Reynolds 수 `rho U h / mu`가 약 12.5 이하일 때만 권합니다. 덕트에서 12.5까지는 7행 모두 단일 V-cycle보다 반복 수가 적었고, 그 위에서는 11행 중 9행에서 많았으며 25에서는 6.1배였습니다. 시간 풀이에서 18.8로 시작하면 V-cycle이 수렴한 곳에서 2단계에 멈췄습니다. 두 수준 풀이 뒤의 GMRES 정체 메시지는 이제 `velocity_block=None`도 권합니다. `mass_density`가 0이면(Stokes 유동) `solve_navier_stokes_3d`의 정체 메시지와 수렴 실패 메시지가 Reynolds 수를 올리라고 권하지 않고, 과도 풀이의 정체 메시지는 더 작은 시간 간격을 권하지 않습니다. 문서에 덕트 시간(거기서는 미지수 9,363개까지 직접 풀이가 더 빠르며, 제조해 사례의 교차점은 2,984개와 16,908개 사이)과 점성 대비 연구(1e3까지 `schur_complement="pressure_mass"`, 1e6에서는 `solver="direct"`)를 더했습니다. [관성과 풀이 고르기](packages/galerkin/navier_stokes3d.md#속도-블록-two_level).
