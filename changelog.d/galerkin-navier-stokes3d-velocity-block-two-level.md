# Added

## English

- `galerkin`: `solve_navier_stokes_3d(..., solver="gmres", velocity_block="two_level")` and the same keyword on `solve_transient_navier_stokes_3d` use a P2 → P1 two-level cycle for the velocity block, with flexible GMRES outside. At the finest meshes it about halves the mean GMRES iterations of the single V-cycle: 68.75 against 127.5 on the manufactured case at n = 16. The wall time at n = 16 is 0.62 of the V-cycle's. It gives the same solutions as the direct solve, within 3.2e-9. It is not the default: the counts still grow with the mesh, and the registered growth gate is not met on three of four cases. `velocity_block=None` (the default) gives the same bytes as before. [Contract and validation](docs/packages/galerkin/navier_stokes3d.md#velocity-block-two_level).

## 한국어

- `galerkin`: `solve_navier_stokes_3d(..., solver="gmres", velocity_block="two_level")`와 `solve_transient_navier_stokes_3d`의 같은 키워드는 속도 블록에 P2 → P1 두 수준 순환을 쓰고, 바깥은 flexible GMRES입니다. 가장 고운 메시에서 단일 V-cycle의 평균 GMRES 반복 수를 약 절반으로 줄입니다: 제조해 사례 n = 16에서 68.75 대 127.5. n = 16의 경과 시간은 V-cycle의 0.62배입니다. 해는 직접 풀이와 3.2e-9 안에서 같습니다. 기본값은 아닙니다: 반복 수가 아직 메시에 따라 늘고, 네 사례 중 셋에서 등록한 증가 문턱을 넘지 못했습니다. `velocity_block=None`(기본)은 이전과 같은 바이트를 냅니다. [계약과 검증](packages/galerkin/navier_stokes3d.md#속도-블록-two_level).
