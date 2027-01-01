# Changed

## English

- `galerkin`: **the Spalart-Allmaras solve no longer lets its pseudo time step shrink through a slow rise of the residual: on the flat plate at ν = 5e-8 on its finest mesh it converges in 18 steps instead of 188.** After three rises of the step control in a row with the residual at or below 1e-2, the CFL number is raised to at least 1e3 until a step is undone (at most three times). With the first cell height 0.275 times as large, the solve failed in 400 steps and now converges in 24. The converged flow is unchanged, and its wall friction is not usable: on these meshes it alternates from one wall edge to the next by about ±18 to ±33 % with or without the rule, and the solve warns of it. On the registered plate at ν = 2e-7 the finest mesh takes 14 steps instead of 20, within 1e-8 of the converged state. Steps are bit-identical where the rule does not act; `solve_rans_k_omega_sst_2d` is unchanged. `RansConvergenceError` now also says whether the rule acted, each block's last residual and place, and what to change. [RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **Spalart-Allmaras 풀이가 잔차의 느린 오름 때문에 의사 시간 간격을 계속 줄이지 않습니다. 가장 고운 메시의 ν = 5e-8 평판에서 188단계 대신 18단계에 수렴합니다.** 잔차가 1e-2 이하인 채로 걸음 제어값이 세 번 연달아 오르면, 단계가 되돌려질 때까지 CFL 수를 적어도 1e3으로 올립니다(최대 세 번). 첫 셀 높이를 0.275배로 한 메시에서는 400단계에서 실패하던 풀이가 24단계에 수렴합니다. 수렴한 유동은 그대로이고 그 벽 마찰은 쓸 수 없습니다. 이 메시들에서 표면 마찰은 규칙이 있든 없든 벽 모서리마다 약 ±18–±33 %씩 번갈아 튀고, 풀이가 이를 경고합니다. ν = 2e-7의 등록 평판은 가장 고운 메시에서 20단계 대신 14단계이고 수렴 상태와 1e-8 안입니다. 규칙이 작동하지 않는 곳의 단계는 비트까지 같고, `solve_rans_k_omega_sst_2d`는 그대로입니다. `RansConvergenceError`는 이제 규칙이 작동했는지, 블록마다의 마지막 잔차와 자리, 바꿀 것도 말합니다. [RANS](packages/galerkin/rans.md).
