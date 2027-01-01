# Changed

## English

- `galerkin`: **`solve_rans_spalart_allmaras_2d` and `solve_rans_k_omega_sst_2d` now warn when the wall shear alternates from one wall edge to the next.** On the finest flat-plate mesh at ν = 5e-8 the skin friction alternated over 93 % of the plate by about ±18 % of its local value (±33 % with a thinner first cell) with no warning; the mesh twice as coarse was smooth. A `RansResolutionWarning` now names the place, the number of edges and the size, and says that single-edge values there, and means over neighbouring edges, are not usable. It also warns on the finest mesh of the registered plate at ν = 2e-7 (about ±3 % over 79 % of the plate). The cause is not known. [RANS](docs/packages/galerkin/rans.md#results).

## 한국어

- `galerkin`: **`solve_rans_spalart_allmaras_2d`와 `solve_rans_k_omega_sst_2d`가 벽 전단이 벽 모서리마다 번갈아 튈 때 경고합니다.** ν = 5e-8의 가장 고운 평판 메시에서 표면 마찰은 경고 없이 판의 93 %에 걸쳐 국소 값의 약 ±18 %씩(첫 셀이 더 얇으면 ±33 %) 번갈아 튀었고, 두 배 성긴 메시는 매끈했습니다. 이제 `RansResolutionWarning`이 자리, 모서리 수, 크기를 말하고, 그곳의 한 모서리 값과 이웃 모서리의 평균을 쓸 수 없다고 말합니다. 등록 평판의 가장 고운 메시(ν = 2e-7)에서도 경고합니다(판의 79 %에서 약 ±3 %). 까닭은 모릅니다. [RANS](packages/galerkin/rans.md#결과).
