# Changed

## English

- galerkin: **a study of the 3D Navier–Stokes GMRES preconditioner, with a negative result for pressure convection–diffusion (PCD)**. No option or limit changes.
  - With the velocity block solved exactly, PCD keeps its iteration counts flat on open flows.
  - With the engine's V-cycle it is no better than LSC in a developing duct, and it is worse on the enclosed lid cavity at Re 400. The velocity block limits the counts, so PCD is not added.
  - The same section reports stretched cells: both iterative solvers stop with their convergence error beyond about 4:1.
  - It also reports `solve_stokes_3d(solver="minres-amg")` at 1,550,115 and 2,152,761 unknowns: 6.70 and 9.49 GiB, measured with the refusal limit raised in the measuring process only.
  - The scripts are `studies/navier_stokes3d_pcd.py` and `studies/flow3d_stretched_and_size.py`. [3D Navier–Stokes](docs/packages/galerkin/navier_stokes3d.md#schur-approximations-stretched-cells-and-size-studies-not-gates).

## 한국어

- galerkin: **3D Navier–Stokes GMRES 전처리기 연구와 압력 대류–확산(PCD)의 부정 결과**. 옵션도 한계도 바뀌지 않습니다.
  - 속도 블록을 정확히 풀면 PCD는 열린 흐름에서 반복 수가 늘지 않습니다.
  - 엔진의 V-cycle로는 발달 덕트에서 LSC보다 낫지 않고, Re 400의 닫힌 뚜껑 구동 공동에서는 더 나쁩니다. 반복 수를 제한하는 것은 속도 블록이므로 PCD는 넣지 않았습니다.
  - 같은 절에 늘린 셀 결과가 있습니다. 두 반복 풀이 모두 약 4:1을 넘으면 수렴 오류로 멈춥니다.
  - `solve_stokes_3d(solver="minres-amg")`를 미지수 1,550,115개와 2,152,761개에서 측정한 결과도 있습니다. 6.70 GiB와 9.49 GiB이며, 거부 한계는 측정 프로세스 안에서만 올렸습니다.
  - 스크립트는 `studies/navier_stokes3d_pcd.py`와 `studies/flow3d_stretched_and_size.py`입니다. [3D Navier–Stokes](packages/galerkin/navier_stokes3d.md#슈어-근사-늘린-셀-크기연구이며-관문-아님).
