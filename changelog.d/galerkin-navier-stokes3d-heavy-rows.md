# Changed

## English

- `galerkin`: the 3D Navier–Stokes page now records the rows that CI does not run (defined only with `OPENPHYSICS_NS3D_HEAVY=1`). The finest-pair orders to n = 16 meet every gate: manufactured 3.03 / 1.98 / 2.92 and 3.03 / 1.98 / 2.93, Beltrami 3.00 / 2.00 / 2.09 and 3.53 / 2.43 / 2.06. It also gives the solver's size and time: 115,700 unknowns took 49 min and 9.2 GiB with one BLAS thread, so the direct factorization, not the 300,000-unknown limit, sets the practical size. [Contract and validation](docs/packages/galerkin/navier_stokes3d.md#rows-ci-does-not-run).

## 한국어

- `galerkin`: 3D Navier–Stokes 문서에 CI가 돌리지 않는 행(`OPENPHYSICS_NS3D_HEAVY=1`일 때만 정의)을 적었습니다. n = 16까지의 마지막 쌍 차수는 모든 문턱을 충족합니다. 제조해는 3.03 / 1.98 / 2.92와 3.03 / 1.98 / 2.93, Beltrami는 3.00 / 2.00 / 2.09와 3.53 / 2.43 / 2.06입니다. 솔버의 크기와 시간도 적었습니다. BLAS 1 스레드로 미지수 115,700에 49분, 9.2 GiB가 들었습니다. 따라서 실용 크기는 300,000 미지수 한도가 아니라 직접 인수분해가 정합니다. [계약과 검증](packages/galerkin/navier_stokes3d.md#ci가-돌리지-않는-행).
