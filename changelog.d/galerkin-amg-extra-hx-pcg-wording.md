# Fixed

## English

- `galerkin`: without PyAMG, `solve_magnetostatics_3d(..., solver="hx-pcg")` and `solve_eddy_current_3d(..., solver="hx-pcg")` now raise `AMGUnavailableError` naming `solver="hx-pcg"`; the message named `preconditioner="amg"`, an option of the steady 3D heat solve. The `galerkin[amg]` extra's comment and the [third-party](docs/third-party.md) entry for PyAMG now list the hx-pcg iterations as its users, and the [3D magnetostatics](docs/packages/galerkin/magnetostatics_3d.md) and [3D eddy current](docs/packages/galerkin/eddy_current_3d.md) pages state the error.

## 한국어

- `galerkin`: PyAMG가 없을 때 `solve_magnetostatics_3d(..., solver="hx-pcg")`와 `solve_eddy_current_3d(..., solver="hx-pcg")`가 내는 `AMGUnavailableError`가 이제 `solver="hx-pcg"`를 알려 줍니다. 전에는 정상 3D 열 풀이의 옵션인 `preconditioner="amg"`를 알렸습니다. `galerkin[amg]` extra 주석과 PyAMG의 [제3자 소프트웨어](third-party.md) 항목이 hx-pcg 반복도 쓴다고 적고, [3D 정자기](packages/galerkin/magnetostatics_3d.md)·[3D 와전류](packages/galerkin/eddy_current_3d.md) 문서가 그 오류를 적습니다.
