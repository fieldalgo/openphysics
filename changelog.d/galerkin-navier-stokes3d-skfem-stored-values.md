# Added

## English

- `galerkin`: `tests/galerkin/test_crosscheck_skfem_navier_stokes3d.py` compares `solve_navier_stokes_3d` with stored scikit-fem 12.0.2 Taylor–Hood values on two cases without body force or traction data: developing duct flow at Re 50 and a smooth-lid cavity at Re 100. The meshes are matched by hash. Measured differences are 2.6e-15 and 1.1e-11 of the velocity, against a gate of 1e-10. [Contract and validation](docs/packages/galerkin/navier_stokes3d.md#validation).

## 한국어

- `galerkin`: `tests/galerkin/test_crosscheck_skfem_navier_stokes3d.py`가 `solve_navier_stokes_3d`를 scikit-fem 12.0.2 Taylor–Hood 저장값과 비교합니다. 체적력·traction 자료가 없는 두 사례, 곧 Re 50 발달 덕트 유동과 Re 100 매끈한 덮개 공동입니다. 메시는 해시로 맞춥니다. 측정한 속도 차이는 2.6e-15와 1.1e-11이고 문턱은 1e-10입니다. [계약과 검증](packages/galerkin/navier_stokes3d.md#검증).
