# Fixed

## English

- `galerkin`: the porous flow and poroelasticity solvers refine each step in double-double arithmetic instead of `np.longdouble`, so the residual is the same on every platform. On Windows and on macOS on ARM long double is plain double: there the fluid balance of the undrained gate B3 read 5.6e-9 (macOS on ARM) for its bound of 1e-10. The storage of the last step on the right-hand side is computed the same way, since its rounding over a small time step enters the balance. B3 now reads 2.4e-14 (Linux), and at most 3.8e-14 with the mesh renumbered at random. [Darcy flow](docs/packages/galerkin/porous_flow.md).

## 한국어

- `galerkin`: 다공성 유동과 다공 탄성 해석기가 각 단계를 `np.longdouble` 대신 double 두 개의 쌍으로 정밀화하므로 잔차가 모든 플랫폼에서 같습니다. Windows와 ARM의 macOS에서는 long double이 그냥 double이라서, 비배수 관문 B3의 유체 수지가 한계 1e-10에 대해 5.6e-9(ARM의 macOS)였습니다. 오른쪽 항의 지난 단계 저장량도 같은 방식으로 계산합니다. 그 반올림이 작은 시간 간격으로 나뉘어 수지에 들어가기 때문입니다. 지금 B3은 2.4e-14(리눅스), 메시 번호를 무작위로 바꾸어도 최대 3.8e-14입니다. [다르시 유동](packages/galerkin/porous_flow.md).
