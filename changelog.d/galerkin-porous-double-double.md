# Fixed

## English

- `galerkin`: the porous flow and poroelasticity solvers refine each step in double-double arithmetic instead of `np.longdouble`, so the residual is the same on every platform. On Windows and on macOS on ARM long double is plain double: there the fluid balance of the undrained gate B3 read 5.6e-9 (macOS on ARM) for its bound of 1e-10; with the change it reads 2.9e-11 without an extended type. [Darcy flow](docs/packages/galerkin/porous_flow.md).

## 한국어

- `galerkin`: 다공성 유동과 다공 탄성 해석기가 각 단계를 `np.longdouble` 대신 double 두 개의 쌍으로 정밀화하므로 잔차가 모든 플랫폼에서 같습니다. Windows와 ARM의 macOS에서는 long double이 그냥 double이라서, 비배수 관문 B3의 유체 수지가 한계 1e-10에 대해 5.6e-9(ARM의 macOS)였습니다. 바꾼 뒤에는 확장 정밀도 형이 없어도 2.9e-11입니다. [다르시 유동](packages/galerkin/porous_flow.md).
