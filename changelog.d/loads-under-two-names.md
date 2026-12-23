# Fixed

## English

- `galerkin`, `simcase`: **a load given under two names for the same edges is refused.** A side and a boundary selection on it may hold the same mesh edges. When both were given data, the load was applied twice without a word: tractions in 2D Stokes, Navier–Stokes and transient Navier–Stokes flow and in poroelasticity, fluxes in Darcy flow and poroelasticity, electrodes, current densities and species fluxes in electrochemistry. The error names both and an edge they share, also when they overlap in part. In the porous solvers a flux on an edge of prescribed pressure, and a traction on a component of prescribed displacement, are refused under two names too, as they were under one. If you gave a side and a selection on it the same load, compute those results again. [Stokes flow](docs/packages/galerkin/stokes.md), [porous flow](docs/packages/galerkin/porous_flow.md), [poroelasticity](docs/packages/galerkin/poroelasticity.md), [electrochemistry](docs/packages/galerkin/electrochemistry.md).

## 한국어

- `galerkin`, `simcase`: **같은 변에 두 이름으로 준 하중을 거부합니다.** 옆변과 그 위의 경계 선택은 같은 메시 변을 가질 수 있습니다. 둘 다 데이터를 주면 하중이 아무 말 없이 두 번 걸렸습니다. 2D Stokes·Navier–Stokes·과도 Navier–Stokes 유동과 다공 탄성의 견인력, 다르시 유동과 다공 탄성의 유속, 전기화학의 전극·전류 밀도·화학종 플럭스가 그랬습니다. 오류는 두 이름과 공유한 변 하나를 밝히며, 일부만 겹쳐도 거부합니다. 다공성 풀이에서는 압력을 지정한 변의 유속과 변위를 지정한 성분의 견인력도, 한 이름일 때처럼 두 이름일 때도 거부합니다. 옆변과 그 위의 선택에 같은 하중을 주었다면 그 결과를 다시 계산하십시오. [Stokes 유동](packages/galerkin/stokes.md), [다공성 유동](packages/galerkin/porous_flow.md), [다공 탄성](packages/galerkin/poroelasticity.md), [전기화학](packages/galerkin/electrochemistry.md).
