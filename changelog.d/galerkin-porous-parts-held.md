# Fixed

## English

- `galerkin.porous_flow`, `galerkin.poroelasticity` and the documents `flow.darcy2d`, `flow.darcy_transient2d` and `mechanics.poroelasticity2d` refuse, before the solve, a separate part of the mesh whose pressure level nothing sets, and a part of a porous skeleton that no support holds. They name the part. Such models returned pressures up to 2.6e15 Pa and displacements up to 6.9e9 m. A transient step in which the storage of a closed part is lost in rounding is refused too; it read 728 Pa for 5 Pa. Answers of other models are bit-identical. [Porous flow](docs/packages/galerkin/porous_flow.md#refusals).

## 한국어

- `galerkin.porous_flow`, `galerkin.poroelasticity`와 문서 `flow.darcy2d`, `flow.darcy_transient2d`, `mechanics.poroelasticity2d`가 압력의 기준이 없는 떨어진 부분과, 지지가 잡지 않는 다공성 골격의 부분을 풀기 전에 거부하고 어느 부분인지 알려 줍니다. 그런 모델에 2.6e15 Pa까지의 압력과 6.9e9 m까지의 변위를 돌려주었습니다. 닫힌 부분의 저장이 반올림에 묻히는 과도 단계도 거부합니다. 전에는 5 Pa가 728 Pa로 나왔습니다. 다른 모델의 답은 비트까지 같습니다. [다공성 유동](packages/galerkin/porous_flow.md#거부).
