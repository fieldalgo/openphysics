# Fixed

## English

- `galerkin`: the 3D contact, small-strain plasticity (J2, Chaboche, Drucker–Prager), finite-strain plasticity and hyperelastic solvers refuse, before the solve, a part that meets the rest only along a line or at a point and that no support holds, and say how to hold it. The contact solver returned displacements of 2.8e7 m for a 1 mm body hanging on one node; the plasticity solvers returned a turn that depended on the node numbers. Answers of models that are held are bit-identical. [Contact](docs/packages/galerkin/contact3d.md#limits).
- `galerkin.fsi.solve_st_venant_kirchhoff_2d` refuses a separate part of which no edge is held, and names a part that hangs on the rest at a point when it does not converge; `solve_prestressed_modes_3d` without a load no longer names buckling as the cause for a part that nothing holds.

## 한국어

- `galerkin`: 3D 접촉, 소변형 소성(J2, Chaboche, Drucker–Prager), 유한 변형 소성, 초탄성 풀이가 나머지와 선이나 점으로만 만나고 지지가 잡지 않는 부분을 풀기 전에 거부하고, 잡는 방법을 알려 줍니다. 접촉 풀이는 절점 하나에 매달린 1 mm 물체에 2.8e7 m의 변위를 돌려주었고, 소성 풀이는 절점 번호에 따라 달라지는 회전을 돌려주었습니다. 잡혀 있는 모델의 답은 비트까지 같습니다. [접촉](packages/galerkin/contact3d.md#한계).
- `galerkin.fsi.solve_st_venant_kirchhoff_2d`는 잡힌 변이 없는 떨어진 부분을 거부하고, 수렴하지 않으면 나머지에 점 하나로 매달린 부분을 알려 줍니다. 하중이 없는 `solve_prestressed_modes_3d`는 아무것도 잡지 않는 부분의 까닭으로 더는 좌굴을 들지 않습니다.
