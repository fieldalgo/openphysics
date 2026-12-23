# Fixed

## English

- `galerkin`, `simcase`: **the contact force of a pair is that pair's alone.** When one body was in several contact pairs, `contact_force` (3D) and `contact_force_per_depth` (2D) of every pair held the force of all of the body's pairs together: a pair that did not touch reported the force of its neighbour. All 2D and 3D contact solvers and the documents `mechanics.contact2d` and `mechanics.contact3d` were affected. The nodal forces, pressures and displacements were right and are unchanged, and so are results in which no body is in two pairs. [3D contact](docs/packages/galerkin/contact3d.md#results), [2D contact](docs/packages/galerkin/contact2d.md#results).

## 한국어

- `galerkin`, `simcase`: **접촉 쌍의 합력은 이제 그 쌍만의 힘입니다.** 한 물체가 여러 접촉 쌍에 들어 있으면 쌍마다 `contact_force`(3D)와 `contact_force_per_depth`(2D)에 그 물체의 모든 쌍의 힘이 더해져 있었습니다. 닿지 않은 쌍이 이웃 쌍의 힘을 보고했습니다. 2D·3D 접촉 풀이기 모두와 `mechanics.contact2d`, `mechanics.contact3d` 문서가 해당됩니다. 절점 힘, 압력, 변위는 옳았고 바뀌지 않으며, 두 쌍에 든 물체가 없는 결과도 그대로입니다. [3D 접촉](packages/galerkin/contact3d.md#결과), [2D 접촉](packages/galerkin/contact2d.md#결과).
