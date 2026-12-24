# Fixed

## English

- `galerkin`: **3D contact of two bodies of very different stiffness settles: the complementarity constant is taken per contact pair, from the pair's softer body.** The large-sliding solvers and `solve_frictional_contact_3d` scaled every node by the stiffest body's modulus, so with one body 1e4 times stiffer the line search cycled and no step settled. Two blocks 1e6 times apart now settle with both bodies as slave or master; three stacked blocks (a steel pair and a pair 1e4 times softer) settle where the old constant did not; results with equal moduli or one elastic body are bit-identical. A stiff body with a soft layer on its contact face is still scaled by its stiff modulus. [Constant per pair](docs/packages/galerkin/contact3d.md#complementarity-constant-per-contact-pair-2026-12-24).

## 한국어

- `galerkin`: **강성이 아주 다른 두 몸체의 3D 접촉이 자리 잡습니다: 상보 상수를 접촉 쌍마다, 그 쌍의 무른 몸체에서 잡습니다.** 대미끄러짐 풀이기와 `solve_frictional_contact_3d`는 모든 노드를 가장 단단한 몸체의 영률로 맞췄고, 한 몸체가 1e4배 단단하면 선 탐색이 맴돌아 어떤 걸음도 자리 잡지 않았습니다. 이제 1e6배 차이 나는 두 블록이 어느 쪽이 slave이든 자리 잡고, 쌓은 세 블록(강철 쌍과 1e4배 무른 쌍)도 옛 상수로는 안 되던 것이 자리 잡습니다; 영률이 같거나 탄성 몸체가 하나인 결과는 비트까지 같습니다. 접촉면에 무른 층이 붙은 단단한 몸체는 여전히 단단한 영률로 맞춰집니다. [쌍마다의 상수](packages/galerkin/contact3d.md#접촉-쌍마다의-상보-상수2026-12-24).
