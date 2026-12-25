# Fixed

## English

- `galerkin`: **2D sliding contact of two bodies of very different stiffness settles: the complementarity constant is taken per contact pair, from the pair's softer body.** The four sliding solvers of `galerkin.contact2d` tested their sets with one constant from the stiffest body's modulus, so with a softer slave 1e4 times apart the frictional set iteration cycled. Two blocks 1e6 times apart now settle with either body as slave or master, and a steel pair beside a pair 1e4 times softer gives the soft pair's force as if solved alone; results with equal moduli are bit-identical. The finite-strain solvers keep one constant; their convergence error now says when a pair's slave is the stiffer body and that making the softer body the slave helps up to a ratio of about 1e3. [Constant per pair](docs/packages/galerkin/contact2d.md#complementarity-constant-per-contact-pair-2026-12-25).

## 한국어

- `galerkin`: **강성이 아주 다른 두 몸체의 2D 미끄러짐 접촉이 수렴합니다: 상보 상수를 접촉 쌍마다, 그 쌍의 무른 몸체에서 잡습니다.** `galerkin.contact2d`의 미끄러짐 풀이기 넷은 가장 단단한 몸체의 영률로 잡은 상수 하나로 집합을 시험했고, 1e4배 무른 slave에서 마찰 집합 반복이 순환했습니다. 이제 1e6배 차이 나는 두 블록이 어느 쪽이 slave이든 수렴하고, 강철 쌍 옆에 둔 1e4배 무른 쌍도 혼자 풀었을 때와 같은 힘을 냅니다; 영률이 같은 결과는 비트까지 같습니다. 유한 변형 풀이기는 상수 하나를 그대로 씁니다; 그 수렴 오류는 이제 쌍의 slave가 더 단단한 몸체일 때 그렇다고 알리고, 무른 몸체를 slave로 두면 강성비 1e3쯤까지 도움이 된다고 알립니다. [쌍마다의 상수](packages/galerkin/contact2d.md#접촉-쌍마다의-상보-상수-2026-12-25).
