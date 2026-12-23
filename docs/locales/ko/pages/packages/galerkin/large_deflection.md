# 선형 해로 보는 큰 처짐

[English](../../../../../packages/galerkin/large_deflection.md) | **한국어**

선형 이론은 물체의 처짐이 그 늘어남을 바꾸는 것을 빼놓습니다. 끝이 안으로 움직일 수 없는 띠는 굽으면서 뻣뻣해지고 당긴 막대도
그렇습니다. 얕은 아치는 하중을 받으면 물러지다가 뒤집힙니다. 회전이 1보다 훨씬 작을 때 일어나며, 선형 해에는 아무 표시가
없습니다. `galerkin.large_deflection`은 선형 풀이를 많아야 한 번 더 해서 이를 추정합니다. 결과를 바꾸지 않으며, 풀이 함수가 스스로
부르지 않습니다.

```python
import numpy as np
from galerkin.elasticity import solve_elasticity
from galerkin.large_deflection import estimate_large_deflection
from galerkin.mesh import rectangle_mesh

mesh = rectangle_mesh(0.1, 0.005, 80, 4)                                    # 양 끝 고정
held = {(int(k), c): 0.0 for side in ("left", "right") for k in np.unique(mesh.boundary_edges[side]) for c in (0, 1)}
steel = {"youngs_modulus": 200e9, "poisson_ratio": 0.3}
result = solve_elasticity(mesh, plane="stress", prescribed_displacement=held, traction={"top": (0.0, -60e6)}, **steel)
found = estimate_large_deflection(mesh, result.displacement, plane="stress", prescribed_displacement=held, **steel)
found.ratio, found.second_solve                                             # 0.69, True
```

선형 처짐은 두께의 1.27배이고, 참 처짐은 그 0.69배쯤입니다. `Mesh3D`에는 `plane`을 주지 않습니다. 1차 셀, 등방 재료(수나
`{영역 이름: 값}`), 방향이 변하지 않는 하중, 0으로 잡은 지지만 됩니다.

## 방법

선형 해를 u, 그 변형률을 ε라 하면 선형 이론이 버리는 변형률은 η = ½ ∇uᵀ∇u입니다. η를 고유변형률로, 지지를 0으로 놓은 두 번째 선형
풀이가 η를 가장 많이 풀어 주는 변위 v를 줍니다. 자유롭게 미끄러지는 끝은 η를 모두 풀어 줍니다. U = ∫ ε·D·ε라 하면

```
C3 = ∫ ε·D·η / U        K4 = ∫ (η + ε(v))·D·(η + ε(v)) / U + C3²
a − 1 + 3 C3 a² + 2 K4 a³ = 0
```

이고, 첫 양의 근 a가 큰 변형 이론의 처짐과 선형 처짐의 비입니다. `inf`는 근이 없다는 뜻입니다. 하중이 없는 상태에서 편
초기 후좌굴 전개(Koiter, 1945)이며 맞춘 상수는 없습니다.

3|C3| + 2(∫ η·D·η / U + C3²)가 0.1보다 작거나(풀이 없이 알 수 있는 값입니다) 가장 큰 처짐이 평균 두께 2 부피/겉넓이의 3분의 1보다
작으면 두 번째 풀이를 하지 않고 1.0을 돌려줍니다. 그래서 뭉툭한 물체와 작은 처짐에는 풀이 시간의 약 4 %가 들고, 그보다 크게
처지는 가는 물체에는 첫 풀이만큼이 더 듭니다. 변위 미지수가 300,000개를 넘으면 두 번째 풀이를 하지 않고 `ratio`는 `None`입니다.

문서는 그 시간을 요약의 `timing.wall_time`에 `large_deflection_check`로, 기록에 한 줄로 남깁니다. 필요한 확인을 하지 못했으면
`W-SMALL-STRAIN`으로 알립니다. 회전이나 변형률을 이미 알렸으면 이 확인을 하지 않습니다.

## 검증

같은 메시의 `solve_hyperelastic_3d`와 비교했습니다. 띠의 길이는 두께 t의 20배, 판은 20 × 20 t입니다.

| 경우 | 선형 처짐 / t | 참 비율 | 추정 |
|---|---|---|---|
| 양 끝을 고정한 띠 | 0.33 / 0.67 / 1.33 / 2.67 | 0.96 / 0.87 / 0.71 / 0.53 | 0.96 / 0.87 / 0.70 / 0.52 |
| 한 끝이 미끄러지는 같은 띠 | 0.69 / 2.7 | 0.96 / 0.78 | 0.96 / 0.70 |
| 고정한 정사각 판 | 0.45 / 0.89 | 0.98 / 0.93 | 0.99 / 0.93 |
| 높이 1.5 t인 얕은 아치, 누름 | 0.26 / 0.65(뒤집힘) | 1.31 / 3.39 | 1.29 / 3.35 |
| 같은 아치, 위로 당김 | 0.26 / 1.05 | 0.85 / 0.64 | 0.85 / 0.64 |
| 세게 당기며 굽힌 외팔보 | 2.1 | 0.22 | 0.39 |
| 좌굴 가까이 누르며 굽힌 외팔보 | 1.0 | 1.8 | 5.5 |
| 외팔보 | 2.1 / 10.3 / 31 | 0.99 / 0.83 / 0.46 | 1.00 / 1.00 / 1.00 |

시험: `tests/galerkin/test_large_deflection.py`, `tests/simcase/test_small_strain_diagnostic.py`.

## 한계

- **크게 도는 외팔보에는 1을 줍니다.** 처짐이 줄어드는 까닭이 늘어남이 아니라 끝의 회전이기 때문입니다. 문서는 회전도 따로
  판단합니다([작은 변형률 이론](../simcase/mechanics_elasticity3d.md#작은-변형률-이론)).
- **모형 전체에 진폭 하나입니다.** 에너지 대부분을 가진 단단한 부분 옆에서 늘어나는 얇은 부분은 묻힙니다.
- 2가 넘는 값은 "여러 배"라는 뜻일 뿐입니다. 물체가 좌굴에 가깝거나 뒤집힙니다.
- 열응력에는 쓸 수 없습니다. 양 끝을 고정하고 좌굴 온도를 넘게 가열한 띠도 1.0이 나옵니다. 팽창이 굽힘을 가리기 때문입니다.
- 움직이는 지지, 면을 따라 도는 압력, 쉘과 판에는 쓸 수 없습니다.
- 굽기에 너무 성긴 셀에서는 처짐이 작게 나오고 그 효과도 작게 나옵니다: [지나치게 뻣뻣한 1차 요소](stress_recovery.md)를 보십시오.
