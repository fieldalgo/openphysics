# 부분 모델: 거친 모델의 한 부분을 곱게 풀기

[English](../../../../../packages/galerkin/submodel3d.md) | **한국어**

`galerkin.submodel3d`는 거친 해를 이미 구한 물체의 작은 조각을 고운 메시로 다시 풉니다. 조각을 잘라낸 면은 거친 해의 변위(또는 온도)를 그대로 받습니다.
탄성은 `solve_submodel_elasticity_3d`, 정상 열전도는 `solve_submodel_steady_heat_3d`가 맡습니다.

```python
import numpy as np

from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.submodel3d import solve_submodel_elasticity_3d

steel = dict(youngs_modulus=200e9, poisson_ratio=0.3)
whole = QuadraticMesh3D(box_mesh(0.4, 0.05, 0.02, 16, 2, 1))              # a coarse cantilever
clamp = {(int(n), a): 0.0 for n in whole.boundary["x0"] for a in range(3)}
coarse = solve_elasticity_3d(whole, prescribed_displacement=clamp, traction={"x1": (0, 0, -1e6)}, **steel)

box = box_mesh(0.1, 0.05, 0.02, 10, 6, 4)                                 # a finer piece of it, x = 0.1 ... 0.2 m
piece = QuadraticMesh3D(Mesh3D(box.nodes + [0.1, 0, 0], box.tets, tagged_faces=box.tagged_faces))
fine = solve_submodel_elasticity_3d(piece, cut_faces=("x0", "x1"), global_mesh=whole, global_result=coarse, **steel)
print(fine.summary())
print(fine.cuts["x1"].force, fine.cuts["x1"].global_force)                # N, through the cut in both models
print(fine.local.stress.shape)                                            # an ordinary Elasticity3DResult
```

## 입력

- `mesh`는 조각이며 전체 모델과 같은 위치에 있어야 합니다. 두 메시가 맞을 필요는 없습니다. `cut_faces`는 조각의 면 가운데 전체 물체 안쪽에 놓이는 면의 태그입니다.
- `global_mesh`와 `global_result`는 거친 모델과 그 해입니다. 1차와 2차 메시를 섞어도 됩니다.
- 재료, 지지, 하중은 [`solve_elasticity_3d`](elasticity3d.md)나 [`solve_steady_heat_3d`](thermal3d.md)와 같고 조각에만 작용합니다. **전체 모델이 그 자리에 가진
  하중과 지지를 빠짐없이 다시 주십시오.** 직접 준 값은 절단면의 값보다 우선합니다.
- 2차 열전도는 조각을 `QuadraticMesh3D`로 줍니다.

조각에는 구멍이나 필릿처럼 전체 모델에 없는 세부가 있어도 됩니다. 전체 모델은 그 세부 때문에 물체가 물러지는 것을 모르므로 절단면을 더 멀리 두어야 합니다.

## 전체 메시 밖의 절단면 절점

개수, 가장 먼 거리와 그 위치를 알리며 거부합니다. 고운 곡면이 거친 면 밖으로 튀어나온 곳이라면 `outside_distance_limit`(m)를 그 틈보다 조금 크게 주십시오.
그런 절점은 가장 가까운 경계점의 값을 받으며, 결과에 그 개수와 가장 먼 거리가 있습니다.

## 절단면이 충분히 먼가

절단면마다 `cuts[tag]`는 절단면 바로 뒤 사면체의 중심에서 두 모델의 면력 t = σn을 비교합니다.

    relative_traction_difference = sqrt(sum A |t_local - t_global|² / sum A |t_local|²)

`total`은 모든 절단면을 합친 값입니다. `force`, `moment`와 `global_force`, `global_moment`는 면 위에서 면력을 적분한 값이고 `reaction_force`는 그곳 절점 반력의 합입니다.
`stress_ratio`가 1에 가까우면 가장 높은 응력이 절단면에 있다는 뜻입니다. 열전도에서는 법선 열유속과 열량을 같은 방식으로 비교합니다. 두 모델 모두 면력이 없는 절단면의 차이는 `nan`이고, 전체 모델에만
있으면 무한대이며 경고를 냅니다.

**이 수는 오차의 상한이 아닙니다.** 세부에 너무 가까운 절단면, 거친 전체 메시, 거친 조각 메시가 섞여 있고, 그 차이가 알고 싶은 응력에 얼마나 전해지는지는 보여 주지
않습니다.

**절단면이 너무 가까운지 보려면 세부에서 적어도 두 배 멀리 옮겨 최고 응력을 비교하십시오.** 같은 크기의 요소로 더 큰 조각을 하나 더 푼 뒤 다음을 부릅니다.

    change = compare_submodel_stress_3d(near, far, position=points)      # (P, 3) m, 두 조각 모두에 있는 점
    print(change.relative_peak_change)

최고 응력이 받아들일 수 있는 것보다 많이 바뀌면 절단면이 너무 가까웠던 것입니다. 두 가지를 주의하십시오.

- **바뀐 양은 남은 오차가 아닙니다.** 전체 모델에 없는 구멍에서 절단면이 r₁과 r₂에 있으면 r₂에 남은 오차는 대략 변화 / ((r₂/r₁)² − 1)이며, 더 클 수도 있습니다. 구멍 반지름의 5배와
  5.5배에 두면 최고 응력은 1.8 %만 바뀌지만 9.1 % 낮습니다. 5배와 10배에 두면 8.0 % 바뀌고 3.0 %가 남습니다. 이 네 값은 닫힌 형태의 해입니다.
- **바뀌지 않아도 전체 모델은 틀릴 수 있습니다.** 두 조각이 같은 오차를 물려받기 때문입니다.

비틀린 외팔보를 푼 개발 중 결과이며, 점 40개에서 가장 큰 von Mises 응력의 오차를 더 고운 해와 비교한 값입니다.

| 전체 메시 | 가까운 절단면을 옮길 때 변화 | 먼 절단면을 옮길 때 변화 | 가장 먼 절단면의 최고 응력 오차 |
|---|---|---|---|
| 2차, 거친 메시 | 11 % | 0.2 % | 2.8 % |
| 2차, 중간 메시 | 1.1 % | 0.2 % | 0.7 % |
| 2차, 고운 메시 | 2.3 % | 0.2 % | 0.2 % |
| 1차, 거친 메시 | 72 % | 15 % | 87 % |
| 1차, 중간 메시 | 31 % | 4.7 % | 81 % |
| **1차, 고운 메시** | **0.9 %** | **0.2 %** | **55 %** |

마지막 줄은 수렴한 것처럼 보이지만 그렇지 않습니다.

절단면의 차이가 0.3을 넘으면 `SubmodelCutWarning` 경고를 냅니다. 경고가 없어도 결과가 나쁠 수 있습니다. 이 기준은 한 형상을 푼 18번의 결과에
맞춘 것입니다. 전체 모델에 없는 구멍에서는 절단면이 구멍 반지름의 3.8배를 넘으면 경고가 멈추는데, 그때도 최고 응력이 17 % 낮습니다. 비틀린 외팔보를 푼 개발 중 결과는
다음과 같습니다(점 40개에서 모든 응력 성분의 제곱평균제곱근 오차이며, 조각의 메시는 위보다 거칩니다).

| 전체 메시 | 응력 오차, 전체 | 응력 오차, 조각 | 가장 큰 차이 | 경고 |
|---|---|---|---|---|
| 1차, 메시 셋 | 88~102 % | 56~90 % | 0.95~3.9 | 있음 |
| 2차 중간 메시, 먼 절단면 | 3.2 % | 1.5 % | 0.26 | 없음 |
| 2차 중간 메시, 가까운 절단면 | 3.2 % | **4.9 %** | 0.14 | **없음** |

- **절단면이 가까우면 조각이 전체 모델보다 나쁠 수 있으며**, 이 차이로는 드러나지 않습니다.
- **조각은 지나치게 뻣뻣한 전체 모델을 고쳐 주지 못합니다.** 굽힘이 있으면 전체 모델에 2차 사면체를 쓰십시오.

## 검증

**판정 기준은 등록했지만 아직 실행하지 않았습니다.** 개발 중에 가늘어지며 비틀린 외팔보와 가열한 쐐기로 시험했습니다. 쐐기에서 2차 조각의 가장 큰 온도 오차는 1.1 K였습니다. 정확도는
아직 주장하지 않습니다.

## 한계

- 등방성 선형 탄성과 위에 적은 항의 정상 열전도만 다룹니다. 열변형, 접촉, 접합은 없습니다.
- 거친 해는 고치지 않습니다. 조각은 전체 모델에 되돌려 작용하지 않습니다.
- 절단면 자체의 응력은 전체 모델보다 낫지 않습니다.

[탄성](elasticity3d.md) · [정상 열전도](thermal3d.md) · [부분 구조](substructuring3d.md)
