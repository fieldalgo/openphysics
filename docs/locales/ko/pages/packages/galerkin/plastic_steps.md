# 소성 경로의 하중 계수가 너무 적을 때

[English](../../../../../packages/galerkin/plastic_steps.md) | **한국어**

소성 흐름의 후방 Euler 갱신은 흐름의 방향이 한결같고 경화가 선형이면 정확합니다. 그렇지 않으면 단계에 1차 오차가 있습니다.
[Chaboche 경화](chaboche_plasticity3d.md) 막대를 한 번에 당기거나 하중의 방향이 도는 소성 물체는 하중 계수가 적으면 틀리는데, 결과만 보아서는
알 수 없습니다. `galerkin.plastic_steps`는 결과만으로 마지막 하중 계수에서의 오차를 추정합니다.
[`solve_j2_plasticity_3d`](plasticity3d.md), [`solve_chaboche_plasticity_3d`](chaboche_plasticity3d.md),
[`solve_drucker_prager_3d`](drucker_prager3d.md)에 쓰며 선형 사면체와 10절점 사면체 모두 됩니다. 결과를 바꾸지 않으며, 풀이 함수가 스스로 부르지
않습니다.

```python
import numpy as np
from galerkin.chaboche_plasticity3d import solve_chaboche_plasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.plastic_steps import estimate_load_step_error

mesh = box_mesh(0.04, 0.01, 0.01, 4, 1, 1)                   # 롤러 위의 막대를 5단계로 380 MPa까지 당김
held = {(int(n), c): 0.0 for c, tag in enumerate(("x0", "y0", "z0")) for n in np.unique(mesh.tagged_faces[tag])}
steel = {"youngs_modulus": 200e9, "poisson_ratio": 0.3, "yield_stress": 250e6,
         "back_stress_modulus": [60e9, 5e9], "back_stress_recovery": [400.0, 50.0]}
result = solve_chaboche_plasticity_3d(mesh, prescribed_displacement=held, load_factors=[0.2, 0.4, 0.6, 0.8, 1.0],
                                      traction={"x1": np.array([380e6, 0.0, 0.0])}, **steel)
found = estimate_load_step_error(mesh, displacement=result.displacement_history, prescribed_displacement=held, **steel)
found.displacement                                           # 약 0.28. 단계를 16배로 늘리면 0.19 달라짐
```

`displacement`는 변위의 가장 큰 변화를 경로의 가장 큰 변위로 나눈 값이고, `reaction`은 반력 변화의 크기를 경로에서 가장 큰 반력의 크기로 나눈
값입니다. 재료값, `prescribed_displacement`, `load_cases`, `curved_faces`는 풀이 함수에 준 것을 그대로 줍니다.

## 방법

변위 이력을 따라 각 단계를 둘로 나누어 재료 갱신을 한 번 더 합니다. 그러면 끝에서의 응력이 풀이의 응력과 1차 오차의 절반만큼 다릅니다. 내력 차이의
두 배를 마지막 접선으로 선형 풀이 한 번에 평형시키면 변위와 반력의 변화가 나옵니다.

## 검증

기준은 비교하기 전에 등록했습니다(2026-12-24). 참값은 단계를 16배로 나눈 같은 풀이입니다. 무작위 보, 패드, 막대, 블록 60개이며 모형마다 20개, 하중 계수
1~8개입니다. 작은 메시의 일부는 10절점 사면체입니다.

| 기준 | 측정 |
|---|---|
| 380 MPa까지 당긴 강철 막대(위)와 당긴 뒤 전단한 정육면체: 참 오차 10 % 이상이면 모두 경고 | 6개 중 6개 |
| 무작위, 참 오차 10 % 이상: 95 % 이상에서 경고 | 2개 중 2개. 판정하기에는 적음 |
| 무작위, 참 오차 2.5 % 이하: 경고가 5 % 이하 | 52개 중 0개 |
| 시간의 중앙값이 풀이의 40 % 이하 | 26 % |

무작위 경우에 크게 틀린 것이 둘뿐이라, 하중이 더 크고 방향이 돌거나 경화가 비선형이며 단계가 1~3개씩인 60개를 나중에 더 뽑았습니다. 10 % 이상인 6개 모두
경고가 났고, 2.5 % 이하인 27개에서는 하나도 나지 않았습니다. 참 오차가 10 % 이상일 때 추정은 그 0.86~1.5배였습니다.

| 경우 | 하중 계수 | 참 | 추정 |
|---|---|---|---|
| 위의 막대 | 1 / 5 / 10 / 20 | 0.27 / 0.19 / 0.11 / 0.06 | 0.44 / 0.28 / 0.14 / 0.07 |
| 당긴 뒤 전단한 정육면체, J2 | 2 / 4 / 10 | 0.16 / 0.09 / 0.04 | 0.12 / 0.07 / 0.03 |
| 같은 것, Chaboche | 2 / 4 / 10 | 0.10 / 0.06 / 0.03 | 0.08 / 0.05 / 0.02 |
| 같은 것, Drucker–Prager | 2 / 4 / 10 | 0.15 / 0.08 / 0.04 | 0.09 / 0.06 / 0.03 |

시험: `tests/galerkin/test_plastic_steps.py`.

## 문서에서

`mechanics.plasticity3d`는 두 값 중 하나가 0.05보다 크면 `physics.<name>.load_factors`나 `load_cases`에 `W-LOAD-STEPS`를 내고, 계수를 몇 배로
늘리면 그 안에 드는지 알려 줍니다. `accept`가 이를 인정합니다. 요약의 `load_step_error`에 수치가 있습니다.
`mechanics.finite_strain_plasticity3d`는 보지 않습니다.

## 한계

- **하중 계수가 하나뿐이면 흐름의 방향이 도는 것이 보이지 않습니다.** 경로가 직선이 되어 그 직선 위의 비선형 경화만 보입니다. 6 % 틀린 블록에서 추정이 0이었습니다.
  적어도 두세 개를 주십시오.
- 마지막 하중 계수에서만 판단합니다. 중간 단계와, 가장 큰 소성 변형률 같은 국부 값은 보지 않습니다.
- 1차 추정이라 오차가 클 때는 절반까지 크게 나옵니다.
- 한계 하중처럼 마지막 접선이 특이하면 두 값이 모두 `None`이며, 문서가 이를 알립니다.
