# 소성 경로의 하중 계수가 너무 적을 때

[English](../../../../../packages/galerkin/plastic_steps.md) | **한국어**

소성 흐름의 후방 Euler 갱신은 흐름의 방향이 한결같고 경화가 선형이면 정확합니다. 그렇지 않으면 단계에 1차 오차가 있습니다.
[Chaboche 경화](chaboche_plasticity3d.md) 막대를 한 번에 당기거나 하중의 방향이 도는 소성 물체는 하중 계수가 적으면 틀리는데, 결과만 보아서는
알 수 없습니다. `galerkin.plastic_steps`는 경로를 다른 단계로 한 번 더 풀어 마지막 하중 계수에서의 오차를 추정합니다.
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
found = estimate_load_step_error(mesh, displacement=result.displacement_history, load_factors=result.load_factor,
                                 applied_force=result.applied_force, prescribed_displacement=held, **steel)
found.displacement                                           # 약 0.21. 단계를 16배로 늘리면 0.19 달라짐
```

`displacement`는 변위의 가장 큰 변화를 경로의 가장 큰 변위로 나눈 값이고, `reaction`은 반력 변화의 크기를 경로에서 가장 큰 반력의 크기로 나눈
값입니다. 재료값, `prescribed_displacement`, `load_cases`, `curved_faces`는 풀이 함수에 준 것을 그대로 줍니다.

## 방법

경로를 다른 단계로 한 번 더 풀고, 끝에서의 차이를 1차 오차에 맞게 환산한 값이 추정입니다. 하중 경로의 곧은 부분마다 소성 단계가 넷 이상이면 둘씩 합칩니다. 아니면 소성 단계를 모두 반으로
나누며, 탄성으로 시작하는 단계는 소성인 부분만 나눕니다. 두 번째 풀이는 단계마다 주어진 해에서 출발하고 분해를 되풀이해 쓰므로, 단계마다 분해가 한 번쯤 듭니다.

## 검증

첫 추정은 다시 풀지 않고 해의 변형률만 따라갔습니다. 검토는 하중의 방향이 돌거나 되돌아가면서 10 % 이상 틀린 126개 가운데 32개에서 이 추정이 말이 없음을 찾았습니다. 한 단계 안에서
항복이 번지는데, 단계 양 끝의 변형률에는 그것이 드러나지 않습니다. 지금의 추정은 2026-12-24에 등록한 기준과 새 무작위 경우로 판정했습니다. 참값은 단계를 16배로 나눈 같은 풀이입니다. 절점 130개까지의
보, 패드, 막대, 블록이며 세 모형이 같은 수입니다.

| 기준 | 60개, 계수 1~8개 | 방향이 돌거나 되돌아가는 600개, 부분마다 계수 1~4개 |
|---|---|---|
| 참 오차 10 % 이상: 95 % 이상에서 경고 | 그만큼 틀린 것이 없음 | 26개 중 25개(96 %) |
| 참 오차 2.5 % 이하: 경고가 5 % 이하 | 49개 중 1개 | 434개 중 0개 |
| 시간의 중앙값이 풀이의 40 % 이하 | **등록, 미충족**: 48 % | **등록, 미충족**: 56 % |

600개 가운데 참 오차가 5 %를 넘는 84개에서는 75개에 경고가 났습니다. 이때 추정은 참 오차의 0.98배(중앙값)였고 가운데 80 %는 0.79~1.31배였습니다. 놓친 하나는 한계 하중 바로 옆의
완전 소성 Drucker–Prager 패드로, 14 % 틀렸는데 추정은 5 %였습니다. 절점 1,331개와 4,913개의 정육면체에서 두 번째 풀이는 첫 풀이의 7~52 %가 걸렸습니다.

| 경우 | 하중 계수 | 참 | 추정 |
|---|---|---|---|
| 위의 막대 | 1 / 5 / 10 / 20 | 0.27 / 0.19 / 0.11 / 0.06 | 0.33 / 0.21 / 0.13 / 0.07 |
| 당긴 뒤 전단한 정육면체, J2 | 2 / 4 / 10 | 0.16 / 0.09 / 0.04 | 0.14 / 0.09 / 0.04 |
| 같은 것, Chaboche | 2 / 4 / 10 | 0.10 / 0.06 / 0.03 | 0.09 / 0.05 / 0.02 |
| 같은 것, Drucker–Prager | 2 / 4 / 10 | 0.15 / 0.08 / 0.04 | 0.14 / 0.08 / 0.03 |

정육면체의 재료와 지지는 [소성 문서](../simcase/mechanics_plasticity3d.md#한계)에 있습니다. 시험: `tests/galerkin/test_plastic_steps.py`.

## 문서에서

`mechanics.plasticity3d`는 두 값 중 하나가 0.05보다 크면 `physics.<name>.load_factors`나 `load_cases`에 `W-LOAD-STEPS`를 내고, 계수를 적어도 몇 배로 늘려야 하는지 알려 줍니다. 그만큼 늘려도 무작위 84개 가운데
13개에서 5 % 넘게(최대 17 %) 남았고, 검토의 619개에서는 135개가 5 %를, 그중 5개가 10 %를 넘었습니다. 그러니 경고가 사라질 때까지 다시 돌리십시오. `accept`가 경고를 인정합니다. 요약의 `load_step_error`에 수치가 있습니다.

모든 하중이 같은 비율로 커지기만 하고 소성 변형률이 두 단계 이상에서 커지는 J2 소성은 다시 풀지 않으며, `load_step_error`에 그렇다고 적습니다(`checked: false`, `skipped`).
모형은 그런 경로를 모형마다 150개씩 새로 무작위로 뽑아(계수 1~8개) 정했습니다.

| 커지기만 하는 하중 | 5 % 넘게 틀림 | 가장 큰 오차 | 확인 |
|---|---|---|---|
| J2 | 150개 중 1개 | 6 % | 안 함 |
| Drucker–Prager | 150개 중 6개 | 11 % | 함 |
| Chaboche | 150개 중 24개 | 46 % | 함 |

그 뒤 검토에서 계수가 하나뿐인 그런 J2 경로 23개 중 7개가 5 % 넘게(최대 15 %) 틀렸고, 둘 이상인 61개에서는 하나도 없었습니다. 그래서 두 단계를 조건으로 두었습니다. **등록, 미충족:** 확인을
건너뛰는 경로 가운데 5 % 넘게 틀린 것이 1 % 이하여야 했는데, 새 표본에서는 139개 중 2개(1.4 %)였고 7 %와 9 % 틀렸습니다.

`mechanics.finite_strain_plasticity3d`는 보지 않습니다.

## 한계

- 마지막 하중 계수에서만 판단합니다. 중간 단계와, 가장 큰 소성 변형률 같은 국부 값은 보지 않습니다.
- 1차 추정이라 오차가 클 때는 절반쯤 작거나 크게 나올 수 있습니다.
- **두꺼운 판을 앞뒤로 누르면 큰 오차가 가려질 수 있습니다.** Chaboche 소성에 하중 계수 1과 −1을 주었을 때 변위가 43 % 틀렸는데 추정은 0.8 %였습니다. 단계를 2배로 하면 2 %, 4배로 하면 15 %,
  16배로 하면 43 % 움직였습니다. 되풀이하는 하중의 부분마다 계수를 여러 개 주십시오.
- 완전 소성 물체의 한계 하중 옆에서는 오차를 놓칠 수 있습니다. 경로를 다시 풀지 못하면 두 값이 모두 `None`이며, 문서가 이를 알립니다.
