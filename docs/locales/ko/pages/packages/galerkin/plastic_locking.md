# 소성 흐름에서 잠기는 선형 사면체

[English](../../../../../packages/galerkin/plastic_locking.md) | **한국어**

소성 흐름은 부피를 지키는데 선형 사면체는 이를 따라가지 못합니다. 거짓 압력으로 버티므로 힘이 훨씬 크게 나옵니다. 같은 오차가
소성 변형률을 작게 묶어 두기 때문에 결과만 보아서는 이상한 곳이 없습니다. `galerkin.plastic_locking`은 하중 경로를 따라 그 정도를
추정합니다. [`solve_j2_plasticity_3d`](plasticity3d.md), [`solve_chaboche_plasticity_3d`](chaboche_plasticity3d.md),
[`solve_drucker_prager_3d`](drucker_prager3d.md),
[`solve_finite_strain_j2_plasticity_3d`](finite_strain_plasticity3d.md)에 씁니다. 결과를 바꾸지 않으며, 풀이 함수가 스스로 부르지 않습니다.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.plastic_locking import estimate_plastic_locking
from galerkin.plasticity3d import solve_j2_plasticity_3d

mesh = box_mesh(0.02, 0.02, 0.0025, 4, 4, 1)                 # 거친 판 사이에서 0.02 mm 눌린 패드의 8분의 1
sides = {"x0": {0: 0.0}, "y0": {1: 0.0}, "z0": {2: 0.0}, "z1": {0: 0.0, 1: 0.0, 2: -1e-5}}
held = {(int(n), c): v for tag, cs in sides.items() for n in np.unique(mesh.tagged_faces[tag]) for c, v in cs.items()}
steel = {"youngs_modulus": 200e9, "poisson_ratio": 0.3, "yield_stress": 250e6}
result = solve_j2_plasticity_3d(mesh, prescribed_displacement=held, load_factors=[0.25, 0.5, 0.75, 1.0], **steel)
found = estimate_plastic_locking(mesh, displacement=result.displacement_history, load_factors=result.load_factor, prescribed_displacement=held,
                                 applied_force=result.applied_force, **steel)
found.ratio                                                  # 약 0.86: 10절점 사면체의 힘은 이 힘의 0.85배
```

`ratio`는 지정 변위에서는 참 힘 / 계산한 힘, 하중에서는 계산한 처짐 / 참 처짐입니다. 풀이 함수에 준 재료값을 그대로 주면 되고, Chaboche나
Drucker–Prager의 값이 있으면 그 모형으로 봅니다. `load_cases`가 있으면 같은 것을 주고 `load_factors`와 `applied_force`는 결과에 있는 그대로
줍니다. 이때 값은 경로 전체의 일에 대한 것이라, 한 묶음이나 끝에서의 힘은 맞을 수도 더 틀릴 수도 있습니다. `mildest`는 더 약하게 본 추정이고,
`bound_volume`은 움직일 수 있는 절점이 없는 소성 셀의 부피 비율입니다(한계 참고).

## 방법

하중 배수를 묶습니다: 탄성 구간 하나와 소성 흐름이 있는 구간 셋쯤이며, 경로가 꺾이는 곳에서도 나눕니다. 구간마다 다음을 합니다.

- **부피.** 셀마다 그 구간의 할선 전단 계수를 쓰고, 체적 변형률은 절점 둘레의 셀에 평균해 선형으로 한 번 풉니다(Bonet과 Burton,
  1998). 이 꼴은 부피를 지키는 흐름에서 잠기지 않습니다. 그 에너지를 구간의 에너지로 나눈 값(하중이면 그 역수)이 V입니다.
- **굽힘.** J = 1 − ∫ [Δσ]:[Δε] / ∫ Δσ:Δε. [·]는 절점 평균과의 차이로, [응력 회복](stress_recovery.md)과 같습니다.

J V를 하중 배수당 일로 가중해 합한 것이 `ratio`이고, J와 V 하나만으로 구한 값 중 작은 쪽이 `mildest`입니다. 맞춘 상수는 없습니다.
유한 변형에서는 작은 변형률 대신 로그 변형률을 씁니다. Chaboche와 Drucker–Prager는 그 풀이 함수의 점 갱신을 그대로 씁니다. 팽창이 있는
Drucker–Prager 재료의 소성 부피 변화는 선형 풀이에 초기 변형률로 넣으므로 고른 상태에서는 1이 나옵니다. 하중 묶음에서는 계수의 방향이 바뀌는
곳(두 단계의 코사인이 0.9보다 작은 곳)에서도 경로를 나눕니다.

## 검증

참값은 같은 메시의 10절점 사면체에서 얻었습니다(작은 변형).

| 경우 | 참 | `ratio` |
|---|---|---|
| 위의 패드, 0.01 / 0.02 / 0.03 mm 누름 | 0.93 / 0.85 / 0.75 | 0.96 / 0.85 / 0.78 |
| 같은 패드, 두께 절반에 셀 둘, 0.03 mm | 0.88 | 0.83 |
| 롤러 위에서 30 % 당긴 막대 | 1.00 | 1.00 |
| 양 끝을 고정하고 1 % 당긴 막대 | 0.93 | 0.91 |
| 하중을 받는 외팔보, 두께에 셀 둘 | 0.47 | 0.52 |
| 양 끝을 고정한 보, 붕괴 가까이, 비정렬 메시 | 0.11 | 0.63 |
| 40 × 40 × 5 mm 패드, 비정렬 5 mm 메시, 0.02 / 0.03 mm, 유한 변형 | 0.73 / 0.60 | 0.87 / 0.80 |

시험: `tests/galerkin/test_plastic_locking.py`, `tests/simcase/test_plastic_locking_diagnostic.py`. 하중 단계가 6개인 작은 변형 경로의 약
30 %가 걸리고 단계가 많을수록 비율이 줄며, 유한 변형 경로에서는 6~12 %입니다.

### 다른 모형과 하중 묶음

기준은 비교하기 전에 등록했습니다(2026-12-24). 절점 16~550개의 무작위 보, 패드, 막대, 블록이며 절반은 Chaboche, 절반은 Drucker–Prager입니다.
강제 변위, 하중, 또는 그 둘 중 하나의 하중 묶음 둘을 걸었습니다. 참값은 같은 메시의 10절점 사면체이고, 경고는 아래 문서의 경고입니다. 첫 묶음에서
팽창과 0.9~0.97 구간에 이 쪽에 적은 처리가 필요함을 알았고, 둘째 묶음은 그 뒤에 새로 뽑았습니다.

| 기준 | 첫 묶음, 60경우 | 둘째 묶음, 60경우 |
|---|---|---|
| 참값 0.85 이하: 95 % 이상에서 경고 | 26개 중 26개 | 30개 중 29개(97 %) |
| 참값 0.98 이상: 잠겼다고 하는 것이 5 % 이하 | 20개 중 0개 | 14개 중 0개 |
| \|`ratio` − 참값\|의 중앙값 ≤ 0.1, Chaboche / Drucker–Prager | 0.069 / 0.013 | 0.034 / 0.047 |
| 시간의 중앙값이 풀이의 40 % 이하 | 34 % | 28 % |

놓친 하나는 하중 묶음 둘이 걸린 Drucker–Prager 패드입니다(참 0.80에 0.97). 구멍 둘레, 비틂, 되풀이하는 하중 등 다른 1,229개를 본 검토에서는 참값이 0.85 이하인 523개
가운데 하나를 더 놓쳤습니다. 되풀이하는 하중 묶음이 걸린 구멍 둘레의 Drucker–Prager입니다(참 0.80에 0.976). 강제 변위로 굽힌 100 × 10 × 10 mm 외팔보에서 요소 5, 2.5, 1.67 mm의 값:

| 모형 | 참 | `ratio` |
|---|---|---|
| Chaboche (3 mm) | 0.46 / 0.74 / 0.85 | 0.33 / 0.64 / 0.79 |
| Drucker–Prager, 30°, 팽창 없음 (0.5 mm) | 0.53 / 0.80 / 0.90 | 0.46 / 0.76 / 0.88 |

## 문서에서

`element_order`가 1인 `mechanics.plasticity3d`와 `mechanics.finite_strain_plasticity3d`는 `ratio`가 0.9보다 작으면
`physics.<name>.element_order`에 `W-P1-LOCKING`을 냅니다. 부피의 4분의 1 이상이 움직일 절점이 없는 소성 셀이면 0.97보다 작을 때 냅니다.
추정으로 가릴 수 없을 때도 경고하며 요약에 `checked: false`를 적습니다. 그런 셀이 그만큼 많은데 `ratio`가 0.97 이상일 때, 그리고 Chaboche나
Drucker–Prager 소성, 또는 `load_cases`에서 소성 흐름이 있고 `ratio`가 0.9~0.97일 때입니다.
`accept`가 이를 인정합니다. 요약의 `p1_locking`에 수치가 있습니다. 유한 변형 형식에는 힘은 맞고 국부 값이
틀린 경우를 위한 [두 번째 규칙](../simcase/mechanics_finite_plasticity3d.md#p1-경고)이 있습니다.

## 한계

- **너무 약하게 볼 때가 많습니다.** 비정렬 메시(참 0.73에 0.87)와 붕괴 가까이(0.11에 0.63)에서 특히 그렇습니다. "적어도 이만큼"으로
  읽고, 10절점 사면체로 다시 풀어 보십시오.
- **거친 두 판 사이의 셀이 하나면** 평균한 문제에서도 움직일 절점이 없습니다. 23 % 틀린 띠가 0.92를 받았습니다. 모든 절점의 변위가 지정되면
  얼마나 틀리든 1이 나옵니다. `bound_volume`이 그런
  셀을 알려 줍니다.
- 더 촘촘한 메시에서는 너무 엄격할 수 있습니다(0.88에 0.83).
- 변위 미지수가 100,000개를 넘으면 추정하지 않으며(`ratio`는 `None`) 문서가 경고와 요약(`p1_locking`의
  `checked: false`)에서 이를 알립니다.
- 힘이나 처짐을 판단하며 국부 값은 보지 않습니다. 공동 둘레에서 힘은 2 %, 가장 큰 압력은 60 % 틀렸습니다.
- 다른 모형에서도 붕괴 가까이, 그리고 하중이나 하중 묶음이 걸린 블록과 패드에서는 훨씬 약하게 봅니다(참 0.49에 0.93, 0.20에 0.85).
- 미소 변형의 von Mises, Chaboche, Drucker–Prager 소성과 유한 변형의 von Mises 소성만 됩니다. 크리프와 접촉은 다루지 않습니다.
