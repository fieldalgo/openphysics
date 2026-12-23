# 자기장 풀이의 철손

[English](../../../../../packages/galerkin/core_loss.md) | **한국어**

`galerkin.core_loss`는 이미 구한 자속 밀도에서 철심의 자기 손실을 계산합니다. 자속 밀도는 2D나 축대칭 풀이
([와전류](eddy_current.md), [축대칭 와전류](eddy_current_axisymmetric.md), [과도 와전류](transient_eddy_current.md),
[회전기](rotating_machine.md))의 결과입니다. SI 단위와 NumPy를 쓰는 사후 계산이며 풀이와 장을 바꾸지 않습니다.
문서로는 [`em.eddy_current2d`](../simcase/em_eddy_current2d.md#철손)와 [`em.transient_eddy2d`](../simcase/em_transient_eddy2d.md#철손)의
`core_loss` 블록을 씁니다.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.core_loss import SteinmetzLoss, core_loss_total, sinusoidal_core_loss
from galerkin.eddy_current import solve_eddy_current

base = rectangle_mesh(0.06, 0.06, 30, 30)                  # 공기 속 강철 고리 안의 구리 막대, 단위 m
radius = np.max(np.abs(base.nodes[base.triangles].mean(axis=1) - 0.03), axis=1)
regions = np.select([radius < 0.006, (radius > 0.012) & (radius < 0.018)], [0, 1], default=2)
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions, ["bar", "core", "air"])

steel = SteinmetzLoss(reference_core_loss_density=1.0e4, reference_frequency=50.0,       # invented numbers
                      reference_magnetic_flux_density=1.0, frequency_exponent=1.4, flux_density_exponent=2.0)
field = solve_eddy_current(mesh, frequency=400.0,                                         # sigma = 0 in the core
                           electrical_conductivity={"bar": 5.8e7, "core": 0.0, "air": 0.0},
                           relative_permeability={"bar": 1.0, "core": 1000.0, "air": 1.0},
                           conductors={"bar": "bar"}, current={"bar": 50.0},
                           prescribed_magnetic_vector_potential={t: 0.0 for t in ("left", "right", "bottom", "top")})
loss = sinusoidal_core_loss(magnetic_flux_density=field.magnetic_flux_density, frequency=400.0,
                            loss={"core": steel}, mesh=mesh)
core_loss_total(mesh, core_loss_density=loss.core_loss_density)                           # W/m
```

## 어떤 장에 어떤 함수를 쓰는가

| 장 | 함수 | Steinmetz 계수를 쓰는 식 |
|---|---|---|
| 정현파, 최댓값 페이저 `(M, 2)` | `sinusoidal_core_loss` | Steinmetz 식 |
| 그 밖의 주기 파형, `(S+1, M, 2)` | `waveform_core_loss` | 개선된 일반화 Steinmetz 식(iGSE) |

Steinmetz 식은 정현파 자속에만 맞습니다. iGSE는 같은 계수를 쓰고, 정현파에서는 같은 손실을 주며, 다른 파형으로 넓힌 식입니다. 둘 다 계수를
맞춘 주파수와 자속 밀도 범위 안에서만 맞습니다. 그 범위를 검사하지는 않습니다.

## 손실 법칙

**`SteinmetzLoss`**는 전체 손실입니다. `P = P_ref (f/f_ref)^alpha (B/B_ref)^beta`이고 `B`는 정현파의 최댓값, `1 <= alpha <= beta`입니다.

**`BertottiLoss`**는 세 성분으로 나눕니다. 정현파에서는

```text
hysteresis   P_h (f/f_ref) (B/B_ref)^beta
classical    pi^2 sigma d^2 f^2 B^2 / 6
excess       P_e (f/f_ref)^1.5 (B/B_ref)^1.5
```

이고 `sigma`는 적층판의 `electrical_conductivity`, `d`는 `thickness`입니다. 파형에서는 고전 성분이 `(sigma d^2 / 12) mean |dB/dt|^2`, 초과 성분이
`mean |dB/dt|^1.5`에 비례하고, 히스테리시스 성분은 `alpha = 1`인 iGSE라 되돌이점에만 달려 있습니다.

**계수와 단위.** 흔히 쓰는 `P = k f^alpha B^beta`의 `k`는 단위가 `W/m^3 Hz^-alpha T^-beta`여서 지수에 따라 바뀝니다. 그래서 기준점 하나에서의
손실을 W/m³로 받습니다.

| 가진 값 | 쓰는 법 |
|---|---|
| SI의 `k`(Hz, T, W/m³) | 임의의 `f_ref`, `B_ref`에서 `reference_core_loss_density = k f_ref^alpha B_ref^beta` |
| kHz, T, mW/cm³의 `k` | 그 단위로 `f_ref`와 `B_ref`에서 계산한 값에 1000을 곱함(1 mW/cm³ = 1000 W/m³) |
| W/kg | 질량 밀도(kg/m³)를 곱함 |

패키지에는 계수가 들어 있지 않습니다. 자기 측정이나, 조건이 허락하는 자료에서 가져오십시오.

## 함수

| 인자 | 뜻 |
|---|---|
| `magnetic_flux_density` | T 단위. 실수나 복소수인 최댓값 페이저 `(M, 2)`(시간 규약은 어느 쪽이든 됨), 또는 `time`에서의 실수 값 `(S+1, M, 2)` |
| `frequency` | Hz, `>= 0` |
| `time` | `(S+1,)`, 순증가, 3개 이상. 양 끝을 포함한 정확히 한 주기이며 사이에서 B는 직선 |
| `loss` | 모든 요소에 쓰는 법칙 하나, 또는 `{영역 이름: 법칙}`. 이름이 없는 영역의 요소는 0 |
| `mesh` | 요소의 메시. 영역 표에 필요 |

둘 다 고정된 `CoreLossResult`를 돌려줍니다. `core_loss_density` (M,)는 W/m³의 시간 평균입니다. `hysteresis_loss_density`, `classical_loss_density`,
`excess_loss_density`는 모든 법칙이 `BertottiLoss`가 아니면 None입니다. `periodicity_gap` (M,)은 정현파에서 None입니다.

`core_loss_total(mesh, core_loss_density=..., regions=None, axisymmetric=False)`는 밀도를 적분합니다. 평면 메시에서는 W/m, `(r, z)` 메시에서는 전체 회전의
W입니다. 적층판이 부피의 일부만 채우면 점적률을 곱하십시오. 이때 강판의 `B`는 고르게 편 장보다 큽니다.

## 방법

**iGSE.** 한 축에서 `P = (1/T) int k_i |dB/dt|^alpha (Delta B)^(beta - alpha) dt`이고
`k_i = k / ((2 pi)^(alpha - 1) int_0^{2 pi} |cos x|^alpha 2^(beta - alpha) dx)`입니다(Mühlethaler, Biela, Kolar, Ecklebe, IEEE Trans. Power
Electron. 27 (2012) 964의 식 1–3을 읽음). 경로는 가장 큰 값에서 시작합니다. 가지를 떠나 방향을 바꾼 뒤 떠난 값으로 돌아오면 그 닫힌 작은 루프를
떼어 내어 자기 `Delta B`와 자기 시간으로 셈합니다. 루프는 겹칠 수 있습니다. 가장 큰 값에 다시 닿는 곳에서는 경로를 나누어 조각마다 따로 닫으므로, 손실은 주기를 어느 시각에서 시작하는지에 달려 있지 않습니다. 작은 루프를 나누는 생각을 그 논문은 Venkatachalam 외(2002)의 것으로
적는데, 그 논문은 읽지 못했고 규칙은 이 모듈이 정한 것입니다. Bertotti의 책도 읽지 못했습니다. 초과 항은 흔히 인용되는 꼴이고, 그 계수는 기준점으로만 정해집니다.

**두 성분.** 정현파 장은 반축 `a >= b`인 타원을 그리고, 히스테리시스와 Steinmetz 손실은 `P(a) + P(b)`입니다. 파형은 시간 공분산의 주축으로 나누어
두 손실을 더합니다. 결과는 좌표축의 방향에 달려 있지 않습니다. 고전 성분과 초과 성분은 `dB/dt`의 크기를 씁니다.

**한 주기.** `B(T) - B(0)`은 직선 표류로 보고 없애며, 범위에 대한 비를 요소별 `periodicity_gap`으로 알립니다. 1e-2를 넘으면 거부합니다. 다만 범위가 가장 큰
요소의 1e-6보다 작은 요소는 거부하지 않습니다. 틈이 1e-2일 때 줄어드는 시작 치우침은 손실을 7e-4 바꾸고, 직선 표류는 바꾸지 않습니다.

## 한계

- **되먹임이 없습니다.** 손실은 장, 코일의 저항과 전류, 풀이의 에너지 수지를 바꾸지 않습니다. 풀이의 임피던스와 전력 수지에는 철손이 들어 있지 않습니다. 철손이
  피상 전력보다 작을 때 쓸 수 있습니다.
- **`periodicity_gap`이 작아도 정상 상태라는 증거는 아닙니다.** 한 주기에 약 5 %씩 커지는 진폭은 틈 1e-2와 7 % 다른 손실을 줄 수 있고, 영점에서 시작한 주기는 틈이 없을 수도
  있습니다. 회로를 켠 뒤의 첫 주기는 보통 틈이 6e-2 이상이라 거부합니다. 그 손실은 3 %에서 29 % 작습니다. 이어지는 두 주기의 손실을 비교하십시오.
- **작은 루프에는 방법상의 불확실도가 있습니다.** 작은 루프를 떼어 내는 방법은 관례이고, 그 차이는 불규칙한 파형에서 드러납니다. 같은 임의 파형(40걸음, 지수 1.45와 2.6)을 거꾸로 돌리면 손실이
  한 표본의 100개 파형에서 중앙값 1.7 %, 최대 8.6 % 달라집니다. 이 최대는 상한이 아닙니다. 독립적으로 뽑은 다른 100개에서는 2.3 %와 13.1 %였고, 다른 파형에서는 더 클 수 있습니다. 법칙 안에 한쪽 방향을 고를 물리적 까닭은 없습니다. 작은 루프가 많은 파형의 손실은 계수의 불확실도에 이만큼을 더해 읽으십시오. 작은 루프가 없는
  파형과 Bertotti 히스테리시스 성분에는 이 불확실도가 없습니다.
- **거의 같은 꼭대기에서는 값이 뜁니다.** 범위의 1e-6 안에 있는 값은 같은 값으로 보고, 두 번 닿은 꼭대기에서 주기를 나눕니다. 그래서 대칭 때문에 같은 꼭대기는 풀이의 반올림(선형 과도 풀이에서 범위의 최대 1.6e-10)이 있어도 같은
  값으로 남습니다. 같은 값으로 보아서 생기는 손실의 변화는 약 1e-6입니다. 두 꼭대기가 그보다 더 다르면 낮은 쪽은 어느 것이 먼저 오느냐에 따라 작은 루프에 들어가기도 하고
  빠지기도 해서, 두 값이 엇갈릴 때 손실이 뛸 수 있습니다. `sin wt + h sin 3wt`의 두 꼭대기에서 `h` = 0.15, 0.3, 0.5일 때 최대 0.13 %, 2.4 %, 4.3 %이고,
  1, 0, 1, −1, 1 T를 1, 1, 8, 10 ms로 지나는 경로에서 8.7 %입니다. 루프 안의 어느 두 값에서나 같은 일이 생깁니다. 같은 값이 많은 파형 300개에서, 2 T까지의 값에 1e-5–1e-4 T의
  잡음을 더하면 손실이 고른 간격에서 최대 5 %, 1e-9–1 s로 고르지 않은 간격에서 최대 48 % 바뀌었습니다. 1e-7 T의 잡음은 최대 1.4e-7만 바꾸었습니다.
- **회전 자기장은 관례입니다.** 원형 장의 손실은 직선 장의 두 배입니다. 실제 회전 히스테리시스 손실은 포화 근처에서 줄어듭니다.
- **주축이 없으면 나누는 방법이 하나로 정해지지 않습니다.** 공분산이 모든 방향에서 같으면 두 축의 합은 임의로 고른 축에 달려 있습니다. 모든 축 각도에서 손실은 원에서 0,
  7차 고조파 10 %를 더한 원에서 −2.2 %에서 +1.2 %, 반대로 도는 5차 20 %에서 −4.3 %에서 +2.1 %, 정사각형 경로에서 −39 %에서 +22 % 바뀝니다.
- **와전류를 두 번 세지 마십시오.** 고전 성분은 메시가 나누지 않은 적층판을 위한 것입니다. 장 풀이에서 `sigma > 0`인 곳은 줄 손실이 이미 와전류를 담고 있으므로
  `BertottiLoss`를 쓰지 마십시오.
- **고전 성분은 `delta >> d`를 가정합니다.** 정확한 인자는 `x = d/delta`에서 `3 (sinh x - sin x) / (x (cosh x - cos x))`입니다. 0.3에서 −1.3e-5, 1에서 −1.6e-3, 3에서 −11 %이고,
  코드는 이것을 적용하지 않습니다. 여기서는 경고도 없습니다. `BertottiLoss`가 투자율을 모르기 때문입니다. 문서로 풀 때는 경고합니다([철손](../simcase/em_eddy_current2d.md#철손)).
- 직류 바이어스는 영향이 없고 자속이 일정한 구간에는 손실이 없습니다. 페라이트에서는 둘 다 측정됩니다(이완, 같은 논문). 온도 의존, 히스테리시스 모형, 계수 맞춤은
  없습니다. 2D와 축대칭 장만 받습니다.
- 비용: 작은 루프가 없는 요소는 한꺼번에 계산합니다(요소 2,000개, 200걸음, 두 축에 0.05초). 작은 루프가 있는 요소는 하나씩 Python 반복으로 계산합니다(그런 요소 2,000개에 0.4초).

## 거부

`ValueError`(글자와 JAX/PyTorch 값은 `TypeError`): `alpha < 1`, `beta < alpha`(`BertottiLoss`는 `beta < 1`), 양수가 아닌 기준 주파수·자속 밀도·전도도·두께, 음의 손실, 증가하지 않거나 3개보다
적은 시간, 닫히지 않는 파형, 잘못된 모양, 유한하지 않거나 불리언인 값, 모르는 영역, 메시 없는 표, 크기가 다른 메시.

## 검증

기준 C1–C18은 2026-12-22에 모듈보다 먼저 등록했습니다. 대부분은 시제품을 잰 뒤에 정한 것이라 결과를 모르고 정한 기준이 아닙니다. C5의 불변성과 C6, C9, C10, C14는 미리 재지 않았습니다.
시험은 `tests/galerkin/test_core_loss.py`입니다. 따로 적지 않으면 지수는 1.45와 2.6이고, 계수는 모두 지어낸 값입니다.

| 확인 | 기준 | 측정 |
|---|---|---|
| C1 Steinmetz 법칙; 돌린 직선 페이저 | `<= 1e-13`; `<= 1e-12` | 0; 0 |
| C2 삼각파(듀티 0.5, 0.2)의 iGSE와 닫힌 꼴, `k_i`는 구적 | `<= 1e-12` | `4.4e-16` |
| C3 400점 정현파의 iGSE와 Steinmetz; 100점에서 줄어든 배수 | `<= 1e-4`; `>= 8` | `1.6e-5`; 22 |
| C4 작은 루프 하나와 손계산(나누지 않으면 `1.1e-1` 다름) | `<= 1e-12` | `4.4e-16` |
| C5 임의 파형 100개: 경로와 시간 보존, 시작점, 치우침 | `<= 1e-11` | `1.8e-15` |
| C5 같은 극값이 많은 파형 200개: 모든 시작점, 부호, 30° 돌린 축 | `<= 1e-11` | `1.3e-15` |
| C6 고전 성분과 [외부 자기장 사례](eddy_current.md#외부-자기장)의 적층판 풀이, `delta/d = 10` | `<= 1e-4` | `1.6e-7` |
| C7 초과 성분: 구적으로 구한 타원; 표본 정현파 | `<= 1e-12`; `<= 1e-4` | 통과; `1.5e-5` |
| C8 되돌이점이 같은 세 파형의 히스테리시스 성분 | `<= 1e-12` | `1.1e-16` |
| C9 30° 돌린 축, 두 고조파 파형과 타원 | `<= 1e-11` | `<= 2.2e-16` |
| C10 400점 원형 장과 직선 손실의 두 배 | `<= 1e-3` | `1.4e-5` |
| C11 전선을 두른 고리 철심, 시간 조화 풀이, 네 수준; 차수 | `<= 1e-3`; `>= 1.8` | `1.5e-4`; 2.00 |
| C12 같은 고리, 삼각파 전류의 과도 풀이, 수준 1; 비 | `<= 5e-3`; `>= 3` | `2.4e-3`; 4.0 |
| C13 고른 밀도의 합계, 평면과 축대칭 | `<= 1e-13` | 통과 |
| C14 PyOpenMagnetics 1.8.0(이 저장소 밖에서 실행): 정현파 손실에 대한 삼각파(듀티 0.5, 0.2) iGSE의 비, 도구에서 읽은 계수 세 벌 | `<= 1e-2` | `1.9e-5`, `2.0e-3` |
| C15 심은 오류 여섯, 각각 기준의 열 배 이상으로 검출 | 모두 | 모두 |
| C18 직선 표류를 없앰; 켠 뒤 첫 주기를 거부 | `<= 1e-12`; 거부 | `2.2e-16`; 거부 |

시작점은 처음에 같은 극값이 없는 파형으로만 시험했습니다. 독립 검토에서 가장 큰 값에 두 번 닿으면 손실이 시작점에 따라 달라지는 것(그 예에서 8.7 %)을 찾았고, 위와 같이 나누어 고쳤습니다. 그 뒤 «같은 값»의 폭을
재서 정했습니다. 1e-12에서는 같은 파형을 갖는 고리 철심의 요소들이 과도 풀이 뒤에 최대 2.2 % 갈렸고, 1e-6에서는 1e-10 안에서 같습니다. 이 표의 측정값은 하나도 바뀌지 않았습니다.

시간 역전에 대한 C5: 등록 기준 미충족. 임의 파형을 뒤집으면 손실이 이 표본에서 최대 8.6e-2 > 1e-11(중앙값 1.7e-2) 바뀝니다. 작은 루프는 떠난 값으로 돌아올 때 닫히므로, 뒤집은 경로에서는 다른 조각이
루프를 닫기 때문입니다. 기대가 틀렸고 규칙은 그대로 두었습니다. 작은 루프가 없는 파형과 Bertotti 히스테리시스 성분은 방향에 달려 있지 않습니다.
