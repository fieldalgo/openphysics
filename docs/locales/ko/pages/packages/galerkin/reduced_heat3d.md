# 3D 정상 열전도의 축소 기저

[English](../../../../../packages/galerkin/reduced_heat3d.md)

`galerkin.reduced_heat3d`는 [`solve_steady_heat_3d`](thermal3d.md)의 정상 3D 열 풀이를 한 번 축소 모델로
만들고(오프라인), 여러 매개변수 값에서 메시 크기와 무관한 비용으로 풉니다(온라인). 매개변수는 영역별
열전도율과 지정한 대류 면의 열전달 계수입니다. 온라인 해마다 오차의 보장된 상한이 함께 나옵니다.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_heat3d import build_reduced_steady_heat_3d

box = box_mesh(1.0, 1.0, 0.25, 16, 16, 4)
centroid = box.nodes[box.tets].mean(axis=1)
mesh = Mesh3D(box.nodes, box.tets, regions=(centroid[:, 0] > 0.5).astype(int),
              region_names=["left", "right"], tagged_faces=box.tagged_faces)
model = build_reduced_steady_heat_3d(
    mesh,
    parameter_range={"thermal_conductivity": {"left": (0.5, 2.0), "right": (0.5, 2.0)},
                     "heat_transfer_coefficient": {"z1": (5.0, 50.0)}},
    prescribed_temperature={int(i): 300.0 for i in mesh.boundary["z0"]},
    heat_source_density={"left": 1e5, "right": 0.0}, ambient_temperature={"z1": 290.0})
result = model.solve(thermal_conductivity={"left": 1.2, "right": 0.7},
                     heat_transfer_coefficient={"z1": 20.0})
result.temperature, result.relative_error_bound, result.reduced_basis_size
```

## 정식화

P1 계는 매개변수 mu = (k_1 .. k_R, h_1 .. h_F)에 대해 아핀입니다.

    a(u, v; mu) = sum_q theta_q(mu) a_q(u, v),   theta = (k_1 .. k_R, h_1 .. h_F).

a_q는 단위 열전도율의 영역 강성이거나 단위 계수의 대류 태그 면 질량이며, 모두 대칭 반정부호입니다.
열원, 유입 열유속, 지정 온도, 주위 온도는 고정입니다.

- **lift.** 온도는 첫 지정 온도 T_ref에서 잽니다. lift는 T_ref에 나머지 지정 온도 차의 영 확장을 더한
  것입니다(지정 온도가 균일하면 어디서나 T_ref). 상수는 모든 a_q의 핵에 있으므로 이 이동은 정확합니다.
- **노름.** ||v||_mu² = a(v, v; mu), ||v||_X² = a(v, v; mu_bar)이고 mu_bar는 각 범위의 기하평균입니다.
- **상한.** alpha_LB(mu) = min_q theta_q(mu)/theta_q(mu_bar), gamma_UB(mu)는 그 최댓값이고
  `Delta_en(mu) = ||r(mu)||_X' / sqrt(alpha_LB(mu))`입니다. 모든 a_q가 반정부호이므로

      ||T_h - T_N||_mu <= Delta_en(mu) <= sqrt(gamma_UB/alpha_LB) ||T_h - T_N||_mu

  입니다. `relative_error_bound`는 `Delta_en / ||T_N - lift||_mu`입니다.
- **잔차 노름.** 쌍대 노름은 X에서 정규직교화한 Riesz 대표자로 계산합니다(Gram–Schmidt 두 번). 제곱
  아핀 전개는 기계 정밀도의 제곱근 정도까지 상쇄되므로 쓰지 않습니다.
- **오프라인.** `training_size`개의 로그-균등 매개변수(`seed`)에서 약한 탐욕이 mu_bar에서 시작해 상대
  상한이 가장 큰 곳의 전차수 해를 더합니다. 학습 집합의 최대 상대 상한이 `relative_tolerance` 이하가
  되면 멈추고, `max_basis`에 먼저 닿으면 도달한 상한을 적어 거부합니다.
- **온라인.** `model.solve(...)`는 기저 N개와 잔차 항 P개에 대해 O(N³ + P²)입니다.
  `reconstruct=False`는 유일한 O(절점 × N) 단계인 절점 온도 재구성을 건너뜁니다.

거부하는 경우:
- 학습 범위 밖의 매개변수, 빠지거나 모르는 이름, 물리량에 준 문자열(TypeError)
- 하한이 0 이하인 범위(양의 보자력 하한이 없음), 모든 영역을 담지 않은 범위
- `relative_tolerance`보다 `max_basis`에 먼저 닿는 경우
- 지정 절점도 대류 면도 없는 메시 성분
- P1 `Mesh3D`가 아니거나 영역 이름이 없는 메시

모듈이 쓰는 내부 열 함수는 모두 어댑터 하나 `galerkin/_reduced_heat_adapter3d.py`에 모여 있습니다.

## 한계

- 아핀 매개변수의 선형 정상 전도만 다룹니다. 복사, 온도 의존 열전도율, 접촉, 이동, 과도, P2, 기하
  매개변수, 비아핀 계수는 범위 밖입니다.
- **대비가 크고 영역이 많은 문제는 큰 기저가 필요합니다.** 아래 R2(영역 4개, 영역마다 열전도율 비 최대
  100, 매개변수 5개)는 1e-6에 기저 248개가 필요해 기본 `max_basis` 60을 넘습니다. 같은 512 학습
  스냅숏의 X-가중 POD(가장 좋은 선형 공간)가 남기는 에너지 비율은 다음과 같습니다.

  | N | 10 | 20 | 40 | 60 | 80 | 120 |
  |---|---|---|---|---|---|---|
  | 남은 에너지 | 9.8e-3 | 2.4e-3 | 3.6e-4 | 8.8e-5 | 2.8e-5 | 4.0e-6 |

  이런 문제에서는 `max_basis`를 키우십시오. 기본값은 이 결과 전에 등록한 값이라 그대로 둡니다.

## 검증

사례와 판정 기준은 결과 전에 등록했습니다. R3은 R2 결과 뒤, R3 스냅숏을 풀기 전에 등록했습니다. 학습
집합은 로그-균등 512개(seed 0), 시험 집합은 로그-균등 64개(seed 1)이며 서로소임을 확인합니다. 전차수
기준은 같은 메시의 공개 `solve_steady_heat_3d`입니다.

- **R1(슬래브):** `box_mesh(1, 0.1, 0.1, 40, 2, 2)`, 영역 a(x < 1/2)와 b. x0에서 T = 300 K, x1에서
  400 K로 대류, k_a, k_b ∈ [1, 100], h ∈ [1, 1000]. 닫힌 꼴은 직렬 저항
  q = 100/(1/(2 k_a) + 1/(2 k_b) + 1/h)이고 층마다 선형이라 P1은 절점에서 정확합니다.
- **R2(체커보드):** `box_mesh(1, 1, 0.25, 16, 16, 4)`, 2 × 2 영역 4개, k_i ∈ [0.1, 10], z1에서
  h ∈ [1, 100](주위 290 K), z0에서 T = 300 K, r1에 1e6 W/m³.
- **R3(반쪽):** 같은 메시, 영역 left(x < 1/2)와 right, k ∈ [0.5, 2], h ∈ [5, 50], left에 1e5 W/m³.
  R3f는 같은 사례를 `box_mesh(1, 1, 0.25, 32, 32, 8)`에서 푼 것입니다.

| 사례 | N(예측; 판정) | 상대 에너지 오차(판정 1e-6) | 절점 오차(판정 1e-5) | 효율 지수(판정) |
|---|---|---|---|---|
| R1 | 2(2; ≤ 4) | 닫힌 꼴과의 절점 차 ≤ 9.0e-14 × 100 K(판정 1e-10) | — | 64점 모두 1e-12 이하라 제외 |
| R2 | 60에서 거부(≤ 40; ≤ 60): **미충족** | 결과 뒤, N = 248: 최대 1.07e-6, **64점 중 1점 초과** | 결과 뒤: 최대 1.5e-6 | 결과 뒤: 1.37–6.33(≤ 10) |
| R3 | 32(≤ 20, **틀림**; ≤ 60) | 최대 5.1e-7 | 최대 1.08e-6 | 1.03–1.63(≤ sqrt(10)) |

- **R2.** 등록 조항 N ≤ 60은 배치에 넣지 않는 별도 커밋에서 등록 문구 그대로 단언합니다. 예측(지수 감소,
  N ≤ 40)은 틀렸고, 위의 POD 표는 결과 뒤의 진단입니다. 결과 뒤에 `max_basis` 300 빌드(탐색 빌드가
  N = 248을 필요로 한 것을 보고 고름)를 시험 밖 연구로 평가했습니다(약 12분). 정확도는 시험 64점 중
  1점에서 미충족(상대 에너지 오차 1.07e-6 > 1e-6, 절점 오차 ≤ 1.5e-6)이고, 효율 지수는 통과(1.37–6.33,
  ≤ 10)입니다. 등록 조항 N ≤ 60은 그대로 미충족입니다.
- **R3 보고값.** 상대 상한 최대 7.1e-7(중앙값 2.0e-7). 등록 첫 문구의 영 확장 lift로 잰 상대 오차는 최대
  3.4e-7입니다.
- **성질.** 기저는 1e-12까지 X-정규직교이고, 고른 매개변수는 1e-10까지 재현되며, 한 프로세스에서 같은
  seed로 두 번 빌드하면 비트 단위로 같습니다(R1, R3).
- **속도(R3, 보고만).** x86_64 Linux, Python 3.12.3, 시험 매개변수 16개의 중앙값:

  | 사례 | 절점 | N | 오프라인 | 온라인 | 전차수 | 전차수/온라인 |
  |---|---|---|---|---|---|---|
  | R3 | 1445 | 32 | 1.5 s | 0.36 ms | 26.9 ms | 74 |
  | R3f | 9801 | 28 | 7.6 s | 0.54 ms | 331 ms | 618 |

  R3에서 R3f로 가면 온라인 시간이 1.47배가 됩니다(예측 ≤ 2).
- **독립 비교(pyMOR, 저장값).** pyMOR 2026.1.1이 넘겨받은 연산자, 기준 매개변수, 시험 매개변수, 기저로
  엔진 값을 보지 않고 같은 상한을 계산했습니다(`tests/galerkin/reference_values/pymor/reduced_heat3d_bounds.json`).
  `tests/galerkin/test_crosscheck_pymor_reduced_heat3d.py`는 기저와 시험 매개변수를 제품 코드로 다시 만들어
  기록된 SHA-256과 먼저 맞추고, R1 N = 1, 2, R2 N = 1–16, R3 N = 1–32에서 비교합니다. 단계별 문턱
  `max(1e-8, 10 ×` 엔진 반올림 바닥`)`은 값 전에 정했고, R1 N = 2는 반올림뿐이라 절대값(양쪽 ≤ 1e-10)으로
  봅니다. 최대 차이는 4.5e-13(R1), 3.8e-14(R2), 4.3e-12(R3, N ≤ 16), 9.0e-10(R3, N = 32, 문턱 1.3e-8)입니다.
- **시험 시간.** R1, R3, 성질, 거부는 약 6 s이고, 속도 보고는 slow 작업에 있습니다(약 15 s).
