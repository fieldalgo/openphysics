# 과도 3D 열전도의 축소 기저

[English](../../../../../packages/galerkin/reduced_transient_heat3d.md)

`galerkin.reduced_transient_heat3d`는 [`solve_transient_heat_3d`](transient_heat3d.md)의 backward Euler 열
풀이를 한 번 축소 모델로 만들고(오프라인, POD-greedy), 여러 매개변수 값에서 온도 이력 전체를 메시와 무관한
비용으로 계산합니다(온라인). 매개변수는 [정상 축소 기저](reduced_heat3d.md)처럼 영역별 열전도율과 대류
계수입니다. 온라인 이력마다 시공간 오차의 보장된 상한이 함께 나옵니다.

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_transient_heat3d import build_reduced_transient_heat_3d

box = box_mesh(1.0, 1.0, 0.25, 16, 16, 4)
centroid = box.nodes[box.tets].mean(axis=1)
mesh = Mesh3D(box.nodes, box.tets, regions=(centroid[:, 0] > 0.5).astype(int),
              region_names=["left", "right"], tagged_faces=box.tagged_faces)
model = build_reduced_transient_heat_3d(
    mesh,
    parameter_range={"thermal_conductivity": {"left": (0.5, 2.0), "right": (0.5, 2.0)},
                     "heat_transfer_coefficient": {"z1": (5.0, 50.0)}},
    volumetric_heat_capacity=2e6, time=np.linspace(0.0, 1.25e5, 51), initial_temperature=300.0,
    prescribed_temperature={int(i): 300.0 for i in mesh.boundary["z0"]},
    heat_source_density={"left": 1e5, "right": 0.0}, ambient_temperature={"z1": 290.0})
result = model.solve(thermal_conductivity={"left": 1.2, "right": 0.7},
                     heat_transfer_coefficient={"z1": 20.0})
result.temperature[-1], result.relative_error_bound
```

## 정식화

시간 이산은 엔진과 같습니다. 균일 격자 위 backward Euler와 일관 P1 용량 행렬 M으로
`(M + dt A(mu)) T^k = M T^(k-1) + dt f(mu)`를 풀고, A(mu)와 f(mu)는 열전도율과 계수에 대해 아핀입니다.
용량, 열원, 열유속, 지정·주위 온도, 초기 온도, 격자는 고정입니다. 온도는 첫 지정 온도에서 재며 lift는 정상
모듈과 같습니다.

- **상한.** 축소 이력의 잔차 `r^k(v) = f(v) - m((w_N^k - w_N^(k-1))/dt, v) - a(w_N^k, v; mu)`로 오차
  방정식에 오차를 넣고 단계마다 더하면 다음을 얻습니다.

      |||e|||^2 = ||e^K||_M^2 + sum_k dt ||e^k||_mu^2 <= Delta^2 = ||e^0||_M^2 + sum_k dt ||r^k||_X'^2 / alpha_LB(mu).

  가정은 양의 정부호 M, 양의 계수를 가진 반정부호 아핀 조각, 시간에 대해 일정한 자료와 매개변수입니다.
  정상 상한과 달리 잔차가 단계마다 쌓이므로 효율 지수에는 증명된 상한이 없습니다. `relative_error_bound`는
  `Delta / |||w_N|||`이고, 쌍대 노름은 정상 모듈의 X-정규직교 Riesz 대표자로 계산합니다.
- **오프라인(POD-greedy).** 반복마다 상대 상한이 가장 큰 학습 매개변수에서 전체 이력을 풀고, 현재 기저에
  투영한 오차의 X-가중 POD 첫 모드를 더합니다. 학습 집합의 최대 상대 상한이 `relative_tolerance`(기본
  1e-5) 이하가 되면 멈추고, `max_basis`(기본 80)에 먼저 닿거나 새 모드가 공간 안에 있으면 거부합니다.
- **온라인.** `model.solve(...)`는 N × N 축소계를 시간 진행하고 상한을 계산합니다. `reconstruct=False`는
  메시에 따라 비용이 커지는 유일한 단계인 절점 이력 재구성을 건너뜁니다.

정상 모듈의 거부에 더해, 균일하지 않거나 증가하지 않는 시간 격자, 유한하지 않은 초기 온도, 0 이하의 용량을
거부합니다. 용량 행렬은 어댑터 하나 `galerkin/_reduced_transient_heat_adapter3d.py`에서 조립합니다.

## 한계

- 균일 격자 위 backward Euler만, 시간에 대해 일정한 자료와 매개변수만 다룹니다. 시간에 따라 바뀌는 열원이나
  경계, 매개변수인 용량, 복사, 접촉, 이동, P2는 범위 밖입니다.
- 학습 집합에서의 정지는 다른 매개변수의 오차를 보장하지 않습니다. 아래 시험 집합에서 T2의 한 매개변수는
  상대 상한이 1.006e-5로 tolerance를 조금 넘습니다.

## 검증

사례, 판정 기준, 예측은 코드와 결과 전에 등록했습니다. 학습 집합은 로그-균등 256개(seed 0), 시험 집합은
로그-균등 64개(seed 1)이며 서로소임을 확인합니다. 기준은 같은 격자의 공개 `solve_transient_heat_3d`입니다.

- **T1(슬래브):** `box_mesh(1, 0.1, 0.1, 40, 2, 2)`, 영역 a(x < 1/2)와 b, rho c = 1e6 J/(m³ K). x0에서
  T = 300 K, x1에서 400 K로 대류, 초기 300 K, k ∈ [1, 10], h ∈ [10, 100]. 50 s 간격 40단계.
- **T2(반쪽):** `box_mesh(1, 1, 0.25, 16, 16, 4)`, 영역 left와 right, rho c = 2e6 J/(m³ K). z0에서
  T = 300 K, z1에서 290 K로 대류, left에 1e5 W/m³, 초기 300 K, k ∈ [0.5, 2], h ∈ [5, 50]. 2500 s 간격
  50단계. T2f는 T2를 `box_mesh(1, 1, 0.25, 32, 32, 8)`에서 푼 것입니다.

| 판정 | T1 | T2 |
|---|---|---|
| N ≤ 80(예측) | 30(≤ 15, 틀림) | 66(≤ 40, 틀림) |
| 상대 시공간 오차 ≤ 1e-4 | 최대 3.2e-6 | 최대 6.6e-6 |
| 최종 시각 절점 오차 ≤ 1e-3 | 최대 4.3e-6 | 최대 1.4e-5 |
| 효율 지수 ≥ 1, 최대 ≤ 100(경험값) | 1.11–2.84 | 1.15–1.97 |
| 1e-5를 넘는 시험 상한(보고) | 0 | 1 |

- **엔진 일치.** 어댑터의 전체 이력은 `solve_transient_heat_3d`와 1e-10 이하로 같습니다(기준점과 시험
  매개변수 4개에서 판정; T2에서 측정 8.1e-15).
- **성질.** 기저는 1e-12까지 X-정규직교이고, 한 프로세스에서 같은 seed로 두 번 빌드하면 비트 단위로 같습니다.
- **속도(보고만).** x86_64 Linux, Python 3.12.3, 시험 매개변수 16개의 중앙값:

  | 사례 | 절점 | N | 오프라인 | 온라인 | 전차수 | 전차수/온라인 |
  |---|---|---|---|---|---|---|
  | T2 | 1445 | 66 | 17.2 s | 1.6 ms | 39 ms | 25 |
  | T2f | 9801 | 65 | 41.2 s | 1.9 ms | 521 ms | 270 |

- **시험 시간.** 기본 시험은 약 55 s이고, 속도 보고는 slow 작업에 있습니다(약 70 s).
