# 면 사이 복사 교환(3D 함체)

[English original](../../../../../packages/galerkin/enclosure_radiation_3d.md)

`galerkin.thermal3d.solve_steady_heat_3d`는 `enclosure_radiation=`을 받습니다. 태그한 면의 바깥 삼각형들이
메시의 빈 공간(공동, 두 물체 사이 틈)을 건너 서로 회색 확산 복사를 주고받고, 서로 보지 못하는 몫으로 주변과도
주고받습니다. `galerkin.thermal3d.enclosure_view_factors_3d`는 이때 쓰는 시야 인자를 돌려줍니다. 3D 정상
풀이이며, 2D 평면판은 [면 사이 복사 교환(2D 함체)](enclosure_radiation.md)입니다. [주변으로의 표면
복사](thermal_radiation.md)(`radiation=`)에는 시야 인자가 없습니다.

## API와 단위

```python
import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermal3d import enclosure_view_factors_3d, solve_steady_heat_3d

plate = box_mesh(0.1, 0.1, 0.01, 4, 4, 1)                  # 0.1 m 떨어져 마주 보는 두 판, 단위 m
shift = plate.num_nodes
mesh = Mesh3D(np.vstack([plate.nodes, plate.nodes + [0.0, 0.0, 0.11]]), np.vstack([plate.tets, plate.tets + shift]),
              tagged_faces={"lower_top": plate.tagged_faces["z1"], "upper_bottom": plate.tagged_faces["z0"] + shift})
fixed = {**{int(n): 800.0 for n in plate.boundary["z0"]},
         **{int(n) + shift: 320.0 for n in plate.boundary["z1"]}}

result = solve_steady_heat_3d(
    mesh, thermal_conductivity=3.0, prescribed_temperature=fixed,
    enclosure_radiation={"lower_top": (0.7, 320.0), "upper_bottom": (0.45, 320.0)},  # (방사율, 주변 K)
)
result.outward_enclosure_radiative_heat_rate   # 절점별 W, 양수는 물체를 떠남
result.newton_residuals                        # Newton 수렴 기록

factors = enclosure_view_factors_3d(mesh, boundary_tags=["lower_top", "upper_bottom"])
factors.view_factor        # (F, F): 행 i = 면 i를 떠난 복사 중 면 j에 처음 닿는 비율
factors.area               # (F,) 면 넓이, m^2
factors.faces, factors.surfaces   # 바깥쪽으로 감은 절점 세 개와 각 면의 태그
```

| 입력 | 계약 |
| --- | --- |
| enclosure_radiation | 바깥 면 태그(`mesh.tagged_faces`) → `(emissivity, ambient_temperature)`, 상수 스칼라 |
| emissivity | `0 <= emissivity <= 1`, 무차원, 회색·확산 |
| ambient_temperature | 절대 K, `> 0`: 그 면의 시야 중 나열한 면이 차지하지 않은 몫이 보는 주변 |
| 면 | `radiation` 면과 같이 검사: 비지 않은 바깥 태그, `enclosure_radiation` 안 중복 면 없음, 태그의 모든 삼각형이 완전히 고정되지 않음. 한 면에 `radiation`, `convection`, `natural_convection`, 열유속을 함께 줄 수 있음 |
| 조합 | `radiation=`, `natural_convection=`, [`ThermalConductivityModel`](thermal_nonlinear_conductivity.md) k(T)와 한 Newton 풀이(아래 W14); `motion=`과 열접촉은 거부; NumPy 값만 |
| 크기 | 나열한 면 3000개까지(넘으면 시야 인자 계산 전에 한도와 개수를 적은 `ValueError`) |

메시의 모든 바깥 삼각형은 나열 여부와 상관없이 불투명합니다. 고체가 한 면을 다른 면에서 가립니다. 면은
바깥쪽(고체 밖)으로 방사합니다. 반투명 매질, 스펙트럼·방향 특성, 정반사는 다루지 않습니다.

## 정식화

나열한 삼각형 하나하나가 radiosity J가 일정한 조각입니다. 조각 방사 E_k = sigma ⟨T⁴⟩_k(Radon 7점 규칙,
선형 면 온도의 4차식에 정확)로 조사와 radiosity는

`G = F J + f sigma T_amb⁴`, `J = eps E + (1 − eps) G`

이고, `f_i = 1 − sum_j F_ij`는 면 i의 열린 몫으로 그 면의 주변 온도에 닿습니다. 바깥쪽 절점 열 흐름률은
`integral(eps sigma T⁴ phi dA) − eps_k G_k integral(phi dA)`입니다. 대수, 정확한 접선(성긴 방사 부분과 G를
통한 조밀 결합), Newton 멈춤 규칙, 오류(`RadiationNewtonError`), 열 균형(1e-10)은 [2D 함체
풀이](enclosure_radiation.md#정식화)와 같습니다. 함체 복사만으로 붙들린 성분은 첫 복사 면의 주변 온도에
고정합니다.

## 시야 인자

`A_i F_ij`는 쌍마다 면 i 쪽에서 계산합니다.

1. 각 삼각형을 상대 평면 앞쪽 반공간으로 정확히 자릅니다.
2. 안쪽 적분은 정확합니다. 단위 법선 n인 점 x에서 그 앞의 다각형까지 인자는 변들에 대한
   `(1/2 pi) sum_k gamma_k n · u_k`입니다(gamma_k는 변이 x에서 이루는 각, u_k는 x와 변을 지나는 평면의 단위 법선).
3. 잘린 원본 위 바깥 적분은 적응 분할 위 Radon 규칙입니다. 부분 삼각형의 지름이 대상까지 거리의 1/4보다
   크면 넷으로 나누고, 최대 6번까지 나눕니다(맞닿는 쌍은 거기서 멈춤).
4. 가림은 광선으로 판정합니다. 쌍의 차단 후보는 두 잘린 다각형 사이 선분을 둘러싼 캡슐에 닿고, 그 평면과 각
   변 평면이 두 다각형을 한쪽에 남기지 않는 바깥 삼각형입니다(두 시험 모두 정확). 후보가 있으면 각 다각형을
   16조각(잘려 사각형이 되면 32조각)으로 나누고 조각 중심의 모든 쌍을 광선으로 잇습니다. 광선이 모두 통과하면
   3단계의 가림 없는 적분을 그대로 쓰고, 아니면 원본 조각(Radon 규칙)과 보이는 대상 조각에 대한 정확한 점-조각
   인자의 합을 씁니다.

쌍의 두 방향은 따로 계산하고, 풀이는 대칭화한 `(A F + (A F)ᵀ)/2`를 써서 나열한 면 사이 교환이 에너지를
정확히 보존합니다. 4단계의 한계는 광선이 놓치는 것입니다. 조각 중심 간격보다 작은 차단면은 광선 사이로 빠질 수
있고, 일부만 가린 대상 조각은 통째로 보이거나 가린 것으로 셉니다. 가린 쌍의 행 합은 면 크기에 대해 1차로
수렴합니다(W7).

## 비용과 크기

시야 인자는 나열한 면 P개에 대해 O(P²) 쌍 작업과, 차단 후보가 있는 쌍의 광선 시험이 듭니다. Newton 접선에는
조밀한 P × P 블록이 있습니다. 2.1 GHz Intel Xeon(Linux) 한 코어에서, 동심 icosphere 두 개 사이 틈(W11
메시)으로 잰 값입니다.

| 나열한 면 P | 메시 | 시야 인자 | 시야 인자 최대 메모리 | Newton 접선(조립 1회) | 접선 포함 최대 메모리 |
| --- | --- | --- | --- | --- | --- |
| 160 | icosphere 수준 1 | 15 s | 171 MiB | 0.02 s | 171 MiB |
| 640 | icosphere 수준 2 | 164 s | 268 MiB | 0.30 s | 313 MiB |
| 2560 | icosphere 수준 3 | 약 3100 s | 재지 않음 | 재지 않음 | 재지 않음 |

여기서 시야 인자는 160면에서 640면까지 약 P^1.75로 늘어납니다. 2560면 시간은 다른 실행과 기계를 함께 쓴 무거운
시험의 값입니다. 닫힌 정육면체 192면과 768면(가림 없음, 맞닿는 쌍이 많음)은 9.1 s와 96 s였습니다.

나열한 면이 3000개를 넘으면 시야 인자 계산 전에 거부합니다. 다른 CPU와 운영체제는 재지 않았습니다.

## 검증

`tests/galerkin/test_enclosure_radiation3d.py`에는 구현을 재기 전에 등록한 관문이 있고, 아래는 잰 값입니다.
모든 기준은 시험 안에서 계산합니다(`tests/galerkin/enclosure3d_cases.py`).

| 관문 | 사례와 기준 | 측정 | 관문 값 |
| --- | --- | --- | --- |
| W1 | 1 x 0.7 m 같은 평행 동축 직사각형, 0.5 m 간격, 각 24 삼각형, Howell C-11 | 2.3e-10 | 1e-8 |
| W2 | 공통 변을 가진 수직 직사각형(1 x 0.6, 1 x 0.8 m), C-14 | 1.4e-10 | 1e-5(1e-6으로 등록, 결과 전에 바꿈) |
| W3 | 동축 원판(반지름 0.5, 0.4 m, 간격 0.3 m)을 내접 N각형 부채꼴로, N = 16–128, C-41 | 7.8e-3 → 1.2e-4; 차수 2.018, 2.005, 2.001 | [1.6, 2.4]; 최종 1e-3 |
| W4 | 닫힌 단위 정육면체(벽마다 2 x 2, 48면)의 행 합 | 2.2e-10 | 1e-8 |
| W5 | 대칭화 전 정육면체 상호성, 가장 큰 A F에 대한 비 | **4.08e-6, 미충족** | 1e-8 |
| W6 | 동심 icosphere(0.5 m, 1.0 m), 수준 1, 2: 안쪽 구의 행(가림 없음) | 2.0e-10, 8.6e-11 | 1e-8 |
| W7 | 바깥 구의 행(안쪽 구가 가림); A2 × 자기 인자 대 A2 − A1 | 1.7e-3 → 4.0e-4; 1.2e-3 → 2.0e-4 | 최종 5e-3, 감소 |
| W8 | 대칭화 전 icosphere 상호성 | 2.2e-3, 1.7e-3 | 1e-2 |
| W9 | 흑체 등온 icosphere(900 K, 400 K), 다면체 A1의 sigma (T1⁴ − T2⁴) A1 | 2.5e-12, 2.2e-12 | 1e-6 |
| W10 | 회색 (0.8, 0.3), (0.1, 0.9), 구 넓이의 두 구 공식 | 7.1e-2 → **1.87e-2, 1.88e-2, 미충족**(감소) | 최종 1e-2, 감소 |
| W11 | 두 껍질(0.25–0.5 m 안쪽 1100 K, 1.0–1.3 m 바깥 320 K, k = 3 W/(m K), 방사율 0.7, 0.45, 주변 320 K), 1D 반경 해; 상승분의 상대 L2 | 수준 1, 2: 7.00e-2, 1.84e-2; 수준 3(무거운 단계): 4.66e-3; 차수 1.929, 1.980 | 마지막 두 수준 차수 [1.6, 2.4]; 최종 2e-2 |
| W12 | W11의 알짜 교환, 합 / 크기 합 | **수준 1 1.11e-3, 미충족**; 수준 2 1.95e-4; 수준 3 8.5e-5 | 1e-3 |
| W13 | W11의 Newton | 7회, 차수 1.99 | ≥ 1.8; ≤ 20 |
| W14 | k = 3 exp(1e-3 (T − 300 K))인 W11, Kirchhoff 변환 해 | 9.08e-2, **수준 2 2.42e-2, 미충족**; 수준 3(무거운 단계) 6.15e-3; 차수 1.910, 1.974; 교환 1.14e-3(**미충족**), 2.0e-4, 8.7e-5; Newton 6회, 차수 2.0 | W11–W13 관문 |
| W15 | 모든 방사율 0; 나열한 면을 보지 않는 면 대 `radiation=` | 비트 동일; 8.1e-17(온도), 8.1e-16(율) | 비트 동일; 1e-12 |
| W16 | 바꾸기 전후 2D 함체 결과와 키 없는 기존 3D 결과 | 다이제스트 동일(2D 고리, 3D 6사례) | 동일 |
| X1–X3 | 결함 주입: 가림 끔; 상호성 깨기(A_i 대신 A_j, 면 크기가 다른 벽의 정육면체); 반사 몫 뺌 | 바깥 행 0.25; 0.80; W10 0.48 | 관문을 넘어야 함 |

**W5, 수준 1의 W12, 기본 단계(수준 2)에서 W14의 최종 오차는 등록대로 충족하지 못했습니다.** 수준 3(`OPENPHYSICS_ENCLOSURE3D_GATES=1`)에서는 W14 최종 오차 6.15e-3이 관문 안입니다. 실패한 비교는 시험에 기록하고
단언하지 않습니다. W5: 변을 공유하는 쌍의 바깥 적분이 깊이 한도에서 멈춰 두 방향이 거기서 다릅니다. 행 합은
충족합니다. W10: 다면체 넓이가 구 넓이와 O(h²)만큼 달라, 오차가 약 1.9 차수로 줄어듭니다. W12: 320 K 주변에
닿는 바깥 면의 열린 몫이 가린 행 합의 1차 오차(W7)입니다.

[`test_crosscheck_skfem_enclosure_radiation3d.py`](../../reference-comparisons.md)는 W11 껍질(수준 1)을
scikit-fem P1 형식과 시험 안에서 쓴 radiosity·반복으로 풀고, galerkin 시야 인자 행렬을 공유 입력으로 씁니다.
온도 4.0e-15, 교환율 1.4e-14 안에서 맞습니다(관문 1e-9). 전도, 교환과 그 Newton 풀이를 검사하며 시야 인자는
검사하지 않습니다.

## 한계

- 광선 가림: 쌍의 조각 간격보다 작은 차단면을 놓칠 수 있고, 일부만 가린 조각은 통째로 보이거나 가린 것으로
  셉니다. 가린 행 합은 1차로 수렴합니다(W7).
- 변이나 꼭짓점을 공유하는 쌍은 바깥 적분의 깊이 한도에서 멈춥니다(W5).
- radiosity는 면 단위가 아니라 삼각형 단위로 풉니다. 조각별 상수 radiosity입니다.
- 3D 정상 열만: 과도 풀이, 참여 매질, 스펙트럼·방향 특성, 정반사는 없습니다.
