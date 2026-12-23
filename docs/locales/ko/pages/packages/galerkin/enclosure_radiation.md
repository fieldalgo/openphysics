# 면 사이 복사 교환(2D 함체)

[English original](../../../../../packages/galerkin/enclosure_radiation.md)

`galerkin.thermal.solve_steady_heat`는 `enclosure_radiation=`을 받습니다. 나열한 바깥 변들이 메시의 빈
공간(공동, 두 물체 사이 틈)을 건너 서로 회색 확산 복사를 주고받고, 서로 보지 못하는 몫으로 주변과도 주고받습니다.
`galerkin.thermal.enclosure_view_factors`는 이때 쓰는 시야 인자를 돌려줍니다. 2D 평면 정상 풀이만 받습니다.
[주변으로의 표면 복사](thermal_radiation.md)(`radiation=`)에는 시야 인자가 없습니다.

## API와 단위

```python
import numpy as np
from galerkin import Mesh, annulus_mesh
from galerkin.thermal import enclosure_view_factors, solve_steady_heat

inner, outer = annulus_mesh(0.02, 0.03, 2, 16), annulus_mesh(0.05, 0.06, 2, 16)     # 진공 틈을 둔 두 관, 단위 m
shift = inner.num_nodes
mesh = Mesh(np.vstack([inner.nodes, outer.nodes]), np.vstack([inner.triangles, outer.triangles + shift]), {},
            {"inner_out": inner.boundary_edges["outer"], "outer_in": outer.boundary_edges["inner"] + shift})
fixed = {**{int(n): 800.0 for n in inner.boundary["inner"]},
         **{int(n) + shift: 300.0 for n in outer.boundary["outer"]}}

result = solve_steady_heat(
    mesh, thermal_conductivity=3.0, prescribed_temperature=fixed,
    enclosure_radiation={"inner_out": (0.7, 300.0), "outer_in": (0.45, 300.0)},  # (방사율, 주변 K)
)
result.outward_enclosure_radiative_heat_rate_per_depth   # 절점별 W/m, 양수는 물체를 떠남
result.newton_residuals                                  # Newton 수렴 기록

factors = enclosure_view_factors(mesh, boundary_tags=["inner_out", "outer_in"])
factors.view_factor        # (E, E): 행 i = 변 i를 떠난 복사 중 변 j에 처음 닿는 비율
factors.perimeter          # (E,) 변 길이, m
factors.edges, factors.surfaces   # 각 변의 절점 쌍과 태그
```

| 입력 | 계약 |
| --- | --- |
| enclosure_radiation | 바깥 변 태그 → `(emissivity, ambient_temperature)`, 상수 스칼라 |
| emissivity | `0 <= emissivity <= 1`, 무차원, 회색·확산 |
| ambient_temperature | 절대 K, `> 0`: 그 변의 시야 중 나열한 변이 차지하지 않은 몫이 보는 주변 |
| 변 | `radiation`의 변처럼 검사: 바깥 변, 소유 삼각형 하나, `enclosure_radiation` 안 중복 없음, 고정 절점 두 개 사이 변 아님. 한 변이 `radiation`, `convection`, `natural_convection`, 유속도 함께 가질 수 있음 |
| 좌표 | 평면만(`coordinate_system="axisymmetric"` 거부), NumPy 값만, `motion=`과 함께면 거부 |
| 열전도도 | 상수, 영역 표, 또는 [`ThermalConductivityModel`](thermal_nonlinear_conductivity.md) k(T): k(T) 접선과 교환 접선을 더해 한 Newton 풀이로 풂(아래 I1, I2) |

메시의 모든 바깥 변은 나열 여부와 관계없이 불투명합니다. 고체가 한 면을 다른 면에서 가립니다. 변은 바깥 법선
쪽(고체 밖)으로 방출합니다. 반투명 매질, 분광·방향 특성, 거울 반사는 모델에 없습니다.

## 정식화

나열한 변 하나가 radiosity J가 일정한 패치 하나입니다. 패치 방출 E_k = sigma ⟨T⁴⟩_k(4점 Gauss, 선형 변 온도의 4차식에
정확)로 조사와 radiosity는

`G = F J + f sigma T_amb⁴`, `J = eps E + (1 − eps) G`

입니다. `f_i = 1 − sum_j F_ij`는 변 i의 열린 몫으로, 그 변의 주변 온도에서 주변에 닿습니다(닫힌 함체는 반올림
안에서 f = 0). 패치의 순 바깥 유속은 `J − G = eps (E − G)`이고 바깥 절점 열률은

`integral(eps sigma T⁴ phi ds) − eps_k G_k integral(phi ds)`

입니다(점별 방출, 패치 상수 조사). 나열한 변이 서로 보지 않으면 G = sigma T_amb⁴이고 열률은 `radiation=`과
같습니다. 정확한 접선(희소 방출 부분과 G를 거친 밀집 결합)의 Newton으로 풀며, 정지 규칙, 오류
(`RadiationNewtonError`), 성분 열 수지(1e-10)는 [복사 풀이](thermal_radiation.md#newton-풀이)와 같습니다. 주변
온도에서 선형화한 교환의 해에서 시작합니다. 면 사이 복사만으로 붙잡힌 성분은 첫 복사 변의 주변 온도로 기준을
잡습니다. 물체를 붙잡는 것이 닫힌 함체뿐이면 절대 온도 수준이 정해지지 않아 풀 수 없습니다.

## 시야 인자

`L_i F_ij`는 변 i에서 변 j로 가며 다른 바깥 변을 만나지 않는 직선 측도의 절반입니다. 쌍마다 먼저 각 변을 상대
변 직선의 앞쪽으로 (정확히) 자릅니다.

- 자른 두 선분의 볼록 껍질 내부에 다른 바깥 변이 들어오지 않으면 `L_i F_ij`는 Hottel 교차 줄 식(정확)입니다.
- 들어오면 출발 선분을 사건 꼭짓점 두 개(상대 변의 끝과 껍질 안 가림 변의 끝, 모든 쌍)를 잇는 직선이 가로지르는
  곳과 그 꼭짓점에서 내린 수선의 발에서 나누고, 선분 길이의 1/8보다 긴 조각은 같은 길이로 더 나눈 뒤, 조각마다
  16점 Gauss–Legendre 규칙을 씁니다. 출발점마다 상대 변의 보이는 부분까지의 시야 인자는 정확합니다: 그림자 없는
  각 구간마다 `(1/2) sum |sin a − sin b|`.

쌍의 두 방향을 따로 계산하므로 `L_i F_ij = L_j F_ji`는 규칙의 정확도만큼 성립합니다(가리는 것이 없으면 정확).
풀이는 대칭화한 `(L F + (L F)ᵀ)/2`를 써서 교환이 에너지를 정확히 보존합니다.

## 비용과 크기

시야 인자는 나열한 변 P개, 바깥 변 B개일 때 O(P² B) 일이고, Newton 접선에는 P × P 밀집 블록이 있습니다. 나열한
변이 2000개보다 많으면 시야 인자를 계산하기 전에 거부합니다(`ValueError`, 한도와 받은 개수를 알림). 코어 하나에서
대략 P = 1000이면 9분·0.5 GiB, P = 2000이면 50분·1.5 GiB입니다. 2.3 GHz Intel Xeon 코어 하나(Linux)에서, 동심 두 고리 사이 틈(나열 변
P개, 바깥 변 2P개, 모든 벽 쌍이 안쪽 고리에 일부 가려짐)으로 잰 값:

| P | 시야 인자 | 시야 인자 최대 메모리 | Newton 접선(조립 한 번) | 접선 포함 최대 메모리 |
| --- | --- | --- | --- | --- |
| 250 | 24 s | 84 MiB | — | — |
| 500 | 105 s | 101 MiB | 0.05 s | 131 MiB |
| 1000 | 526 s | 186 MiB | 0.22 s | 310 MiB |
| 2000 | 3108 s | 527 MiB | 1.0 s | 1023 MiB |

이 사례에서 시야 인자는 대략 P^2.5로 늘어납니다. 가리는 쌍이 없는 공동은 훨씬 적게 듭니다(교차 줄만). 반올림은
작게 남습니다: P = 2000에서 행 합 오차 최대 8.5e-13, 상반 오차 4.7e-12. 250과 500 실행은 다른 작업과 코어를
나눠 썼습니다. 다른 CPU와 운영 체제는 재지 않았습니다.

## 검증

`tests/galerkin/test_enclosure_radiation.py`에는 구현을 재기 전에 등록한 관문이 있고, 아래는 잰 값입니다. 기준은
모두 시험 안에서 계산합니다.

| 관문 | 사례와 기준 | 측정 | 관문 값 |
| --- | --- | --- | --- |
| V1 | 직사각 공동(2 x 1.2 m, 벽 변 14개) 대 refsol `parallel_strips`; 삼각 공동(변 1.3, 0.9 m, 1.1 rad, 한 변에 5개) 대 `wedge`; 벽 대 벽 인자 | 3.9e-16; 3.3e-16 | 1e-10 |
| V2 | 닫힌 공동의 행 합: 직사각; 동심 24각형 사이 틈; L자 공동 | 1.3e-15; 2.7e-15; 1.3e-15 | 1e-10(볼록); 1e-6(가린 쌍) |
| V3 | 대칭화 전 상반 오차(가장 큰 L F 대비), 같은 공동 | 8.6e-16; 2.8e-15; 9.2e-16 | 1e-12(볼록); 1e-6 |
| V4 | 맞선 두 띠(폭 2 m, 간격 1.5 m, 각 12개 변) 사이 정사각·정육각·축 밖 정사각 장애물, 시험에서 쓴 다각형 둘레 팽팽한 줄과 비교 | 9.7e-16 – 2.4e-15 | 1e-6 |
| V4 | 내접 N각형(N = 32 – 256)이 refsol `strips_with_cylinder`로 가는 수렴 | 오차 3.4e-4 → 5.1e-6; 차수 2.055, 1.992, 2.013 | [1.6, 2.4] |
| V5 | 30각형 벽 안 중심을 비킨 10각형, 900 K와 400 K, `sigma (T1^4 - T2^4) L1 / (1/e1 + (L1/L2)(1/e2 - 1))`과 비교 | (1, 1): 1.3e-16; **(0.8, 0.3): 2.60e-4, (0.1, 0.9): 7.76e-6, 미달**; 교환 합은 4.2e-15 안에서 0 | 1e-10 |
| V6 | 동심 두 고리(안 0.25–0.5 m 1100 K, 바깥 1.0–1.3 m 320 K, k = 3 W/(m K), 방사율 0.7, 0.45) 대 1D 반경 해; 승온 L2 | 둘레 32–256개 변에서 1.58e-2, 4.04e-3, 1.02e-3, 2.55e-4; 차수 1.966, 1.991, 1.998 | [1.6, 2.4]; 최종 2e-3 |
| V7 | V6 닫힌 함체 순 교환, 합 / 크기 합 | ≤ 1.6e-14 | 1e-6 |
| V8 | V6의 Newton | 6회; 차수 1.90–1.99 | ≥ 1.8; ≤ 20 |
| V9 | 모든 방사율 0; 나열 변을 보지 않는 변 대 `radiation=` | 비트 동일, 열률 0; 0 | 비트 동일; 1e-12 |
| V10 | 주변 300 K로 열린 회색 판(방사율 0.6, 0.8, 간격 g = 1 cm), 판 1 순 열 대 radiosity 적분 방정식의 256점 Nyström 해, 패치 8–64 | w/g = 2, 4, 8: 최종 1.0e-6, 3.6e-6, 8.4e-6, 차수 ≥ 1.92, Richardson ≤ 1.7e-8; **w/g = 16: 차수 1.522, 1.926, 1.991, 미달**(최종 1.7e-5, Richardson 1.4e-7) | 최종 2e-3; 차수 ≥ 1.8; Richardson 2e-4 |
| V11 | 검은 등온 판 대 정확한 3절점 망 | ≤ 6.3e-16 | 1e-12 |
| X1–X3 | 고장 주입: 가림 검사 끔; 상반 깨기(L_i 대신 L_j); 반사 항 제거 | 행 합 0.5, V4 0.29; 상반 0.36; V5 0.76 | 관문을 넘어야 함 |

**V5와 V10은 등록대로 미달입니다.** 실패한 비교는 시험에 기록하고 assert하지 않습니다. 결과 뒤(사후):

- V5: 두 면 공식은 면마다 radiosity가 균일하다고 가정합니다. 등록 사례에서는 벽 radiosity가 4.1% 흩어지고, 풀이는
  이를 패치별로 풀어내므로 이 공식은 그 사례의 올바른 검사가 아닙니다(방사율 1이면 반사가 없어 성립). 따로 둔 사후
  시험은 변 수가 같은 동심 정다각형을 써서 대칭으로 면마다 radiosity를 균일하게 합니다: N = 10, 30과 방사율 쌍 셋
  모두 1.2e-16 – 8.1e-16(관문 1e-10). 등록 V5 사례는 고장 없이도 관문을 넘으므로 X3도 그 사례에 주입합니다(1.06).
- V10: w/g = 16 미달은 같은 이산화를 쓴 이전 구현에서 이미 알려져 있었고(1.52, 1.93, 1.99) 실행 전에 등록에
  적었습니다. 가장 굵은 8패치는 길이 2g로 핵 폭 g보다 굵습니다. 16–128 패치는 차수 1.926, 1.991, 1.998입니다(V10을
  대신하지 않는 사후 시험).

[`test_crosscheck_skfem_enclosure_radiation.py`](../../reference-comparisons.md)는 V6 고리(둘레 64개 변)를
scikit-fem P1 형식으로 풀고, 시야 인자·radiosity·반복은 시험에서 따로 씁니다(자른 교차 줄, 안쪽 다각형 둘레 팽팽한
줄): 온도 1.7e-14, 교환 열률 3.6e-14 안에서 일치합니다(관문 1e-9).

`tests/galerkin/test_enclosure_radiation_conductivity_model.py`는 함체 복사와 온도 의존 열전도도를 함께 검사합니다.

| 관문 | 사례와 기준 | 측정 | 관문 값 |
| --- | --- | --- | --- |
| I1(사후) | 상수 `ThermalConductivityModel` 대 상수 k 풀이, 둘레 32변의 V6 고리 | 2.1e-16 | 1e-12 |
| I2 | k = 3 exp(1e-3 (T - 300 K)) W/(m K)인 V6 고리 대 Kirchhoff 변환의 1D 반경 해(고리마다 log r에 선형, 틈을 건너는 회색 두 원기둥 교환); 온도 상승의 L2, 닫힌 교환, Newton | 1.07e-2, 2.70e-3, 6.77e-4, 1.69e-4; 차수 1.991, 1.998, 1.999; 교환 ≤ 1.6e-14; 6회, 차수 1.99–2.00 | V6–V8 관문 그대로 |

I2는 첫 실행 전에 썼고, I1의 한계는 두 기능을 처음 함께 돌린 뒤 정했습니다.

## 한계

- radiosity는 면별이 아니라 변별로 풉니다. 조사가 변하는 면에서는 radiosity도 변하므로, 두 면 함체 공식은 균일하지
  않은 사례의 올바른 검사가 아닙니다.
- 패치 상수 radiosity는 변이 틈을 건너는 거리보다 짧아지면 2차로 수렴합니다. 훨씬 굵은 변은 점근 전입니다(V10의
  w/g = 16).
- 시야 인자 규칙은 가리는 것이 없는 쌍에서 정확합니다. 일부 가려진 쌍은 위 조각에 16점 규칙을 씁니다. 그 직선
  위에 있지 않은 피적분 함수의 꺾임(예: 볼록하지 않은 한 경계의 두 꼭짓점을 잇는 선분이 비어 있을 때)은 나누지
  않고 적분합니다.
- 2D 평면 정상 열만: 축대칭 시야 인자, 과도 풀이는 없습니다. 3D 면은 [따로](enclosure_radiation_3d.md) 다룹니다. 참여 매질, 분광·방향 특성, 거울 반사도
  없습니다.
