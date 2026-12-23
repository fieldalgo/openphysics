# 엔탈피법 상변화

[English](../../../../../packages/galerkin/phase_change.md) | **한국어**

**한눈에**

- **하는 일:** `galerkin.phase_change.solve_phase_change_heat`는 고정 P1 삼각형 메시에서 고체–액체 상변화가 있는 2D 과도 열전도를 계산합니다. 잠열은 한 녹는 온도에서 흡수되거나(등온) 고상선과 액상선 사이의 mushy 구간에서 선형으로 흡수됩니다. 미지수는 노드 체적 엔탈피이고, 후퇴 Euler 각 단계를 반평활 Newton으로 풉니다.
- **1D:** 위아래 변을 단열로 둔 한 칸 띠 `rectangle_mesh(X, X/n, n, 1)`에서 풉니다. 이 메시의 P1 계는 1D 계와 같습니다.
- **한계:** 평면만, 경계값과 열원은 상수, 영역별 재료표 없음, 복사 없음, 녹을 때 밀도 변화 없음(유동·수축 없음), 3D 없음. 초기 상태는 온도로 주므로, 등온 녹는 온도에 정확히 있는 노드는 고체로 시작합니다.
- **검증:** 1상·2상 Stefan 문제를 Neumann 유사해와 비교, 에너지 보존, 시간·메시 수렴, 잠열 0 극한을 [과도 열](transient_heat.md)과 비교, mushy 구간 평활, 같은 이산의 scikit-fem. 등록한 수렴 차수 몇 개는 **미충족**입니다([검증](#검증) 참고).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.phase_change import solve_phase_change_heat

mesh = rectangle_mesh(0.05, 0.05 / 100, 100, 1)          # 1D 띠, m
wall = mesh.boundary["left"]
initial = np.full(mesh.num_nodes, 295.0)
initial[wall] = 320.0                                     # 벽은 320 K에서 시작
result = solve_phase_change_heat(
    mesh, thermal_conductivity={"solid": 0.24, "liquid": 0.15},          # W/(m K)
    volumetric_heat_capacity={"solid": 1.8e6, "liquid": 1.9e6},         # J/(m^3 K)
    volumetric_latent_heat=1.9e8,                                        # J/m^3
    solidus_temperature=300.0, liquidus_temperature=300.0,               # K, 등온
    time=np.linspace(0.0, 3600.0, 121), initial_temperature=initial,
    prescribed_temperature={int(i): 320.0 for i in wall})
melted = result.liquid_fraction[-1]
```

예제 값은 단위를 보이기 위한 것이며 검증한 물성 기록이 아니고, 풀이 결과도 여기 옮기지 않습니다.

정확한 키워드 전용 API:

```text
solve_phase_change_heat(
    mesh, *, thermal_conductivity, volumetric_heat_capacity, volumetric_latent_heat,
    solidus_temperature, liquidus_temperature, time, initial_temperature,
    prescribed_temperature, heat_source_density=None, inward_heat_flux=None,
    convection=None, lumped_mass=True)
```

## 모형

체적 엔탈피 H(J/m³)는 고상선 온도 T_s의 고체에서 0입니다. c_s, c_l은 두 상의 열용량, c_m = (c_s + c_l)/2, L은 단위 부피당 잠열, T_l은 액상선 온도입니다.

```text
H(T) = c_s (T - T_s)                                   T <= T_s
     = c_m (T - T_s) + L (T - T_s)/(T_l - T_s)        T_s < T < T_l   (mushy)
     = c_m (T_l - T_s) + L + c_l (T - T_l)             T >= T_l
```

T_s = T_l(등온)이면 가운데 줄이 평탄 구간이 됩니다. H가 0에서 L까지 가는 동안 T = T_m입니다.
액상률 f는 고체에서 0, mushy 구간에서 (T − T_s)/(T_l − T_s)(등온 평탄 구간에서는 H/L), 액체에서 1입니다. 열전도도는 고체에서 k_s, 액체에서 k_l, 그 사이에서는 T에 선형입니다. 전도항은 Kirchhoff 변수

```text
u(T) = T_s에서 T까지 k(T') dT'의 적분
```

를 써서 div(k grad T) = div(grad u)로 씁니다. T(H), u(H), f(H)는 노드 H의 조각별 함수입니다.

## 이산과 풀이

```text
M (H_n - H_{n-1})/dt_n + K1 u(H_n) + Hc T(H_n) - B + G - F = 0
```

- K1은 k = 1의 P1 강성입니다.
- M은 밀도 1의 P1 질량입니다. 집중(`lumped_mass=True`, 기본) 또는 일치 질량을 씁니다.
- Hc와 B는 대류 변 질량과 주변 하중, G는 바깥 방향 플럭스 하중(g = 0.0 − q_in), F는 열원 하중입니다. 여기서 받는 상수 자료에서는 모두 정확합니다.
- Dirichlet 노드는 H = H(T_D)로 고정합니다. H(T)는 등온 평탄 구간 밖에서 일대일이므로, 등온 녹는 온도와 같은 지정 온도는 거부합니다.
- k_s = k_l이면 Kirchhoff 항은 k K1 T이고, L = 0이면 계는 선형 후퇴 Euler 열 방정식입니다.

각 단계는 이전 엔탈피에서 시작해 반평활 Newton을 돕니다. 접선은 M/dt + K1 diag(du/dH) + Hc diag(dT/dH)입니다. 꺾임점(H = 0 또는 액상선 엔탈피)에 있는 노드는 걸음이 향하는 쪽의 한쪽 미분을 씁니다. 자유 잔차에 대한 되돌림 탐색이 걸음을 최대 20번 반으로 줄입니다. 감소를 찾지 못하면 선형 완화 (M/dt + μ K1) ΔH = −R(μ ≥ max du/dH)를 다섯 번 합니다. 이 완화는 어떤 걸음 크기에서도 수렴합니다. 그다음 Newton을 다시 합니다.

정규화 자유 잔차가 1e-12 이하가 되거나, 1e-8 아래에서 더 이상 반으로 줄지 않으면 멈춥니다. 한 단계는 반복 1000회에 자유 노드마다 8회를 더한 만큼 돌 수 있습니다(`MAX_ITERATIONS`, `ITERATIONS_PER_NODE`). 등온 경계 근처에서는 선 탐색이 아주 짧은 걸음을 받아들일 수 있고, 그러면 잔차가 느리지만 꾸준히 줄어듭니다. 한 단계에 필요한 반복은 메시와 함께 늘어납니다: 자유 노드마다 최대 5.3회를 쟀고, 25단계로 녹인 400칸 얼음 띠의 한 단계에서는 2890회였습니다. 예전 상한 50회는 이런 단계를 아직 수렴하는 중에 멈췄습니다. 상한에 이르거나 1e-8 위에서 끝난 단계는 `time_index`, `time`, `history`, `reason`을 가진 `PhaseChangeConvergenceError`(ValueError)를 냅니다. 단계는 열수지도 합산 열률의 1e-10 안에 있을 때만 수렴한 것으로 봅니다. 잔차 기준을 맞추고도 잔차의 합이 그 밖에 있는 단계가 있습니다. 예를 들어 정상 상태에 가까운 상태에서 시작한 단계에서 정규화 잔차 6.2e-13과 수지 -1.06e-9를 쟀습니다. 그런 단계는 반복을 이어 갑니다. 잔차가 반올림 바닥에 이르렀는데도 수지가 맞지 않으면, 수지를 밝히는 별도의 이유와 함께 거부합니다.

일치 질량은 [과도 열](transient_heat.md)과 비교하려고 둡니다. 날카로운 경계에서는 온도가 단조롭지 않게 나오므로(일치 질량 엔탈피법의 알려진 성질) 기본은 집중 질량입니다.

## 입력과 결과

| 입력 | 계약 |
|---|---|
| thermal_conductivity, volumetric_heat_capacity | 두 상에 같은 유한 > 0 스칼라, 또는 `{"solid": 값, "liquid": 값}`(정확히 이 두 키) |
| volumetric_latent_heat | 유한 ≥ 0, J/m³ |
| solidus_temperature, liquidus_temperature | 유한 K, solidus ≤ liquidus; 같으면 등온 상변화 |
| time | 1D, 둘 이상, 음이 아니고 순증가하는 초 |
| initial_temperature | 유한 (N,) K; time[0]의 지정 온도와 32 eps 안에서 일치 |
| prescribed_temperature | 노드 → K 또는 callback(time) → K |
| heat_source_density | `None` 또는 상수 W/m³ |
| inward_heat_flux | `None` 또는 `{boundary_edges 꼬리표: q_in}`, 상수 W/m², 들어가는 쪽이 양 |
| convection | `None` 또는 `{boundary_edges 꼬리표: (h, T_amb)}`, 상수, h ≥ 0 |
| lumped_mass | `True`(기본) 또는 `False` |

양에 문자열을 주면 TypeError, 그 밖의 잘못된 입력은 ValueError입니다.

`inward_heat_flux`와 `convection`의 변은 `solve_transient_heat`와 같은 방식으로 검사합니다. 각 변은 바깥 변(삼각형
하나에 닿는 변)이어야 하고, 한 조건의 모든 꼬리표를 통틀어 방향과 관계없이 한 번만 나와야 합니다. 두 번 나온 변은
예전에 두 번 적재되었습니다. 두 절점이 모두 지정된 변의 열유속이나 대류는 거부합니다.

`PhaseChangeHeatResult`는 고정(frozen) 결과이고 배열은 읽기 전용 복사본이며, `.units`가 각 양 필드의 SI 단위를 줍니다. 필드는 다음과 같습니다.

- `time` (Nt,).
- `temperature`, `liquid_fraction`, `volumetric_enthalpy`, 각각 (Nt, N).
- `heat_flux` (Nt, M, 2): 각 삼각형에서 P1 Kirchhoff 보간의 −grad, W/m².
- `stored_heat_per_depth` (Nt,) = 1ᵀ M H, J/m.
- `generated_heat_rate_per_depth` (Nt, N).
- 단계 열률, 각각 (Nt−1, N): `reaction_heat_rate_per_depth`(고정 노드, 양이면 열 주입), `residual_heat_rate_per_depth`, `heat_storage_rate_per_depth`, `outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`. 마지막 둘은 플럭스·대류 자료가 없으면 None입니다.
- 단계마다의 `iteration_count`와 `newton_residuals`.
- 재료 상수, 메시와 지정 온도 기록의 복사본.

매 단계 저장 열률의 합은 생성 + 반력 − 지정 − 대류 열률의 합과 같습니다. 열률은 깊이 1 m당(W/m)이므로, W가 필요하면 두께를 곱합니다.

## 검증

2026-12-16에 코드와 결과 전에 사전 등록했고, 같은 날 Linux(Python 3.13, NumPy·SciPy는 `tools/requirements-py312-linux.txt` 고정 버전)에서 쟀습니다. 시험: `tests/galerkin/test_phase_change.py`, `test_crosscheck_skfem_phase_change.py`.

**공통 조건.**

- T_m = 273.15 K. 왼쪽 벽은 283.15 K로 고정하고 오른쪽 끝은 단열입니다.
- 정확한 Neumann 해를 t0 = 0.01 s에 놓고 0.25 s에 비교합니다.
- 1D 사례는 n칸 한 칸 띠와 2n 단계를 씁니다.
- e_s는 녹은 길이 l_h = Σ w_i f_i / 높이(w_i는 집중 가중치)의 상대 오차입니다. 온도 오차는 집중 L2와 노드 최대 노름을 벽–초기 온도차로 나눈 값입니다.
- 차수는 이웃 오차의 log2 비이고, 마지막 두 쌍이 각각 문턱을 넘어야 합니다.

**기준 해.** 1상 해는 s = 2λ√(α_l t), λ e^{λ²} erf λ = St/√π입니다. 2상 해는 다음 방정식을 씁니다.

```text
St_l / (e^{λ²} erf λ) − St_s / (ν e^{ν²λ²} erfc(νλ)) = λ √π,    ν = sqrt(α_l / α_s)
```

**결과 뒤의 정정:** 등록 문서는 St_s / ν 자리에 St_s ν를 적었습니다. 등록한 온도 분포를 Stefan 조건 L ds/dt = −k_l T_l,x + k_s T_s,x에 넣으면 St_s / ν가 나오고, 시험이 닫힌 해가 이 조건을 만족하는지 확인합니다. 온도 분포와 모든 문턱은 등록한 그대로입니다. 정정 전의 근으로는 P2가 모든 메시에서 13–14 %에 머물렀습니다.

| 기준 | 사례 | 문턱 | 측정 | |
|---|---|---|---|---|
| P1 | 1상, k = c = 1, L = 10(St = 1), n = 25 … 400 | 최세 e_s, L2 ≤ 5e-3, 최대 ≤ 2e-2; 차수 ≥ 0.8 | e_s 3.1e-7, L2 1.3e-4, 최대 2.3e-4; e_s 차수 1.56, 2.04, 0.789, 9.76; L2 차수 1.79, 0.38, −0.15, 1.41 | **registered, not met**: 차수 0.789(e_s), −0.154(L2); 크기는 통과 |
| P2 | 2상, k_s 2, c_s 1.5, T_i 263.15 K, X = 4 m, n = 50 … 800 | P1과 같음; 벽 열량 1e-2 안 | e_s 2.0e-3(차수 1.21, 1.39), L2 1.8e-4(차수 0.882, 0.789), 최대 2.1e-3, 벽 열량 1.2e-3 | **registered, not met**: L2 차수 0.789; 나머지는 통과 |
| P3 | P2 n = 200, 50 … 1600 단계(자기 수렴) | 차수 ≥ 0.8 | 녹은 길이 0.98, 1.00; 온도 1.01, 1.01 | 통과 |
| P4 | 열수지: P2 n = 200; 대류·플럭스·열원의 2D 사각형, 집중·일치 질량 | 단계 ≤ 1e-12, 누적 ≤ 1e-10 | 3.5e-16, 5.3e-14 | 통과 |
| P5 | L = 0, k 2, c 3, 4 × 4 정사각형, 움직이는 Dirichlet, 대류, 플럭스, 열원 | 일치 질량 vs `solve_transient_heat` ≤ 1e-10; 집중 질량 vs 밀집 후퇴 Euler ≤ 1e-12; 보정 ≤ 2 | 5.1e-15(비트 일치 아님), 2.1e-14, 1 | 통과 |
| P6 | P2, n = 400, mushy 폭 δ = 0 … 1.6 K | ≤ 20회로 수렴; δ = 1e-9가 δ = 0의 1e-6 안; δ ≤ 0.4 K에서 D(δ) ≤ 1e-2 | 보정 ≤ 5; 4.7e-7, 2.9e-11; D 2.6e-3, 4.9e-3, 8.2e-3, **1.32e-2**(0.05, 0.1, 0.2, 0.4 K) | 0.4 K에서 **registered, not met** |
| P7 | 찌그러진 4 × 0.25 m 띠(내부 노드를 0.2 h까지 이동)의 P2, n_x = 64, 128, 256 | 최세 e_s, L2 ≤ 1e-2; 차수 ≥ 0.8 | e_s 6.1e-3(차수 3.16, −0.242), L2 3.1e-4(차수 0.89, 2.19) | **registered, not met**: e_s 차수 −0.242 |
| P8 | scikit-fem 12.0.2(BSD-3-Clause), P7 n_x = 64, 20단계, 자체 법칙과 완화 풀이 | ≤ 1e-9 | T 5.1e-14, H 2.9e-12 | 통과 |
| P9 | 거부와 비수렴 | 오류 발생 | 시험에 나열한 대로 | 통과 |

**평활 폭.** P6(벽 과열 10 K, n = 400)에서 녹은 길이는 mushy 폭 δ가 커질수록 등온 결과에서 벗어납니다. 아래
연구는 이 차이가 대부분 mushy 경계의 이산화 오차이며(n = 400에서 800으로 가면 약 4분의 1 줄어듦) δ에 비례하지도 않음을
보입니다.

| δ (K) | 0.05 | 0.1 | 0.2 | 0.4 | 0.8 | 1.6 |
|---|---|---|---|---|---|---|
| D(δ) | 2.6e-3 | 4.9e-3 | 8.2e-3 | 1.3e-2 | 2.2e-2 | 3.9e-2 |

mushy 구간은 수치 보조가 아니라 모형 선택입니다. δ = 0에서도 풀이는 똑같이 수렴합니다. 경계 위치 1 %가 중요하면 δ를 구동 온도차의 약 2 % 이하로 두십시오.

**미충족 읽기.** 실패한 기준은 모두 쌍별 수렴 차수이고, 크기 기준은 모두 통과했습니다. 등온 엔탈피법의 노드 온도와 녹은 길이는 단조롭게 수렴하지 않습니다. 비교 시각에 경계가 칸 안의 어디에 있느냐에 따라 오차가 달라지기 때문입니다(고정 격자 엔탈피법의 계단 현상). 시간 걸음만 줄이면(P3) 깨끗한 1차가 나옵니다. 이것은 결과 뒤의 관찰이며 기준은 등록한 그대로입니다.

### 놓친 기준의 원인(결과 뒤의 연구)

이 결과 뒤에, 그러나 자기 실험 전에 등록한 연구가 위의 계단 읽기와 P6의 mushy 폭 설명을 시험했습니다.
`studies/phase_change_unmet_causes.py`가 다시 돌립니다(한 스레드로 약 5분). 실험마다 예측한 신호가 나타나고 경쟁 가설의
신호가 나타나지 않을 때만 원인을 정합니다. 위의 기준과 문턱은 바꾸지 않습니다. Linux, OpenBLAS 한 스레드: Haswell과 SkylakeX
커널이 같은 판정과 같은 자릿수를 줍니다.

연구는 먼저 기준 숫자를 재현했습니다: P1 e_s 3.06e-7, P2 2.05e-3, P7 6.09e-3, P6 D(0.4 K) 1.324e-2.

**계단(P1, P2, P7): 셋 모두 가려지지 않았습니다.**

- **시험.** 셀 통과가 다섯 번 이상 들어가는 창의 모든 시간 단계에서 비교했습니다. P1은 n = 200, [0.20, 0.25] s, P2는
  [0.05, 0.25] s, P7은 n_x = 256입니다. 추세를 뺀 오차의 주기(영점 교차 간격 평균의 두 배)를 재고, 경계가 한 칸을
  지나는 평균 시간과 비교했습니다.
- **녹은 길이.** 주기가 셀 통과 시간과 0.5 %(P1), 0.6 %(P2), 1.4 %(P7) 안에서 맞습니다.
- **온도 L2 오차.** P1에서는 0.6 % 안에서 맞지만, P2와 P7에서는 그 절반입니다(비 0.49).
- **메시 크기 60개(P1).** n을 곱한 오차는 칸 안의 경계 위치의 함수가 아닙니다. 위치 구간 여덟 개 안의 퍼짐이 구간 사이
  퍼짐의 0.62(녹은 길이)와 0.37(온도)로, 계단의 0.3보다 큽니다.
- **P1의 경쟁 가설.** P1의 작은 오차(약 1e-4)에서는 단계를 네 배로 늘리면 e_s가 1.2e-4 바뀌고, 시작 시각을 0.005나
  0.02 s로 옮기면 1.1e-3까지 바뀝니다. 둘 다 진동 진폭(8.8e-5)을 넘으므로, 시간 단계와 시작 시각이 경계 위치만큼
  중요합니다.
- **P2와 P7의 경쟁 가설.** 단계와 시작 시각은 e_s와 온도 오차를 진폭의 9 % 이하로만 바꿉니다(P2 1.3e-2,
  P7 6.0e-3).
- **사후**(판정에 쓰지 않음): P1처럼 메시 크기에 걸쳐 구간으로 나누면 P2 0.14·0.22, P7 0.06·0.12입니다.
- **읽기.** P2의 녹은 길이와 P7에서는 그 사례에서 잰 모든 신호가 계단을 가리킵니다. 그러나 크기 사이 시험은 P1에
  등록했고, P1에서는 맞지 않습니다. P2의 온도 오차는 셀 통과 주기의 절반으로 진동합니다. 다음 조치는 정해지지
  않았습니다.

**P6, mushy 폭: 메시에 따르는 부분이 지배합니다.**

- 0.1, 0.2, 0.4 K에서 D(δ)는 다음과 같습니다.

  | 메시 | 0.1 K | 0.2 K | 0.4 K |
  |---|---|---|---|
  | n = 200 | 6.41e-3 | 1.13e-2 | 1.77e-2 |
  | n = 400 | 4.90e-3 | 8.15e-3 | 1.32e-2 |
  | n = 800 | 3.54e-3 | 5.96e-3 | 1.02e-2 |

- n = 400에서 800으로 가면 D가 28 %, 27 %, 23 % 줄어듭니다. 모형 효과라면 10 % 이하여야 합니다.
- 따라서 n = 400에서 등록한 D(δ)는 대부분 mushy 경계의 이산화 오차이고, 연속 문제가 δ에 보이는 응답이 아닙니다.
- 등록한 여섯 폭에 걸친 로그–로그 기울기는 0.76이라, D가 δ에 비례하지도 않습니다.
- 위의 δ 안내는 n = 400 값에서 나온 것입니다.

## 한계

- 평면 2D만(1D는 띠로); 축대칭·3D 풀이 없음. 영역별 재료표, 시간에 따라 변하는 플럭스·대류·열원, 복사, JAX·PyTorch 입력 없음.
- 한 재료: 밀도 변화, 용융물 유동, 과냉각, 핵생성 없음.
- 초기 상태는 온도로 줍니다. 등온 녹는 온도에 정확히 있는 노드는 고체로 시작하므로, 일부 녹은 등온 초기 상태는 줄 수 없습니다.
- 일치 질량 선택은 날카로운 경계에서 진동합니다.
- 시간 걸음은 요청한 것 그대로입니다(적응 걸음 없음). Newton 반복마다 다시 분해합니다(성능 주장 없음).
- scikit-fem 비교는 엔진과 같은 저자가 썼고, 물리가 아니라 이산해를 확인합니다.
