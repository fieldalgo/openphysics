# 3D 정상 열전 냉각과 발전

[English](../../../../../packages/galerkin/thermoelectric3d.md) | **한국어**

`galerkin.thermoelectric3d`는 미터 단위 `Mesh3D`의 P1 사면체에서 정상 직류 전도와 열전도를 양방향으로 묶어 풉니다.
열전 냉각기나 발전 소자의 온도, 전위, 단자 전류와 전압, 양쪽에서 드나드는 열량을 줍니다.

```python
from galerkin.thermoelectric3d import SeebeckModel, solve_steady_thermoelectric_3d

result = solve_steady_thermoelectric_3d(
    mesh, electrical_conductivity=1e5, thermal_conductivity=1.5, seebeck_coefficient=2e-4,
    prescribed_temperature={**cold_nodes, **hot_nodes}, initial_temperature=300.0,
    prescribed_electric_potential={"hot": 0.0}, inward_current={"cold": 0.5})
result.reaction_heat_rate_on("cold")        # 찬 쪽에서 빼내는 열(W)
```

실행 예제는 [`thermoelectric_cooler_3d.py`](../../../../../../examples/galerkin/thermoelectric_cooler_3d.py)입니다.
구리판 사이에 둔 다리 하나를 풉니다.

## 식

    J = −σ (∇V + S ∇T),   q = −k ∇T + S T J,   ∇·J = 0,   ∇·q = −J·∇V

S는 제베크 계수, T는 절대온도입니다. S T J 항에 접합의 펠티에 열(S의 불연속)과 톰슨 열(전류를 따라 T dS/dT)이 모두
들어 있으며, 어느 쪽도 따로 더하지 않습니다. 열유속 q는 S T J를 포함합니다. 물체 밖 도선은 S = 0이므로, 단자의 열에는
도선과 맞닿는 면의 펠티에 열이 들어갑니다.

## 입력

모든 양은 키워드 전용 SI 수입니다. `str`은 `TypeError`입니다.

- **재료.** `electrical_conductivity`(S/m), `thermal_conductivity`(W/(m K)), `seebeck_coefficient`(V/K, 부호는
  어느 쪽이든)를 받습니다. 각각 상수, 온도 모델(`ConductivityModel`, `ThermalConductivityModel`, `SeebeckModel`),
  또는 `{영역 이름: 둘 중 하나}`입니다. 모델은 사면체의 절점 온도 평균에서 계산하고, 모든 절점이 모델 범위 안에
  있어야 합니다. 이 풀이에는 재료 값이 들어 있지 않습니다.
- **온도는 절대온도(K)입니다.** 0 이하는 거부합니다. 양수인 섭씨 값은 구별할 수 없습니다. 25는 25 K로 읽습니다.
- **열.** `prescribed_temperature`는 바깥 절점을 K로, `convection`은 면 태그를 (h, 주변 온도 K)로,
  `inward_heat_flux`는 면 태그를 들어오는 전체 법선 열유속으로 잇습니다. 이 열유속은 펠티에 몫을 포함합니다. 나머지
  면은 열을 통과시키지 않습니다. 열 조건이 없는 단자는 단열된 끝입니다.
- **단자**는 바깥 면 태그이고 각각 등전위입니다. `prescribed_electric_potential`은 `{태그: V}`, `inward_current`는
  `{태그: 총전류 A}`(양수는 물체로 들어감), `external_resistor`는 `{(태그, 태그): ohm}`이며 물체 밖 저항 하나입니다.
  나머지 면은 절연입니다.
- **기준.** 연결된 부분마다 지정 전위(외부 저항은 부분을 이어 줌)와, 지정 온도 또는 대류가 있어야 합니다. 떠 있는
  부분은 풀기 전에 영역과 단자 이름을 들어 거부합니다. 전류만, 또는 저항만으로는 전위가 정해지지 않습니다.
- `initial_temperature`(K)는 필수입니다. 정상해가 여럿이면 이 값이 가지를 고릅니다.

## 반복과 실패

V와 T를 함께 Newton 법으로 풉니다. 한 걸음마다 절점 수의 두 배 크기인 희소 직접 풀이를 한 번 합니다. 잔차가 줄고 모든
온도가 양수이며 재료 범위 안에 들 때까지 걸음을 반으로 줄입니다. 다음이 모두 맞을 때만 결과를 돌려줍니다. 온전한 걸음이
어떤 온도도 `temperature_tolerance`(기본값은 최고 온도의 1e-9)보다 크게 바꾸지 않아야 하고, 자유 잔차가 모두 그 행의
절댓값 항 합의 1e-10 이하여야 하며, 에너지 수지

    모든 경계로 들어오는 열 + 단자의 Σ V I = 0

이 절댓값 합의 1e-10 안에서 맞아야 합니다. 뒤의 두 검사는 다른 열 풀이처럼 반올림을 허용합니다.

그렇지 않으면 `history`와 `last_temperature`를 담은 `ThermoelectricConvergenceError`를 냅니다. 중간 상태를 결과로
돌려주지 않습니다. 정상해가 없는 전류, 곧 열 폭주와 유일한 해의 온도가 0 K 아래인 경우도 여기에 듭니다.

## 결과

`SteadyThermoelectric3DResult`에는 절점 전위와 온도, 사면체별 전류 밀도와 열유속, 단자 전위와 전류,
`reaction_heat_rate`(온도를 지정한 절점마다 들어오는 열, 면 합은 `reaction_heat_rate_on(tags)`), 대류와 지정 열유속의
경계 열량, `inward_electric_power`(발전이면 음수), `resistor_power`, 에너지 수지 오차, Newton 기록이 있습니다.
`.units`는 필드별 단위입니다.

## 한계

정상, 등방, P1 사면체, NumPy 전용입니다. 다루지 않는 것: 과도, 전기·열 접촉 저항, 복사, 자기장(네른스트·홀), 저항 하나를
넘는 회로, 2D와 축대칭, simcase 문서, Studio.

## 검증

문턱은 풀이를 돌리기 전에 등록했습니다. 상수(σ 1e5 S/m, k 1.5 W/(m K), S 2e-4 V/K)는 예시값입니다. 막대는
1.6 × 0.4 × 0.4 mm이고 길이 방향으로 8, 16, 32칸이며, 차수는 마지막 두 메시로 구합니다(문턱 1.8). 오차는 가장 고운
메시의 값입니다. 등록에는 단면 칸 수를 정하지 않았습니다. 표는 단면도 길이와 함께 나눈 결과(2, 4, 8칸)이며, 단면 2칸
고정에서 차수가 1에 가깝게 나온 뒤 **post hoc**으로 고른 것입니다.

| 번호 | 경우와 독립 기준 | 문턱 | 측정 |
|---|---|---|---|
| A | 다리 하나, 280/320 K, 0·0.5·1 A: 닫힌 식의 열량과 전압 | 1e-3 | 반올림(최대 2e-16 W) |
| B | 최대 온도차 Z Tc²/2, 단열된 찬 끝 229.6693 K | 0.05 K | 0.029 K |
| C | 톰슨 계수 3e-4 V/K 일정, ±1 A: 지수함수 해 | 0.1 K, 차수 1.8 | 0.052 K, 차수 1.99 |
| D | 구 껍질 조각, σ(T)·k(T)·S(T), 0과 ±600 A/m: 상미분방정식으로 정확히 환원; 4·8·16칸 | 열량과 전압 1e-2, 온도 0.3 K | 열량 1.0e-3, 차수 1.99; 전압 4.5e-4, 차수 1.98; 온도 0.13 K |
| E | 두 재료 직렬, ±0.3 A: 접합의 펠티에 열, 닫힌 식 | 접합 0.05 K, 열량 1e-3 | 0.0052 K; 6.6e-7 |
| L | 발전, 500/300 K, 외부 저항은 다리 저항의 0.5·1·2배: 전류, 출력, 효율 | 1e-3 | 5e-15 |
| M | 구리판 사이의 다리(σ 600배, k 250배), 280/320 K, 0과 ±0.5 A: 닫힌 식 | 접합 0.05 K, 열량 1e-3 | 2.1e-4 K; 6.6e-9 |
| N1 | 두 재료에 3 A, 닫힌 식은 −6300 K | 오류 | 오류 |
| N2 | 열 폭주(Frank-Kamenetskii 판): δ = 0.5·0.8은 닫힌 식과 비교, δ = 1은 정상해 없음 | 최고 온도 0.1 K; 오류 | 0.5에서 0.012 K; 1에서 오류 |
| G | 온사거 상반 T ∂I/∂T = ∂Q/∂V, 비대칭 두 재료 덩어리 | 1e-6 | 9.7e-11 |
| I | scikit-fem으로 조립하고 자체 반복으로 푼 같은 이산식 | 1e-8 | 4.5e-14(V), 2.7e-15(T) |
| J | 길이 단위 1e-9~1e3 m; σ와 k를 함께 1e-6배, 1e6배 | 1e-9 | 9e-15(길이) |
| K | Jacobian 대 중앙 차분; Newton의 마지막 차수 | 1e-7; 1.8 | 충족; 2.2 |

두 검사는 정확도의 근거가 아닙니다. 에너지 수지(F, 문턱 1e-10, 측정 9e-16)는 이산식의 항등식이고, S = 0에서는
[줄 발열 풀이](steady_joule_heat3d.md)를 재현할 뿐입니다(H, 1e-7 K와 1e-9).

### 등록했으나 미충족

- **절점 온도 최대 오차의 차수(B, D, E, M), 문턱 1.8: registered, not met(미충족).** B 1.66, D 1.61~1.64, E 1.64, M 1.61. main의 열 풀이도 같은 메시와 균일 열원에서 똑같이 1.66이므로, 원인은 결합이 아니라 단열된 끝·접합·모서리에서의 P1 요소입니다. post hoc: L2 오차의 차수는 B 1.95, D 1.93~1.94, E 1.96, M 1.93이고, 한 단계 더 고운 메시에서 B와 E의 최대 오차 차수는 1.72와 1.71입니다.
- **δ = 0.8의 최고 온도(N2), 32칸에서 문턱 0.1 K: registered, not met(미충족).** 0.113 K, 차수 1.96. post hoc: 64칸에서 0.028 K.

모든 메시에서 단면을 2칸으로 두면 B는 0.072 K로 문턱을 넘고 B, E, M의 차수는 1.0입니다. 다리의 길이뿐 아니라 단면도 함께
나누십시오.

시험: `tests/galerkin/test_thermoelectric3d.py`, `tests/galerkin/test_thermoelectric3d_references.py`.
