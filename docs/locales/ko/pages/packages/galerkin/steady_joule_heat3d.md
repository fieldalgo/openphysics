# 온도 의존 전도도의 정상 3D 줄 발열

[English](../../../../../packages/galerkin/steady_joule_heat3d.md) | **한국어**

`galerkin.steady_joule_heat3d`에서 `solve_steady_temperature_joule_heat_3d`를 가져옵니다. 전기 전도도가 온도에
따라 바뀔 때 미터 기준 `Mesh3D` 하나에서 [정상 3D 직류 전도](electric_steady3d.md)와 [정상 3D 열](thermal3d.md)을
결합합니다: −∇·(σ(T)∇V) = 0, −∇·(k∇T) = J·E.

```python
from galerkin.mesh3d import box_mesh
from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
from galerkin.temperature_joule_heating import ConductivityModel

mesh = box_mesh(0.1, 0.01, 0.01, 20, 2, 2)                              # x 방향 막대
ends = {int(n): 300.0 for tag in ("x0", "x1") for n in mesh.boundary[tag]}
sigma = ConductivityModel(lambda T: 1e6 / (1 + 4e-3*(T - 300)), (250.0, 1000.0))          # S/m, 이 온도 범위(K)에서
result = solve_steady_temperature_joule_heat_3d(
    mesh, electrical_conductivity=sigma, prescribed_electric_potential={"x0": 0.0, "x1": 0.1},
    thermal_conductivity=20.0, prescribed_temperature=ends, initial_temperature=300.0, temperature_tolerance=1e-6)
```

인자:

```text
solve_steady_temperature_joule_heat_3d(
    mesh, *, electrical_conductivity, prescribed_electric_potential, thermal_conductivity,
    prescribed_temperature, initial_temperature, temperature_tolerance, relative_tolerance=1e-10,
    iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None,
    thermal_contact_conductance=None, heat_mesh=None, method="picard")
```

모든 양은 키워드 전용 SI 값입니다(`str`은 `TypeError`). `electrical_conductivity`는 S/m의 양의 상수,
켈빈 범위를 가진 `galerkin.temperature_joule_heating.ConductivityModel`, 또는 영역 이름에서 그 둘로의 매핑입니다.
`prescribed_electric_potential`은 `solve_steady_electric_3d`처럼 `mesh`의 면 태그를 볼트로 잇습니다. 열 입력은
`solve_steady_heat_3d`의 것(`prescribed_temperature`는 절점을 K로)이고 `heat_mesh`에 작용합니다. `heat_mesh`의
기본값은 `mesh`이며, 절점·사면체·영역이 같고 면 태그만 다른 메시여야 합니다(아니면 `ValueError`).
`initial_temperature`(K, 스칼라나 `(N,)` 배열)는 [2D](temperature_joule_heating.md)처럼 필수입니다: 열 가지를 암묵적으로
고르지 않습니다. 고정 온도는 첫 평가 전에 그 위에 덮어씁니다.

## 반복

완화 Picard 반복입니다. T_i에서 사면체마다 절점 온도 평균으로 σ를 계산하고(모든 절점이 모델 범위 안), 전기장을
풀고, 그 요소별 Joule 전력 밀도로 가열된 열 H(T_i)를 풉니다. 모든 절점에서
|H(T_i) − T_i| ≤ `temperature_tolerance` + `relative_tolerance` max(|T_i|, |H(T_i)|)이고 가장 큰
|σ(H) − σ(T_i)| / max(σ(H), σ(T_i))가 `relative_tolerance` 이하이면 멈춥니다: [2D 솔버](temperature_joule_heating.md)의
멈춤 시험입니다. 아니면 T_(i+1) = T_i + `relaxation_factor` (H(T_i) − T_i)이고 `relaxation_factor`는 (0, 1]입니다. 모든 사면체에서
σ(H)와 σ(T_i)가 같으면 열도 다시 같으므로 다음 상태는 H(T_i) 그대로입니다.
`ConductivityModel`이 없으면 첫 반복을 돌려줍니다(한 번, 두 직접 풀이와 같음). 기본값은 `method="picard"`이고
`method="newton"`은 [아래](#newton-방법)에 적었습니다. 비선형 잔차 검사는 없습니다(2D 솔버에는 있음). 각 하위
풀이는 자신의 잔차·수지 검사를 그대로 가집니다.

완화 0.5는 전도도가 거의 바뀌지 않을 때 결함을 반복마다 반으로 줄이므로, 답에서 먼 시작은 반복이 많습니다:
300 K에서 시작해 50 K 오르는 막대는 `temperature_tolerance` 1e-9 K에서 0.5로 29회입니다. 전혀 바뀌지
않는 모델(α = 0)은 어느 값에서나 2회입니다.

## Newton 방법

`method="newton"`은 같은 이산 방정식을 전위 V와 온도 T에 대한 Newton 방법으로 함께 풉니다. 규칙은
[2D 규칙](temperature_joule_heating.md#newton-방법)과 같습니다. 모든 상태 T_i는 위와 똑같이 평가하므로(σ(T_i),
전기 풀이, H(T_i), 이력 기록, 멈춤 시험) Newton 결과는 Picard 결과와 같은 한계를 만족합니다. 스텝은 (V(T_i), T_i)에서
선형화한 결합 잔차의 희소 직접 풀이 한 번에서 나옵니다. 잔차는 전기 `K(σ(T)) V`와 열 `A T − Q(V, T) − b`이며,
`A`는 열 풀이의 연산자(전도, 대류, 열 접촉)이고 `Q`는 Joule 하중입니다. 평가한 상태에서 열 잔차는
`A (T_i − H(T_i))`입니다. 단자 절점과 고정 온도는 그대로 둡니다. Jacobian 요소 블록은 복소 스텝으로 구하고, σ는
dσ/dT로 1차 연장합니다(절점 하나가 사면체 평균을 4분의 1만큼 움직임). dσ/dT는 `ConductivityModel`의
`derivative`가 주고, 없으면 2D의 `evaluate` 차분이 주며 그때는 스텝 모양에만 영향을 줍니다.

다음 상태는 T_i + α dT입니다. α는 1, 1/2, ..., 2⁻³⁰ 중 평가가 성공하고, 멈춤 시험을 통과하거나 유클리드 결함
‖H(T) − T‖가 T_i의 (1 − 1e-4 α)배 이하인 첫 값입니다. 짧아져도 T가 바뀌지 않으면 줄이기를 멈춥니다. 평가가 예외를
내는 후보(모델 범위 밖, 하위 풀이의 거부)는 줄입니다. 맞는 α가 없으면 `JouleConvergenceError`가
`Newton step does not reduce the temperature defect`를 마지막으로 받아들인 상태와 함께 알립니다. `relaxation_factor`는
쓰지 않고, `iteration_limit`은 받아들인 상태 수(이력 기록 하나씩)를 묶습니다. 스텝은 절점 수의 두 배 크기(전위와
온도) 계를 풀므로 그 크기의 희소 LU만큼 메모리를 씁니다.

Newton은 이산화를 바꾸지 않습니다. 정확도는 일치하는 Picard 결과의 것이며, `joule.steady3d`에 기록한 검증
결과도 그대로 물려받습니다(거기서 미달인 관문은 Newton에서도 미달입니다).

## 결과와 실패

`SteadyTemperatureJouleHeat3DResult`는 `electric`(σ(T_i)에서의 `SteadyElectric3DResult`), `heat`
(`SteadyHeat3DResult`, H(T_i)), `evaluation_temperature`(T_i, 읽기 전용, K), `history`(반복마다
`SteadyJouleIteration3D` 하나: `iteration_count`, `temperature_change`(K), `relative_electrical_conductivity_change`,
H(T_i)의 `minimum_temperature`·`maximum_temperature`(K), `joule_power`·`inward_electric_power`(W))를 담습니다.

평가 중의 모든 `Exception`(모델 범위 밖 시험 온도, 하위 풀이의 거부)과 `iteration_limit` 도달은 2D처럼
`history`와 `last_temperature`를 가진 `galerkin.temperature_joule_heating.JouleConvergenceError`를 냅니다: 열 풀이
전 실패면 평가하던 상태, 그 뒤면 H(T_i), 한도면 완화한 다음 상태입니다. 원래 예외는 `__cause__`입니다. 옵션
(`relaxation_factor`, 허용 오차, `iteration_limit`, `initial_temperature`, `heat_mesh`)은 먼저 검사해
`ValueError`나 `TypeError`를 냅니다.

## 검증

동작은 `tests/galerkin/test_steady_joule_heat3d.py`에 있습니다. Newton은 Picard 결과를 본 뒤에 사전 등록했고
(문턱은 2D Newton 계약에서 가져옴)
`tests/galerkin/test_steady_joule_heat3d_newton.py`에서 봅니다. 요소·조립 Jacobian은 결합 잔차의 중앙차분과 1e-7
안에서 일치합니다(막대, 두 영역, 대류와 열속). 열 연산자는 열 풀이의 것입니다(접촉 포함). 가장 고운 막대
(32 x 4 x 4 칸)에서 결함 0.18, 1.3e-3, 1.3e-7, 2.1e-15가 차수 1.84(관문 1.8)로 줄며 Picard 36회 대비 4개 상태에서
끝납니다. Newton과 Picard(둘 다 1e-9 K, 1e-12)는 대류와 열속, 영역별 모델, 접촉과 단자 넷, `derivative` 없음에서
3e-12–6e-12 K 안에서 일치합니다(관문 1e-7 K, Picard 관측 축약률 0.50–0.52). α = 0은 2개 상태 이하에서 상수
전도도와 1e-12 안에서 같습니다. 실패는 증거를 남깁니다. 정확도는 simcase
[`joule.steady3d`](../simcase/joule_steady3d.md#온도-의존-전도도)에서 Kohlrausch 관계와 2D 솔버로 봅니다(관문과
결과, 실패 포함은 거기).
