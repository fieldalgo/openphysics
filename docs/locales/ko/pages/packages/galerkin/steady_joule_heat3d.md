# 온도 의존 전도도의 정상 3D 줄 발열

[English](../../../../../packages/galerkin/steady_joule_heat3d.md) | **한국어**

`galerkin.steady_joule_heat3d`에서 `solve_steady_temperature_joule_heat_3d`를 가져옵니다. 전기 전도도가 온도에
따라 바뀔 때 미터 기준 `Mesh3D` 하나에서 [정상 3D 직류 전도](electric_steady3d.md)와 [정상 3D 열](thermal3d.md)을
결합합니다: −∇·(σ(T)∇V) = 0, −∇·(k∇T) = J·E.

```python
solve_steady_temperature_joule_heat_3d(
    mesh, *, electrical_conductivity, prescribed_electric_potential, thermal_conductivity,
    prescribed_temperature, initial_temperature, temperature_tolerance, relative_tolerance=1e-10,
    iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None,
    thermal_contact_conductance=None, heat_mesh=None)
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
멈춤 시험입니다. 아니면 T_(i+1) = T_i + `relaxation_factor` (H(T_i) − T_i)이고 `relaxation_factor`는 (0, 1]입니다.
`ConductivityModel`이 없으면 첫 반복을 돌려줍니다(한 번, 두 직접 풀이와 같음). Newton 방법과 비선형 잔차 검사는
없습니다(2D 솔버에는 둘 다 있음). 각 하위 풀이는 자신의 잔차·수지 검사를 그대로 가집니다.

완화 0.5는 전도도가 거의 바뀌지 않을 때 결함을 반복마다 반으로 줄이므로, 답에서 먼 시작은 반복이 많습니다:
300 K에서 시작해 50 K 오르는 막대는 `temperature_tolerance` 1e-9 K에서 0.5로 29–32회, 1로 2회(α = 0)입니다.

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

동작은 `tests/galerkin/test_steady_joule_heat3d.py`에, 정확도는 simcase
[`joule.steady3d`](../simcase/joule_steady3d.md#온도-의존-전도도)에서 Kohlrausch 관계와 2D 솔버로 봅니다(관문과
결과, 실패 포함은 거기).
