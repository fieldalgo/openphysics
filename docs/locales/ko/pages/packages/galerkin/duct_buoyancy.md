# 가열되는 수직 관로의 액체금속 유동

[English](../../../../../packages/galerkin/duct_buoyancy.md) | **한국어**

`galerkin.duct_buoyancy`는 자기장 속의 긴 수직 관로에서 **가열이 유동을 바꿀 때** 입구에서 먼 곳의 속도와 온도를 줍니다. 가열되는 벽 근처의 따뜻한 액체는 가볍습니다. 위로 흐르며
가열되면 그곳이 앞서 흐르며 벽을 더 잘 식히고, 아래로 흐르며 가열되면 그곳이 뒤처지다가 어느 가열부터는 유동이 옆으로 뒤집힙니다. 아래 예제의 벽은 액체보다 3.0 K
높습니다. 부력이 없는 [`solve_duct_heat`](duct_heat.md)는 6.9 K를 주고, 같은 관로를 아래로 흐르게 하면 거부합니다.

> **발달한 상태만 주고, 그것이 하나뿐인지만 봅니다.** 유동이 정상인지는 보지 않습니다. 벽에 제트가 생기는 가열 상승 유동은 정상이 아닌 경우가 많습니다. 관로를 따라 속도가
> 바뀌는, 부력이 있는 열 입구 구간은 다루지 않습니다.

## API와 단위

```python
from galerkin.duct_buoyancy import solve_buoyant_mhd_duct
from galerkin.mhd_duct import rectangular_duct_mesh

mesh = rectangular_duct_mesh(width=0.1, height=0.1, hartmann_number=100, field_axis="y")
duct = solve_buoyant_mhd_duct(
    mesh, dynamic_viscosity=4.5e-4, electrical_conductivity=3e6, magnetic_flux_density=(0.0, 0.0245),
    volumetric_flow_rate=5e-4, mass_density=500.0, isobaric_expansion_coefficient=2e-4,
    axial_gravitational_acceleration=-9.81,                                   # +z가 위쪽
    thermal_conductivity=50.0, volumetric_heat_capacity=2.1e6, inward_heat_flux={"right": 1e4})
duct.heat.maximum_wall_temperature_rise, duct.flow.axial_velocity, duct.critical_heating_share
```

| 입력 | 약속 |
| --- | --- |
| volumetric_flow_rate | +z 방향 m³/s, 0이 아님. 압력 기울기는 대신 줄 수 없습니다. 두 높이의 압력계가 읽는 값에는 액체 기둥의 무게가 들어 있고, 그 크기는 어느 온도로 재는지에 달려 있습니다 |
| axial_gravitational_acceleration | +z 방향 m/s²: +z가 위쪽이면 −9.81, 아래쪽이면 +9.81 |
| mass_density, isobaric_expansion_coefficient, volumetric_heat_capacity | rho > 0, beta ≥ 0, rho c > 0. 액체에서 값 하나씩 |
| 나머지 | [`solve_mhd_duct`](mhd_duct.md)(벽, 전극, 대칭면, 고체 영역)와 [`solve_duct_heat`](duct_heat.md)(가열)와 같음 |

결과의 `flow`는 `MhdDuctResult`이고 `heat`는 그 유동의 `DuctHeatResult`입니다. `flow.pressure_gradient`는 **혼합 평균 온도인 액체의 무게를 뺀** −dp/dz입니다. 이렇게 재면 부력이 하는 알짜 일이 0이라, 압력 기울기와 유량의 곱이 손실과
같습니다. 그 밖에 `critical_heating_share`, `whole_critical_heating_share`, `own_heat_share`, `relative_force_balance`, `iteration_count`가 있습니다.

## 가열이 유동을 막을 때

아래로 흐르며 가열되거나 위로 흐르며 식는 유동에서는 임계 가열까지만 발달한 해가 하나입니다. 임계 가열에서는 알짜 유량이 없는 둘째 유동이 생길 수 있습니다. 관로 한쪽에서는 액체가 올라가고
다른 쪽에서는 내려갑니다. 그 너머에서는 발달한 정상해가 실제 유동이 아니므로 **해석기가 거부하고 얼마까지 가열할 수 있는지 알립니다**. `critical_heating_share`는 준 가열을 임계 가열로
나눈 값이고, 가열이 유동을 도우면 0입니다.

**대칭면이 있는 절반이나 사분의 일에는 옆으로 뒤집히는 유동이 들어 있지 않아** 네 배에서 여섯 배 더 많은 가열을 허용하게 됩니다. 그래서 해석기는 대칭면마다 반대칭인 유동도 찾습니다.
`whole_critical_heating_share`는 전체 관로의 값이고, 1을 넘으면 `SymmetricOnlyWarning`이 나옵니다. 이때 푼 유동은 실제로 일어나는 유동이 아닙니다.

간격이 2a인 평판 둘을 같은 열유속 q로 가열할 때 L = rho g beta q a³/(k mu U)이고, 위로 흐르며 가열되면 양수입니다.

| Ha | 임계 L, 전체 폭 | 절반 폭(대칭 유동만) |
| --- | --- | --- |
| 0 | −31.285 | −237.72 |
| 10 | −312.16 | −1,338.3 |
| 20 | −1,100.4 | −4,483.3 |
| 큼 | −(π/2)² Ha² | −π² Ha² |

자기장은 유동이 훨씬 큰 가열을 견디게 합니다. 한 변이 2a이고 모든 벽을 가열한 정사각형 관로의 임계 L은 Ha 0, 20, 100에서 −22.12, −43.42, −151.6입니다.

## 모델

T = G z + T'(x, y)이고 G는 가열과 유량에서 정해집니다. 액체에서

    div(mu grad w) + Lorentz 힘 - rho beta g_z (T' - T'_bulk) = dp/dz,      rho c w G - div(k grad T') = Q,

이며 밀도는 무게에서만 변합니다(Boussinesq). 유동 자신의 줄 발열과 점성 발열은 Q에 **없습니다**. `own_heat_share`가 그것을 가열과 견주고, 5 %를 넘으면 `OwnHeatWarning`이 알립니다.
이 식은 선형입니다. 온도에 대해 GMRES로 풀며, 유동과 전위에 하나, 온도에 하나의 대칭 분해를 써서 4~20단계가 걸립니다. 위의 정사각형 관로는 스레드 하나로 약 7초입니다. 임계 가열은 같은
연산자의 고윳값입니다.

자기장이 가로지르는 평판 사이에서는 반간격을 단위로 `w'''' − Ha² w'' + L w = 0`입니다. k² = L/Ha²를 두고 자기장을 키우면 Nusselt 수는 8 sinh²k/(sinh(2k)/(2k) − 1)로 가고,
부력이 없으면 12입니다.

## 검증

코드를 쓰기 전에 등록했고, 검토자가 한 번 돌려보낸 뒤(첫 판은 대칭 유동만 알았습니다) 승인했습니다. 기준은 평판 사이의 닫힌 해와, 정사각형 관로의 속도·유도 자기장·온도를 푼 Chebyshev
해입니다. 뒤의 표는 검토자가 속도·전위·온도로 쓴 자신의 프로그램으로 다시 얻었습니다. **실험과 비교한 것은 없습니다.** 관로의 기준은 모두 충족합니다. Nu는 수력 직경 기준이고, "축"은 축의
속도를 평균으로 나눈 값입니다.

| 기준 | 점검 | 측정 | 한계 |
| --- | --- | --- | --- |
| B1 | 평판, Ha 10과 20, L 1e3, 1e4, 임계값의 절반: Nu; 축 | ≤ 1.7e-4; ≤ 1.4e-3 | 2e-3; 5e-3 |
| B2 | 평판 사이의 임계 L, 전체 폭과 절반 폭 | ≤ 1.6e-5 | 1e-3 |
| B8 | 정사각형 관로, Ha 0·20·100, L 10, 1,000, 임계값의 절반; 전체 관로의 값을 넘어 경고하는 사분의 일 관로: Nu; 축 | ≤ 6.9e-4; ≤ 2.2e-3 | 1e-2 |
| B11 | 자기장이 없는 평판, L 10~1e4와 −15.6: Nu; 축; 임계 L | ≤ 1.7e-3; ≤ 7.9e-4; ≤ 6.0e-5 | 2e-3; 5e-3; 1e-3 |
| B12 | 평판, Ha 50~200, k² = 10과 −2: Nu; 자기장이 두 배일 때 강한 자기장 극한과의 차이가 줄어드는 비 | ≤ 3.2e-6; 1.85~1.96 | 5e-3; 1.7~2.3 |
| B13 | 정사각형의 임계 L, 전체와 사분의 일 | ≤ 2.3e-4 | 5e-3 |
| B14 | 임계값 너머는 거부; 그 0.99배와 메시지가 허용한 값은 풀림; 절반과 사분의 일은 두 값 사이에서 경고 | 등록한 대로 | 목록대로 |
| B15 | 힘과 열의 수지 | ≤ 1e-12 | 1e-9 |
| B16 | 중력이 없을 때 다른 해석기의 강제 유동과 같음 | 0 | 1e-10 |

등록하지 않은 점검: 평판 사이의 압력 기울기는 닫힌 해와 3e-5 안에서 맞습니다. 결함 주입 때문에 더했습니다. 부력을 혼합 평균이 아닌 다른 온도에서 재는 결함은 B15와 그 밖의 모든 기준을 통과하고
압력 기울기만 바꿉니다. 관로에 등록한 다른 결함은 저마다 기준에 걸립니다: beta의 부호, 자기장이 없는 임계값, 절반의 임계값을 전체에 쓰는 것.

## 한계

- 완전히 발달한 층류, Boussinesq, 상수 물성, 액체 하나. 입구 길이가 없고 정상인지도 말하지 않습니다.
- 자기장은 단면 안에 있습니다. 기울어진 관로는 다루지 않습니다. 축을 가로지르는 중력은 단면 안의 유동을 만듭니다.
- 절반이나 사분의 일의 반대칭 유동에서, 대칭면에 닿지 않는 떠 있는 전극이나 온도가 하나인 벽 묶음은 거울상과 따로인 것으로 봅니다.
- `solve_mhd_duct`처럼 속도와 전위의 미지수 1,000,000개까지.
