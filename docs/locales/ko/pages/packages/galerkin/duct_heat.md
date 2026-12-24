# 액체금속 유동의 열

[English](../../../../../packages/galerkin/duct_heat.md) | **한국어**

`galerkin.duct_heat`는 [액체금속이 흐르는](mhd_duct.md) 길고 곧은 관로의 온도를 줍니다. 액체보다 높은 벽 온도, Nusselt 수, 액체가 관로를 따라 데워지는 빠르기입니다.
유동이 스스로 내는 줄 발열과 점성 발열, 고체 벽, 그 밖의 열원을 모두 셉니다. 유동이 내는 열은 [평면 유동](mhd.md)과
[공액 열전달](conjugate_heat.md)에도 쓸 수 있습니다([아래](#평면-유동의-열)).

> **열은 유동을 바꾸지 않습니다.** `solve_duct_heat`는 완전히 발달한 온도를 줍니다. 액체금속의 열 입구 길이는 지름의 수십 배일 때가 많아 관로보다 길 수 있고, 그 구간의
> 벽은 더 차갑습니다. [`solve_duct_heat_entry`](#입구에서부터)가 입구에서부터 온도를 따라갑니다. 수직 관로에서 유동을 완전히 바꿀 수 있는 부력과, 난류는 없습니다.

## API와 단위

```python
from galerkin.duct_heat import solve_duct_heat
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct

mesh = rectangular_duct_mesh(width=0.1, height=0.1, hartmann_number=100, field_axis="y")
flow = solve_mhd_duct(mesh, dynamic_viscosity=4.5e-4, electrical_conductivity=3e6, magnetic_flux_density=(0.0, 0.0245),
                      volumetric_flow_rate=5e-4, wall_sheet_conductance={"bottom": 7500.0, "top": 7500.0})
heat = solve_duct_heat(flow, thermal_conductivity=50.0, volumetric_heat_capacity=2.1e6,
                       inward_heat_flux={"right": 1e4})                                      # W/m^2, 옆벽 하나
heat.maximum_wall_temperature_rise, heat.axial_temperature_gradient, heat.wall_nusselt_number["right"]
```

| 입력 | 계약 |
| --- | --- |
| flow | `solve_mhd_duct`의 `MhdDuctResult`. 알짜 유량이 있어야 함 |
| thermal_conductivity | W/(m K), `> 0`, 스칼라나 영역별. 고체 벽 포함 |
| volumetric_heat_capacity | `rho c`, J/(m³ K), `> 0`, 스칼라나 영역별. 고체 영역의 값은 쓰지 않으므로 0이거나 빼도 됨 |
| inward_heat_flux | `{태그: W/m²}`, 태그의 모든 점에서 같음. 음수면 냉각 |
| axially_uniform_heat | `{태그나 태그 묶음: W/m}`, 관로 1 m마다 들어오는 열. 두껍거나 열을 잘 전하는 벽처럼 단면 둘레의 **온도가 하나인** 벽. 묶음끼리는 맞닿을 수 없음 |
| heat_source_density | 유동이 내는 열 말고 더할 W/m³: 스칼라, 영역 표, `(Q, 2)` 위치의 콜백, 또는 유동의 `heat_source_density()` 배열([아래](#평면-유동의-열)). 같은 유동의 배열이면 `joule_heating`과 `viscous_heating`을 끌 것 |
| joule_heating, viscous_heating | 기본 `True`. 얇은 벽과 고체 벽의 열은 줄 발열에 듦 |

태그끼리 변을 공유해도 됩니다. 태그마다 자기 변을 모두 갖지만, 열 조건이 있는 두 태그가 변을 공유할 수는 없습니다. `axially_uniform_heat`의 한 묶음 안에서는 되며, 그 변은 한 번만 셉니다. 그 밖의 바깥 변은 단열이고, 유동의 대칭면도 단열입니다. **관로를 따라** 온도가 일정한 벽은 분포가 줄어드는 다른 문제이며 `solve_duct_heat_entry`가 받습니다.

결과의 `temperature_rise`는 절점과 변의 중점에서 **혼합 평균 온도보다 높은 만큼**입니다. 혼합 평균은 `rho c u`로 가중한 단면 평균이고, 입구의 값에서
1 m마다 `axial_temperature_gradient`만큼 오릅니다. 그 밖에 `wall_temperature_rise`(벽마다, 액체와 고체의 경계면마다의 평균), `maximum_wall_temperature_rise`,
`maximum_temperature_rise`, `nusselt_number`, `wall_nusselt_number`, `heat_rate_per_depth`(관로 1 m당 W, 출처별), `relative_energy_balance`가
있습니다.

**Nusselt 수**는 `q D/(k dT)`입니다. D는 유동의 수력 지름, q는 액체로 들어가는 열유속, dT는 혼합 평균보다 높은 벽의 평균 온도입니다. 부피 발열도 벽을 데우므로 줄 발열이
크면 이 수는 별 뜻이 없습니다. 온도를 보십시오. 벽을 지나 액체로 들어가는 알짜 열이 없으면 `None`입니다.

## 모델

입구에서 멀고 열 입력이 관로를 따라 변하지 않으면 `T = G z + T'(x, y)`이고

    rho c u G - div(k grad T') = Q,      G = (벽의 열 + 부피 발열) 1 m당 / (rho c · 유량).

T'은 유동의 삼각형에서 2차입니다. Q는 삼각형 평균이 아니라 적분점의 전류와 전단에서 구합니다. 평균의 제곱은 너무 작기 때문입니다. 그래서 유동이 내는 열은 유동을
미는 압력과 전극의 전력과 반올림까지 같습니다.

열유속이 같은 두 평판 사이에서 부피 발열이 없으면 수력 지름 기준으로 `Nu = 4/∫F²`입니다. F는 평균으로 나눈 속도를 가운데에서 벽 쪽으로 적분한 값입니다. 강한 자기장은 분포를
평평하게 합니다. 자기장이 없으면 8.235, Ha 20에서 10.98, Ha 100에서 11.77, 최대 12입니다.

## 입구에서부터

```python
from galerkin.duct_heat import solve_duct_heat_entry

entry = solve_duct_heat_entry(
    flow, positions=[0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0], inlet_temperature=600.0,                   # m, K
    thermal_conductivity=50.0, volumetric_heat_capacity=2.1e6,
    inward_heat_flux={"right": lambda z: 1e4 if z < 1.0 else 0.0})                                    # 처음 1 m만 가열
entry.maximum_wall_temperature, entry.bulk_temperature, entry.wall_nusselt_number["right"], entry.developed_length
```

같은 단면, 유동, 물성으로 `rho c u dT/dz = div(k grad T) + Q`를 하류로 한 단계씩 풉니다. 열은 관로를 따라 변할 수 있고, 벽의 온도를 지정할 수도 있습니다.

| 입력 | 계약 |
| --- | --- |
| positions | 입구에서 알짜 흐름 방향으로 잰, 늘어나는 거리(m). 결과를 주는 자리이며 **단계의 크기를 정함** |
| inlet_temperature | K, 균일 |
| inward_heat_flux, axially_uniform_heat | 위와 같음. 값마다 z의 콜백도 됨 |
| prescribed_temperature | `{태그: K나 z의 콜백}` |
| heat_source_density | 위와 같으나 콜백은 `(위치 (Q, 2), z)`를 받음 |
| steps_per_interval | 4. 두 자리 사이의 같은 크기 단계 수. 입구 뒤와 가열이 뛴 뒤에는 점점 커지는 단계를 두 배로 둠 |

**자리를 고르는 법.** 중요한 첫 자리보다 훨씬 앞에서 시작해 열 배마다 여섯 개쯤 등비로 주고, **가열이 뛰는 곳마다 하나씩** 두십시오. 콜백은 그 자리에서는 불리지 않습니다. 열 배씩
떨어진 세 자리만 주면 평판 사이의 Nusselt 수가 0.7 %까지 틀렸습니다. 벽의 온도를 지정했고 액체가 거의 그 온도에 이른 곳에서는 Nusselt 수가 작은 두 수의 비이므로 간격을 더
줄여야 합니다.

결과에는 자리마다의 `temperature`, `bulk_temperature`, `wall_temperature`, `maximum_wall_temperature`, `maximum_temperature`, 국소 `nusselt_number`와
`wall_nusselt_number`, `peclet_number`, `developed_length`가 있습니다. `developed_length`는 혼합 평균보다 높은 벽의 평균 온도가 그 뒤로 계속 발달한 값의 5 % 안에 머무는 첫 자리입니다.

**관로를 따른 열전도는 뺐습니다.** 액체와 고체 벽 모두 그렇습니다. 입구 근처, 가열이 뛰는 곳, Péclet 수 `Pe = rho c U D/k`가 작은 곳에서 중요합니다. `AxialConductionWarning`은 50보다 작은
Péclet 수와 가열이 뛰는 벽을 알립니다. Ha 20인 평면 채널을 z = 0부터 또는 가운데부터 가열했을 때의 차이를, 혼합 평균보다 높은 발달한 벽 온도의 백분율로 적습니다.

| Pe | 혼합 평균보다 높은 벽 온도, 입구나 뛰는 곳에서 D보다 먼 곳 | 같은 값, D 안쪽 | 벽 온도 자체, D보다 먼 곳 |
| --- | --- | --- | --- |
| 20 | 0.05 | 10, 뛰는 곳은 32 | 11 |
| 50 | 0.29 | 5, 뛰는 곳은 20 | 1.8 |
| 200 | 0.03 | 1.3, 뛰는 곳은 9 | 0.12 |

마지막 열은 44/Pe²로 줄어듭니다. 상류로 스며든 열이 가열부에 닿기 전의 액체를 데우고, 그만큼은 계속 남기 때문입니다.

**어딘가에서 거꾸로 흐르는 유동은 거부합니다.** 그곳의 온도는 하류에서 오기 때문입니다. 자기장이 가로지르는 벽이 완전 전도체(떠 있는 도체)이면 액체가 측벽 제트 옆에서 실제로 거꾸로 흐르며, 가장 큰
속력의 0.2 %(Ha 100)에서 4 %(Ha 1,000)입니다. 절연 벽이나 얇은 전도 벽(c 0.1까지, Ha 1,000까지)에서는 찾지 못했습니다.

## 평면 유동의 열

```python
source = flow.heat_source_density()                   # solve_mhd_flow의 결과. joule=False나 viscous=False로 하나를 뺌
heat = solve_conjugate_heat(mesh, prescribed_velocity=flow, heat_source_density=source, element_order=2, ...)
```

`MhdFlowResult`와 `MhdDuctResult`의 `heat_source_density()`는 `solve_conjugate_heat`가 적분하는 점에서 W/m³를 (삼각형, 적분점) 배열로 줍니다. 자기장을 콜백으로 준 유동의 결과는 이를 위해 자기장의 값을 보관합니다(관로는 삼각형마다 768바이트). 배열은 자기 메시를 모릅니다. 삼각형 수가 같은 다른
메시도 말없이 받으므로 그 유동의 메시에서만 쓰십시오. `region_submesh`에서 푼 유동이면
전체 메시에서 남긴 삼각형의 자리에 그 행을 넣고 나머지는 0으로 두십시오. 얇은 벽의 열은 들어 있지 않으므로 `wall_joule_power_per_depth`에서 구해 `inward_heat_flux`로 주십시오.

## 검증

코드를 쓰기 전에 등록했고 모든 기준을 충족합니다. 단면의 기준은 엔진과 코드를 나누지 않는 자체 스펙트럼 풀이(유동과 열)이며, 그 오차(1.5e-4 이하)를 먼저 공개했습니다. 이중
급수, 차분법, 평판과 맞춰 검산했습니다. 둘 다 한 저자가 썼습니다. **실험과 비교한 것은 없습니다.**

| 기준 | 점검 | 측정값 | 한계 |
| --- | --- | --- | --- |
| H1 | 유동이 내는 열의 적분과 전력, 평면과 관로 | 2.2e-15 | 1e-12 |
| H2 | 평판, Ha 10~100: Nusselt 수; 온도 분포 | ≤ 1.1e-5; ≤ 1.1e-4 | 1e-3; 2e-3 |
| H3 | 줄·점성 발열이 있는 평판(전체 열의 95 %와 98 %), c = 0과 0.1, Ha 20: 벽; 분포; 기울기 | 4.1e-5; 1.5e-3; 6.3e-5 | 2e-3 |
| H4 | 온도의 차수, 열전도도 둘 | 2.99, 2.99 | 2.8 |
| H5 | 정사각형 관로, Ha 0·20·100, c = 0과 0.1, 벽 온도 하나 또는 균일 열유속: Nusselt 수 | ≤ 3.2e-5 | 5e-3 |
| H6 | 2:1 관로, 30° 기운 자기장, Ha 30, 벽 하나 가열: Nusselt 수 | 1.6e-6 | 1e-2 |
| H7 | 평면 채널, Ha 20, 발달한 곳: Nusselt 수; 혼합 평균의 기울기 | ≤ 1.0e-4; 1.3e-5 | 5e-3; 2e-3 |
| H8 | 줄 발열이 있는 고체 벽, 하나는 밖에서 가열: 벽 온도 넷 | ≤ 3.6e-6 | 2e-3 |
| H9 | 열 수지; 유동이 내는 열과 압력·전기 전력 | 1.4e-13; 2.0e-15 | 1e-10 |
| H10 | 사분의 일과 전체 단면; 두 배의 열; 뒤집은 유동 | 1.4e-13; 0; 0 | 1e-9 |
| H11 | 이미 있던 호출의 결과 | 마지막 비트까지 같음 | 같음 |

등록한 결함 다섯은 모두 지정한 기준에 걸립니다: 평균 전류의 제곱, 부피 발열을 뺀 기울기, 혼합 평균 대신 면적 평균, 열을 내지 않는 고체 벽, 벽 온도 하나 대신 열유속.

### 입구

코드를 쓰기 전에 따로 등록했습니다. 기준은 관로 방향으로 정확한 자체 모드 풀이이고 그 오차는 1.2e-4 이하입니다. `z* = z/(D Pe)`.

| 기준 | 점검 | 측정값 | 한계 |
| --- | --- | --- | --- |
| E1 | 평판, Ha 0·20·100, 균일 열유속: z* = 1e-3; 1e-2; 1e-1의 Nusselt 수 | ≤ 6.2e-5; 7.9e-5; 6.7e-6 | 1e-2; 5e-3; 2e-3 |
| E2 | 온도가 일정한 벽으로 같은 점검 | ≤ 2.2e-4; 2.2e-4; 6.6e-6 | 1e-2; 5e-3; 2e-3 |
| E3 | 먼 하류와 `solve_duct_heat`: 온도; 기울기 | 3.8e-8; 9.4e-12 | 1e-6; 1e-8 |
| E4 | 관로 방향의 차수 | 2.05, 2.05, 2.09 | 1.9 |
| E5 | 정사각형 관로, c = 0.1, Ha 20과 100, 옆벽 하나 가열: Nusselt 수와 가장 뜨거운 벽 | ≤ 8.7e-5 | 1e-2 |
| E6 | 2:1 관로, 30° 기운 자기장, 길이 일부만 가열: 다섯 자리의 가장 뜨거운 벽 | ≤ 7.6e-5 | 1e-2 |
| E7 | 열 수지 | 1.0e-12 | 1e-10 |
| E8 | 먼 하류의 고체 벽 | 7.3e-13 | 1e-6 |
| E9 | 관로를 따른 열전도, D보다 먼 곳에서 혼합 평균보다 높은 벽 온도, Pe 50 | 2.9e-3 | 2e-2 |
| E9 | 같은 값이 Pe 20, 50, 200으로 갈수록 줄어듦: **등록 기준 미충족** | 5.4e-4, 2.9e-3, 2.6e-4 | 감소 |
| E11 | `solve_duct_heat`의 결과 | 마지막 비트까지 같음 | 같음 |

E9의 둘째 부분은 예상이 틀린 것입니다. Pe 20에서는 입구에서 지름 하나만 지나도 온도가 이미 발달했고, 관로를 따른 열전도는 발달한 분포를 바꾸지 않습니다. Pe 50에서는 그곳이 아직 발달하는 중입니다. 벽 온도 자체의
차이는 11 %, 1.8 %, 0.12 %로 줄어듭니다.

주입한 결함 여섯은 모두 지정한 기준에 걸립니다: Crank–Nicolson 단계, 분포 대신 평균 속도, 단계 시작에서만 잡은 가열, 면적 평균, 열을 나르는 고체 벽, 인수가 틀린 콜백.

네 벽을 모두 가열한 정사각형 관로의 Nusselt 수(스펙트럼 풀이):

| Ha | 자기장이 가로지르는 벽 | 벽 온도 하나 | 균일 열유속 |
| --- | --- | --- | --- |
| 0 | | 3.6080 | 3.0874 |
| 20 | 절연 | 5.0631 | 4.2207 |
| 20 | c = 0.1 | 5.5318 | 4.6203 |
| 100 | 절연 | 6.0616 | 5.0577 |
| 100 | c = 0.1 | 8.2560 | 6.4642 |

## 한계

- 관로를 따른 열전도가 없고, 유동은 입구부터 발달했다고 봅니다. 액체가 자석으로 들어가는 곳에서는 유동도 발달하는 중입니다.
- 부력, 난류, 시간 변화가 없고 물성은 상수입니다.
- 열전 전류가 없습니다. 벽 온도가 변하는 곳에서 리튬과 강철 벽 사이의 열전 전류는 유도 전류만큼 클 수 있습니다.
- NumPy 값만 받고 미분은 없습니다.
