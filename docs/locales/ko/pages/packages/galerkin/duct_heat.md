# 액체금속 유동의 열

[English](../../../../../packages/galerkin/duct_heat.md) | **한국어**

`galerkin.duct_heat`는 [액체금속이 흐르는](mhd_duct.md) 길고 곧은 관로의 온도를 줍니다. 액체보다 높은 벽 온도, Nusselt 수, 액체가 관로를 따라 데워지는 빠르기입니다.
유동이 스스로 내는 줄 발열과 점성 발열, 고체 벽, 그 밖의 열원을 모두 셉니다. 유동이 내는 열은 [평면 유동](mhd.md)과
[공액 열전달](conjugate_heat.md)에도 쓸 수 있습니다([아래](#평면-유동의-열)).

> **열은 유동을 바꾸지 않고**, 온도는 완전히 발달했다고 봅니다. 액체금속의 열 입구 길이는 지름의 수십 배일 때가 많아 관로보다 길 수 있습니다. 그때 벽은 여기서 주는
> 값보다 차갑습니다. 수직 관로에서 유동을 완전히 바꿀 수 있는 부력과, 난류는 없습니다.

## API와 단위

```python
from galerkin.duct_heat import solve_duct_heat
from galerkin.mhd_duct import rectangular_duct_mesh, solve_mhd_duct

mesh = rectangular_duct_mesh(width=0.1, height=0.1, hartmann_number=100, field_axis="y")
flow = solve_mhd_duct(mesh, dynamic_viscosity=4.5e-4, electrical_conductivity=3e6, magnetic_flux_density=(0.0, 0.0245),
                      volumetric_flow_rate=5e-5, wall_sheet_conductance={"bottom": 7500.0, "top": 7500.0})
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

태그끼리 변을 공유해도 됩니다. 태그마다 자기 변을 모두 갖지만, 열 조건이 있는 두 태그가 변을 공유할 수는 없습니다. 그 밖의 바깥 변은 단열이고, 유동의 대칭면도 단열입니다. **관로를 따라** 온도가 일정한 벽은 분포가 줄어드는 다른 문제이며 키가 없습니다.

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

## 평면 유동의 열

```python
source = flow.heat_source_density()                   # solve_mhd_flow의 결과. joule=False나 viscous=False로 하나를 뺌
heat = solve_conjugate_heat(mesh, prescribed_velocity=flow, heat_source_density=source, element_order=2, ...)
```

`MhdFlowResult`와 `MhdDuctResult`의 `heat_source_density()`는 `solve_conjugate_heat`가 적분하는 점에서 W/m³를 (삼각형, 적분점) 배열로 줍니다. 배열은 자기 메시를 모릅니다. 삼각형 수가 같은 다른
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

네 벽을 모두 가열한 정사각형 관로의 Nusselt 수(스펙트럼 풀이):

| Ha | 자기장이 가로지르는 벽 | 벽 온도 하나 | 균일 열유속 |
| --- | --- | --- | --- |
| 0 | | 3.6080 | 3.0874 |
| 20 | 절연 | 5.0631 | 4.2207 |
| 20 | c = 0.1 | 5.5318 | 4.6203 |
| 100 | 절연 | 6.0616 | 5.0577 |
| 100 | c = 0.1 | 8.2560 | 6.4642 |

## 한계

- 완전히 발달한 온도만 다룹니다. 입구 길이와 관로를 따라 변하는 열 입력은 없습니다.
- 부력, 난류, 시간 변화가 없고 물성은 상수입니다.
- 열전 전류가 없습니다. 벽 온도가 변하는 곳에서 리튬과 강철 벽 사이의 열전 전류는 유도 전류만큼 클 수 있습니다.
- NumPy 값만 받고 미분은 없습니다.
