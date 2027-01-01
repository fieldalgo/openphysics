# 액체금속 관로의 열 (`thermal.mhd_duct2d`)

[English](../../../../../packages/simcase/mhd_duct_heat2d.md) | **한국어**

이 문서는 자기장 속에서 관로를 따라 흐르는 액체금속의 온도를 줍니다. 벽이 얼마나 뜨거워지는지, 액체가 얼마나 빨리, 어느 길이에 걸쳐 데워지는지, 수직 관로에서 부력이 유동을 어떻게 바꾸는지를
알 수 있습니다. 구성 요소는 [`flow.mhd_duct2d`](mhd2d.md)처럼 관로의 *단면*이고, z = x × y가 관로 방향입니다.

문서에 무엇을 주느냐에 따라 **세 상태 중 하나**를 풉니다. 로그의 첫 줄과 요약의 `thermal_state`에 그 이름이 나옵니다.

| 상태 | 주는 것 | 푸는 것 |
| --- | --- | --- |
| `developed` | 아래 둘 다 없음 | 입구에서 먼 곳: 혼합 평균보다 높은 온도가 더는 변하지 않음([`solve_duct_heat`](../galerkin/duct_heat.md)) |
| `entry` | `inlet_temperature`와 `positions` | 입구에서부터([`solve_duct_heat_entry`](../galerkin/duct_heat.md#입구에서부터)) |
| `buoyant` | `axial_gravitational_acceleration` | 가열이 속도를 바꾸는, 입구에서 먼 수직 관로([`solve_buoyant_mhd_duct`](../galerkin/duct_buoyancy.md)) |

**액체금속은 지름의 수십 배를 지나야 발달하는 일이 많고**, 그 전에는 벽이 더 차갑습니다. 관로가 그보다 짧을 수 있으면 `entry`로 푸십시오.

```json
{
  "openphysics": "0.3",
  "name": "Liquid lithium warms from the inlet of a duct on",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "2d", "length_unit": "mm", "depth": "1 m",
    "domain": {"xmin": -50, "xmax": 50, "ymin": 0, "ymax": 50},
    "background": {"material": "lithium"}}}},
  "materials": {"lithium": {
    "dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m",
    "thermal_conductivity": "50 W/(m K)", "volumetric_heat_capacity": "2.1e6 J/(m^3 K)",
    "source": "document values"}},
  "physics": {"heat": {
    "type": "thermal.mhd_duct2d", "magnetic_flux_density": ["0 T", "4.899 mT"],
    "volumetric_flow_rate": "1.25e-4 m^3/s", "velocity_symmetry": ["bottom"],
    "inward_heat_flux": {"top": "1e4 W/m^2"}, "flow_heat": false,
    "inlet_temperature": "300 degC",
    "positions": {"unit": "m", "values": [0.2, 0.5, 1, 2, 5, 10]}}},
  "mesh": {"element_size": "6 mm", "controls": [
    {"select": "top", "near": "1.2 mm", "far": "6 mm", "refinement_distance": "16 mm"},
    {"select": "left", "near": "2.5 mm", "far": "6 mm", "refinement_distance": "10 mm"},
    {"select": "right", "near": "2.5 mm", "far": "6 mm", "refinement_distance": "10 mm"}]},
  "study": {"type": "single"}
}
```

`examples/simcase/mhd_duct_heat_entry.json`이며 3초쯤 걸립니다. 가장 뜨거운 벽은 0.2 m에서 혼합 평균보다 3.4 K, 먼 하류에서 4.2 K 높습니다. 다른 예제는 `mhd_duct_heat_side_wall`(발달한 상태, Hartmann 수 100에서
한쪽 측벽을 가열)과 `mhd_duct_heat_upward`(부력 포함)입니다. 물성은 액체 리튬과 크기가 비슷한 문서 값이며 측정값이 아닙니다. Studio 화면과 그림은 없습니다.

## 키

[`flow.mhd_duct2d`](mhd2d.md#flowmhd_duct2d의-키)의 모든 키와 다음 키를 받습니다.

| 키 | 뜻 |
| --- | --- |
| `inward_heat_flux` | `{경계: W/m²}`, 단면으로 들어오는 열유속. 음수는 냉각 |
| `axially_uniform_heat` | `{"boundaries": [...], "heat_rate_per_depth": W/m}`의 목록: 두껍거나 열을 잘 전하는 벽처럼 단면 둘레의 **온도가 하나인** 벽들을 지나 관로 1 m마다 들어오는 열. 값은 묶음 전체의 것 |
| `heat_source_density` | W/m³, 값 하나나 `{영역: 값}` |
| `flow_heat` | `true`나 `false`, **필수**: 유동 자신의 줄 발열과 점성 발열을 셈하는지. 부력이 있으면 `false`만 받음 |
| `inlet_temperature`, `positions` | 둘 다 주거나 둘 다 안 줌. 자리는 흐르는 쪽으로 잰 입구에서의 거리이고 커지는 순서 |
| `prescribed_temperature` | `{경계: K}`, 관로를 따라 같은 값. 입구가 있을 때만 |
| `axial_gravitational_acceleration` | +z 방향의 m/s². 이때는 압력 기울기가 아니라 유량을 줌 |

나머지 경계와 대칭면은 단열입니다. 가열 하나나 지정한 벽 온도, 또는 `"flow_heat": true`가 있어야 합니다.

**재료.** 모든 영역에 `thermal_conductivity`, 액체에 `volumetric_heat_capacity`가 필요하고, 부력이 있으면 `mass_density`와 `isobaric_expansion_coefficient`도 필요합니다. 이때 액체 전체의 값이 하나여야 합니다. 모두 상수입니다.
고체 벽의 열용량처럼 그 상태에서 읽지 않는 물성은 무시하지 않고 거부합니다.

**`positions`는 결과를 볼 자리만 정합니다.** 해석기는 받은 자리들 사이에서 걸음을 나누므로, 자리가 드물면 답이 틀립니다. 그래서 문서가 자리를 스스로 더합니다. 1e-4 D Pe부터 열 배마다 여덟 자리이고,
D는 수력 지름, Pe는 Peclet 수입니다. `marching_places`가 그 수를 알려 줍니다. 파일에는 요청한 자리만 들어갑니다.

## 중력의 부호

x를 오른쪽, y를 위쪽으로 두고 단면을 보면 **+z는 화면에서 보는 사람 쪽으로 나옵니다**. 유량은 이 방향이 양수이고 `axial_gravitational_acceleration`도 이 방향으로 잽니다. 유동이 중력을 거슬러 흐르면 가열이 유동을 돕습니다.

| 관로 | 유량 | 중력 | 가열 | 냉각 |
| --- | --- | --- | --- | --- |
| 위로 흐름 | + | −9.81 m/s² | 도움 | 막음 |
| 아래로 흐름 | + | +9.81 m/s² | 막음 | 도움 |

두 부호를 함께 뒤집으면 같은 관로입니다. 가열이 유동을 막으면 벽이 더 뜨거워지고, 임계 가열부터는 발달한 유동이 하나로 정해지지 않아 따뜻한 액체가 한쪽에서 다른 쪽으로 뒤집힙니다.
**임계 가열이거나 그보다 크면 문서를 `E-MHD-CRITICAL-HEATING`으로 거부하고** 얼마까지 가열할 수 있는지 알립니다. 절반이나 사분의 일 단면도 *전체* 관로의 한계로 판정합니다. 그 단면의 대칭 유동은 실제로 일어나는
유동이 아니기 때문입니다. `critical_heating_share`와 `whole_critical_heating_share`는 가열을 임계 가열로 나눈 값입니다.

**한쪽 벽을 가열하고 다른 쪽을 같은 만큼 식히면 비율은 0이고, 이 값이 맞습니다.** 액체가 관로를 따라 데워지지 않아 커지는 것이 없습니다. 그래도 온도가 일으키는 유동은 클 수 있고 한쪽에서 거꾸로 흐를 수 있습니다.

## 결과

발달한 상태와 부력: 혼합 평균의 `axial_temperature_gradient`, 벽과 고체 접촉면마다의 `wall_temperature_rise`, `maximum_wall_temperature_rise`, `nusselt_number`와 `wall_nusselt_number`, 원인별 `heat_rate_per_depth`. 부력이 있으면
위의 비율과 `own_heat_share`, `relative_force_balance`도 있습니다. 입구: 자리마다 `bulk_temperature`, `wall_temperature`, `maximum_wall_temperature`, Nusselt 수, 그리고 `peclet_number`와 `developed_length`. 유동의 결과는
`flow.mhd_duct2d`와 같습니다. `fields.npz`에는 혼합 평균보다 높은 `temperature_rise`나 자리마다의 `temperature`가 있습니다.

- **발달한 상태와 부력의 온도는 혼합 평균과의 차이입니다.** 혼합 평균은 열용량과 속도로 가중한 평균입니다. 어는지 끓는지는 알 수 없습니다. 입구 상태의 온도는 절대 온도이고 어떤 한계와도 견주지 않습니다.
- Nusselt 수는 뜻이 없는 곳에서 `null`입니다. 알짜 열이 없을 때, 입구, 액체가 벽 온도에 이른 곳이 그렇습니다.
- 유량과 열은 *모델로 만든* 단면의 것입니다. 절반이면 유량도 절반입니다.

## 진단

| 코드 | 언제 |
| --- | --- |
| `E-MHD-CRITICAL-HEATING` | 부력: 가열이 임계 가열이거나 그보다 큼. 결과 없음 |
| `W-MHD-NEAR-CRITICAL` | 부력: 임계의 절반을 넘음. 부력이 양쪽의 차이를 최대 약 1/(1 − 비율)배까지 키움. 고르지 않은 가열의 답은 모든 입력에 크게 좌우되고, 고른 가열의 답에는 실제 관로의 치우침이 빠져 있음 |
| `W-MHD-NOT-DEVELOPED` | 입구: 마지막 자리에서 온도가 아직 변함. 열유속이면 벽이 혼합 평균보다 높은 최종 온도에서 5 % 넘게 벗어난 경우이고, 온도를 지정했으면 벽의 Nusselt 수가 ln z 1마다 5 % 넘게 변하거나 그곳에서 값이 없는 경우 |
| `W-MHD-AXIAL-CONDUCTION` | 입구: Peclet 수가 50보다 작거나, 자리가 입구에서 5 D/Pe보다 가까움. 관로를 따른 열전도를 뺐는데, 그 거리에서 Nusselt 수를 약 5 %, 1 D/Pe에서 약 17 % 높임 |
| `W-MHD-ENTRY-MESH` | 입구: 첫 자리에서 가열된 벽의 가열층이 그곳 메시 한 칸보다 얇음. 칸이 가장 적은 벽의 이름을 알림. 메시지에 메시를 믿을 수 있는 거리와 필요한 칸 크기가 있음 |
| `W-MHD-HARTMANN-LAYER`, `W-MHD-SIDE-LAYER` | 유동의 층을 가로지르는 칸이 모자람. 더할 `mesh.controls` 항목 포함. **Nusselt 수도 틀리게 되며** 입구 가까이에서 가장 큼: 고른 10 mm 메시, Hartmann 수 50인 평판 사이에서 z = 1e-4 D Pe이면 9 %, 1e-3 D Pe이면 2.5 % |
| `W-MHD-OWN-HEAT` | 부력: 빼놓은 유동 자신의 발열이 가열의 5 %를 넘음 |
| `W-NON-BOUSSINESQ` | 부력: 혼합 평균과 액체 어느 곳의 밀도 차이가 10 %를 넘음 |
| `W-CONTACT-WITHOUT-AREA`, `W-MHD-TURBULENT`, `W-MHD-ENGINE` | [`flow.mhd_duct2d`](mhd2d.md#진단)와 같음 |

## 검증

코드를 쓰기 전에 등록하고, 두 번 검토받아 판정 실행 전에 고쳤습니다. 비교 대상은 닫힌 해와, 단면의 모드로 따로 푼 자체 해입니다. 부력이 있는 정사각형의 값은 검토자가 다시 구해 확인했습니다. **실험과 비교한 것은 없습니다.**
메시는 문서의 것이고 층 경고가 적어 준 항목을 넣었습니다.

| 기준 | 점검 | 측정 | 한계 |
| --- | --- | --- | --- |
| K1 | 예제와 손으로 쓴 엔진 호출 | 모든 비트가 같음 | 같음 |
| K2 | 발달한 상태, 평판 사이 Ha 0~100과 정사각형 Ha 0·20, 고른 열유속과 벽 온도 하나: Nusselt 수 | ≤ 1.5e-5; ≤ 3.7e-5 | 5e-3; 1e-2 |
| K3 | 평판 사이의 입구, Ha 0~100, z/(D Pe) 0.001~0.1: Nusselt 수; 발달 길이 두 경우 | ≤ 9.3e-5; 맞는 간격 안 | 1e-2 |
| K3b | 메시 경고를 정할 때 쓰지 않은 메시와 Hartmann 수, 21회 실행. 그중 Nusselt 수가 1e-2보다 크게 틀린 넷에서 메시 경고 없이 나온 수 | 0 | 0 |
| K3b | 같은 점검에서 `W-MHD-ENTRY-MESH`만 셈, 처음 등록한 대로: **등록 기준 미충족** | 1 | 0 |
| K4 | 드문 자리와 약 네 배 많은 자리의 계산: 온도; Nusselt 수 | ≤ 7.2e-5; ≤ 9.6e-5 | 2e-3; 5e-3 |
| K5 | 부력이 있는 정사각형, Ha 20과 100: Nusselt 수; 축 속도 | ≤ 1.7e-4; ≤ 2.6e-4 | 1e-2 |
| K6 | 정사각형의 임계 가열, Ha 0과 20; 1.02배는 거부, 0.98배와 메시지가 허용한 값은 풀림 | ≤ 7.9e-5; 등록한 대로 | 1e-2 |
| K7 | 전체 관로 임계의 1.5배와 9배에서 절반과 사분의 일: 거부, 메시지가 허용한 값의 0.999배는 풀림 | 등록한 대로 | 목록대로 |
| K8 | 유량과 중력을 함께 뒤집음; 한쪽 가열 한쪽 냉각과 닫힌 해 | 0; ≤ 5.7e-5 | 1e-9; 5e-3 |
| K9 | 문서 열하나의 `W-MHD-NOT-DEVELOPED` | 등록한 대로 | 목록대로 |
| K10, K11 | 경고마다 만든 문서, 예제에는 경고 없음; 거부 28가지의 코드와 경로 | 등록한 대로 | 목록대로 |
| K12 | 단위만 바꾼 같은 문서 | 0 | 1e-12; 1e-9 |
| K13 | 모든 키와 물성이 결과를 바꾸거나 거부됨 | 무시된 것 없음 | 없음 |
| K16 | `flow.mhd_duct2d`와 `flow.mhd2d`의 예제가 전과 같음 | 모든 비트가 같음 | 같음 |
| K17 | 모든 열의 합에 대한 열 균형 | ≤ 4.4e-11 | 1e-9 |
| K14, K15 | 저장하고 다시 실행; 모든 종류를 적는 목록마다 이 종류가 있음 | 등록한 대로 | 목록대로 |
| K18 | 기본 시험에 더한 시간 | 47~56초 | 60초 |

**K3b가 보여 주지 않는 것.** 판정 문구를 메시 경고를 정한 뒤, 21회 실행 전에 바꾸었습니다. 거친 메시는 유동부터 망치고, 그때는 유동의 층 경고가 나오기 때문입니다. `W-MHD-ENTRY-MESH`가 나온 실행에서는 언제나
층 경고도 나왔으므로 K3b는 이 경고만을 따로 시험하지 않았습니다. 이 경고는 Ha 0과 20인 평판으로 정했습니다. 이 경고만으로 놓치는 실행은 Ha 50, 고른 10 mm 메시이고 2.5 % 틀립니다. 여기서는 한 칸이 Hartmann 층의
몇 배입니다.

등록한 오류 가운데 셋은 정해 둔 기준이 잡지 못했습니다. 묶음의 열을 벽마다 세는 오류는 Nusselt 수가 열의 크기와 무관해 K2가 모르고, 값이 없는 벽을 발달했다고 보는 오류는 K9가, 벽의 칸 대신 평균 칸을 쓰는 오류는
K3b가 모릅니다. 셋 다 따로 시험을 두었습니다. K4는 액체가 벽 온도에 이른 곳에서 해석기가 반올림으로 만들어진 Nusselt 수를 낸다는 것을 찾았고, 해석기를 고쳤습니다.

그 뒤 코드를 검토받았습니다. 절반 단면의 가열이 그 단면의 한계까지 넘으면, 거부 메시지가 허용 가열을 네 배 크게 알린다는 것을 검토가 찾았습니다. 이제 언제나 전체 관로의 값을 알리며 K7을 넓혔습니다.

## 한계

- 상수 물성, 층류. 입구 상태는 단면 전체가 한 방향으로 흐를 때만. 난류 없음.
- **부력이 있는 입구 길이**, 기울어진 관로, 관로를 따라 변하는 가열은 없습니다. 변하는 가열은 Python에서 [`solve_duct_heat_entry`](../galerkin/duct_heat.md#입구에서부터)에 함수를 주십시오.
- 부력 유동이 정상인지는 보지 않습니다.
- [`flow.mhd3d`](mhd3d.md)에는 열이 없습니다.
