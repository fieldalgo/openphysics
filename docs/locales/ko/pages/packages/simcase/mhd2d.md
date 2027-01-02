# 액체금속 문서(`flow.mhd_duct2d`, `flow.mhd2d`)

[English](../../../../../packages/simcase/mhd2d.md) | **한국어**

주어진 균일 자기장 속에서 액체금속이나 다른 전도성 액체의 정상 층류를 풉니다. 저자기 레이놀즈수를 가정하므로 전류가 액체를 밀지만 자기장은
바꾸지 않습니다.

- **`flow.mhd_duct2d`**: 구성 요소가 길고 곧은 관로의 *단면*입니다. 액체는 z = x × y 방향으로 흐르며 관로를 따라 더 변하지 않습니다
  ([`galerkin.mhd_duct`](../galerkin/mhd_duct.md)).
- **`flow.mhd2d`**: [`flow.navier_stokes2d`](flow2d.md)처럼 구성 요소 *안*의 평면 유동입니다([`galerkin.mhd`](../galerkin/mhd.md)).

구성 요소의 `depth`는 어떤 결과도 바꾸지 않습니다. 관로의 유량은 m³/s, 평면 유동의 유량은 m²/s이고, 전력과 전류는 1 m당 값입니다. 둘 다 버전 1의 `2d` 구성 요소 하나와 `study` `{"type": "single"}`을 받습니다. 명령줄과 Python에서 실행하며, Studio 화면과 그림은
없습니다(`results.plots`는 false).

```json
{
  "openphysics": "0.3",
  "name": "Liquid lithium in a square duct across a magnetic field",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "2d", "length_unit": "mm", "depth": "1 m",
    "domain": {"xmin": -50, "xmax": 50, "ymin": -50, "ymax": 50},
    "background": {"material": "lithium"}}}},
  "materials": {"lithium": {
    "dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m", "mass_density": "500 kg/m^3",
    "source": "document values"}},
  "physics": {"flow": {
    "type": "flow.mhd_duct2d", "magnetic_flux_density": ["0 T", "24.495 mT"],
    "volumetric_flow_rate": "5e-5 m^3/s",
    "wall_sheet_conductance": {"bottom": "7500 S", "top": "7500 S"}}},
  "mesh": {"element_size": "5 mm", "controls": [
    {"select": "bottom", "near": "0.25 mm", "far": "5 mm", "refinement_distance": "15 mm"},
    {"select": "top", "near": "0.25 mm", "far": "5 mm", "refinement_distance": "15 mm"},
    {"select": "left", "near": "1.2 mm", "far": "5 mm", "refinement_distance": "12 mm"},
    {"select": "right", "near": "1.2 mm", "far": "5 mm", "refinement_distance": "12 mm"}]},
  "study": {"type": "single"}
}
```

Hartmann 수 100인 `examples/simcase/mhd_duct_lithium_hunt.json`입니다. 스레드 하나로 약 3초 걸립니다. 다른 예제는 `mhd_duct_thick_walls`(벽이
단면의 영역), `mhd_channel_brake2d`(채널을 가로지르는 자기장, 관성 포함), `mhd_pump2d`(전극이 액체를 밂)입니다. 물성값은 뜨거운 액체 리튬 정도의
크기이며 측정값이 아닙니다.

## `flow.mhd_duct2d`의 키

| 키 | 뜻 |
| --- | --- |
| `magnetic_flux_density` | `[Bx, By]`, T. 필수 |
| `pressure_gradient` 또는 `volumetric_flow_rate` | 둘 중 정확히 하나. 기울기는 -dp/dz(Pa/m)이고 액체를 +z로 밀 때 양수 |
| `wall_sheet_conductance` | `{경계: S}`: 얇은 벽의 전도도 × 두께. 전류가 벽을 따라 다음 얇은 벽으로 흐름 |
| `floating_electrodes` | 경계 목록의 목록. 목록 하나가 알짜 전류가 없는 완전 도체 하나 |
| `prescribed_electric_potential` | `{경계: V}` |
| `velocity_symmetry` | 벽이 아니라 대칭면인 경계의 목록 |
| `solid_regions` | 고체 벽인 영역의 목록. 흐르지 않고 `electrical_conductivity`를 따로 가짐 |

나머지 경계는 미끄러지지 않는 절연 벽이고, 구멍의 테두리도 같습니다.

**반쪽이나 1/4 단면.** 입력하거나 돌려받는 유량, 전류, 전력은 *모델에 있는* 단면의 값입니다. 관로의 1/4에는 유량의 1/4을 주십시오.
Hartmann 수는 대칭면에 대해 뒤집어 펼친 전체 단면의 값이고, 수력 직경의 젖은 둘레에는 대칭면이 들어가지 않습니다. 대칭면의 전기 조건은
자기장에서 정해집니다. 자기장이 가로지르면 전류가 지나지 않으며 그 면의 전기 키는 거부합니다. 자기장이 따라가면 면의 전위는 하나이고, 키로 주지 않으면 0 V입니다. **자기장을 따라가는 면의 전위 V0은 양쪽 절반의 평균입니다.** 모델에 있는 절반의 전극이 V이면 다른 절반의 전극은 2 V0 − V입니다. 양쪽을 같은 V로 하려면 그 면에도 V를 주십시오. 0 V를 주면 반대쪽 전극은 −V입니다.
문서에 다른 전위가 있으면 키를 주어야 합니다.

**고체 영역.** 넓이, 폭, 평균 속도, 수력 직경, Hartmann 수는 액체의 값입니다. 대칭면은 액체와 벽을 함께 지나도 되지만, 고체 영역에만 닿는
대칭면은 거부합니다.

## `flow.mhd2d`의 키

| 키 | 뜻 |
| --- | --- |
| `magnetic_flux_density` | `[Bx, By, Bz]`, T. 필수. 면 안(Bz = 0)이거나 면에 수직(Bx = By = 0) |
| `inertia` | `true` 또는 `false`. 필수이며 기본값 없음. `false`면 `rho (u · grad) u`를 빼고 `mass_density`를 받지 않음 |
| `prescribed_velocity`, `traction`, `body_force_density` | [`flow.navier_stokes2d`](flow2d.md)와 같음. 함께 쓰는 모서리는 먼저 쓴 이름이 갖고, 벽 옆의 유입구도 지정한 유량을 나르며 그렇지 못하면 `W-PRESCRIBED-FLOW`가 알림. 조건이 없는 경계에는 표면력이 없음. **함께 쓰는 모서리의 속도는 이름을 쓴 순서가 정함.** 벽 옆의 유입구처럼 모서리에서 속도가 뛰면 그곳의 압력은 격자를 줄여도 수렴하지 않으므로 `maximum_pressure`는 결과로 쓸 수 없음. `mhd_channel_brake2d`에서 0.218 Pa, 이름을 거꾸로 쓰면 0.152 Pa이고, 칸을 절반으로 줄이면 0.370과 0.250 Pa임. 두 순서의 점성 손실은 0.4 %, 줄인 격자에서 0.6 % 다르고 유량은 같음 |
| `spanwise_electric_field` | V/m. 자기장이 면 안에 있을 때만. 없으면 면에 수직한 알짜 전류가 0인 전기장 |
| `prescribed_electric_potential`, `floating_electrodes` | 자기장이 면에 수직일 때만 |
| `wall_sheet_conductance` | `{경계: S}` |

전기 키에 이름이 없는 경계는 **입구와 출구까지 모두** 절연입니다.

**`prescribed_velocity`에도 `traction`에도 이름이 없는 경계는 벽이 아니라 열린 경계입니다.** 응력이 0이어서 액체가 드나들 수 있습니다. 벽마다
`["0 m/s", "0 m/s"]`를 주십시오. `I-DEFAULT-BOUNDARY`와 풀기 전의 요약이 열린 경계의 이름을 댑니다. `flow.mhd_duct2d`는 반대로, 키가 없는 경계가
벽입니다.

**면에 수직인 자기장은 닫힌 회로가 있어야 흐름을 늦춥니다.** 회로가 없으면 전위가 생겨 유도 전기장을 어디서나 지우므로 전류가 흐르지 않고, Hartmann 수가
얼마이든 유동은 자기장이 없을 때와 같습니다. 도체 벽만으로는 회로가 닫히지 않고, 벽 하나를 접지하는 것처럼 전극이 하나여도 마찬가지입니다. 멈춘 벽을 따라서는 전위가 일정하기 때문입니다. 흐름 양쪽의
전극은 회로를 닫습니다. 두 벽을 잇는 `floating_electrodes`나 벽마다 준 `prescribed_electric_potential`입니다. `I-MHD-FIELD-IDLE`은 닫힌 회로가
없을 때 알립니다. 얇은 벽이 멈춘 경계에만 있고, 전극이 없거나 멈춘 벽 위에 한 조각으로만 있을 때입니다(전극은 격자를 만든 뒤에야 알 수 있어 실행할 때 알립니다). 풀이는 서로 지우는 두 힘을 그대로 계산하므로 그 격자 오차는 자기장과 함께
커집니다. 크기가 2 mm로 고른 격자에서 입구가 있는 채널의 압력강하는 자기장이 없을 때보다 Hartmann 수 20에서 0.08 %, 1,633에서 9 % 벗어납니다. 이 유동은
자기장을 0 T로 두고 푸십시오.

## 재료

모든 영역에 상수 `electrical_conductivity`가, 모든 액체 영역에 `dynamic_viscosity`가 필요합니다. 고체 영역은 점도를 받지 않습니다. 관로에서
`mass_density`는 선택이며 Reynolds 수와 마찰 계수에만 씁니다. 모든 액체 영역에 주거나 아무 데도 주지 마십시오. 액체가 여럿이면 이 수들과
Hartmann 수에는 넓이로 평균한 물성을 씁니다.

## 결과

`fields.npz`에 전위, 전류 밀도, 속도가 있습니다. 관로는 벽 변의 면전류를, `flow.mhd2d`는 압력을 더합니다. `flow.mhd2d`의 전위와 전류 밀도는 삼각형마다의
평균입니다. 요약에는 **Hartmann 수** `B H sqrt(sigma/mu)`, 전력, 전극 전류(액체로 들어갈 때 양수), 층마다의 칸 수, `velocity_recovery_share`, 전력 수지의 상대 차이가 있고, 다음이
더 있습니다.

- 관로: 압력 기울기, 유량, 평균 속도, 수력 직경, 밀도를 주면 Reynolds 수와 Darcy 마찰 계수
- 평면 유동: 경계마다의 유량, 알짜 유량이 있는 경계마다의 `mean_pressure`, `pressure_drop`(유량으로 가중한 유입 경계의 평균 압력에서 유출 경계의 것을 뺀
  값. [`thermal.conjugate2d`](conjugate_heat.md)와 같음), 스팬 방향 전기장, 반복 횟수, 전하 수지

H(요약의 `hartmann_length`)는 자기장 방향 폭의 절반이고, 자기장이 면에 수직이면 영역의 짧은 변의 절반입니다. **자기장이 흐름과 나란하면 H는 채널
길이의 절반이고, 이때 Hartmann 수는 제동의 세기가 아닙니다.** 자기장은 자신을 가로지르는 속도만 늦춥니다. `velocity_share_across_field`는 면 안의
자기장을 가로지르는 속도의 비율(제곱평균제곱근)이고, 0.1보다 작으면 `I-MHD-FIELD-ALONG-FLOW`를 알립니다.

**벽 옆의 입구에서 잰 압력강하는 격자에 따라 달라집니다.** 지정한 속도가 모서리에서 뛰므로 압력이 모서리까지 거리의 역수로 커지고, 입구를 따라 평균한
값은 격자를 줄일수록 한없이 커집니다. 자기장이 없고 길이가 폭의 네 배인 채널에서 2, 1, 0.5 mm일 때 0.0122, 0.0129, 0.0135 Pa로 격자를 반으로 줄일 때마다
5 %씩 커졌고, 하류 절반의 압력 기울기는 0.3 %만 달라졌습니다. `mesh_dependent_mean_pressure`와 로그가 그런 경계의 이름을 댑니다. 채널의
압력 기울기는 `fields.npz`의 `pressure`에서 입구와 떨어진 곳으로 구하거나, 양 끝에 `traction`을 주어 흐르게 하십시오.

## 경계층의 격자

자기장은 벽에 얇은 층을 만듭니다. 자기장이 가로지르는 벽에서는 `H/Ha`, 자기장과 나란한 벽에서는 `H/sqrt(Ha)`입니다. 층의 칸이 모자라고 푼 속도도 성기면(아래)
`W-MHD-HARTMANN-LAYER`나 `W-MHD-SIDE-LAYER`가 벽의 이름을 대고 **더할 `mesh.controls` 항목을 써 줍니다**. 층의 기준은 벽을 가로지르는 칸의 높이이고 `near`는
변의 길이입니다. 항목은 변의 길이를 그 높이로 잡으므로 칸이 필요한 것보다 약 13 % 얇아집니다.

**얇은 층을 언제 말하는가.** 층의 칸이 적다고 유동이 꼭 틀리지는 않습니다. Hartmann 수가 작으면 층의 두께가 액체의 폭과 비슷합니다. 그래서 푼 속도의 기울기를
절점에서 평균한 기울기와 비교합니다. 요약의 `velocity_recovery_share`는 액체에서 `int |grad u - 평균|^2 / int |grad u|^2`이고, 두 경고는 이 값이 0.02를
넘을 때만 나옵니다. `galerkin`의 파이썬 경고와 풀이가 실패한 문서의 경고는 칸 수만 봅니다.

이 규칙은 등록한 뒤 새 무작위 문서 420개(얇은 벽, 완전 전도 벽, 두꺼운 벽의 관로, 사다리꼴과 L자, 아무 각도의 자기장, 전극, 계단 위의 평면 유동,
Hartmann 수 1~300)로 판정했습니다. 기준은 칸을 1/4로 줄인 풀이입니다. 오차는 유량이나 압력, 벽과 전극의 전류, 전위차 가운데 가장 큰 것이고, 기준이 정해진 문서는 285개입니다.

| 오차 | 문서 | 말함 | 칸 수만 볼 때 |
| --- | --- | --- | --- |
| 10 % 초과 | 11 | 11 | 11 |
| 5~10 % | 14 | 11 | 14 |
| 1 % 안 | 202 | 6 | 87 |

- **등록했으나 미충족: 5~10 % 틀린 문서 가운데 조용한 것이 5 % 이하여야 했는데 14개 중 3개였습니다.** 셋 다 얇은 벽의 가장 큰 전류만 5.2~5.9 % 틀렸고 Hartmann 수는 3~5입니다.
  유량, 전위차, 벽의 손실은 2.6 % 안이었습니다. 가장 큰 `wall_sheet_current_density`는 칸을 반으로 줄인 실행과 비교하십시오.
- 뚜껑이 유동을 끄는 닫힌 상자는 등록한 모양에 없었습니다. 독립 확인에서 Hartmann 수 57, Hartmann 층에 칸 1/4개인 상자 하나가 전류의 제곱평균이 6.4 % 틀리는데 조용했습니다
  (`velocity_recovery_share` 0.011). 이런 격자는 요약의 `hartmann_layer_cells`에 드러납니다.
- 경고한 문서를 다섯에 하나씩 메시지의 항목을 넣어 다시 풀었더니 11개 모두 경고가 사라지고 0.4 % 안에 들었습니다.
- 기준이 정해지지 않아 판정하지 못한 것: 줄인 격자의 풀이가 끝나지 않은 77개와 줄인 두 풀이가 3 % 넘게 다른 34개. 34개는 모두 경고했습니다. 3D 유동(`galerkin.mhd3d`)은 판정하지 않았습니다.

메셔는 변의 길이가 거의 같은 삼각형을 만들기 때문에 얇은 층은 벽 전체에 걸쳐 삼각형을 씁니다. 벽이 절연인 정사각 관로를 경고가 써 준 항목으로 나누면
다음과 같았습니다.

| Hartmann 수 | 삼각형 | 미지수 | 시간, 스레드 하나 | 최대 메모리 |
| --- | --- | --- | --- | --- |
| 500 | 64,172 | 266,000 | 14초 | 1.1 GB |

유량은 1e-4 안에서 맞았습니다. **곧 두 변이 비슷한 관로에서 문서로 풀 수 있는 Hartmann 수는 약 500까지입니다.** 자기장이 가로지르는 벽이 길면
그만큼 더 듭니다. 그보다 크면 Python에서 [`galerkin.mhd_duct`](../galerkin/mhd_duct.md#경계층의-격자)의 `rectangular_duct_mesh`를 쓰십시오. 직사각형을 층에 맞게 나누며 15,000까지
확인했습니다.

## 진단

| 코드 | 때 |
| --- | --- |
| `W-MHD-HARTMANN-LAYER` | Hartmann 층을 가로지르는 칸이 하나보다 적고 `velocity_recovery_share`가 0.02를 넘음 |
| `W-MHD-SIDE-LAYER` | 측벽층을 가로지르는 칸이 둘보다 적고 `velocity_recovery_share`가 0.02를 넘음 |
| `W-MHD-TURBULENT` | 밀도를 준 관로에서 Reynolds 수가 2,000과 200 Ha 가운데 큰 값을 넘음(둘 다 수력 직경 기준). 층류라고 확신할 수 없음. 절연 관로에서 천이가 일어나는 Re/Ha 200~500은 Smolentsev 외(2015)의 값임. 전도 벽 사이의 유동은 훨씬 일찍 불안정해질 수 있음. `flow.mhd2d`는 이 주의를 내지 않음 |
| `W-MHD-WALL` | `flow.mhd2d`: 떠 있는 전극을 포함해 전극들을 잇는 얇은 벽의 S가 액체의 전도도 × 영역 크기의 1e8배를 넘어, 반올림이 그 전류를 망침. 위치는 그 벽의 `wall_sheet_conductance` |
| `W-CONTACT-WITHOUT-AREA` | 단면의 두 도체나 `flow.mhd2d`의 두 액체가 점으로만 닿아 거기의 전류가 메시에 따라 달라짐([무엇을 보는가](contact_without_area_currents.md)) |
| `W-MHD-ENGINE` | 해석기의 그 밖의 경고 |
| `I-MHD-FIELD-IDLE` | `flow.mhd2d`: 면에 수직인 자기장이 회로를 닫지 못해 아무것도 바꾸지 않음 |
| `I-MHD-FIELD-ALONG-FLOW` | `flow.mhd2d`: 면 안의 자기장을 가로지르는 속도가 0.1보다 작음. Hartmann 수의 길이를 함께 알림 |
| `I-DEFAULT-BOUNDARY` | `flow.mhd2d`: 속도나 표면력이 없는 경계는 표면력이 0 |

풀기 전에 코드와 위치를 들어 거부하는 것: 압력 기울기와 유량을 둘 다 주거나 둘 다 빼기, 면 안과 면에 수직인 성분이 함께 있는 자기장, 자기장의 방향에 맞지
않는 전기 키, 한 경계의 두 전기 조건, 얇은 벽이기도 한 대칭면, 없는 경계나 영역, 액체가 하나도 없음, 빠졌거나 양수가 아닌 물성. 변을 함께 쓰는 두 경계와
고체 영역에만 닿는 대칭면은 격자를 만든 뒤에 압니다. 수렴하지 않은 풀이는 물리 항목의 `E-DOMAIN`입니다.

## 검증

문서 종류를 판정하기 전에 등록했고, 모든 기준을 충족합니다.

| 기준 | 확인 | 측정 | 한계 |
| --- | --- | --- | --- |
| D1 | 예제와 두 액체의 유동을 직접 쓴 엔진 호출과 비교 | 모든 비트가 같음 | 같음 |
| D2 | Hunt의 관로, Ha 100, c 0.05, 급수와 비교: 유량; 두 중심선의 속도 | 1.1e-4; 1.9e-3 | 1e-3; 5e-3 |
| D3 | 절연 관로, Ha 20, 유량을 줌: 압력 기울기 | 3.5e-5 | 1e-3 |
| D4 | 영역으로 나눈 벽, Ha 20, 정확한 급수와 비교 | 4.5e-5 | 1e-3 |
| D5 | 입구 뒤의 채널, Ha 20, Hartmann 유동과 비교: 압력 기울기; 스팬 방향 전기장 | 4.5e-4; 1e-14 | 1e-2 |
| D6 | 자기장 없이 `flow.navier_stokes2d`, `flow.stokes2d`와 비교 | 1.2e-15 | 1e-9 |
| D7 | 같은 문서를 다른 단위로 | 0 | 1e-12 |
| D8 | 거부 | 25가지, 등록한 코드와 위치 | 목록대로 |
| D9 | 경고가 써 준 항목을 붙여 넣으면 경고가 사라짐 | 문서 셋 | 목록대로 |
| D10 | 저장, 반복, 새 프로세스에서 반복 | 시간 말고는 같음 | 같음 |
| D11 | 예제의 전력 수지 | ≤ 1.0e-11 | 1e-8 |
| D13 | Ha 0, 4, 40에서 한계의 1 % 위와 아래의 `W-MHD-TURBULENT` | 등록한 대로 | 목록대로 |
| D14 | 1/4 단면과 전체 단면: Hartmann 수와 수력 직경; 다른 수 | 2e-16; ≤ 5.2e-6 | 1e-12; 1e-3 |
| D15 | 두꺼운 벽과 얇은 벽에서 액체의 Hartmann 수와 수력 직경이 같음 | 2e-16 | 1e-12 |

주입한 결함 열 가지는 모두 기준 하나 이상을 어깁니다. 뒤바뀐 자기장 성분, T로 읽은 mT, 엉뚱한 벽의 전도도, 액체로 다룬 고체 영역이 들어 있습니다. mT를
T로 읽는 결함은 등록한 D7이 아니라 D2가 잡습니다. D7은 함께 틀릴 두 문서를 비교하기 때문입니다.

## 한계

- 균일한 자기장만 다룹니다. 물성은 상수이고 열(관로는 [`thermal.mhd_duct2d`](mhd_duct_heat2d.md)), 난류, 시간 변화, 유도 자기장이 없습니다.
- 관로에는 입구 길이가 없습니다. 상자 모양 관로의 3D 유동은 [`flow.mhd3d`](mhd3d.md)이고, 다른 3D 모양은 Python에서 풉니다([`galerkin.mhd3d`](../galerkin/mhd.md)).
- `flow.mhd2d`에는 얇은 벽만 있습니다. `solid_regions`는 관로의 키입니다.
- 벽과 액체 사이의 접촉 저항은 없습니다.
- `flow.mhd2d`에서 덜 통하는 액체 사이에서 점으로만 만난 두 액체에는 전류가 훨씬 적게 건너갑니다. 전위를 준 전극 사이라면 실행이 [경고합니다](contact_without_area_currents.md#변으로만-지나는-전류).

## 출처

S. Smolentsev et al., "An approach to verification and validation of MHD codes for fusion applications", *Fusion
Engineering and Design* (2015).
