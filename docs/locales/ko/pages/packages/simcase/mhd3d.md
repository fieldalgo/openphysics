# 3D 액체금속 관로(`flow.mhd3d`)

[English](../../../../../packages/simcase/mhd3d.md) | **한국어**

곧은 상자 모양 관로를 흐르는 액체금속의 정상 층류를 3D로 풉니다. 자기장은 균일하거나 **자석의 끝을 지나며 변하고**, 저자기 레이놀즈수를
가정합니다. 자기장이 관로를 따라 변하는 곳에서는 전류가 관로를 따라 흐르고, 단면만 푼 계산에는 보이지 않는 압력을 소모합니다. 이 문서는 압력
강하와, 그중 완전 발달 유동의 몫과 3D 몫을 나누어 줍니다.

[`galerkin.mhd3d`](../galerkin/mhd.md)를 쓰고, 양 끝에는 [`galerkin.mhd_duct`](../galerkin/mhd_duct.md)를 씁니다. 균일한 자기장에서 끝에서
떨어진 곳의 기울기는 [`flow.mhd_duct2d`](mhd2d.md)가 몇 초 만에 같은 값으로 줍니다.

```json
{
  "openphysics": "0.3",
  "name": "Liquid lithium leaves a magnet in a square duct with conducting walls (Ha 50, a quarter)",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -200, "xmax": 200, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 50},
    "background": {"material": "lithium"}}}},
  "materials": {"lithium": {
    "dynamic_viscosity": "4.5e-4 Pa s", "electrical_conductivity": "3e6 S/m", "source": "document values"}},
  "physics": {"flow": {
    "type": "flow.mhd3d", "flow_axis": "x", "volumetric_flow_rate": "1.25e-5 m^3/s", "inertia": false,
    "magnet_end": {"direction": "y", "upstream": "12.247 mT", "downstream": "0.12247 mT",
                   "transition_length": "80 mm", "center": "0 mm"},
    "wall_sheet_conductance": {"top": "7500 S", "z1": "7500 S"},
    "velocity_symmetry": ["bottom", "z0"]}},
  "study": {"type": "single"},
  "results": {"plots": false}
}
```

`examples/simcase/mhd_magnet_exit3d.json`에서 `"grid_refinement": 0.5`를 뺀 것입니다. 기본 격자로 약 50초, 추정 메모리 5 GB가 들고, 300 mm에서
0.02766 Pa를 줍니다. 그중 0.00763 Pa가 관로를 따라 흐르는 전류의 몫입니다. 실린 파일은 5초에 0.02763 Pa와 0.00759 Pa를 주고 경계층의 칸이 모자란다고
경고합니다. `mhd_magnet_entry3d`는 자석으로 들어가는 더 넓은 관로이고 관성이 있습니다. 실린 대로 15초, 기본 격자로 4분입니다. 물성 값은
뜨거운 액체 리튬의 값과 비슷한 크기이며 측정값이 아닙니다.

## 관로

버전 1의 `3d` 구성 요소 하나에 `domain`과 배경 재료만 있고 **형상(feature)은 없습니다**. 면은 `left`, `right`(x), `bottom`, `top`(y), `z0`,
`z1`(z)입니다. `flow_axis`를 가로지르는 두 면이 끝이고, 나머지 넷은 벽이나 대칭면입니다. 다른 모양은 메시를 만들어 Python에서
`galerkin.mhd3d.solve_mhd_flow_3d`를 부르세요.

## 키

| 키 | 뜻 |
| --- | --- |
| `flow_axis` | `"x"`, `"y"`, `"z"` 중 하나. 필수 |
| `volumetric_flow_rate` | **모델링한** 단면을 지나는 m³/s. 필수이고 0이 아님. 음수면 아래쪽 끝으로 흐름 |
| `magnetic_flux_density` | `[Bx, By, Bz]`, T. 균일하고, 흐름 방향 성분이 없음. 이것 또는 `magnet_end` |
| `magnet_end` | 자석의 끝. 아래 참고 |
| `inertia` | `true` 또는 `false`. 필수. `true`는 `mass_density`가 필요하고 `false`는 받지 않음 |
| `wall_sheet_conductance` | `{면: S}`. 얇은 벽의 전기 전도도와 두께의 곱 |
| `prescribed_electric_potential` | `{면: V}` |
| `floating_electrodes` | 면 이름 목록의 목록. 목록마다 알짜 전류가 없는 완전 도체 하나 |
| `velocity_symmetry` | 벽이 아니라 대칭면인 면의 목록 |
| `grid_refinement` | 0.5부터 3까지, 기본 1. 모든 방향의 칸 수를 늘림 |

전기 키가 없는 면은 절연입니다. 면은 통째로만 받습니다. 면의 일부에 놓인 전극은 아직 거부합니다.

## 자석의 끝

`magnet_end`는 `direction`(흐름을 가로지르는 자기장의 축), `upstream`과 `downstream`(T, `flow_axis`의 아래쪽과 위쪽 끝으로 멀리 간 곳의 자기장.
액체가 어느 쪽으로 흐르든 같음), `center`(`flow_axis` 위에서 변하는 자리), `transition_length` L을 받습니다. s를 중심에서 관로를 따라 잰
거리, t를 관로 가운데에서 `direction`으로 잰 거리라 하면

B_t + i B_s = b(s + i t),  b(s) = (downstream + upstream)/2 + (downstream − upstream)/2 · tanh(s/L).

이 자기장은 철심 밖의 실제 자기장처럼 회전과 발산이 없습니다. 축 위에서는 b(s)이고, 축에서 벗어나면 **흐름 방향** 성분이 생깁니다. 성분 하나 b(s)만
있는 자기장은 받지 않습니다. 관로 안에 존재할 수 없고, 엔진 연구에서 3D 몫을 3~12 % 낮게 만들었습니다. L은 자기장 방향 관로 폭의
절반 이상이어야 합니다. 직접 만든 자기장은 Python에서 쓰세요.

**L 고르기.** 축 위의 자기장은 중심에서 가장 빠르게, 1 m당 (downstream − upstream)/(2 L)만큼 변하고, 변화량의 10 %에서 90 %까지 2.2 L에 걸쳐 갑니다.
간격이 g인 긴 이상적인 철 자극에서 이 폭을 맞추면 얇은 판은 L ≈ g, 끝이 직각인 두꺼운 자극은 L ≈ 1.5 g입니다(등각 사상, 차폐 없음). 실제로 그런 자극의 바깥쪽 꼬리는
tanh보다 깁니다. 잰 자기장이 있으면 그 10~90 % 폭으로 L을 정하세요.

가운데는 전체 관로의 가운데이므로, `direction`을 가로지르는 대칭면은 t = 0에 있습니다.

양 끝의 유동은 **그 자리의 자기장에서 완전히 발달했다고** 보고 유량에 맞춥니다. 관성이 있으면 하류 끝은 견인력이 없는 출구입니다. 끝의 자기장이
한계값에서 변화량의 1 %보다 더 떨어져 있으면 `W-MHD-END-FIELD`가 알립니다. 관로를 늘리세요.

## 절반이나 사분의 일

`velocity_symmetry`는 관로의 절반이나 사분의 일을 모델링합니다. 3D에서는 이것이 풀 수 있는 크기를 정합니다. 유량은 모델링한 부분의 값입니다.
요약은 전력과 전류를 `modelled_part`와 `full_duct` 두 번 줍니다. 압력, Hartmann 수, 평균 속도는 전체 관로의 값입니다. 대칭면의 전기 조건은
[`flow.mhd_duct2d`](mhd2d.md#flowmhd_duct2d의-키)처럼 자기장에서 정해집니다. 자기장이 가로지르는 대칭면에는 전류가 지나지 않으며 전기 키를 거부합니다.
자기장과 나란한 대칭면은 전위가 하나이고, 키가 없으면 0 V입니다. 다른 면에 지정 전위가 있으면 이 키가 필요합니다.

## 격자

자기장은 가로지르는 벽에 두께 `H/Ha`, 나란한 벽에 두께 `H/sqrt(Ha)`의 층을 만듭니다. H는 자기장 방향 전체 관로 폭의 절반입니다. 3D 메셔는 변이 거의 같은
요소를 만들어 수백만 개가 필요합니다. 그래서 이 종류는 납작한 상자를 사면체 여섯 개씩으로 나눈 **격자를 스스로 만들고**, `mesh.element_size`와
`mesh.controls`를 거부합니다.

- 자기장이 가로지르는 벽의 첫 칸은 H/Ha 이하, 나란한 벽은 H/sqrt(Ha)의 절반 이하이고, 가운데로 가며 1.4배씩 커집니다. 비스듬한 자기장에서는 모든
  벽이 첫 규칙을 따릅니다. Ha는 관로 안의 가장 큰 자기장으로 셉니다.
- 관로를 따라서는 자석 끝의 중심에서 바깥으로, 첫 칸은 0.22 H와 L/10 중 작은 값이고 1.1배씩 커집니다. 균일한 자기장에서는 8칸입니다.

**기본 격자는 압력 강하를 위한 것입니다. 벽 근처의 속도는 이 격자에서 수렴하지 않았습니다.** 요약에도 그렇게 나옵니다. 쓰기 전에 `grid_refinement`를 올려
비교하세요.

## 들어가는 크기

`galerkin.mhd3d`는 큰 연립방정식을 한 번에 풀며 미지수 280,000개까지 받습니다. 요약 문구는 풀기 전에 미지수, 메모리, 시간을 보여 주고, 한도를 넘거나 추정
메모리가 12 GB를 넘는 관로는 거부합니다. 예제만 한 길이로 자석의 끝을 지나는 정사각형 관로에서는

| Hartmann 수 | 사분의 일 | 절반 | 전체 |
| --- | --- | --- | --- |
| 20 | 미지수 8e4 | 1.6e5 | 거부 |
| 50 | 1.4e5 | 2.7e5 | 거부 |
| 100 | 1.9e5 | 거부 | 거부 |
| 200 | 2.6e5 | 거부 | 거부 |

**전체 관로는 Hartmann 수 약 15까지, 사분의 일은 약 200까지 들어갑니다.** 그 이상은 `velocity_symmetry`로 사분의 일을 풀거나, 자기장이 균일한 곳이면
`flow.mhd_duct2d`를 쓰세요. 미지수 100,000개는 한 스레드에서 단계마다 약 45초와 4 GB가 듭니다. 관성이 없으면 한 단계, 있으면 다섯 단계쯤입니다.

## 결과

`fields.npz`에는 속도, 압력, 전류 밀도, 전위, 얇은 벽의 면전류가 있습니다. 요약에는 다음이 있습니다.

- `pressure_drop`: 양 끝에서 H만큼 안쪽에 있는 두 단면 사이의 값. `total`은 두 단면 평균 압력의 차, `developed`는 축 위의 국소 자기장에서 완전 발달한 유동의
  기울기를 적분한 값, `three_dimensional`은 둘의 차입니다.
- 가장 큰 자기장으로 센 Hartmann 수 `B H sqrt(sigma/mu)`와 평균 속도. 관성이 있으면 수력 지름의 레이놀즈 수와 상호작용 수 `sigma B² H/(rho v)`도 줍니다.
- 점성, 줄, 벽의 전력, 전극이 넣는 전력과 전극 전류(액체로 들어가면 양수).
- 층마다의 칸 수, 수지, 추정값, 답을 낸 `factorization`.

벽 전체가 전극이면 발달 몫은 단면을 하나씩 따로 풀며, 전극이 관로를 따라 나르는 전류는 넣지 않습니다.

## 진단

| 코드 | 언제 |
| --- | --- |
| `W-MHD-HARTMANN-LAYER`, `W-MHD-SIDE-LAYER` | Hartmann 층의 칸이 하나보다, 측벽층의 칸이 둘보다 적음. 정할 `grid_refinement`를 알려 줌 |
| `W-MHD-END-FIELD` | 관로 끝의 자기장이 한계값에서 변화량의 1 %보다 더 떨어져 있음 |
| `W-MHD-TURBULENT` | [`flow.mhd_duct2d`](mhd2d.md#진단)와 같음 |
| `W-MHD-FACTORIZATION` | 빠른 분해가 잔차 시험에 못 미쳐 느린 분해가 답을 냄 |
| `W-MHD-MEMORY` | 미지수 120,000개부터: 메모리 여러 GB가 필요함 |
| `W-MHD-WALL`, `W-MHD-ENGINE` | [`flow.mhd2d`](mhd2d.md#진단)와 같음 |

메시를 만들기 전에 코드와 경로로 거부하는 것: 다른 모양, 메시 키, 흐름 방향의 자기장 성분, 두 자기장 키를 다 주거나 하나도 주지 않음, H보다 짧은 전이 길이, 끝에서
H 안쪽이나 바깥에 있는 중심, 4 H보다 짧은 관로, 없는 면, 끝 면의 조건, 한 면의 전기 조건 둘, 면 일부의 조건, 대칭면의 틀린 전기 조건, 대칭면에 비스듬한 자기장,
마주 보는 대칭면, 없거나 양수가 아닌 물성, 밀도와 어긋나는 `inertia`, 들어가지 않는 크기(`E-MESH-COUNT`).

## 검증

**아직 판정하지 않았습니다.** 기본 격자를 독립적인 유한체적 해석기와 견주는 비교(Hartmann 수 20~100)와 사분의 일을 전체 관로와 견주는 비교는 등록만 했고
돌리지 않았습니다. 기본 시험은 문서를 직접 쓴 엔진 호출과 견주고(비트까지 같음), 균일한 자기장의 Hartmann 수 20과 50에서 `flow.mhd_duct2d`와
견줍니다(기울기 3e-3 이내).

## 한계

- 물성이 상수인 액체 하나가 든 곧은 상자 하나. 관, 굽은 관로, 영역으로 만든 고체 벽, 열, 난류, 시간 변화, 유도 자기장은 없습니다.
- 위 분포를 가진 자석 하나의 한쪽 끝. 자기장 지도는 받지 않습니다.
- 전극은 면 전체를 덮습니다.
- Studio 화면과 그림은 없습니다.
