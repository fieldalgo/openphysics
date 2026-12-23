# 매질 속 전도와 복사(`thermal.participating_radiation2d`)

[English](../../../../../packages/simcase/participating_radiation2d.md) | **한국어**

문서 종류 하나가 정상 열전도와, 복사를 흡수·방출·산란하는 매질 속의 회색 열복사를 함께 풉니다. 노 안의 뜨거운 기체, 판 사이의
기체층, 섬유 단열재가 그 예입니다. 평면이고 깊이 1 m당이며,
[`galerkin.participating_radiation`](../galerkin/participating_radiation.md)을 Python과 명령줄에서 실행합니다. Studio는 실행하지
않습니다.

> **굴절률은 1입니다.** 유리에는 쓰지 마십시오. 유리는 약 2.25배 많이 방출하고, 그 표면은 불투명하지 않습니다.

```json
"materials": {"gas": {"thermal_conductivity": "22.68 W/(m K)", "absorption_coefficient": "1 1/m"}},
"physics": {"heat": {
  "type": "thermal.participating_radiation2d",
  "method": "discrete-ordinates", "angular_quadrature": {"polar": 8, "azimuthal": 32},
  "prescribed_temperature": {"left": "1000 K", "right": "500 K"},
  "wall_radiation": {"left": {"emissivity": 1}, "right": {"emissivity": 1}},
  "symmetry": ["bottom", "top"]}}
```

함께 배포하는 예제:

- `participating_gas_slab`: 흑체 벽 사이의 기체층. 전도와 복사의 크기가 비슷합니다.
- `participating_furnace_square`: 식는 피가열물 위의 가열된 정사각형 기체와 단열된 내화벽.
- `participating_fibrous_insulation`: 광학적으로 두껍고 주로 산란하는 층. 값은 예시용입니다.

## 문서

형식 0.3, 버전 1 `2d` 구성요소 하나, `mesh.element_size`, 연구 `{"type": "single"}`(기본값)입니다. 영역마다 재료가 달라도 됩니다. 빈
형상(void)은 거부합니다. 틈을 건너거나 매질 속 물체를 도는 복사는 다루지 않습니다.

| 키 | 계약 |
|---|---|
| `materials.<m>.thermal_conductivity` | 필수, 상수 |
| `materials.<m>.absorption_coefficient` | 필수, `>= 0`, `1/m` 또는 `1/cm`. 열적(전 파장, 회색) 계수이며 한 파장의 광학 계수가 아닙니다 |
| `materials.<m>.scattering_coefficient` | 선택, 등방 산란 |
| `method` | 필수: `"p1"` 또는 `"discrete-ordinates"`. [고르는 법](../galerkin/participating_radiation.md#방법-고르기) |
| `angular_quadrature` | `{"polar": n, "azimuthal": n}`. 구분종좌표에서는 필수, P1에서는 거부. `azimuthal`은 4의 배수 |
| `wall_radiation` | `{경계: {"emissivity": [0, 1]의 수}}`. **대칭선이 아닌 모든 바깥 변에 방사율이 필요합니다.** 가정하는 값은 없습니다 |
| `symmetry` | 거울 대칭선인 경계의 목록. 다른 조건을 받지 않으며, 같은 변을 가진 선택 이름으로 준 조건도 거부합니다 |
| `prescribed_temperature`, `inward_heat_flux`, `convection`, `heat_source_density` | [`thermal.steady2d`](thermal_regions2d.md) 영역 문서와 같고 상수. 이웃한 두 벽은 온도가 하나인 모서리 절점을 함께 쓰므로 거기서 서로 다른 지정 온도는 거부합니다 |

벽의 온도는 그 위에 있는 매질 절점의 온도입니다. 열 조건이 없는 벽은 단열입니다. 그래도 흡수하고 방출하며, 받은 열은 전도로
돌려줍니다. 한 변의 일부에 붙인 `boundary_tags` 이름은 그 변에서 변 조각을 가져가므로 둘 다 쓸 수 있습니다. 선택 영역(selection)은
변 조각을 그 변과 함께 가지므로 둘을 같이 쓸 수 없습니다.

다른 열 문서의 `radiation`과 `enclosure_radiation`은 뜻이 다릅니다. 앞의 것은 표면이 주위와 주고받는 복사, 뒤의 것은 빈틈을 두고
마주 보는 표면 사이의 복사입니다. 이 종류는 둘을 이름으로 거부하고, `natural_convection`도 거부합니다.

## 결과

`fields.npz`에는 절점의 `temperature`와 `incident_radiation`, 삼각형마다의 `heat_flux`(전도), `radiative_heat_flux`,
`radiative_heat_source_density`(양수면 매질이 식음)가 있습니다. `summary.json`에는 다음이 더 있습니다.

- 벽마다의 `wall_radiative_heat_rate_per_depth`. **벽으로 들어갈 때 양수**입니다.
- `thermal.steady2d`와 같은 발열, 반력, 지정 열유속, 대류의 열 흐름률
- 크기 합에 대한 비인 `relative_heat_imbalance`와 `relative_radiation_imbalance`
- Newton 잔차, 복사 스윕 수, 가장 작은 입사 복사와 음수인 절점 수

## 거부와 경고

풀기 전에 거부하는 것: `wall_radiation`과 `symmetry`에 모두 있는 경계, 변 조각을 함께 가진 두 이름, 어디에도 없는 바깥 변(경계 이름을
알려 줌), 빠지거나 필요 없는 방향 수, P1에서 투명한 영역, 0 K 이하의 온도, 온도를 붙잡는 조건이 없는 문서. 삼각형 수 × 방향 수가
800만을 넘는 풀이도 예상 메모리와 함께 거부합니다. 수렴하지 않은 풀이는 물리 항목의 `E-DOMAIN`이고 엔진의 이유를 담습니다.

| 경고 | 뜻 |
|---|---|
| `W-RADIATION-THIN` | 얇은 매질에 P1을 씀(소산 계수 × 평균 광선 길이가 1 미만). 재료가 하나면 `validate`도 냅니다 |
| `W-RADIATION-LAYER` | 셀이 복사 경계층에 비해 거침. 벽과 모서리 근처의 값에는 더 작은 셀이 필요합니다 |
| `W-RADIATION-NEGATIVE` | 음수인 입사 복사. 절점 수와 최솟값을 적습니다 |
| `W-RADIATION-ENGINE` | 엔진의 그 밖의 경고 |

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

종류를 쓰기 전에 등록했고, 어떤 기준도 돌리기 전에 두 번 개정했습니다. `tests/simcase/test_participating_radiation2d.py`.

| 기준 | 검사 | 측정값 | 한도 |
|---|---|---|---|
| K1 | 문서와 손으로 쓴 엔진 호출: 예제 셋과 두 영역 문서, 각각 두 방법 | 비트까지 같음 | 같음 |
| K2 | 기체층, 8 × 32 방향, 정확한 평판 해와 비교: 열유속과 가운데 온도 | 6.3e-5 | 5e-3 |
| K2b | 같은 사례를 P1으로 | 5.1e-2: 방법의 오차 | 기록만 |
| K3 | 다른 단위로 쓴 문서 | 충족 | 1e-12 |
| K4 | 흡수·산란·방출이 없을 때 `thermal.steady2d`와 비교 | 충족 | 1e-10 |
| K5 | K1의 모든 사례의 두 수지 | ≤ 2e-13 | 1e-10 |
| K6 | 노의 피가열물로 들어가는 복사: 4 × 16 방향에서 200, 100, 50 mm, 그다음 100 mm에서 8 × 32 | 73.81, 74.33, 74.47 kW/m: 마지막 변화 1.9e-3, 방향 1.0e-4 | 1e-2 |
| K7, K8 | 엔진을 부르기 전의 거부, 요약에 실리는 경고 | 충족 | 목록대로 |
| K9 | 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 시간 말고는 같음 | 같음 |
| K11 | 차가운 벽을 대류로 붙잡은 기체층, 정확한 평판 해와 비교: 열유속과 벽 평균 온도 | 1.9e-5, 2.2e-5 | 5e-3 |

기준에 걸린 주입 결함: 흡수와 산란을 바꿈, 두 벽의 방사율을 바꿈, 대칭선을 흑체 벽으로 읽음. 풀이에 음의 복사가 나오는 문서는 찾지
못했고, 그 경고는 주입한 경고로 시험합니다.

## 한계

- [엔진의 한계](../galerkin/participating_radiation.md#한계)가 그대로 있습니다: 회색, 등방 산란, 정상, 상수 물성, 구분종좌표의 광선
  효과, 얇은 매질에서 P1의 오차.
- 한 문서에서 다른 물리와 연성하지 않고, Studio 화면이 없습니다.
- 구분종좌표의 시간은 삼각형 수 × 방향 수에 비례합니다. 노 예제는 코어 하나에서 4 × 16 방향으로 약 5 s이고, 8 × 32로는 28 s가
  걸렸습니다.
