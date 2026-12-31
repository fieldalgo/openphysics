# 토양의 2D 변포화 유동(`flow.richards2d`)

[English](../../../../../packages/simcase/richards2d.md) | **한국어**

[문서 홈](../../index.md)

문서 유형 하나가 [`galerkin.richards`](../galerkin/richards.md)로 변포화 토양의 물 흐름(Richards 방정식)을 2D,
깊이 1 m당으로 JSON 파일에서 풉니다.

| 해석 | 엔진 |
|---|---|
| `{"type": "transient", "time": ...}` | `solve_richards`: 후진 오일러, 수정 Picard 또는 Newton, 실패하면 단계를 나눔 |
| `{"type": "single"}` | `solve_steady_richards`: 경계 자료 이어 풀기와 Newton |

이 유형은 헤드리스입니다. Python(`simcase.run`)과 명령줄에서 실행하며 Studio에서는 실행하지 않습니다. 예제는
`richards_rain_ditch`(`python -m simcase example richards_rain_ditch`)입니다. 지하수면 위 모래 덩어리에 비가 내리고
빈 도랑으로 빠집니다. 도랑으로 나가는 최대 유량은 첫 단계의 값이라 시간 간격을 줄일수록 커집니다(절반에서 +11 %, 8분의 1에서 +32 %).
도랑이 처음부터 비어 있기 때문입니다. 끝까지 더한 유출은 0.4 %만 바뀝니다. 그리고
[`richards_dam_rain.json`](../../../../../../examples/simcase/richards_dam_rain.json)은 저수지와 하류 수위 사이의 롬 댐으로, 마루와 비탈진
하류 면에 비가 온 뒤 증발합니다([아래](#대기-경계와-수위)).

## 형상과 메시

| 형태 | 형상 | 메시 | 토양을 적는 곳 |
|---|---|---|---|
| 직사각형 | 평면 블록, 또는 특징도 배경 재료도 없는 버전 1 `2d` 구성 요소 | `mesh.subdivision_count [nx, ny]`(`galerkin.rectangle_mesh`, 변 `left`, `right`, `bottom`, `top`; 삼각형 최대 400,000개) | 물리 항목(`soil_model`, `specific_storage`) |
| 영역 | 버전 1 `2d` 구성 요소 하나: 배경 재료, 재료가 있는 특징, 빈 공간, `boundary_tags`, 경계 선택 | `mesh.element_size`와 메시 제어(영역 메셔) | `materials.<m>` |

- 직사각형 격자는 둔각이 없어 엔진의 집중 기법이 단조입니다. 영역 메셔의 삼각형은 그렇다고 보장되지 않습니다.
- 빈 공간 특징은 물이 통하지 않으며 그 경계는 경계 이름 `outer`입니다.
- **깊이 1 m당만.** 적분한 출력은 모두 깊이 1 m당입니다. `null`이 아닌 `depth`는 거부합니다(`geometry.depth` 또는
  `geometry.components.<c>.depth`에서 `E-CONTRACT`). 축대칭이나 3D 구성 요소, 구성 요소 둘 이상도 거부합니다.

## 키

### 토양

```json
"soil_model": {"type": "van_genuchten_mualem", "residual_water_content": 0.102, "saturated_water_content": 0.368,
               "van_genuchten_alpha": "3.35 1/m", "van_genuchten_exponent": 2, "pore_connectivity": 0.5,
               "saturated_hydraulic_conductivity": "9.22e-5 m/s"},
"specific_storage": "1e-4 1/m"
```

| `soil_model.type` | 필수 | 선택 |
|---|---|---|
| `van_genuchten_mualem` | `residual_water_content`, `saturated_water_content`, `van_genuchten_alpha`(1/m 또는 1/cm), `van_genuchten_exponent`(> 1), `saturated_hydraulic_conductivity`(`m/s`, `mm/day`, `cm/day` 또는 `m/day`) | `pore_connectivity`(없으면 Mualem의 0.5) |
| `exponential_gardner` | `residual_water_content`, `saturated_water_content`, `gardner_alpha`(1/m 또는 1/cm), `saturated_hydraulic_conductivity` | 없음 |

- 법칙의 매개변수가 빠지면 `E-PROPERTY-MISSING`, 다른 법칙의 매개변수는 `E-UNREAD`,
  `residual_water_content >= saturated_water_content`는 `E-DOMAIN`입니다. 값의 단위와 범위는 등록부가 확인합니다.
- `specific_storage`(1/m, `>= 0`)는 어느 법칙에도 속하지 않으며 없으면 0입니다. 정상 해석에는 저장 항이 없으므로
  준 값은 확인만 하고 알립니다(`I-UNUSED-PROPERTY`).
- 같은 재료를 쓰는 영역은 토양 하나를 함께 씁니다. 라이브러리 재료(`physmat:`)는 거부합니다.

### 중력

`gravity_direction`은 **필수**입니다. 중력 방향의 단위 벡터를 숫자 둘로 적고(y가 위이면 `[0, -1]`), 중력이 없으면
`[0, 0]`입니다. 길이가 1e-12 안에서 1이거나 0이어야 합니다(`E-DOMAIN`). `gravitational_acceleration`은 이름으로
거부합니다. 수두 형식에는 g의 크기가 들어가지 않습니다.

### 경계

| 키 | 값 | 비고 |
|---|---|---|
| `prescribed_pressure_head {이름: 값}` | `m` 또는 `cm`, 상수 또는 (과도) 시간 표 | 매 단계 끝에 그 이름의 절점에서 유지 |
| `inward_volumetric_flux {이름: 값}` | `m/s`, `mm/day`, `cm/day` 또는 `m/day`, 몸체로 들어가는 쪽이 양수; 상수 또는 시간 표 | 각 단계는 표의 단계 평균을 씀 |
| `rainfall_rate {이름: 값}` | `mm/h`, `mm/day`, `cm/day`, `m/day` 또는 `m/s`, `>= 0`; 상수 또는 시간 표 | `gravity_direction`을 따라 내리는 비(아래) |
| `free_drainage [이름]` | 경계 이름 | 유출 `K(h) g_hat · n`; 중력을 거슬러 향한 변은 거부 |
| `seepage_face [이름]` | 경계 이름 | 침출하는 동안 `h = 0`, 아니면 흐름 없음(엔진의 절점 단위 규칙) |
| `atmospheric_boundary {이름: 항목}` | `rainfall_rate`, `potential_outward_volumetric_flux`(각각 `mm/h`, `mm/day`, `cm/day`, `m/day` 또는 `m/s`, `>= 0`; 상수 또는 시간 표), `critical_pressure_head`, `ponding_pressure_head`(`m` 또는 `cm`) | 엔진의 전환하는 비·증발 면([아래](#대기-경계와-수위)) |
| `water_level_elevation {이름: 값}` | `m` 또는 `cm`, 상수 또는 (과도) 시간 표 | 자유 수면: 그 아래는 고정, 위는 침출면([아래](#대기-경계와-수위)) |

- 시간 표는 `{"waveform": "table", "time": ..., "values": ...}`입니다. 점 사이는 선형이고 양 끝에서 유지되며, 점이
  둘 이상이고 시각이 증가해야 합니다. 정상 해석은 표를 거부합니다(`E-VALUE-FORM`).
- **경계 이름 하나에 조건 하나.** 두 키에 있거나 두 번 적은 이름은 두 번째 경로에서 거부합니다. 같은 변을 가진 두
  이름이 다른 수두를 주면 두 번째 이름에서 거부하고, 같은 변을 가진 두 이름이 유속·비·배수·침출 키에 있으면 엔진이
  거부합니다(물리 항목에서 `E-CONTRACT`, 두 이름을 밝힘).
- **태그 없는 경계는 흐름이 없습니다**(물이 통하지 않는 경계 또는 분수계). 어느 키도 이름 붙이지 않은 변이나 태그는
  `physics.<n>.<변>`에서 `I-DEFAULT-BOUNDARY`를 받고, 선택이 일부를 덮으면 부분별로 받습니다. 요약에는
  `"other_boundaries": "no flow"`라고 적습니다.
- 이름으로 거부(`E-KEY-UNKNOWN`): `rain`(`rainfall_rate`로 씀), `outward_volumetric_flux`, `prescribed_pore_pressure`,
  `prescribed_pressure`, `initial_pore_pressure`(Richards 문서는 압력 수두로 적음), `water_level`과 `water_level_height`(`water_level_elevation`로
  씀). `atmospheric_boundary` 항목에서는 `evaporation_rate`와 `potential_evaporation_rate`(`potential_outward_volumetric_flux`로
  씀), `ponding_depth`(`ponding_pressure_head`로 씀), `runoff`(결과임).

**비의 뜻.** 비는 `g_hat`을 따라 수평 단위 면적에 내리는 음이 아닌 물의 세기입니다(우량계의 값). 바깥 법선이 `n`인
변으로는 `q = R max(0, −g_hat · n)`이 들어갑니다. 평평한 윗면은 정확히 `R`, 경사면은 `R`에 수평 길이를 곱한 만큼,
수직 변은 아무것도 받지 않습니다(이름의 `I-RICHARDS-RAIN-SIDEWAYS`가 그 변 중 몇 개가 중력 방향을 따라 놓였는지 알려
줍니다. 옆면으로 드는 물은 `inward_volumetric_flux`로 주십시오). 중력 방향을 향한 변(돌출부)은 메시 뒤에, `gravity_direction [0, 0]`의 비는 그
전에 거부합니다. 유속이나 비의 시간 표는 표의 정확한 적분을 가진 객체로 엔진에 넘기므로, 각 단계는 그 단계의 표
평균을 쓰고 누적 유입은 표가 넣은 물입니다(예제의 120–125분 단계는 비가 10에서 0 mm/h로 줄므로 5 mm/h를 받습니다).
수두는 각 단계 끝 값을 씁니다.

### 대기 경계와 수위

```json
"atmospheric_boundary": {
  "crest": {"rainfall_rate": {"waveform": "table", "time": {"unit": "h", "values": [0, 2, 2.01]},
                              "values": {"unit": "mm/h", "values": [10, 10, 0]}},
            "potential_outward_volumetric_flux": {"waveform": "table", "time": {"unit": "h", "values": [0, 2, 2.01]},
                                                  "values": {"unit": "mm/h", "values": [0, 0, 0.3]}},
            "critical_pressure_head": "-150 m", "ponding_pressure_head": "0 m"}},
"water_level_elevation": {"left": "1.8 m", "right": "0.3 m"}
```

**대기 항목**은 `rainfall_rate`, `potential_outward_volumetric_flux`(잠재 증발) 또는 둘 다를 줍니다. 없는 값은 0입니다.
잠재 유속은 `R(t) − E(t)`이며, 엔진은 토양이 받아들이거나 내줄 수 있는 동안 이를 적용합니다(엔진의
[대기 경계](../galerkin/richards.md#대기-경계와-수위)). `ponding_pressure_head`(기본 0 m, 최대 0.1 m) 위로 오를 절점은
그곳에 고정되고 나머지는 곧바로 유출되며, `R − E < 0`인 곳에서 `critical_pressure_head`(기본 −150 m, 최소 −1e4 m)
아래로 내려갈 절점은 그곳에 고정되고 대지 못한 증발이 부족분입니다. 지표 저류와 유하는 없습니다. 유출은 제거하고
보고하며, 비탈 아래로 보내지 않습니다.

**두 유량의 뜻**(사후, 검토: 키 하나에 뜻 하나):

| 키 | 기준 | 바깥 법선이 `n`인 변에서 |
|---|---|---|
| `rainfall_rate` | 우량계처럼 수평 면적당(최상위 `rainfall_rate`와 같은 뜻) | 표면 길이당 `R max(0, −g_hat · n)`: 평평한 윗면은 `R`, 30° 비탈은 `R cos 30°`, 수직 옆면은 0(`I-RICHARDS-RAIN-SIDEWAYS`); 아래를 향한 변은 거부 |
| `potential_outward_volumetric_flux` | 이름처럼 표면 면적당 | 비탈이든 수직이든 모든 변에서 표면 길이당 `E`, 투영하지 않음 |

예제는 마루와 1:1 비탈에 같은 10 mm/h의 비와 0.3 mm/h의 증발을 줍니다. 비탈은 문서가 적지 않아도 표면 길이당
10 × cos 45° = 7.071 mm/h의 비를 받습니다. 어느 유량의 표든 `R − E`의 정확한 적분과 함께
넘기므로 각 단계는 잠재 유속의 단계 평균을 씁니다. 단계 안에서 `R − E`의 부호가 바뀌면 그 평균만 보이며, 그 이름에서
`W-RICHARDS-SIGN-CHANGE`를 내고 요약이 이를 한 줄로 말합니다(`atmospheric_sign_change_note`, 이름과 단계를 밝힘).

**단계가 보지 못하는 것**(사후, 검토). 유량 표는 각 단계에 단계 평균으로 들어가고, 수위·수두 표는 각 단계 끝에서
읽습니다. `K_s` 10.4 mm/h인 롬에 한 시간 동안 60 mm/h의 폭우가 내리면 고운 단계에서는 19.2 mm가 유출되었지만(독립
풀이기 20.3 mm) 하루나 6시간 단계에서는 아무 말 없이 0.0 mm였습니다. 이제 문서는 풀이 전에 다음을 냅니다.
- 비나 유입 유속 표(최상위 또는 대기)에서 단계 평균이 가리는, 그 이름 흙의 포화 투수 계수 `K`를 넘는 부분이 표 전체의
  1 %를 넘으면 그 표에서 `W-RICHARDS-STEP-PEAK`:
  `H = Σ_e L_e Σ_k [∫ max(f_e R − K_e, 0) dt − Δt max(f_e R̄_k − K_e, 0)] > 0.01 Σ_e L_e f_e ∫ R dt`, 변마다 그 길이
  `L_e`, 비 투영 `f_e`(유속은 1), 그 요소 흙의 `K_s`인 `K_e`로 판정하며(두 흙에 걸친 이름은 각각에서), 적분은 표에 대해
  정확합니다(재점검 뒤, 코드 전에 등록; 단계 평균의 2배라는 규칙을 바꿈. 그 규칙은 하루 단계 안
  13시간 동안 20 mm/h를 놓쳤고(유출 0.0 대 64.5 mm), 숨은 부분이 0.02 mm인 1시간 단계의 같은 비에는 경고했습니다);
- 수위·수두 표가 단계 안에서 양 끝 값을 표 범위의 0.1보다 더 넘어서면 그 수위에서 `W-RICHARDS-STEP-PEAK`(한 단계 안에서
  오르내린 수위를 잃었습니다: 검토의 경우 유입 0.108 m² 대신 3.6e-12 m²);
- 표 시각이 안에 있는 단계에서 `R − E`가 두 부호를 모두 가지면 그 대기 이름에서 `W-RICHARDS-SIGN-CHANGE`.

각각 숨은 양과 그 비율(또는 벗어난 크기), 가장 많이 가리는 단계와 그 정점·평균, 그리고 더할 해석 시각으로 그 단계 안의 표
시각을 밝힙니다. 해석 시각은
문서의 것이며 바꾸지 않습니다. 둘 다 늦은 경고입니다. `accept`가 이유와 함께 인정하지 않으면 `--strict`는 3으로
끝납니다. 증발 표는 이렇게 판정하지 않습니다.

**증발 한계와 메시**(사후, 검토). 증발이 한계 수두에 고정되는 곳에서 증발량은 표면 요소의 높이에 1차로 달라집니다.
참 건조층은 얇은데 한계가 걸리기 전에 위 요소가 통째로 마르기 때문입니다. 검토의 롬 기둥(10일 동안 6 mm/day,
`h_crit` −150 m)은 0.1, 0.05, 0.02, 0.01 m 요소에서 25.0, 20.5, 17.1, 15.8 mm를 증발시켰고 참값은 14.4 mm입니다.
측정한 규칙: 표면 절점이 한계 수두까지 마를 때마다 해석은 단위 길이당 약 `d (θ_wet − θ(h_crit))`만큼 더 증발시킵니다.
`d`는 표면 위 요소의 높이, `θ_wet`은 시작 또는 직전 한계 단계 이후 그 절점의 가장 큰 함수량입니다. 1차원 경우 256개
(Carsel–Parrish 모래, 롬, 실트 롬, 점토 롬의 1 m 기둥, −1 m와 −0.3 m에서 시작, 6과 2 mm/day로 10일과 30일,
`h_crit` −150 m와 −10 m, 1시간 단계, 위 요소 0.01–0.1 m, 0.000625 m와 0.0003125 m에서 외삽한 기준)에서 참 초과분은
이 추정의 0–1.76배였습니다.

| 흙 | `h_crit` | 0.1 / 0.05 / 0.02 / 0.01 m에서 참 초과분(−1 m에서, 6 mm/day, 10일) | 기준 | 참 / 추정, 이 `h_crit`에서 그 흙의 32회 |
|---|---|---|---|---|
| 모래 | −150 m | +1385 % / +777 % / +346 % / +189 % | 0.03 mm | 1.00–1.76 |
| 모래 | −10 m | +778 % / +478 % / +235 % / +130 % | 0.03 mm | 0.57–1.40 |
| 롬 | −150 m | +157 % / +86 % / +37 % / +19 % | 10.12 mm | 0.04–1.30 |
| 롬 | −10 m | +75 % / +38 % / +15 % / +6 % | 9.96 mm | 0.06–0.81 |
| 실트 롬 | −150 m | +106 % / +58 % / +25 % / +13 % | 19.41 mm | 0.00–1.23 |
| 실트 롬 | −10 m | +41 % / +20 % / +6 % / +2 % | 18.71 mm | 0.00–0.70 |
| 점토 롬 | −150 m | +121 % / +66 % / +28 % / +14 % | 13.77 mm | 0.03–1.17 |
| 점토 롬 | −10 m | +43 % / +20 % / +6 % / +2 % | 12.98 mm | 0.07–0.64 |

참 해석이 한계에 겨우 닿는 곳(젖은 시작, 약한 잠재 유속)에서는 비가 1보다 작고, 초과분이 1차보다 느리게 줄어드는
모래에서는 1보다 큽니다. 해석 뒤 한계 수두까지 마른 절점이 있는 대기 이름마다 추정, 그 한계(추정의 1.76배), 그리고
양에서 한계를 뺀 값에 대한 한계의 비를 구합니다. 10 %를 넘으면 `W-RICHARDS-EVAPORATION-RESOLUTION`을 내고 한계를
약 10 %로 낮출 요소 높이를 알려 주며, 아니면 `I-RICHARDS-EVAPORATION-RESOLUTION`이 크기를 알려 줍니다. 참 초과분이 더
작은 곳에서도 경고가 나올 수 있습니다(`h_crit` −10 m의 롬, 0.01 m 요소: +6 %, 한계 24 %). 양은 보정하지 않습니다.
`resolution_check`는 다듬은 해석에서 증발량을 비교합니다. 정상 해석은 이렇게 판정하지 않습니다.

이 규칙은 표면 절점이 한계 수두에 닿을 때만 시작합니다. 두꺼운 표면 요소에서는 해상된 표면이라면 한계에 이를 때에도
절점이 끝내 닿지 않는 일이 흔합니다(재점검: 0.2 m 요소에서 7.5 mm 대신 12.0 mm, 한계 절점 없음). 재점검 뒤, 코드 전에
등록: 절점이 증발 수요 `E`(표면 면적당)를 가진 유속 상태로 끝나는 단계마다 `Z = ∫_{h_crit}^{h} dh / (γ + E/K(h))`는
정상 상향 유속 `E`가 절점 수두 `h`를 `h_crit`까지 내리는 높이입니다(`γ`는 표면 법선 방향의 중력 성분; `log |h|`에서
64점 Gauss–Legendre, 128점과 7.6e-7 안). `Z`가 요소 높이 `d`의 절반보다 작으면 해상된 표면은 요소 안에서 한계에 이르므로
그 절점-단계의 증발 `l E Δt`는 위험량입니다. 경고는 위험량과 위의 한계를 합쳐 둘을 뺀 증발량과 견줍니다.

**수위**는 좌표 원점에서 `−gravity_direction` 방향으로 잰 자유 수면의 높이로, `m` 또는 `cm`의 상수 또는 (과도) 각
단계 끝에 읽는 표입니다. 이름의 절점 중 그 높이 이하인 것은 `h = z_w − z`에 고정되고 나머지는 침출 규칙을 따르므로,
하류 수위 위의 면은 침출면이고 저수지 위의 면은 `h < 0`인 동안 흐름이 없습니다. 몸체의 높이 범위(가장 낮은 절점과
가장 높은 절점의 높이, 양끝 포함) 밖의 수위는 그 값에서 `E-DOMAIN`이며 범위를 밝힙니다. 기본 물리량은 부호 있는
`elevation`이므로 수위는 좌표 원점이나 그 아래에 있어도 됩니다(사후, 검토: 첫 구현은 정의역이 `> 0`인 `height`를 써서 이를
거부했습니다). `y = 0`을 지표로 두면 깊이 1.2 m의 지하수면은 `"water_level_elevation": {"left": "-1.2 m"}`로 씁니다.
`water_level_height`는 써야 할 키를 알려 주며 거부합니다.
수위에는 `W-RICHARDS-HEAD-NOT-LEVEL`을 내지 않습니다.

**규칙.** 각 이름은 조건 하나를 받습니다(`atmospheric_boundary`나 `water_level_elevation`의 이름이 다른 키에도 있으면 두
번째 경로에서 `E-CONTRACT`). `gravity_direction [0, 0]`은 두 키와 함께 거부합니다. 정상 해석은 표를 거부하고
(`E-VALUE-FORM`), 대기·수위 이름을 수준으로 받습니다. 엔진의 모서리 규칙(침출·수위 절점과 함께 쓰는 대기 절점은
`ponding_pressure_head` 0이 필요; 한 절점의 두 대기 이름은 한계가 같아야 함)은 첫 단계 전에 물리 항목에서
`E-CONTRACT`입니다.

### 초기 상태와 해석

- 과도: `initial_pressure_head`(`m` 또는 `cm`) 또는 `initial_water_table`(정수압 지하수면 위의 점 `[x, y]`, 절점에서
  `h0 = g_hat · (x − p)`). 하나는 반드시 주고, 둘 다 주면 거부합니다. 저장 항, 수두 이름, 침출 이름 없이 모든 곳이
  포화된 시작은 메시 뒤에 거부합니다.
- `study.time`: 증가하는 시각 둘 이상, 최대 20,001개. 각 구간이 후진 오일러 한 단계입니다. 시각은(여기와 시간
  표에서) `time` 메뉴를 따르며 `day`(86400 s)도 받습니다. 기호 `d`는 "day로 쓰라"는 안내와 함께 거부됩니다.
- 정상: 초기 상태를 주면 엔진의 Newton 추정값이 됩니다. 주지 않으면 엔진이 고릅니다(자유 배수만 수위를 정하면 단위 경사
  상태: [엔진](../galerkin/richards.md#자유-배수의-기본-추정값)). 정상 문서에는 지정 수두, 침출면, 자유 배수, 대기, 수위 이름
  가운데 하나가 필요합니다(물리 항목에서 `E-CONTRACT`).
- **한계 가까운 정상 증발**(사후, 검토 6): 흙은 지하수면에서 한정된 유속만 끌어올릴 수 있고, 그보다 크면 흙이 그만큼
  대지 못할 수 있다는 문장과 함께 거부됩니다. 그 한계 가까이에서 윗면의 수두는 메시에 매우 민감합니다: 1 m 실트
  기둥에서 하루 1 mm를 내보내면 10칸에서 −3.17 m, 50칸에서 −4.79 m, 200칸에서 −5.10 m이고, 1D 상미분방정식은
  −5.126 m입니다(독립 검토는 자기 토양에서 −2.190, −2.507, −2.529 m를 쟀습니다).

### 해석기 선택 사항

문서가 줄 때만 엔진에 넘깁니다. 요약의 `engine_options`는 쓴 값을 모두 적습니다(문서의 값, 없으면 엔진 함수 자신의
기본값).

| 키 | 해석 | 엔진 기본값 |
|---|---|---|
| `nonlinear_solver`(`picard`, `newton`) | 과도 | `newton`(엔진의 수정 3부터) |
| `head_tolerance`(`m` 또는 `cm`), `residual_tolerance` | 둘 다 | `null`(1e-8 m), 1e-10 |
| `iteration_limit` | 둘 다 | 100 |
| `step_halvings` | 과도 | 8 |
| `seepage_passes` | 둘 다 | 20 |
| `continuation_steps` | 정상 | 4 |

물리 항목의 `accept`(`{코드: 이유}`)는 `W-RICHARDS-PONDING`, `W-RICHARDS-HEAD-NOT-LEVEL`,
`W-RICHARDS-RESOLUTION`, `W-RICHARDS-STEP-PEAK`, `W-RICHARDS-SIGN-CHANGE`, `W-RICHARDS-EVAPORATION-RESOLUTION`, `W-RICHARDS-FRONT-RESOLUTION`,
`W-RICHARDS-RUNOFF-NOT-JUDGED`, `W-RICHARDS-STEP-ERROR`를
인정합니다. 이 경고들은 해석 중에 나오며, 인정하지 않은 경고가 하나라도 있으면 `simcase run --strict`는 3으로 끝납니다.
결과는 그래도 씁니다.

`element_order`(P1만), `time_integration`(후진 오일러만), `mass`(집중 저장만), `fluid_source_density`(원천 항
없음)는 거부합니다(`E-CONTRACT`). `results.plots: true`도 거부합니다.

### 단계 점검

**`step_check: true`**(과도 해석만, 선택)는 해석의 시간 단계 오차를 추정합니다: 엔진의
[단계 점검](../galerkin/richards.md#단계-점검step_check). 문서를 해석 시각에서 한 번, 모든 구간을 반으로 나눠 한 번 더
풀고, **결과는 반분한 해석의 것입니다**: 요약, 필드, 그림에 중간 시각이 들어갑니다. `step_check` 없이 같은 문서를 풀면
적은 시각 그대로의 다른 답이 나옵니다. 해석 작업의 세 배쯤 걸립니다.

- 추정이 3 %를 넘으면 `physics.<n>.step_check`에 `W-RICHARDS-STEP-ERROR`를 냅니다(늦은 경고; `accept`로 인정하며,
  인정하지 않은 동안 `simcase run --strict`는 3으로 끝남). 경고는 양, 추정, 그리고 1.5 %쯤으로 낮출 단계 수를 말하고,
  점검은 그 단계를 다시 반으로 나눕니다. 또 추정이 상한이 아니라고 말합니다: 배수가 더해진 물을 상쇄하는 곳에서 더해진
  물의 깊이의 오차는 추정의 몇 배일 수 있습니다. "추정 오차"라고 말하며 "틀림"이라고 하지 않습니다: 개발 해석에서는 좋은
  해석의 16 %쯤(80개 중 13개)에서 울렸습니다.
- 양은 영역마다의 저장 수량, 이름마다의 누적 유입량, 더해진 물의 깊이입니다. 수두는 판정하지 않습니다.
- 추정이 3 %를 넘으면 무엇이든 경고합니다(경고 먼저). 추정이 3 % 이하인 양은 변화가 하한 아래이거나, 요청 단계가 4보다 적거나, 변화의 5 %보다 많은 몫이 요청 단계의 해석이 점검만큼 스스로 반분한 단계에 들면(거기서
  두 해석은 같은 단계를 품) 그 양은 판정하지 않습니다. `physics.<n>.step_check`의 `I-RICHARDS-STEP-NOT-JUDGED` 하나가 그런
  양의 이름, 가장 흔한 이유, 권고 하나(더 작은 고정 단계의 해석과 견주기)를 적으며, 경고가 있으면 그 곁에 냅니다. 단계를 일부 반분하는 해석에서는 이것이 경고하지 않는 양 대부분에 미칩니다.
- 점검이 전혀 비교할 수 없는 곳(요청한 단계의 해석이 거부됨, 요청 단계가 4보다 적고 경고가 없음, 모든 양이 판정되지 않음, 또는 그
  해석이 모든 단계를 점검만큼 스스로 반분함)에서는 같은 정보가 이유를 말합니다.
- 키가 없으면 과도 해석은 `physics.<n>`에 `I-RICHARDS-STEP-NOT-JUDGED`를 냅니다: 시간 단계 오차를 판정하지 않습니다.
- 정상 해석과 용질 블록에서는 거부합니다(`E-CONTRACT`); `true`나 `false`가 아닌 값도 거부합니다.

### 용질

과도 항목의 선택적 `solute` 블록은 [`galerkin.richards_solute`](../galerkin/richards_solute.md)로 흐름 위에서 녹은
비휘발성 용질을 수송합니다. 흐름의 요약과 필드는 그대로이며, 블록은 화학종마다 `solute` 요약 행을,
그리고 화학종마다 성분 하나를 지닌 `concentration` 필드를 더합니다. 예제 [`richards_column_salt.json`](../../../../../../examples/simcase/richards_column_salt.json)은
Celia 모래의 짠 기둥을 이틀 동안 깨끗한 비로 씻은 뒤, 지하수면 위에서 열흘 동안의 증발로 다시 짜게 만듭니다.

```json
"solute": {
  "species": {"salt": {"diffusion_coefficient": "2e-9 m^2/s", "longitudinal_dispersivity": "5 cm",
                       "transverse_dispersivity": "5 mm", "distribution_coefficient": "0 cm^3/g",
                       "liquid_first_order_rate_constant": "0 1/s", "sorbed_first_order_rate_constant": "0 1/s"}},
  "initial_concentration": {"salt": "2 mol/m^3"},
  "inflow_concentration": {"top": {"salt": "0 mol/m^3"}, "bottom": {"salt": "1 mol/m^3"}},
  "prescribed_concentration": {},
  "advection": "upwind"
}
```

- `species`는 이름을 키로 씁니다. `diffusion_coefficient`는 선택이며, 빼면 그 화학종은 분자 확산이 없고 요약이
  `"molecular_diffusion": "none (diffusion_coefficient not given)"`라고 말합니다. 0은 거부합니다. 0보다 큰
  `distribution_coefficient`는 물리 항목의 `bulk_mass_density`(kg/m³, 값 하나)가 필요합니다.
- `inflow_concentration`은 이름을 통해 들어오는 물의 농도이며 상수 또는 시간 표입니다. 지정 수두와 수위 이름, 비가
  있는 이름, 값이 표이거나 0보다 큰 유입 유속 이름마다 모든 화학종에 필요합니다(깨끗한 물은 0). 침출이나 배수 이름은
  거부합니다. 표는 정확한 적분과 함께 넘기며 각 단계는 정확한 평균을 씁니다(사후, 검토: 3점 규칙은 점 사이의 펄스를 놓쳤습니다). 한 단계에 들어오는 용질은 그
  평균과 단계의 물의 곱이므로, 한 단계 안의 농도 펄스와 비 펄스는 따로 평균됩니다. `W-RICHARDS-STEP-PEAK`는 단계
  평균이 용질 부하 `∫ c q dt`의 1 %보다 많이 가리는 농도 표를 밝힙니다(단계마다 `|∫ c q dt − Δt c̄ q̄|`의 합, `q`는
  그 이름의 물 표). 평균이 정확하므로 물 유입이 상수면 가려지는 것이 없습니다. 농도는 `>= 0`입니다(`E-DOMAIN`).
- 대기 이름에서 이 유형은 잠재 유속의 비 부분(투영한 `rainfall_rate`)을 따로 넘기므로 한 단계 안의 비와 증발도
  비의 염을 모두 남기며, 증발은 용질을 싣지 않습니다. `critical_pressure_head`보다 마른 절점에 내린 비는
  퇴적(`deposited_species_amount`)으로 두었다가 첫 물에 녹입니다.
- 어떤 이름으로든 나가는 물은 그 자리 농도로 나갑니다. 바깥 방향 `inward_volumetric_flux`는 양수이며
  `I-RICHARDS-SOLUTE-WITHDRAWAL`이 알려 줍니다.
- 진단: `I-RICHARDS-SOLUTE-SUBSTEPS`(어떤 단계가 Courant 한계 1에서 수송 부분 단계를 둘 이상 씀),
  `W-RICHARDS-SOLUTE-DISPERSION`(농도가 변하는 곳에서 흐름을 따라, 또는 농도가 흐름을 가로질러 변하는 곳에서 흐름을 가로질러 수치 분산과
  물리 분산의 비가 0.22를 넘음, 그 수와 방향과 더해지는 넓이와 함께; 그리고 화학종에서, 증발하는 표면 아래 상류 기법의
  종방향 비가 염이 쌓인 증발 표면 아래에서 0.1을 넘음, 그 염은 최대 약 50 `r` % 낮을 수 있음: [엔진](../galerkin/richards_solute.md#결과와-경고)),
  `W-RICHARDS-SOLUTE-RANGE`(화학종에서: 무엇도 올리거나 내릴 수 없는 곳에서 농도가 초기·유입·지정 값의 범위를 벗어남,
  가파른 전선의 중앙 이류처럼), `W-RICHARDS-SOLUTE-NEGATIVE`(농도가 가장 큰 값의 −1e-3 아래; 잘라내지 않음). 비를 가져오는
  이름만 `inflow_concentration`이 필요합니다.
- 거부: 정상 해석의 블록; 모르는 키, 화학종, 이름; `retardation_factor`, `dispersivity`, `tortuosity`, `decay_rate`,
  `porosity`는 써야 할 키를 알려 주며 거부; 한 화학종에 대해 두 농도 맵에 모두 있는 이름; `kg/m^3`의 물질량
  농도(`E-UNIT-DIMENSION`)나 리터 단위(`E-UNIT-UNKNOWN`: 등록부는 `mol/m^3`과 `mmol/cm^3`을 읽음). 수송의 Courant
  한계는 엔진의 기본값 1이며 문서 키가 아닙니다.

관문(`tests/simcase/test_richards2d_solute.py`, 기본, 한 스레드에서 1.4 s): SK1 예제와 손으로 쓴
`solve_richards_solute`(가장 큰 농도의 1e-12 이내), SK2 단위에 상관없이 같은 바이트, SK4 요약 행과 엔진 배열(SM1,
SM2는 1e-11 이내), SK5와 SK10 거부와 그 코드·경로, SK7 각 진단은 그 규칙이 성립할 때만, SK9 블록 없는 문서는
그대로, 그리고 농도 표의 단계 봉우리 규칙. 아직 다루지 않음: SK3(유입 표의 정확한 적분: 이 유형은 표의 보간 함수를
넘김), SK6(예제의 저장 점검), SK8(영역별 겉보기 밀도).

## 결과

`summary.json`(SI, 깊이 1 m당)에는 공통 머리, 필드 표, 메시와 영역, 그리고 다음이 있습니다.

| 키 | 내용 |
|---|---|
| `time`, `steps`, `substep_count`, `iteration_count`, `seepage_passes` | 시각과 구간별 횟수(반복 횟수는 보고만 하고 판정하지 않음) |
| `fluid_volume_per_depth` | 저장된 물 `sum_i m_i W_i(h_i)`, m² |
| `outward_volumetric_flow_rate_per_depth` | `{이름: 계열}` m²/s, 나가는 쪽이 양수; 유속·비 이름은 단계 평균 |
| `cumulative_inflow_per_depth` | `{이름: 계열}` m², 들어오는 쪽이 양수 |
| `fluid_balance_residual`, `fluid_balance_step_residual` | 각 단계의 `(ΔW − dt × 순유입)`을 해석에서 가장 큰 단계 척도로, 그리고 그 단계 자신의 척도로 나눈 값 |
| `maximum_pressure_head` | `{이름: 계열}` 유속·비 이름마다 가장 큰 절점 수두 |
| `seepage` | `{이름: {nodes, active_nodes, first_active_time}}` |
| `ponding`, `engine_warnings` | 아래의 경고와 그 수치 |
| `front_resolution`, `front_conductivity_ratio`, `front_resolution_judged`, `front_resolution_note` | 엔진의 두 전선 척도(보고만 하고 판단하지 않음); `front_resolution_judged`는 해상도 점검 뒤에만 `true`; 불포화 흙으로 물이 들면 알림이 있음 |
| `estimated_infiltration_error` | `{이름: 값}`, 주어진 수두가 있는 경계마다 마지막 시각의 침투량에 대한 상대 오차의 어림 |
| `resolution_check` | `resolution_check: true`일 때: `{applicable, coarse, refined, relative_change, evaporated_coarse, evaporated_refined, evaporated_relative_change, runoff, head_change, head_scale, compared, changes, not_judged, quantity, resolved, refined_nodes, refined_steps}`(비교한 양, 이름으로; `runoff`는 `{name: {coarse, refined, relative_change}}`, 사후, 검토 R1), 또는 `{applicable: false, reason}` |
| `step_check` | `step_check: true`일 때: `{steps_asked, steps_solved, note, estimates, largest_estimate, limit, advised_steps, not_judged, intervals_halved_as_far_by_the_run, same_step_shares}`([단계 점검](#단계-점검)); note는 결과가 반분한 해석의 것임을 말함 |
| `engine_options` | 쓴 선택 사항 |
| `atmospheric` | `atmospheric_boundary`가 있을 때: `{이름: {nodes, ponded_nodes, limited_nodes, potential_inward_volumetric_flow_rate_per_depth, runoff_volumetric_flow_rate_per_depth, unmet_evaporation_volumetric_flow_rate_per_depth, runoff_fluid_volume_per_depth}}`: 시각마다의 개수, 잠재 유입·유출·증발 부족분(m²/s)과 누적 유출(m²). 이름의 바깥 유량은 실제 유입(잠재 − 유출 + 부족분)의 음수 |
| `water_level` | `water_level_elevation`가 있을 때: `{이름: {held_nodes, seepage_nodes, seepage_volumetric_flow_rate_per_depth, active_nodes}}`, 이름의 유출 중 침출 부분 |
| `atmospheric_sign_change_note` | 표의 `R − E`가 단계 안에서 부호를 바꿈: 이름과 단계 |

정상 요약은 시간 축 없이 같은 키를 갖고 `balance_residual`이 있습니다. 물 수지의 네 행은 엔진의 배열 그대로입니다.
필드(`fields.npz`): `node_coordinates`, `triangles`, `triangle_regions`(영역), `time`, `pressure_head`,
`hydraulic_head`, `water_content`, `degree_of_saturation`(θ/θ_s, 유효 포화도가 아님), `darcy_velocity`(중심에서
`−K_e (∇h − g_hat)`), `seepage_active`, 그리고 `atmospheric_boundary`가 있으면 `atmospheric_state`(int8: 0 유속,
1 담수, −1 한계). 대기·수위 행은 엔진의 배열 그대로입니다. `hydraulic_head`(m)는 `h + z`입니다. 표고 `z = −g_hat · x`는
문서의 좌표 원점에서 `−gravity_direction` 방향으로 잽니다. 지하수면이나 지표면에서 재는 것이 아닙니다. 이 기준은
`water_level_elevation`이 재는 기준과 같으므로, 수위 아래에 고정된 이름에서 `hydraulic_head`는 그 수위와 같습니다.
`gravity_direction`이 `[0, 0]`이면 `pressure_head`와 같습니다. 결과 형식은 `flow.richards2d-result-v1`, 배치는 `flow.richards2d-p1-v1`과
`flow.richards2d-steady-p1-v1`입니다. 필드가 2 GiB를 넘을 해석은 풀기 전에 거부합니다.

## 진단

| 코드 | 때 | 경로 |
|---|---|---|
| `I-DEFAULT-BOUNDARY` | 어느 키도 이름 붙이지 않은 변이나 태그 | `physics.<n>.<변>` |
| `W-RICHARDS-PONDING` | 비나 유속 이름을 지나는 침투가 위를 향한 변의 수두를 `10 × head_tolerance` 위로 올림(엔진의 규칙; 유속이 0이거나 아래에서 넣거나 우물 벽으로 넣으면 나오지 않음) | `physics.<n>.rainfall_rate.<이름>` 또는 `….inward_volumetric_flux.<이름>` |
| `W-RICHARDS-RESOLUTION` | `resolution_check: true`일 때, 다듬은 해석에서 침투량이나 증발량, 대기 이름의 유출(사후, 검토 R1), 또는 (정상) 압력 수두가 5 %보다 많이 바뀜 | `physics.<n>.resolution_check` |
| `W-RICHARDS-STEP-ERROR` | `step_check: true`일 때, 어떤 양의 추정 시간 단계 오차가 3 %를 넘음: 양, 추정, 권하는 단계 수([단계 점검](#단계-점검)) | `physics.<n>.step_check` |
| `I-RICHARDS-STEP-NOT-JUDGED` | `step_check` 없는 과도 해석(시간 단계 오차를 판정하지 않음), 또는 점검이 있을 때: 판정되지 않은 양마다 이름과 이유, 또는 전혀 비교할 수 없는 이유 | `physics.<n>` 또는 `physics.<n>.step_check` |
| `W-RICHARDS-HEAD-NOT-LEVEL` | `g_hat` 방향 높이가 `10 × head_tolerance`보다 넓게 걸친 이름에 지정 수두: 높이에 걸친 값 하나는 웅덩이도 지하수면도 아님 | `physics.<n>.prescribed_pressure_head.<이름>` |
| `I-RICHARDS-SUBSTEPS` | 어떤 단계를 하위 단계로 나누어 풂 | `physics.<n>` |
| `W-RICHARDS-FRONT-RESOLUTION` | 주어진 수두가 있는 경계의 침투량이 5 % 넘게 틀린 것으로 어림됨(*젖음 전선을 메시가 담는가*) | `physics.<n>.prescribed_pressure_head.<name>` 또는 `….water_level_elevation.<name>` |
| `I-RICHARDS-FRONT-NOT-JUDGED` | 어림하지 않는 곳(지정 유속, 대기 경계, 정상 해석)에서 불포화 흙으로 물이 들거나 전선이 지나온 흙 때문에 어림을 믿기 어려운데 `resolution_check`를 주지 않음(사후, 검토 4) | `physics.<n>` |
| `W-RICHARDS-RUNOFF-NOT-JUDGED` | 사후(검토 R1): 대기 이름에서 유출이 생겼고 `resolution_check`를 주지 않음: `I-RICHARDS-ATMOSPHERIC-LIMIT`의 진술, 유출이 비에서 차지하는 몫, 성긴 표면 요소에서 측정한 오차와 할 일(더 작은 표면 요소, 또는 `resolution_check: true`) | `physics.<n>.atmospheric_boundary.<name>` |
| `I-RICHARDS-ATMOSPHERIC-LIMIT` | 대기 이름의 절점이 어느 단계(정상 상태)에서 담수 또는 한계였음: 개수와 누적 유출(정상: 유출 유량); 유출이 있고 `resolution_check`가 없으면 `W-RICHARDS-RUNOFF-NOT-JUDGED` | `physics.<n>.atmospheric_boundary.<name>` |
| `W-RICHARDS-STEP-PEAK` | 표가 단계 안에서 그 단계가 받는 값보다 크게 치솟음(사후, 검토; *단계가 보지 못하는 것*) | 그 표의 경로 |
| `W-RICHARDS-SIGN-CHANGE` | 대기 이름의 `R − E`가 표 시각이 안에 있는 단계에서 부호를 바꿈(사후, 검토) | `physics.<n>.atmospheric_boundary.<name>` |
| `W-RICHARDS-EVAPORATION-RESOLUTION` | 이름이 한계 수두까지 말랐고 측정한 규칙으로 증발량이 10 %보다 더 크다고 추정됨(사후, 검토; *증발 한계와 메시*) | `physics.<n>.atmospheric_boundary.<name>` |
| `I-RICHARDS-EVAPORATION-RESOLUTION` | 같은 경우로 추정이 10 % 이하: 그 크기 | `physics.<n>.atmospheric_boundary.<name>` |
| `I-RICHARDS-LEVEL-START` | 첫 시각의 수위가 그 절점을 초기와 `10 × head_tolerance`보다 더 다른 수두에 고정함(사후, 검토) | `physics.<n>.water_level_elevation.<name>` |
| `I-RICHARDS-RAIN-SIDEWAYS` | 비 이름의 일부 변이 중력 방향을 따라 놓여(`|g_hat · n| ≤ 1e-12`) 비를 받지 않음(사후, 검토 4) | `physics.<n>.rainfall_rate.<name>` |

`W-RICHARDS-PONDING`은 담수를 모형화하는 대기 이름에 내지 않고, `W-RICHARDS-HEAD-NOT-LEVEL`은 수위에 내지 않습니다.

**젖음 전선을 메시가 담는가.** 주어진 수두나 수위로 물이 들어가는 과도 해석은 침투량이 얼마나 틀렸는지를 다시 풀지 않고 어림합니다(요약의
`estimated_infiltration_error`). 5 %를 넘으면 그 경계에서 **`W-RICHARDS-FRONT-RESOLUTION`**을 냅니다. 오차, 젖은 흙의 깊이가 요소 몇 개인지, 오차를 3 %쯤으로 줄일 요소 높이와
걸음 수를 적습니다. 경고가 맞는지 보려면 `resolution_check: true`를 주세요. 한 검토에서 헛경고 11개 중 10개가 그것으로 풀렸습니다. 물 수지는 이 오차를 드러내지 않습니다. 43 % 크게 나온 해석에서도 4e-15로 닫힙니다.

- 전선의 요소는 물을 자기 높이 `dz`의 일부 `c`만큼 앞질러 보냅니다. 그래서 침투량이 `c dz/d`만큼, 대개 크게 틀립니다. `d`는 젖은 흙의 깊이로, 늘어난 물이 경계에서
  떨어진 평균 거리의 두 배입니다.
- `c`는 0.2 이상이고, `dz/L`, `K₀/K_wet`, `|h₀|/dz`의 로그에 대한 다항식을 더 촘촘한 풀이 1,054개에 맞춘 값입니다. `L` = ∫K dh/(K_wet − K₀)는 처음 수두 `h₀`와 경계 수두 사이의
  모세관 길이입니다.
- 경계가 곧은 변 중간에서 끝나면 그 끝의 유속이 특이합니다. 끝마다 경계 길이에 대한 `dz`의 0.2배를 더합니다. 걸음이 적으면 0.12를 걸음 수로 나눈 값으로 보고, 요소의 몫보다 크면 그것을 씁니다.
- **걸음 안에서 수두가 바뀌면** 더 더합니다. 걸음은 끝의 수두를 쓰므로 오르는 수두는 물을 너무 일찍 들입니다. 세 걸음 동안 −22 m에서 0으로 오른 해석은 물을 45~56 % 더 들였습니다.
  몫은 √D − 1입니다. D는 걸음 끝의 F에 걸음 길이를 곱해 더한 값을 F의 시간 적분으로 나눈 것이고, F = ∫K dh는 `h₀`에서 그 수두까지입니다. 메시지가 그곳의 걸음을 몇 배 짧게 할지 적습니다.
- 수두가 내려 물이 다시 나갔으면, 남은 물에 대한 나간 물의 비율에 0.3을 곱해 더합니다.
- **전선이 지나온 흙**에는 그 흙의 요소가 낸 오차가 남습니다. 요소 하나나 둘로 된 겉층은 전선이 건너는 동안 물을 너무 많이 들이고, 그 물은 끝까지 침투량에 남습니다.
  지나온 흙마다 `d` 대신 그 층의 두께로 위와 같이 어림하고, 그 층의 몫을 곱합니다. 몫은 흐름 저항(두께 ÷ 그 층의 들머리가 겪은 가장 높은 수두에서의 K)의 비율과 전선까지 잃은 전수두의 비율 중 큰 것입니다. 이것과 전선의 몫, 걸음의 몫 중 가장 큰 것을 씁니다.
  이 몫 때문에만 어림이 5 %를 밑돌면 알 수 없다고 `I-RICHARDS-FRONT-NOT-JUDGED`로 말합니다.
- 수위는 해석 시각에 한 번이라도 물에 잠긴 변만 세고, 물이 끝나는 자리는 경계의 끝으로 보지 않습니다.
- 어림은 마지막 시각의 것입니다. 전선이 얕던 앞선 시각에는 더 많이 틀렸습니다.
- **지정 유속이나 비**는 침투량을 정합니다. 성긴 메시는 물의 자리를 옮깁니다. 요소가 젖은 깊이의 0.04~0.6배인 기둥 160개에서 그 깊이는 5 % 이내로
  맞았지만, 압력 수두가 절반이 되는 깊이는 56 %까지 틀렸습니다. 전선은 함수율로 읽거나, 전선을 가로질러 한 번 다듬은 메시와 견주세요. `I-RICHARDS-FRONT-NOT-JUDGED`가 물리 항목에서 이를 말합니다.
- 대기 경계와 정상 해석은 어림하지 않으며, 예전 문장의 정보를 그대로 냅니다. 한 번 다듬은 메시와 절반 걸음으로 견주거나 `resolution_check`를 주세요. 그 점검이 침투량을
  비교하면 어림을 대신합니다.

새 문서 368개로 판정했습니다(2026-12-24). 무작위 흙의 기둥 200개, 두 층 56개, 마른 땅 위의 물 띠 112개이고, 기준은 3~5배 촘촘한 메시와 3~4배 많은 걸음의 외삽입니다.

| 먼저 등록한 기준 | 결과 |
|---|---|
| 10 % 넘게 틀린 문서가 지나가지 않음 | 68개 중 0: 충족 |
| 5~10 % 틀린 문서는 5 % 이하만 지나감 | **등록·미충족**: 66개 중 5 |
| 2 % 이내의 문서는 10 % 이하만 경고 | **등록·미충족**: 155개 중 42 |
| 5 % 넘게 틀린 문서의 80 %에서 어림이 2배 안, 95 %에서 3배 안 | 앞의 것은 **등록·미충족**: 77 %. 뒤의 것은 96 %로 충족 |
| 적어 준 높이와 걸음이 문서의 90 %에서 5 % 이내 | 198개 중 193: 충족 |

세 번째 꼴입니다. 문서 293개로 한 첫 판정에서는 10 % 넘게 틀린 65개 중 3개가 지나갔습니다. 그 뒤 경계의 끝, 걸음 수, 지하수면 위의 `h₀`를 읽는 법을 고쳤습니다(post hoc).

**검토**에서 수두가 바뀌는 문서와 수위 문서가 말없이 41 %까지 틀린 것이 나와, 위 목록의 걸음 안의 수두, 다시 나간 물, 수위의 세 항목을 더하고(post hoc) 새 문서로 판정했습니다. 기준은 먼저
등록했습니다. 윗면의 일정한 수두는 어림이 그대로입니다.

| 기준 | 수두가 도중에 오르거나 뛰거나 내리는 기둥 198개 | 옆면에 수위가 있는 126개 |
|---|---|---|
| 10 % 넘게 틀림: 경고 없이 지나감 | 99개 중 0: 충족 | 51개 중 0: 충족 |
| 5~10 % 틀림: 지나감 5 % 이하 | **등록·미충족**: 51개 중 3 | 32개 중 1: 충족 |
| 2 % 이내: 경고 10 % 이하 | **등록·미충족**: 23개 중 15 | **등록·미충족**: 20개 중 13 |
| 5 % 넘게 틀린 것의 80 %에서 2배 안, 95 %에서 3배 안 | 90 %와 98 %: 충족 | 86 %와 98 %: 충족 |
| 적어 준 높이와 걸음이 90 %에서 5 % 이내 | 136개 중 134: 충족 | 85개 중 84: 충족 |

- 기둥 둘은 들어간 물이 거의 다 다시 나가 어림이 없습니다. 이들은 `I-RICHARDS-FRONT-NOT-JUDGED`를 냅니다.
- 검토의 표본(일정한 수두, 더 촘촘한 기준 메시)에서는 10 % 넘게 틀린 179개 중 3개가 지나갔고 그중 둘은 수위였습니다. **5~10 % 틀린 것은 46개 중 14개**가 지나갔고, 2 % 이내의 142개 중 11개에
  경고가 났습니다.

**두 번째 검토**에서 요소 하나나 둘로 된 얇은 겉층이 말없이 물을 14~27 %, 두 층 문서 하나는 218 % 더 들인 것이 나왔습니다. 지나온 흙의 항목을 더했고(post hoc), 첫 판정에서 문서 하나(43 % 틀림)를 놓쳐 한 번 고친 뒤 새 문서로 다시 판정했습니다.
기준은 먼저 등록했습니다. 다른 흙 위에 놓인 3~25 cm 겉층(요소 약 1~8개, 4분의 1은 수두가 오름)과, 경계가 아무 깊이에나 있는 두 층입니다. 겉층의 기준 풀이는 10배 촘촘한 메시와 5배 많은 걸음의 외삽입니다.

| 기준 | 겉층 146개 | 두 층 99개 | 세 번째 검토의 겉층 141개 |
|---|---|---|---|
| 10 % 넘게 틀림: 경고 없이 지나감 | **등록·미충족**: 41개 중 2 | 4개 중 0: 충족 | **등록·미충족**: 36개 중 3 |
| 5~10 % 틀림: 지나감 5 % 이하 | 25개 중 1: 충족 | **등록·미충족**: 16개 중 1 | **등록·미충족**: 23개 중 4 |
| 2 % 이내: 경고 10 % 이하 | **등록·미충족**: 54개 중 20 | **등록·미충족**: 64개 중 12 | **등록·미충족**: 43개 중 7 |
| 5 % 넘게 틀린 것의 80 %에서 2배 안, 95 %에서 3배 안 | **등록·미충족**: 74 %와 89 % | 80 %: 충족. 뒤의 것은 **등록·미충족**: 90 % | 판정 안 함 |
| 적어 준 높이와 걸음이 90 %에서 5 % 이내 | 95개 중 93: 충족 | 41개 중 40: 충족 | 판정 안 함 |

- **그래서 이 경고는 겉층에서 완전하지 않습니다.** 지나간 넷(13, 14, 6.4, 6.5 % 틀림)은 모두 층의 몫에 기댄 어림이라, 판단하지 않는다는 문장을 판정 뒤에 더했습니다(post hoc). 같은 문서에서 넷 모두에 나오고, 2 % 이내의 118개 중 26개와 2~5 %인 9개에도 나옵니다. 세 번째 검토의 겉층에서 지나간 일곱에도 모두 나왔습니다.
- **겉층 아래쪽이 마르면 그 층의 몫을 작게 봅니다.** 겉층 위쪽이 가장 젖었을 때의 전도도를 쓰는데, 아래쪽 전도도는 그 10~18 %일 수 있습니다. 10 % 넘게 틀렸는데 정보만 나온 셋(36, 24, 14 %)의 어림은 4.9, 3.8, 2.9 %였습니다.
- 흙이 하나인 문서의 어림은 그대로입니다. van Genuchten 지수가 1.18보다 작은 흙은 겉층 표본에서 뺐습니다. 다듬은 해석이 자주 수렴하지 않았습니다.

엔진의
[앞선 두 척도](../galerkin/richards.md#수정-3두-번째-독립-검토-뒤)가 실패한 것은 전선의 깊이가 들어 있지 않았기 때문입니다.

**`resolution_check: true`**(선택, 엔진의 수정 4)는 메시를 한 번 다듬고 시간 단계를 반으로 줄여 문서를 한 번 더 풉니다.
- 다듬기는 직사각형에서 `subdivision_count`를 두 배로, 영역 문서에서 `element_size`를 반으로 합니다.
- 각 구간의 중점을 해석 시각에 넣습니다.

점검은 침투량을 비교합니다: 물을 받아들이는 지정 수두 이름들의 마지막 시각 누적 유입(정상: 그들의 유입률)입니다.
`resolution_check: {coarse, refined, relative_change}`를 보고합니다.
- 유속이나 비는 유입을 지정하므로 비교하지 않습니다. 유입이 모두 지정된 과도 해석은 판정하지 않으며("not judged: the
  infiltrated amount is fixed by the given flux ...") 한 번만 풉니다. 이 점검은 지정 유속 아래의 전선을 보지 못합니다. 그곳의
  오차는 얼마나 들어오는가가 아니라 물이 어디로 가는가에 있습니다. 두 메시 사이 함수량의 이동을 측정했지만 가르지
  못하므로(10칸에서 변화 2.9 %와 1.9 %, 오차 54 %와 31 %) 그곳에서는 아무것도 비교하지 않습니다. 그 이유는 대신 할
  일을 밝힙니다: 한 번씩 다듬은 세 메시에서 전선의 깊이를 비교하거나, 비를 `atmospheric_boundary`에 두면 그 유출과 숨은
  비(`W-RICHARDS-STEP-PEAK`)를 판단합니다.
- 지정 수두 이름이 하나이고 자유 배수나 침출면이 없는 정상 해석은 침투량을 비교하지 않습니다(사후, 검토 6): 그 이름의
  유입은 어떤 메시에서도 주어진 유속과 같습니다. 이 규칙 전에는 한계 가까운 정상 증발이 3.5e-14의 변화를 보고했는데
  윗면 수두는 38 % 틀렸습니다(위의 *한계 가까운 정상 증발*).
- **정상 해석은 압력 수두도 봅니다**(코드 전에 등록):
  해석 절점에서 수두의 가장 큰 변화(다듬은 장을 그곳에 보간; 두 배로 나눈 직사각형에서는 다듬은 절점)를 그곳에서 다듬은
  수두의 범위로 나눈 값이며, 범위는 가장 큰 `|h|`의 1e-3 이상입니다(요소가 정확히 담는 균일 흐름은 그러면 판정하지 않음).
  판정은 [두 메시 비교](comparing_two_meshes.md)의 공용 판정입니다. 1e-9보다 적게 바뀌는 양은 판정하지 않고, 가장 많이
  바뀌는 양이 같은 5 %에 대해 정합니다. 개발 경우(지하수면 위 실트와 롬, 층상 기둥 둘, 단위 경사 배수, 영역 메시)에서
  수두 오차는 그 변화의 1.3–3.8배였고, 5 %는 10 % 넘게 틀린 메시를 모두 경고하며 5 % 안의 메시는 경고하지 않습니다.
  실행 전에 판정을 적은 따로 둔 경우 여섯에서 성립합니다. 두 흙을 지나는 증발(오차 0.7 %), 두 수위 사이의 댐(0.4 %),
  롬 위 모래(5.0 %), 점토 렌즈(0.5 %)는 조용하고, 정수압 기둥은 판정하지 않으며, 2 m에서 증발하는 점토 롬은 변화 100 %로
  경고됩니다(여덟 배 고운 기준에 정상 상태가 없어 오차는 모름). 38 % 틀린 정상 증발은 이제 경고됩니다. 과도 해석은 수두를
  보지 않습니다. 움직이는 전선은 `h`에서 거의 계단이라, 그 수두는 해상 여부와 관계없이 모든 메시에서 범위의 약 0.6만큼
  바뀝니다(−3 m에서 5–80칸의 롬).
- 다듬은 메시가 더 촘촘하지 않으면(기하가 메시를 정할 때 절점이 1.5배보다 적으면) 그 키에서 `E-DOMAIN`으로
  거부합니다.
- 사후(검토): 해가 유입을 정하는 이름은 지정 수두, 수위, 대기 이름입니다(담수되는 면은 흙이 받는 만큼 받음: 검토의
  경우 0.1 m 요소에서 120.8 mm, 참 117.3 mm였는데 `not applicable`로 보고했음). 점검은 한계 수두에 고정된 대기 이름의
  증발량(각 단계 유출의 합)도 비교합니다. `relative_change`는 침투량을 비교했으면 그 변화, `evaporated_relative_change`는
  다른 하나이며, 경고는 더 큰 것을 씁니다. 점검이 침투량을 비교하지 않았으면 `I-RICHARDS-FRONT-NOT-JUDGED`를 냅니다.
- 사후(검토 R1): 점검은 유출이 생긴 각 대기 이름의 누적 유출(정상: 유출 유량)도, 다듬은 유출과 그 이름의 비의 5 % 중
  큰 것에 대해 비교합니다(`runoff: {name: {coarse, refined, relative_change}}`). 경고는 5 %를 넘은 양을 모두 밝히고, 유출이면
  더 작은 표면 요소를 권합니다. `resolution_check`가 없으면 유출이 생긴 대기 이름은 `I-RICHARDS-ATMOSPHERIC-LIMIT` 대신
  `W-RICHARDS-RUNOFF-NOT-JUDGED`를 냅니다(늦은 경고; 예제는 이유와 함께 인정함). 표면에서 성긴 메시의 유출은 너무 작고,
  침투량도 물 수지도 이를 보이지 않습니다: 0.05 m의 사양토에서 침투량은 4.5 % 바뀌었지만(조용함) 유출은 31 % 작았습니다.
  −3 m에서 시작해 자유 배수인 1 m 흙기둥, 1분 단계에서 측정했습니다(기준은 검토자의 1차원 유한 체적이며 150칸과 600칸이
  0.1 % 안에서 맞음):

  | 표면 요소 | 식양토, 15 mm/h로 2 h (19.80 mm) | 사양토, 90 mm/h로 0.5 h (11.27 mm) | 양토, 40 mm/h로 1 h (18.61 mm) |
  |---|---|---|---|
  | 0.1 m | 9.69 mm (−51 %), 변화 32.5 % | 4.47 mm (−60 %), 42.8 % | 6.26 mm (−66 %), 47.5 % |
  | 0.05 m | 14.35 mm (−28 %), 16.5 % | 7.81 mm (−31 %), 18.3 % | 11.92 mm (−36 %), 23.0 % |
  | 0.025 m | 17.19 mm (−13 %), 8.0 % | 9.56 mm (−15 %), 9.1 % | 15.48 mm (−17 %), 10.6 % |
  | 0.0125 m | 18.68 mm (−5.6 %), 3.5 % | 10.52 mm (−6.7 %), 4.2 % | 17.31 mm (−7.0 %), 4.5 % |
  | 0.00625 m | 19.36 mm (−2.2 %), 1.4 % | 10.98 mm (−2.6 %), 1.8 % | 18.12 mm (−2.6 %), 1.8 % |

  변화는 단계를 그대로 두고 한 번 다듬었을 때의 유출 변화입니다. 오차는 그 1.6–1.8배였으므로, 5 % 바로 아래의 변화
  (0.0125 m)에서도 유출은 6–7 % 작습니다.
- 이 두 규칙은 첫 실행 뒤에 생겼습니다(사후). 그 전에는 좁은 층상 기둥이 자기 자신과 비교했고, 유속 아래의 젖음
  구근은 지정된 유입을 비교했습니다. 변화가 5 %를 넘으면
`physics.<n>.resolution_check`에서 `W-RICHARDS-RESOLUTION`을 냅니다(늦은 경고; `accept`가 인정함). 그러면 요약
본문은 변화와 함께 "the change stayed below 5 %" 또는 "the change exceeds 5 %"라고 말하고, 둘 다 "the run on this mesh
may be off by about 2 to 3 times this change"를 덧붙입니다(요약의 `resolution_check.meaning`). 점검은 전선이
해상되었다고 말하지 않습니다.
- 5 %는 맞춘 값이 아니라 정한 값입니다. 사후(검토 5): 롬 기둥에서 변화는 실제 오차의 0.38–0.51배에 그쳤습니다(−3 m의
  롬: 변화 3.8 %에서 오차 +10 %와 +8.5 %, 한계 아래라 조용함). 그래서 5 % 아래의 변화도 10 % 오차일 수 있습니다.
- 이전 경고가 +78, +37, +44, +19 %에서 조용했던 −5 m에서 시작한 검토의 실트 기둥에서 잰 변화는 셀/단계 10/4,
  20/4, 20/20, 40/20에서 26, 16, 19, 11 %이므로 넷 모두 경고됩니다.
- 보류한 기둥(480단계, 12 h)에서 −1 m에서 시작한 실트는 5–20 셀에서 경고되고(오차 +57에서 +14 %) 40–160 셀에서
  조용합니다(+7.0에서 +1.2 %).
- −3 m에서 시작한 롬은 5와 10 셀에서 경고되고(+34, +19 %) 20 셀부터 조용합니다. 20 셀에서 오차는 +11.3 %인데
  변화는 4.5 %입니다: **등록했으나 충족하지 못함**. 그곳에서 롬은 0.7 가까운 차수로 수렴하므로 변화는 오차의 약
  0.4일 뿐입니다.
- 층상 기둥(실트 위의 롬)은 미터당 10과 20 셀에서 범위 안에 있습니다.
- 불포화 흙으로의 침투가 없는 해석은 `not applicable`을 보고하고 한 번만 풉니다.
- 두 번째 풀이는 요소가 약 4배, 단계가 두 배이므로 해석 비용의 약 8배가 듭니다.

고임 경고는 유속이 그대로 강제로 들어가므로 그곳의 수두가 물리적이지 않다는 것(고인 깊이가 아님), 그리고 들어가지
못했을 물은 추정하지 않는다는 것을 분명히 말합니다. 그 물을 알려면 그 면에 수두 조건을 두고 한 번 더 풀어야 합니다.

수렴하지 않은 풀이(`RichardsConvergenceError`)는 물리 항목에서 엔진의 말과 함께 `E-DOMAIN`입니다(Picard이면
`nonlinear_solver "newton"`이 수렴할 수 있다는 말이 붙음). 엔진의 다른 거부는 그곳에서 `E-CONTRACT`입니다.
밖으로 나가는 유속이 그 변을 −150 m 아래로 끌어내리면(토양이 공급할 수 없는 증발) 그 유속 이름에서 `E-DOMAIN`이며, 메시지가
표면을 대신 `critical_pressure_head`에 고정하는 `atmospheric_boundary`를 권합니다. 실패한 해석은 아무것도 쓰지 않습니다.

## 검증

`tests/simcase/test_richards2d.py`(기본, 한 스레드로 17 s; 8 s를 넘는 시험 없음). 기준은 코드보다 먼저 등록했습니다.
아래 기준은 모두 충족했고 한계는 바꾸지 않았습니다. 첫 실행 뒤 시험 설정 하나를 바꿨습니다(아래 K9c). 반복 횟수는
보고만 하고 단언하지 않습니다.

| 기준 | 검사 | 한계 | 측정값 |
|---|---|---|---|
| K1a | 예제를 같은 메시에서 손으로 적은 `solve_richards`와 비교 | 바이트 동일, 아니면 최대 크기의 1e-12 | 바이트 동일(모든 배열) |
| K1b | 모든 키가 있는 영역 문서를 시험 자신의 영역 메시에서 엔진과 비교 | K1a와 같음 | 바이트 동일 |
| K1c | 정상 FD 띠를 `solve_steady_richards`와 비교 | K1a와 같음 | 바이트 동일 |
| K2a | 평평한 윗면의 비 R을 `inward_volumetric_flux` R과 비교 | 바이트 동일 | 바이트 동일 |
| K2b | 경사진 윗면(모서리를 자른 빈 공간)의 비: 각 이름이 R × 수평 길이를 받음 | 상대 1e-12 | `top`과 `outer`에서 2.2e-16, 정상과 한 단계 모두 |
| K2c | mm/h의 비를 m/s로 적은 같은 비와 비교 | 바이트 동일 | 바이트 동일 |
| K3a | 정상 FD, nz = 10과 40: `h = ln 0.5`; 유출 = 유입 | 1e-10 m; 1e-12 | 4.7e-15, 2.8e-14 m; 5.1e-15, 2.2e-14 |
| K3b | 과도 FDT, nz = 40 | 1e-6 m; 유출/유입 − 1 ≤ 1e-6 | 2.4e-14 m; 1.7e-14 |
| K4a, K4b | element_size 0.025 m 영역 경로의 LAY와 LAY-W | 1e-4 m; 상대 1e-4(구조 격자 띠에서만 측정한 한계; 어긋나면 수치와 함께 기록하고 단언하지 않음) | 3.7e-5 m(0.05 m에서 8.7e-5 m; 차수 1.26, 보고만); 1.8e-5 |
| K5a | 요약의 물 수지를 다시 읽어 엔진과 비교 | 같은 배정밀도 값 | 같은 배정밀도 값과 정수 |
| K5b | 요약만으로 본 단계 항등식 | 1e-12 | 0(같은 배정밀도 값) |
| K5c | 모든 과도 문서(10개 해석)의 M1과 M2 | 1e-9 | M1 ≤ 6.8e-12(예제), M2 ≤ 1.8e-12 |
| K5d | 예제 누적 유입의 부호 | 모든 시각 | 성립 |
| K6 | cm, s, m/s로 적은 예제 | 바이트와 요약 값 동일 | 동일 |
| K7 | R1–R50의 모든 거부의 코드와 경로 | — | 모두, 풀이 전에는 엔진을 부르지 않음; `RichardsConvergenceError`는 `E-DOMAIN`, 그 밖의 엔진 `ValueError`는 `E-CONTRACT` |
| K8 | 예제의 저장된 점검(`tests/simcase/richards2d_example_values.json`, `tests/simcase/richards2d_example_values.py --write`로 한 번 씀) | 그 규칙 | 성립; `OPENBLAS_CORETYPE` Haswell과 SkylakeX에서도 |
| K8e | 예제의 누적 비: 120분에 0.04 m², 125분부터 49/1200 m² | 상대 1e-12 | 3.3e-16; 3.3e-16 |
| K9a | 예제의 `I-DEFAULT-BOUNDARY` | 정확히 left와 bottom | 정확히 left와 bottom |
| K9b | 닫힌 기둥에 2 Ks의 비로 `W-RICHARDS-PONDING`; 예제와 바닥으로 위로 넣는 유속에서는 없음 | 그 경로에서 나옴; 없음 | 8단계에서 나오고(가장 큰 수두 0.455 m) 유속이 여전히 강제되므로 그곳의 수두는 물리적이지 않으며 아무것도 추정하지 않는다고 밝힘; 두 경우 모두 없음 |
| K9c | `I-RICHARDS-SUBSTEPS`는 그 규칙이 성립할 때만, 요약 본문의 전선 알림은 불포화 흙으로 물이 들 때만, 모든 과도 문서와 VG2D-D에서 | 있음 ⇔ 규칙 | 성립: 성긴 건조 기둥과 예제에 전선 알림이 있음; `W-RICHARDS-FRONT` 없음; VG2D-D(삼각형 3651개)는 첫 단계를 하위 단계 4개로 나누고 하위 단계 알림을 담음 |
| FN, RS(사후, 검토 4) | 예제에 `I-RICHARDS-FRONT-NOT-JUDGED`가 있고 정지한 기둥에는 없으며, 그 기둥의 `fluid_balance_residual`은 1e-6 이하(엔진의 척도 하한 전에는 −1.0); `left`의 비에 `I-RICHARDS-RAIN-SIDEWAYS` | 있음 ⇔ 규칙; 그 이름에서 | 성립 |
| RC12, CV1(사후, 검토 6) | `resolution_check`를 준 정상 증발; 바닥에 지하수면이 있는 둥근 렌즈와 둥근 빈 곳, 정상은 `h = 0`에서, 과도는 `h = −y`에서 시작 | 침투량은 비교하지 않음(두 메시 수두 전: not applicable, 경고 없음; 이제 수두로 경고, 변화 18 %); `max |h + y|` ≤ 1e-8 m, 빈 곳에 절점 없음 | 성립; 1.0e-15와 1.1e-16 m |
| G | 예제와 K1b를 같은 프로세스에서 두 번, 새 프로세스에서 한 번 | 동일 | 동일 |

예제는 300 s 단계 72개를 나눈 단계 없이 풉니다. `right`의 침출 절점 5개가 처음에 활성이고, 다음에 2개, 25분부터
1개입니다. 가장 큰 `|fluid_balance_residual|`은 6.8e-12입니다. **K9c, 사후:** 전선 사례는 처음에 1시간 단계 24개였는데,
이는 엔진의 WF 기준이 자기 첫 실행 뒤 버린 설정입니다(기둥이 첫 한 시간 안에 차서 전선이 남지 않음: `front_resolution`
0.0을 측정했고 알림이 나오지 않음). 이제 엔진의 WF 사례(60 s 단계 15개)이며 0.572를 측정합니다. 엔진의 수정 3부터 전선 경고는 내지 않고(`W-RICHARDS-FRONT`는
거둠) 요약에 전선 알림을 담습니다. 그 수정의 기준 가운데 문서를 거치는 것은 다음과 같습니다.
- ST: 고임 기둥에서 `--strict`는 3으로 끝나고, `accept`가 있으면 0으로 끝나며 그 이유가 함께 실립니다.
- `W-RICHARDS-HEAD-NOT-LEVEL`: 높이에 걸친 변(1 m, 그리고 중력이 −x 방향일 때 0.5 m)에서 나오고, 수평인 변과 중력이
  없을 때는 조용합니다.
- EV: 실트 기둥 밖으로 하루 5 mm는 그 유속 이름에서 `E-DOMAIN`입니다.

VG2D-D는 이제 Picard를 명시합니다. 등록할 때 엔진의 기본값이 Picard였기 때문입니다.

### 결함 주입(K10)

각 결함을 이 유형의 작업용 사본에 넣고 그것을 겨냥한 기준을 실행했습니다.

| Id | 결함 | 실패해야 할 기준 | 결과 |
|---|---|---|---|
| F1 | 비의 인자를 `−(g_hat · n)` 대신 `+(g_hat · n)` | K2a, K1a, K8e | 셋 모두 잡음: K1a의 수두가 최대 크기의 0.38만큼 다름(한계 1e-12); 비가 들어오지 않음(K8e: 0.04 m² 대신 0); K2a의 바이트가 다름 |
| F2 | 시간표를 인수 하나인 `table(t)`로 | K1a | 잡음: K1a가 인수 하나인 유속 콜백에 대한 엔진의 거부(`E-CONTRACT`)로 멈춤; K1b의 수두 표는 엔진이 넘기는 점에서 실패 |
| F3 | 두 재료의 토양을 맞바꿈 | K1b, K4a | 잡음: K1b의 수두가 0.34 m 다름; K4a 0.315 m(한계의 3.1e3배), K4b 3.8e-3(38배)으로 한계를 넘음 |
| F4 | 호출의 `gravity_direction` 반전 | K3a, K4a | 잡음: K3a가 거부됨(자유 배수 바닥이 반전된 중력을 거슬러 향함); K4a 3.58 m, K4b 0.61 |
| F5 | `cumulative_inflow_per_depth` 부호 반전 | K5a, K5d | 둘 다 잡음 |
| F6 | `fluid_volume_per_depth`를 `water_content` 장에서 다시 계산 | K5a, K4b | K5a: 잡음(마지막 비트에서 바이트가 다름); **K4b: 잡지 못함**, 결함 없을 때와 같은 1.8e-5. 경계면 절점의 `water_content`는 그 토양들의 넓이 가중 평균이므로, 비저류를 주지 않으면 장의 집중 합이 엔진의 저장된 물과 반올림 범위에서 같음 |
| F7 | 호출에서 `seepage_face` 이름을 뺌 | K1a, K8 | 잡음: K1a의 수두가 0.55 m 다름; K8에 `right` 항목이 없음 |
| F8 | `initial_water_table`을 `g_hat · (p − x)`로 | K1a, K8 | 잡음: K1a 1.2 m; K8은 모든 계열과 활성 절점 수가 다름 |
| F9 | `I-DEFAULT-BOUNDARY`를 내지 않음 | K9a | 잡음 |
| F10 | 투영 없는 비 | K2b | 잡음: `outer`가 0.414(sqrt 2 − 1)만큼 더 받음, 정상과 한 단계 모두 |

### 대기 경계와 수위(AK1–AK9)

`tests/simcase/test_richards2d_atmospheric.py`(기본, 한 스레드에서 7.6 s). 관문은 엔진의 대기 경계 등록(8.8)과 그
수정 1의 것입니다. 사후(검토): 수정 1은 두 유량을 투영 없는 경계 단위 길이당 값으로 정했지만(16.8 (2)), 검토가
비에 대해 이를 거두었습니다. 그러면 키 하나가 두 뜻을 갖기 때문입니다(45° 비탈에서 조용한 30 %). 그래서 비는 어디서나
수평 면적당이고 투영하며, AK2, AK4, F-A10이 다시 바뀌고 AK11이 더해졌습니다. 반복 횟수는 보고만 하고 판정하지 않습니다.

| 관문 | 확인 | 기준 | 측정 |
|---|---|---|---|
| AK1 | 예제 `richards_dam_rain`과 같은 영역 메시에서 손으로 쓴 `solve_richards` | 같은 바이트, 아니면 가장 큰 크기의 1e-12 | 같은 바이트(모든 배열) |
| AK2 | 평평한 이름(`top`, 0.5 m), 비탈 이름(`outer`, 0.5 √2 m), 수직 이름(`right`, 0.5 m): 비 1e-6 m/s는 수평 폭(0.5, 0.5, 0 m; `right`에 `I-RICHARDS-RAIN-SIDEWAYS`), 증발 1e-8 m/s는 길이를 받음 | 상대 1e-12 | 정상과 한 단계에서 ≤ 2.2e-16; `right` 0 |
| AK3 | 예제의 유량을 mm/h와 m/s로, 한계와 수위를 m와 cm로 | 같은 바이트 | 같음 |
| AK4 | 예제의 누적 잠재 유입과 정확한 적분: 비 × 이름의 수평 폭 − 증발 × 길이 | 상대 1e-12 | 1.1e-15(`crest`), 1.6e-15(`slope`) |
| AK11(사후, 검토) | AK2의 윗면과 비탈에 비 1e-6 m/s를 최상위 `rainfall_rate`와 `atmospheric_boundary`로, 담수 없음, 10분 | 수두와 유량이 1e-12까지 | 같음(0) |
| AK5 | 요약의 `atmospheric`, `water_level` 행과 `atmospheric_state` 필드를 엔진의 배열과 비교; M1과 M2(척도에 유출과 부족분 포함) | 같은 배정밀도 값; ≤ 1e-9 | 같음; M1 2.2e-14, M2 2.3e-15(예제, 사후: 49단계), 6.0e-15와 8.2e-15(한 단계의 AK2) |
| AK6 | R51–R61의 모든 거부와 그 코드·경로, 풀이 전에는 엔진을 부르지 않음 | — | 모두; R60(비탈과 하류 수위 모서리의 담수 수두)은 엔진의 `E-CONTRACT` |
| AK7 | 예제의 저장 점검(`tests/simcase/richards2d_dam_rain_values.json`, `tests/simcase/richards2d_dam_rain_values.py --write`로 한 번 씀) | 유형 등록 12.2의 규칙 | 성립 |
| AK8 | 이름의 절점이 담수나 한계였을 때만 `I-RICHARDS-ATMOSPHERIC-LIMIT`; 대기 이름에 `W-RICHARDS-PONDING` 없음; 수위에 `W-RICHARDS-HEAD-NOT-LEVEL` 없음; 예제에 경고 없음(사후, 검토: 표의 전환에 해석 시각), 다만 예제가 인정하는 `W-RICHARDS-RUNOFF-NOT-JUDGED`는 있음(사후, 검토 R1: 유출이 생기는 두 이름에서 정보 대신) | 있음 ⇔ 규칙 | 성립: 예제의 두 이름에 있고 AK2에는 없음; 해석 시각 전에는 그 줄이 두 이름의 5단계를 밝혔음 |
| AK9 | 기존 문서와 그 저장 점검 | 바뀌지 않음 | `test_richards2d.py`와 `test_richards2d_resolution.py` 통과; 새 키가 없는 문서에는 새 요약 키나 필드가 없음 |

예제(절점 1552개, 49단계: 30분, 그리고 표가 비에서 증발로 바뀌는 곳의 36초 한 단계, 사후, 검토; 나눈 단계 없음)는 1.8 m의 지하수면에서 시작합니다. 비탈은 처음부터 삼출하고(절점
19개 중 14개 담수, 그다음 19개 모두), 마루는 비의 둘째부터 넷째 단계에 담수되며(절점 39개 중 38개, 36초 단계에서 27개), 누적 유출은 마루
0.0260 m², 비탈 0.0128 m²(깊이 1 m당)입니다. `right`의 침출 절점이 하류 수위 위에서 11개까지 활성이고, 가장 큰
`|fluid_balance_residual|`은 2.2e-14(M2 2.3e-15)입니다. 하류 수위는 초기 지하수면보다 1.5 m 위에서
시작합니다(`I-RICHARDS-LEVEL-START`). 하루 동안 한계에 이른 절점은 없습니다.

**검토 관문**(사후, 검토; `tests/simcase/test_richards2d_review_atmospheric.py`, 기본, 스레드 하나에서 3.2초;
검토의 경우는 −1 m에서 시작하고 바닥이 자유 배수인 1 m 롬 기둥이며, 따로 말하지 않으면 요소 0.1 m):

| 관문 | 점검 | 한계 | 측정 |
|---|---|---|---|
| AK12 | 12시부터 13시까지 60 mm/h의 폭우를 표로(`K_s` 10.4 mm/h), 하루 한 단계 | 표에서 `W-RICHARDS-STEP-PEAK`, 1단계·정점·평균·`K_s`·표 시각 넷을 밝힘; 그 해석 시각이면 없고 5 mm/h 폭우에도 없음; `--strict`는 3, 인정하면 0 | 성립; 유출 하루 단계 0.0 mm, 권한 시각 33.5 mm |
| AK13 | 2시간 단계 안 1–1.01 h에서 비에서 증발로 바뀌는 `R − E`; 4시간 단계 안에서 0.1 m에서 0.6 m로 올랐다 돌아오는 수위(F1) | 이름에서 `W-RICHARDS-SIGN-CHANGE`와 요약 줄, 그 시각이면 없음; 수위에서 `W-RICHARDS-STEP-PEAK`, 0.5 m | 성립 |
| AK14 | `resolution_check`를 준 15분 단계의 폭우(B2); 그것을 준 5일 동안 6 mm/day 증발; 그것을 준 측면 유속 | 침투량(사후, 검토 R1: 그리고 유출)을 비교하고 `I-RICHARDS-FRONT-NOT-JUDGED` 없음; 증발량을 비교하고 5 % 넘는 변화를 경고; not applicable이고 정보 유지 | 성립: 변화 18.7 %와 40.4 % |
| AK15 | 검토의 증발 경우(B3), 하루 단계(규칙은 1시간 단계로 측정): 요소 0.1, 0.05, 0.02, 0.01, 0.0025 m | 앞의 넷에 경고, 마지막에 정보; 참 / 추정이 규칙의 범위 안 | 성립: 참 / 추정 1.05(0.1 m)와 1.53(0.0025 m) |
| AK16 | −1 m에서 시작한 기둥의 0.3 m 수위(F3); 0.3 m 지하수면에서 시작한 같은 기둥 | 수위에서 `I-RICHARDS-LEVEL-START`, 1.3 m까지; 없음 | 성립 |
| AK22(사후, 검토 R1) | 0.1 m와 0.05 m 표면 요소의 식양토, 0.05 m의 사양토와 양토(위의 표) | `resolution_check` 없이: `W-RICHARDS-RUNOFF-NOT-JUDGED`이고 정보 없음; 그것을 주면: 유출을 밝히는 `W-RICHARDS-RESOLUTION`; 0.00625 m에서 그것을 주면: 조용하고 유출이 기준의 3 % 안 | 성립: 성긴 메시에서 유출 28–51 % 작고 변화 16.1–32.2 %; 0.00625 m에서 변화 1.3–1.7 %, 오차 −2.2 ~ −2.6 % |

**재점검 관문**(코드 전에 등록; 경우는
`tests/simcase/richards2d_recheck_cases.py`, 기준은 `richards2d_recheck_references.json`이며 느린
`test_richards2d_recheck_references.py`가 다시 계산함):

| 관문 | 경우 | 기준 | 측정 |
|---|---|---|---|
| AK17 | C1–C10: 폭우, 하루·1시간 단계의 13시간 20 mm/h, 6시간 단계의 30분 30 mm/h와 10분 폭우 둘, 45° 언덕의 14 mm/h, 강제 50 mm/h 펄스, 롬 위 모래, 점토 롬 위 롬, 그리고 (추가 1, 변마다 판정) 0.05 m 요소에서 롬과 점토 롬이 나란한 위에 비 이름 하나(0.1 m에서는 6분 기준이 엔진에서 멈춤) | (a) 6분 단계와 유출이 비의 1 %보다 더 다른(또는 담수 경고가 다른) 경우는 모두 경고; (b) 1시간 경우는 조용 | (b) 성립(오차 0.33 %). (a)는 C1, C2, C7, C10에서 성립(오차 53 %, 40 %, 담수 경고, 12 %; C10은 이름의 가장 큰 `K_s`로는 조용했음); C6, C9에서 **등록, 미충족**: 오차 14.5 %와 15.4 %, 조용(단계 동안 차오르는 몸체는 `K_s`보다 적게 받으며, 이를 가리는 표 부분은 없음; C9는 예측함). C4, C5는 고운 단계에서도 유출이 없는데 경고됨(초기 침투 능력이 `K_s`보다 큼) |
| AK18 | E1–E9: 검토의 흙(`θ_r` 0.05와 `θ_s` 0.43은 가정: 검토가 주지 않음; 0.2, 0.1 m 요소), 사양토, 0.01 m의 검토 흙, 지하수면 위 롬, 실트 롬, 점토 롬, 롬 위 모래, 모래 위 롬 | (a) 증발량이 기준보다 10 % 넘게 큰 경우는 모두 경고; (b) 2 % 안의 경우에 경고는 둘까지 | 성립: 오차 +60 %, +28 %(두 메시), +235 %, +22 %(0.01 m), +103 %, +1674 % 모두 경고; 거짓 경고 하나(−0.3 m의 실트 롬, 오차 0, 위험량 28 %); 지하수면과 모래 위 롬은 조용하거나 정보 |

**결함 주입**(각각 이 유형의 임시 복사본에서):

| Id | 결함 | 실패해야 할 관문 | 결과 |
|---|---|---|---|
| F-A10 | 대기 비를 투영하지 않음(사후, 검토의 규칙에 맞춰 결함을 뒤집음) | AK2 | 잡힘: `outer`가 0.414(√2 − 1) 많이 받음 |
| F-A11 | 수위 높이의 부호를 뒤집음(`z = g_hat · x`) | AK1, AK7 | 잡힘: 둘 다 예제를 거부(수위가 뒤집힌 높이 범위 [−2, 0] m 밖) |

**등록 문안과 다른 점.** 음수 `potential_outward_volumetric_flux`는 문서를 읽을 때가 아니라 검증할 때 거부합니다:
레지스트리의 `volumetric_flux`에는 정의역이 없습니다(음수 `rainfall_rate`는 등록대로 읽을 때 거부). 몸체의 높이 범위
밖의 수위는 메시 뒤, 풀이 전에 거부합니다(범위에 메시가 필요). 사후: 길이가 아닌 단위로 쓴 수위는 모든 물리량처럼
읽기 단계가 자신의 코드(`E-UNIT-DIMENSION`)로 거부합니다. 등록된 `E-VALUE-FORM`과 `E-DOMAIN`은 다른 형식(목록, 불리언,
점 하나의 표; 유한하지 않은 값)에 적용됩니다. 증발 키는 `potential_outward_volumetric_flux`, 수위 키는
`water_level_elevation`입니다(수정 1, 16.8 (14)와 레지스트리 단계의 레지스트리 이름). 요약의 유량은 `potential_inward_`,
`runoff_`, `unmet_evaporation_`, `seepage_volumetric_flow_rate_per_depth`이고 누적 유출은
`runoff_fluid_volume_per_depth`입니다. 예제의 두 이름은 `boundary_tags`로 붙인 `crest`와 `slope`입니다.

## 한계

엔진의 한계([한계](../galerkin/richards.md#한계)): 2D 평면, 등방 스칼라 `K`, 이력 현상과 공기 유입 없음; 탄성
저장은 `h > 0`에서만; 요소 `K`의 산술 평균; 시험한 범위의 둔각 없는 메시에서 단조; 고임 없음; 절점 단위 침출; 후진
오일러, 시간 1차(그 오차는 `step_check`로만 추정하며 수두는 추정하지 않음; 추정은 상한이 아니며, 배수가 더해진 물을 상쇄하는 곳에서 더해진 물의 깊이의 오차는 추정의 몇 배일 수 있음); 건조 토양으로 강한 유입이 있으면 수정 Picard가 실패할 수 있고, `n = 1.09`인 점토는 Newton에서 거부될 수 있음(엔진의 수정 3; 엔진의 포화 가까운 단계 뒤 검토의 점토 해석은 끝남). 이 유형 자신의
한계: `rainfall_rate`의 비는 지정 유속; 밖으로 나가는 유속은 −150 m 아래에서 거부(전환하는 형식은
`atmospheric_boundary`); 원천 없음; 지정 수두는 그 이름을 따라 값 하나(수위 형식은 `water_level_elevation`); 깊이 1 m당;
헤드리스. 대기 이름: 지표 저류와 유하 없음; 비는 수평 면적당이며 각 변에 투영하고, 잠재 증발은 표면 면적당; 증발은 고정된 한계 수두를 가진 잠재량(수증기 흐름, 열, 습도에 따른 한계 없음); 담수·한계·유출점은 절점
단위이고 메시에 따라 달라짐; 한 단계 안에서 부호가 바뀌는 잠재 유속은 그 평균으로만 보임(경고); 한계 수두에서의 증발량은
표면 요소 높이에 1차(추정하고 경고하며 보정하지 않음); 증발 표의 단계 안 정점은 판정하지 않음; 차오르는 몸체나 덜 투수적인 층 위에서 표면 흙의 `K_s`보다 약한 비는 단계 규칙이
판정하지 않음(AK17의 C6, C9: 거의 포화된 표면에서 한 단계 안에 숨은 정점; 그곳에서는 표의 간격보다 길지 않은 단계를
쓰십시오). 수위는 좌표 원점에서
−중력 방향으로 잰 부호 있는 표고.

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.
