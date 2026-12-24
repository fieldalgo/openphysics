# 정전 구동 문서(`em.electrostatic_actuation2d`)

[English](../../../../../packages/simcase/em_electrostatic_actuation2d.md)

`em.electrostatic_actuation2d`는 먼저 한 가지에 답합니다. **이 탄성 전극은 몇 볼트까지 버티는가?** 그다음 문서가 요청한
전압에서의 변위, 전기력, 전하를 냅니다. 풀이는 galerkin의 [정전 구동](../galerkin/electrostatic_actuation.md)이고, `2d` 구성
요소 하나를 깊이 1 m당으로 풉니다.

```json
{
  "openphysics": "0.3",
  "name": "Clamped beam over an electrode",
  "geometry": {"version": 1, "components": {"switch": {
    "dimension": "2d", "length_unit": "um", "depth": "20 um",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 3},
    "background": {"material": "physmat:vacuum"},
    "features": [{"name": "beam", "type": "rect", "x": 0, "y": 1, "w": 100, "h": 2, "material": "silicon"}]}}},
  "materials": {"silicon": {"youngs_modulus": "169 GPa", "poisson_ratio": 0.22}},
  "physics": {"actuator": {
    "type": "em.electrostatic_actuation2d", "solid_regions": ["beam"], "ground": ["bottom"],
    "prescribed_displacement": {"left": {"x": "0 um", "y": "0 um"}, "right": {"x": "0 um", "y": "0 um"}},
    "prescribed_electric_potential": {"unit": "V", "values": [50, 100, 150]}, "maximum_travel": 0.45}},
  "mesh": {"element_size": "1 um"}
}
```

이것은 `examples/simcase/em_actuated_beam.json`입니다. `em_rippling_layer.json`은 풀인보다 먼저 무너지는 무른 층입니다.

## 한계를 먼저 읽기

요약은 `stability`로 시작합니다.

| 키 | 뜻 |
|---|---|
| `usable_limit` | 고체가 안정한 전압의 한계. `travel`과 `reason`이 함께 있음 |
| `usable_limit.reason` | `pull_in`: 전압이 그곳에서 최댓값. `another_mode_before_the_voltage_maximum`: 다른 것이 먼저 무너짐. 무르고 두꺼운 층의 표면 잔물결이나 기둥 위에서 기우는 판 등. 이때 `W-ACTUATION-EARLY-INSTABILITY`로 경고합니다 |
| `voltage_maximum` | 곡선에서 가장 큰 전압. **`reason`이 `pull_in`이 아니면 안전한 한계가 아님.** `pull_in`일 때만 `pull_in_electric_potential`로도 냄 |
| `usable_limit_over_voltage_maximum`, `stable_up_to_the_voltage_maximum` | 둘이 얼마나 떨어져 있는지 |
| `limited_by` | 엔진이 알리는 더 자세한 이유: `pull_in`, `resolved_motions`(메시가 푸는 운동), `short_waves`(그보다 짧은 파장) |
| `limit_of_all_mesh_motions` | 요소 하나 크기의 운동까지 셌을 때의 한계와 `usable_limit`에 대한 비. 이 메시가 짧은 잔물결에 얼마나 틀리는지 보여 줌 |
| `surface_edge_count`, `surface_edges_near_corners`, `ripples_note` | 잔물결 한계가 뺀 것, 또는 아무 변도 판정하지 못했다는 사실: 모서리 근처의 점. 균일하지 않은 상태에는 독립 참조가 없음 |
| `symmetry_note` | `sliding_boundary`가 있거나 고체의 한 변을 한 방향으로만 잡았을 때: «안정»은 그 대칭 안에서 안정하다는 뜻. **기움처럼 그 대칭이 없는 움직임은 판정하지 않으며 더 낮은 전압에서 올 수 있음.** 온 구조로 확인할 것. 없으면 null |
| `unjudged_motion_electric_potential` | 메시가 거칠어 판정하지 못한 운동이 강성을 잃는 전압. `W-ACTUATION-UNJUDGED-MOTION` 경고가 함께 나옴. **기움일 수 있고, 그러면 한계가 너무 높음.** 메시를 줄일 것. 보통은 null |
| `curve_end` | 찾기를 끝낸 곳. `reason`은 `maximum_travel`이거나, 한계를 찾은 뒤 풀이가 더 나아가지 못했으면 `solver_stopped`이고 `detail`에 그 메시지가 있음. `maximum_travel`까지 한계를 찾지 못했으면 `usable_limit`은 큰 수가 아니라 null. 한계를 찾기 전에 풀이가 멈추면 오류 |
| `located_within_travel`, `mesh_error`, `gap_element_layers`, `solid_element_layers`, `surface_element_edge_over_gap`, `mesh_note` | 한계를 얼마나 아는지. 아래 참고 |

`voltages`의 항목마다 `status`가 있습니다.

| `status` | 값 |
|---|---|
| `stable` | `maximum_displacement`(고체 표면), `travel`(간극으로 나눈 값), `electric_force_per_depth`, `charge_per_depth`, 깊이에 대한 합계, `voltage_over_usable_limit`, `travel_sensitivity` |
| `no_stable_equilibrium` | 한계 이상의 전압. 값은 모두 null이고 `W-ACTUATION-ABOVE-LIMIT` 경고가 나옴 |
| `beyond_the_end_of_the_curve` | 한계를 찾지 못했는데 곡선이 이 전압 아래에서 끝남. null이고 같은 경고. `maximum_travel`을 키울 것 |

이런 전압이 있어도 실행은 성공합니다. 한계가 곧 답이기 때문입니다. `--strict`를 쓰면 경고가 종료 코드로 드러납니다.

## 한계는 얼마나 정확한가

- **곡선에서 찾은 오차: 간극의 1e-6**(`located_within_travel`). 메시에 대해서는 아무것도 말해 주지 않습니다.
- **메시 오차: 실행이 메시 둘을 견준 때에만 압니다.** h/L = 1/20인 보에서 두께에 요소가 둘이면, 훨씬 촘촘한 메시보다 한계가 0.11 %
  높습니다. 짧고 얇은 보는 다릅니다. [`W-ACTUATION-MESH`](#한계를-내기에-너무-거친-메시)를 보십시오. 메시 둘을 비교하십시오.
- **잔물결**은 메시가 풀지 못할 만큼 짧으면 메시가 아니라 표면 점마다 판정합니다. 간극만큼 두꺼운 층의 한계는
  전압 최댓값의 0.8715배입니다. 해 본 메시들은 0.866~0.8715배를 냈고, 낮은 것은 틈이 고체보다 훨씬 거친 메시입니다. 함께 내는 메시의 모든 운동의 한계는 0.822~0.904배였습니다. 성긴 메시는
  여전히 한계를 너무 높게, 즉 **위험한 쪽**으로 낼 수 있습니다. 긴 잔물결이 한계를 정하는 곳(간극이 두께의 0.5~0.7배)에서 모서리 없는
  균일한 층이면 최대 0.5 %입니다. 모서리가 있으면 한도가 없습니다(아래). 간극의 요소가 8층보다 적거나, 고체가 4층보다 적거나, 표면에 닿은 요소가 간극의 절반보다 길면 요약이 알립니다
  (`mesh_note`). 잔물결이 나오지 않았을 때도 알립니다.
- **무른 고체의 모서리.** 날카로운 모서리의 전기장은 특이해서, 무른 고체의 한계는 메시를 세분할수록 계속 내려갈 수 있습니다. 한 변
  10 µm, 1 MPa 정사각형은 요소 5, 2.5, 1.7, 1.25 µm에서 1440, 1055, 1013, 919 V였습니다. 표면에 모서리가 있고 εV²/(2g²E)이 1e-3을
  넘으면(여기서는 0.05, 위의 실리콘 보는 5e-7) `W-ACTUATION-CORNERS` 경고가 나옵니다. 그때 한계는
  얼마인지 모를 만큼 높을 수 있습니다. 요소 크기를 반으로 줄여 비교하십시오.
- **한계 가까이에서는 모든 것이 증폭됩니다.** `travel_sensitivity`는 전압의 상대 변화에 대한 변위의 상대 변화입니다. 작은 전압에서
  2, 기둥의 풀인 전압의 절반에서 2.2, 0.999배에서 26입니다. 메시, 간극, 재료의 오차도 그만큼 커집니다. 10을 넘으면
  `W-ACTUATION-NEAR-LIMIT` 경고가 나옵니다.

## 한계를 내기에 너무 거친 메시

**`W-ACTUATION-MESH`**(`physics.<n>`): 삼각형을 모두 넷으로 나눈 메시에서 같은 곡선을 따르면 한계가 1.5 % 넘게 낮거나, 문서의 메시는 한계를
못 찾았는데 나눈 메시는 찾았다는 경고입니다. 두 전압을 함께 적습니다. 앞의 값은 위험한 쪽이고, 참 한계는 둘보다도 낮을 수 있습니다.
`mesh.element_size`를 반으로 줄이고 두 한계를 직접 비교하십시오.

- **까닭.** 보의 두께에 요소가 한둘이면 휨은 풀인을 낼 만큼 맞지만 받침의 응력은 그렇지 않습니다. 짧고 얇은 보는 그곳에서 짧은 물결로 먼저
  무너집니다. 거친 메시는 이를 놓치고 한계를 `pull_in`이라고 적습니다.
- **견주는 것:** 고체의 요소가 두 층 이하인 메시와, `limited_by`가 `short_waves`이면 절점이 250개 이하인 메시. `short_waves`이면서 더 촘촘한 메시에서는
  받침이 표면과 만나는 모서리에 닿은 삼각형만 나누고, 거기서 곡선이 멈추거나 한계를 못 찾으면 요소 하나, 그다음 둘만큼 넓게 나눕니다. 매번 멈추면 `W-CHECK-FAILED`가 한계를 확인하지 못했다고 알립니다. `pull_in`인 더 촘촘한 메시는 견주지 않으므로
  **경고가 사라졌다고 맞다는 뜻은 아닙니다**: 경고가 사라질 때까지 요소를 반씩 줄인 보 72개 가운데 7개는 고체가 4~6층인데도 여전히 5~40 % 높았습니다.
- **짧은 물결의 한계는 수렴하지 않을 수 있습니다.** 표면의 점마다 응력으로 판정하는데, 고정된 모서리로 갈수록 응력이 계속 커집니다. 한 보의
  한계는 메시를 줄일수록 24,731, 20,509, 19,699, 18,619 V였습니다.
- **한계를 못 찾은 것이 안정하다는 증거는 아닙니다.** `usable_limit`이 null이면 이 메시에서 `maximum_travel`까지 찾지 못했다는 뜻입니다. 독립 검토의 보 90개 가운데 5개는 제
  메시에서도 나눈 메시에서도 한계가 없었지만, 더 촘촘한 메시에서는 거친 곡선의 끝보다 6~20 % 낮은 전압에서 짧은 물결로 무너졌습니다. 이것을 알리는 경고는 없습니다. 잡아내는
  더 엄한 견줌은 맞은 보 11개 가운데 2개에도 경고를 붙였습니다. 한계가 없다는 결과를 쓰기 전에 더 촘촘한 메시와 비교하십시오.
- **시간.** 삼각형이 네 배인 메시에서 곡선을 한 번 더 따릅니다: 아래 표본의 가운데 보에서 2.2초, 길게는 52초가 더 걸렸고, 첫 실행의 2.5배쯤입니다. 배포한 층 `em_rippling_layer`는 30초쯤 더 걸리고, 배포한
  보는 네 층이라 견주지 않습니다. 결과의 값은 바뀌지 않습니다.

## 고유진동수

물리 항목에 `mode_count`를, 고체의 재료에 `mass_density`를 적으면 안정한 전압마다 작은 비감쇠 진동의 진동수도 냅니다.

```json
"materials": {"silicon": {"youngs_modulus": "169 GPa", "poisson_ratio": 0.22, "mass_density": "2329 kg/m^3"}},
"physics": {"actuator": {"type": "em.electrostatic_actuation2d", "mode_count": 3, "...": "위와 같음"}}
```

요약에 `vibration`(전압 0에서의 `unbiased_natural_frequencies`와 숫자의 뜻)이 생기고, 전압마다 `natural_frequencies`,
`frequency_over_unbiased`(첫 모드의 f/f₀), `unresolved_fraction`, `frequency_status`가 더해집니다.

| `frequency_status` | 뜻 |
|---|---|
| `computed` | 숫자 |
| `mesh_unstable` | null. 고체는 안정하지만 전압이 `limit_of_all_mesh_motions`보다 높아 요소 하나 크기의 운동이 이미 무너졌고, 낮은 모드가 메시의 오차임. `W-ACTUATION-MESH-MODES`. 정적인 값은 그대로 냄 |
| `no_stable_equilibrium`, `beyond_the_end_of_the_curve` | 다른 값처럼 null |

계산한 모드가 요소 하나만 움직일 때도(`unresolved_fraction` 0.1 초과) `W-ACTUATION-MESH-MODES`가 그 모드를 알립니다.

- 전원이 전압을 붙잡습니다. 전하가 고정되면 진동수가 다르며, 계산하지 않습니다.
- 전압이 커져도 진동수가 꼭 내려가지는 않습니다. 늘어남이 고정 보를 뻣뻣하게 합니다.
  [고유진동수](../galerkin/electrostatic_actuation.md#고유진동수)를 보십시오.
- 감쇠와 동적 풀인은 없습니다. 전압을 갑자기 걸면 `usable_limit`보다 낮은 전압에서 풀인이 일어날 수 있습니다.
- 가늘고 긴 보에서는 반올림이 진동수의 정확도를 정합니다. 엔진 문서를 보십시오.

## 입력

- **형상**: version 1의 `2d` 구성 요소 하나. 재료가 있는 영역은 고체이거나 간극이고, 빈 형상은 구멍입니다. `mesh.element_size`,
  `minimum_angle`, `controls`는 다른 영역 문서와 같습니다.
- **`solid_regions`**: 도체 고체의 영역. `youngs_modulus`와 `poisson_ratio`가 있는 균일한 재료 하나. 간극에 닿은 표면 전체에
  전압이 걸립니다.
- **간극**: 나머지 모든 영역. 실수 `relative_permittivity` 하나(`"physmat:vacuum"`이면 1).
- **`ground`**: 접지 전극의 경계 이름. 간극에만 닿아야 합니다.
- **`prescribed_displacement`**: 지지, `{경계: {"x": "0 um", "y": "0 um"}}`. 0만 받습니다. 둘 다에 닿은 면에서는 고체 쪽만
  고정합니다. 모든 강체 운동을 막아야 합니다.
- **`sliding_boundary`**: 주기 셀의 옆면이나 대칭면처럼(`symmetry_note` 참고) 간극 메시가 따라 미끄러지는 곧은 벽. 나머지 간극 벽은 절연이고 제자리에
  있습니다(`I-DEFAULT-BOUNDARY`).
- **`prescribed_electric_potential`**(선택): 전압 하나 또는 `{"unit": "V", "values": [..]}`. 0 이상이고 커지는 순서.
- **`maximum_travel`**(0.6): 표면이 간극의 이 비율만큼 움직이면 곡선을 끝냅니다. 바로 뒤에서 찾은 전압 최댓값은 마지막 상태로 남깁니다.
- **`mode_count`**(선택): 고유진동수 1~20개. 고체에 `mass_density`가 있어야 합니다.

이름으로 거부하는 것: 기계 하중, 자유 전하, `plane`(늘 평면 변형률), 축대칭 구성 요소, 움직이는 지지, single이 아닌 study, 그림.
Studio에서는 [2D 물리 화면](workspace.md#2d-물리-정전-구동)에서 엽니다.

## 결과

`fields.npz`(`field_layout` `em-electrostatic-actuation2d-p2-v1`): 메시; 안정한 전압의 `electric_potential` (K,)와 메시 절점의
`displacement` (K, N, 2)(간극에서는 메시의 움직임); 곡선 `curve_electric_potential`, `curve_travel`, `curve_charge_per_depth`,
`curve_electric_force_per_depth`, `curve_unstable_modes`, `curve_stable`.
`mode_count`가 있으면 `unbiased_frequency` (m,)와, 계산한 전압의 `modal_electric_potential` (J,), `modal_frequency` (J, m),
`mode_shape` (J, m, N, 2)도 있습니다. 모드는 깊이 1 m당 일반화 질량이 1이고 간극에서는 0입니다.

전기력은 지지 반력의 반대 부호입니다. 그래서 전극의 날카로운 모서리가 힘을 망치지 않습니다.

## 검증

코드보다 먼저 등록했습니다. 다만 D3의 오차는 탐침에서 먼저 보았습니다. `tests/simcase/test_em_electrostatic_actuation2d.py`.

| 확인 | 등록 기준 | 측정 | 판정 |
|---|---|---|---|
| D1, 실행과 시험이 직접 만든 인자의 엔진 호출 | 비트까지 같음 | 같음 | 충족 |
| D2, 탄성 기둥의 변위·힘·전하·한계와 스칼라 식 | 1e-9 | 1e-9 이내 | 충족 |
| D3, h/L = 1/20 보, 두께에 요소 둘, 엔진의 가장 촘촘한 메시와 한계 비교 | 0.2 % | +0.11 % | 충족 |
| D4, g = H 층, 폭 4 g, 요소 8층 이상: 쓸 수 있는 한계/전압 최댓값 | 0.872 ± 0.01 | 8층(절점 1099개)에서 0.8715. 처음에는 0.851 | 잔물결 한계를 바꾼 뒤 충족. 그 전에는 못 미침 |
| D5, 한계 아래, 한계와 최댓값 사이, 둘 다 위의 전압 | 안정; null; null | 등록한 대로 | 충족 |
| D6, 풀인의 0.5배와 0.999배에서 `travel_sensitivity`와 기둥의 미분 | 1 %; 뒤의 것만 경고 | 2.1781(2.1781); 26.270(26.276) | 충족 |
| D7, 곡선 끝까지 한계가 없음 | null과 이유 | 등록한 대로 | 충족 |
| D8, 코드와 경로별 거부, 엔진을 부르지 않음 | 등록한 대로 | 등록한 대로 | 충족 |
| D9, nm·um·mm·m로 쓴 같은 모양 | 1e-9 | 1e-9 이내 | 충족 |
| D10, 저장, 다시 읽기, 두 번째 저장 거부 | 등록한 대로 | 등록한 대로 | 충족 |
| D11, 주입한 결함 일곱 | 모두 잡힘 | 모두 잡힘 | 충족 |
| D12, 성긴 메시의 알림, 잔물결이 없을 때도 | 간극이 8층 미만이면 있음, 이상이면 없음. 검토 뒤 고체 4층 미만이거나 표면 요소가 길 때도 | 등록한 대로 | 충족 |

고유진동수. 코드보다 먼저 등록했습니다. `tests/simcase/test_em_electrostatic_actuation2d_modes.py`. *(알고 정함)*은 탐침을 보고 정한 문턱입니다.

| 확인 | 등록 기준 | 측정 | 판정 |
|---|---|---|---|
| M1, 실행과 같은 인자의 엔진 호출 | 비트까지 같음 | 같음 | 충족 |
| M2, h/L = 1/20 보, 두께에 요소 둘, (f/f₀)²와 보 방정식, 풀인의 0.25~0.99배 | 0.1 % *(알고 정함)* | 0.025 % | 충족 |
| M3, 탄성 기둥의 (2πf)²와 그 식, 풀인의 0, 0.3, 0.5, 0.9배 | 1e-4 | 3e-8 | 충족 |
| M4, `mode_count`가 없는 문서의 요약, 로그, 배열 | 이전과 바이트까지 같음 | 같음(예제 둘) | 충족 |
| M5, 메시의 한계 아래, 그것과 쓸 수 있는 한계 사이, 둘 다 위의 전압 | `computed`; `mesh_unstable`; `no_stable_equilibrium`; 실행은 성공 | 등록한 대로 | 충족 |
| M6, 밀도 없음, `mode_count` 0, 21, 1.5, 운동보다 많은 모드 | 코드와 경로로 거부 | 등록한 대로 | 충족 |
| M7, nm, mm, m | 1e-9 | 1e-9 미만 | 충족 |
| M8, 저장하고 다시 읽기 | 같은 값 | 같음 | 충족 |
| M9, 결함 다섯 | 모두 잡힘 | 모두 잡힘. 둘은 시험을 고친 뒤 | 충족 |
| M10, 새 빠른 시험 | ≤ 6 s | 10.5 s | **등록, 미충족** |

M10: 대부분의 확인이 함께 쓰는 곡선 하나에만 4초가 듭니다. 바꿀 계획은 없습니다.

메시 경고. 새 씨앗에서 재기 전에 등록했습니다(2026-12-24). `tests/simcase/test_actuation_mesh.py`. 양 끝을 고정한 보 140개(100개, 그리고 둘째 줄을 정하기에 하나가 모자라 더 등록한 40개), 두께는 간극의
0.25~1.26배, 길이는 두께의 4.5~14배, 요소는 간극과 두께 가운데 작은 것의 0.5~4배. 기준은 요소를 1/3로, 또는 간극이나 두께의 1/3이 더 작으면 그 크기로
줄인 같은 문서입니다. 105개를 견주었습니다. 14개는 풀이가 실패했고, 4개는 두 메시 가운데 하나에만 한계가 있었고(하나는 거친 메시에 없어서 알렸고, 셋은 기준에 없었음), 17개는 기준 계산이 너무 오래 걸렸습니다.

| 확인 | 등록 기준 | 측정 | 판정 |
|---|---|---|---|
| 5 % 넘게 틀렸는데 알리지 않은 한계. 틀린 35개는 모두 높은 쪽이며 최대 96 % | 5 % 이하 | 35개 중 0 | 충족 |
| 1 % 안에서 맞았는데 알린 한계 | 5 % 이하 | 23개 중 0 | 충족 |
| 요소를 반으로 줄이기를 세 번까지 하면 사라지는 경고 | 80 % 이상 | 72개 중 72. 그 가운데 7개는 여전히 5 % 넘게 틀림 | 충족 |
| 배포한 보와 층 | 조용하고 배열이 같음 | 조용함. 비트까지 같음 | 충족 |
| 더해진 시간의 가운데 값 | 5초 이하 | 2.2초 | 충족 |

35개 가운데 11개에는 다른 경고도 없었습니다. 기준은 참 한계가 아닙니다. 짧은 물결은 한계를 더 낮출 수 있습니다. 1~5 % 틀린 한계는 47개 가운데 37개에서 알렸습니다.

짧은 물결이 한계인 더 촘촘한 메시에서 고정된 모서리만 나누는 견줌(2026-12-25). 독립 검토는 그런 한계 15개 가운데 13개가 말없이 5~28 % 높은 것을 찾았고, 이제 15개를 모두 알립니다. 짧고 얇은 새 보를
기준을 먼저 등록하고 요소를 반으로 줄인 답과 견주었습니다. 첫 번째에는 둘째 곡선이 멈춘 두 건을 말없이 넘겼습니다. 더 넓게 나누기와 `W-CHECK-FAILED`를 더한 뒤 다른 보로 다시 판정했습니다.

| 모서리 견줌 | 등록 기준 | 첫 번째, 25개 견줌 | 두 번째, 27개 견줌 |
|---|---|---|---|
| 5 % 넘게 높은데 알리지 않은 한계 | 5 % 이하 | 20개 중 2: **등록, 미충족** | 18개 중 0, 최대 27 % 높음: 충족 |
| 1 % 안에서 맞았는데 알린 한계 | 5 % 이하 | **등록, 판정 불가**: 1 % 안인 것이 없음 | **등록, 판정 불가**: 1 % 안인 것이 없음 |
| 더한 시간 / 첫 실행, 가운데 값 | 2배 이하 | 2.12배: **등록, 미충족** | 2.07배: **등록, 미충족** |

두 번째의 가운데 보에서 44초가 더 걸립니다.

**D4.** 첫 판은 0.851로 못 미쳤습니다. 바꾼 것은 기준이 아니라 원인입니다. 그때의 한계는 메시의 모든 운동을 셌는데, 임계 운동이 요소만큼
짧아 전기장이 풀리지 않았습니다. 층의 폭 때문이 아니었습니다. 메시 없이 풀면 폭 0.5 g부터 8 g까지 모두 0.8715입니다. 지금 엔진은 이런
짧은 파장을 표면 점마다 판정합니다. [잔물결 한계](../galerkin/electrostatic_actuation.md#잔물결-한계)를 보십시오.

확인하지 않은 것: VTU 내보내기, 설치된 휠, macOS와 Windows.
