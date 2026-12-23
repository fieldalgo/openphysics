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
| `usable_limit.reason` | `pull_in`: 전압이 그곳에서 최댓값. `another_mode_before_the_voltage_maximum`: 다른 것이 먼저 무너짐. 대개 무르고 두꺼운 층의 표면 잔물결 |
| `voltage_maximum` | 곡선에서 가장 큰 전압. **`reason`이 `pull_in`이 아니면 안전한 한계가 아님.** `pull_in`일 때만 `pull_in_electric_potential`로도 냄 |
| `usable_limit_over_voltage_maximum`, `stable_up_to_the_voltage_maximum` | 둘이 얼마나 떨어져 있는지 |
| `limited_by` | 엔진이 알리는 더 자세한 이유: `pull_in`, `resolved_motions`(메시가 푸는 운동), `short_waves`(그보다 짧은 파장) |
| `limit_of_all_mesh_motions` | 요소 하나 크기의 운동까지 셌을 때의 한계와 `usable_limit`에 대한 비. 이 메시가 짧은 잔물결에 얼마나 틀리는지 보여 줌 |
| `surface_edge_count`, `surface_edges_near_corners`, `ripples_note` | 잔물결 한계가 뺀 것, 또는 아무 변도 판정하지 못했다는 사실: 모서리 근처의 점. 균일하지 않은 상태에는 독립 참조가 없음 |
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
- **메시 오차: 실행이 스스로 알 수 없습니다.** h/L = 1/20인 보에서 두께에 요소가 둘이면, 훨씬 촘촘한 메시보다 한계가 0.11 %
  높습니다. 메시 둘을 비교하십시오.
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

## 입력

- **형상**: version 1의 `2d` 구성 요소 하나. 재료가 있는 영역은 고체이거나 간극이고, 빈 형상은 구멍입니다. `mesh.element_size`,
  `minimum_angle`, `controls`는 다른 영역 문서와 같습니다.
- **`solid_regions`**: 도체 고체의 영역. `youngs_modulus`와 `poisson_ratio`가 있는 균일한 재료 하나. 간극에 닿은 표면 전체에
  전압이 걸립니다.
- **간극**: 나머지 모든 영역. 실수 `relative_permittivity` 하나(`"physmat:vacuum"`이면 1).
- **`ground`**: 접지 전극의 경계 이름. 간극에만 닿아야 합니다.
- **`prescribed_displacement`**: 지지, `{경계: {"x": "0 um", "y": "0 um"}}`. 0만 받습니다. 둘 다에 닿은 면에서는 고체 쪽만
  고정합니다. 모든 강체 운동을 막아야 합니다.
- **`sliding_boundary`**: 주기 셀의 옆면처럼 간극 메시가 따라 미끄러지는 곧은 벽. 나머지 간극 벽은 절연이고 제자리에
  있습니다(`I-DEFAULT-BOUNDARY`).
- **`prescribed_electric_potential`**(선택): 전압 하나 또는 `{"unit": "V", "values": [..]}`. 0 이상이고 커지는 순서.
- **`maximum_travel`**(0.6): 표면이 간극의 이 비율만큼 움직이면 곡선을 끝냅니다.

이름으로 거부하는 것: 기계 하중, 자유 전하, `plane`(늘 평면 변형률), 축대칭 구성 요소, 움직이는 지지, single이 아닌 study, 그림.
Studio는 이 문서를 열지 않습니다.

## 결과

`fields.npz`(`field_layout` `em-electrostatic-actuation2d-p2-v1`): 메시; 안정한 전압의 `electric_potential` (K,)와 메시 절점의
`displacement` (K, N, 2)(간극에서는 메시의 움직임); 곡선 `curve_electric_potential`, `curve_travel`, `curve_charge_per_depth`,
`curve_electric_force_per_depth`, `curve_unstable_modes`, `curve_stable`.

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

**D4.** 첫 판은 0.851로 못 미쳤습니다. 바꾼 것은 기준이 아니라 원인입니다. 그때의 한계는 메시의 모든 운동을 셌는데, 임계 운동이 요소만큼
짧아 전기장이 풀리지 않았습니다. 층의 폭 때문이 아니었습니다. 메시 없이 풀면 폭 0.5 g부터 8 g까지 모두 0.8715입니다. 지금 엔진은 이런
짧은 파장을 표면 점마다 판정합니다. [잔물결 한계](../galerkin/electrostatic_actuation.md#잔물결-한계)를 보십시오.

확인하지 않은 것: Studio, VTU 내보내기, 설치된 휠, macOS와 Windows.
