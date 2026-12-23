# 3D 입자 추적 문서(`em.charged_particles3d`)

[English](../../../../../packages/simcase/tracing3d.md) | **한국어**

[문서 홈](../../index.md)

추적 문서는 버전 1 `3d` 구성 요소 하나 속의 입자를 Python 없이 JSON으로 따라갑니다. 물리 항목 하나에 장과 입자를 함께
씁니다. 장을 풀어야 하면 문서가 같은 메시에서 먼저 풀고 이어서 추적합니다.

| 유형 | 엔진 | 장 |
|---|---|---|
| `em.charged_particles3d` | [`trace_charged_particles_3d`](../galerkin/particle_tracing.md) | 정전기장: `prescribed_electric_potential`로 풀거나 균일. 자기장: 균일 |

```json
{
  "openphysics": "0.3",
  "name": "Electrons between two plates",
  "geometry": {"version": 1, "components": {"gap": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "vacuum", "thickness": 10, "material": "physmat:vacuum"}]}]}}},
  "physics": {"beam": {
    "type": "em.charged_particles3d",
    "prescribed_electric_potential": {"z0": "0 V", "z1": "100 V"},
    "releases": {"cathode": {
      "grid": {"origin": ["2 mm", "2 mm", "1 um"], "first_edge": ["6 mm", "0 mm", "0 mm"],
               "second_edge": ["0 mm", "6 mm", "0 mm"], "counts": [4, 4]},
      "initial_velocity": ["0 m/s", "0 m/s", "0 m/s"],
      "particle_charge": "-1.602176634e-19 C", "particle_mass": "9.1093837139e-31 kg"}},
    "wall_actions": {"z1": "stop"},
    "steps_per_interval": 400}},
  "mesh": {"element_size": "2.5 mm"},
  "study": {"type": "transient", "time": {"unit": "ns", "values": [0, 1, 2, 3, 4, 5]}}
}
```

이것은 `examples/simcase/tracing_electron_gap.json`입니다. 한쪽 판 바로 위에서 정지 상태로 놓은 전자 16개가 반대쪽 판에서
멈춥니다. `tracing_proton_cyclotron.json`은 균일 자기장에서 양성자 하나를 돌립니다.

```sh
simcase run examples/simcase/tracing_electron_gap.json -o gap
```

```
16 particles: 16 stopped
  at z1: 16 stopped, 0 escaped; arrival time 3.3719614e-09 to 3.3719614e-09 s, arrival speed 5930673.1 to 5930673.1 m/s
```

## 형상과 메시

버전 1 `3d` 구성 요소 하나를 `mesh.element_size`로 [`thermal.steady3d`](thermal_steady3d.md)의 경로에서 나눕니다. 평판
`layers` 형상 하나뿐이면 `meshine.extrude`(면 태그 `z0`, `z1`, `left`, `right`, `bottom`, `top`), 나머지는 모두
meshloom이며, meshloom에서는 형상 id나 부분 이름으로도 경계를 부릅니다. 경로는 영역 경계를 그대로 지나갑니다.

## 놓는 입자(`releases`)

`releases`는 입자 무리에 이름을 붙입니다. 하나 이상이어야 합니다:

| 키 | 뜻 |
|---|---|
| `position` | 출발점 `[x, y, z]`의 목록 |
| `grid` | `position` 대신: `origin`, `first_edge`, `second_edge`, `counts` [n, m]. 점은 origin + first_edge i/(n − 1) + second_edge j/(m − 1)이고 j가 먼저 변합니다. 개수가 1이면 origin 쪽에 둡니다 |
| `initial_velocity` | 무리에 하나인 `[x, y, z]`, 빛의 속력의 10분의 1 이하 |
| `particle_charge`, `particle_mass` | 무리의 입자마다 갖는 값. 전하에는 부호가 있습니다 |

메시 밖의 출발점은 장을 풀기 전에 무리 이름과 그 안의 번호를 밝혀 거부합니다.

## 벽

`wall_actions`는 경계에 `"escape"`(그곳으로 나감), `"stop"`(그곳에 멈춤), `"reflect"`(속력을 지키며 튐) 가운데 하나를
줍니다. **나머지 바깥 면은 모두 입자를 내보내며**, 메시 태그마다 `I-DEFAULT-BOUNDARY`로 알립니다. 메시 면을 함께 갖는 두
이름은 거부합니다.

## 시각

`study`는 출력 시각을 담은 `{"type": "transient", "time": {...}}`이고 첫 시각이 출발입니다. 두 시각 사이를
`steps_per_interval`(없으면 1)개의 같은 단계로 나눕니다. 경로는 출력 시각에만 저장하지만 벽은 가는 길의 정확한 점에서
만납니다. 그래서 도착 시각은 출력 시각을 어디에 두는지에 달려 있지 않습니다.

## `em.charged_particles3d`: 장

- **`prescribed_electric_potential`**: `{경계: 전위}`. 같은 경계를 가진 [`em.electrostatics3d`](em_electrostatics3d.md)
  문서와 똑같이 풉니다. 공유 절점 규칙, 나머지 면의 절연, 재료의 `relative_permittivity`(없으면 1), 절점 100,000개 한도가
  모두 같습니다.
- **`electric_field`**: 대신 쓰는 균일한 `[x, y, z]`. 둘을 함께 쓸 수 없습니다.
- **`magnetic_flux_density`**: 균일한 `[x, y, z]`.
- 셋 다 없으면 입자는 똑바로 날아갑니다.

비유전율은 푼 장의 모양에만 들어가고, 재료가 입자를 늦추지는 않습니다. 받지 않는 것: 문서로 푼 자기장, 공간 전하, 중력,
유동. 그런 장에는 배열과 함수도 받는 [galerkin을 직접](../galerkin/particle_tracing.md) 쓰십시오.

## 메시를 만들기 전에 확인하는 한도

입자 10,000개, 저장 점(입자 × 출력 시각) 2,000,000개, 단계(`steps_per_interval` × 구간 수) 100,000개입니다. 더 큰 문서는
그렇게 만든 키에서 거부합니다(`E-DOMAIN`).

## 결과

`result_format`은 `em.charged_particles3d-result-v1`, `field_layout`은 `tracing3d-particles-v1`입니다. P는 입자 수, S는
출력 시각 수, N은 절점 수, T는 사면체 수입니다.

| 배열 | 모양 | 뜻 |
|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | 메시 |
| `electric_potential`, `electric_field` | (N,), (T, 3) | 푼 장. 풀었을 때만 있음 |
| `release_index` | (P,) | 입자마다 속한 무리, 요약 `release_names`의 번호 |
| `time` | (S,) | s |
| `position`, `velocity` | (S, P, 3) | m, m/s. 끝난 뒤에는 마지막 상태를 되풀이 |
| `final_status` | (P,) | 어떻게 끝났는지, 요약 `statuses`의 번호 |
| `arrival_boundary` | (P,) | 도착한 곳, `boundary_names`의 번호. 도착하지 않았으면 −1 |
| `end_time` | (P,) | s |
| `reflection_count`, `final_tetrahedron` | (P,) | |
| `step_rotation` | (P,) | rad, 한 단계에 자기장 둘레로 가장 크게 돈 각: 단계가 얼마나 잘았는지 |

요약의 `arrivals`는 경계마다 벽 동작, `stopped`와 `escaped` 개수, `arrival_time`과 `arrival_speed`의 최소·평균·최대를
줍니다. **아무것도 도착하지 않은 곳에서는 0이 아니라 `null`입니다.** `count_by_status`는 끝난 방식마다 세고,
`count_not_arrived`는 벽에 닿지 못한 입자를 셉니다:

| 상태 | 뜻 |
|---|---|
| `completed` | 마지막 출력 시각에 아직 안에 있음 |
| `stopped`, `escaped` | 벽에 도착 |
| `reflection_limit` | 한 단계에 100번 넘게 튐 |
| `speed_limit` | 빛의 속력의 10분의 1을 넘으려 함. 그 위에서는 풀이가 맞지 않음 |
| `lost` | 메시를 따라가지 못함 |

마지막 셋에는 엔진의 경고가 따릅니다. 엔진 경고는 하나마다 물리 항목의 `W-TRACE-LIMITED` 진단 하나가 되어 요약과
`log.txt`에 남습니다.

이 유형들은 화면 없이 돌며 Studio는 열지 않습니다.

## 검증

구현 전에 등록했습니다. `tests/simcase/test_tracing3d.py`.

| 확인 | 한계 | 측정 |
|---|---|---|
| 추적한 모든 배열을 시험이 따로 만든 인수로 엔진을 직접 부른 결과와 비교: 푼 장, 균일장, 직교장, 장 없음, 무리 둘, 영역 둘, meshloom 경로의 이름 붙은 구 | 비트 단위로 같음 | 같음 |
| 푼 장과 `em.electrostatics3d` 문서 | 비트 단위로 같음 | 같음 |
| 두 판 사이의 비행 시간, s = a t²/2 | 1e-6 | 1.3e-8 |
| 41개 시각의 사이클로트론 반지름 m v/(q B) | 1e-10 | 4.4e-15 |
| 같은 문서를 mm, µm, m로 쓴 결과 | 균일 1e-12, 푼 장 1e-9 | 0, 0 |
| 도착 표와 배열에서 다시 센 값, 개수의 합은 P | 정확히 같음 | 같음 |
| 거부의 코드와 경로, 메시 전 크기 거부 | 전부 | 전부 |

엔진 자체의 물리는 [엔진 문서](../galerkin/particle_tracing.md#검증)에서 검증합니다.
