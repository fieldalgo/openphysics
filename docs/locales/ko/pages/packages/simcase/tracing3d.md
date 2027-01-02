# 3D 입자·광선 추적 문서(`em.charged_particles3d`, `flow.particles3d`, `em.rays3d`)

[English](../../../../../packages/simcase/tracing3d.md) | **한국어**

[문서 홈](../../index.md)

추적 문서는 버전 1 `3d` 구성 요소 하나 속의 입자나 광선을 Python 없이 JSON으로 따라갑니다. 물리 항목 하나에 장과
추적할 것을 함께 씁니다. 장을 풀어야 하면 문서가 같은 메시에서 먼저 풀고 이어서 추적합니다.

| 유형 | 엔진 | 장 |
|---|---|---|
| `em.charged_particles3d` | [`trace_charged_particles_3d`](../galerkin/particle_tracing.md) | 정전기장: `prescribed_electric_potential`로 풀거나 균일. 자기장: 균일 |
| `flow.particles3d` | [`trace_drag_particles_3d`](../galerkin/particle_tracing.md) | 유동: `flow_model`과 경계 자료로 풀거나 균일. 중력, 균일 전기장 |
| `em.rays3d` | [`trace_rays_3d`](../galerkin/ray_tracing.md) | 영역마다 재료의 `refractive_index` |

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
멈춥니다. `tracing_proton_cyclotron.json`은 균일 자기장에서 양성자 하나를 돌리고, `tracing_settling_duct.json`은
Stokes 유동에 실려 덕트를 지나는 유리구를 가라앉힙니다. 유리구의 밀도가 물의 2.5배뿐이라, 부가 질량(유리구 질량의 20 %)을 뺐다는 `W-TRACE-LIMITED`가 나오며
파일은 이유를 적어 받아들입니다(`accept`는 그 실행의 모든 `W-TRACE-LIMITED`에 걸리므로, 문서를 바꾸면 다시 읽으십시오). 부가 질량을 넣으면 유리구가 56 µs 대신
67 µs 만에 반응하는데 떨어지는 데는 1.0~1.5초가 걸립니다. 그래서 도착 시각은 0.01 % 미만, 경로는 최대 0.11 µm만 달라집니다. `tracing_glass_ball_rays.json`은 유리구로 평행 광선을 모읍니다.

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

## 출발(`releases`)

`releases`는 입자나 광선의 무리에 이름을 붙입니다. 하나 이상이어야 합니다:

| 키 | 뜻 |
|---|---|
| `position` | 출발점 `[x, y, z]`의 목록 |
| `grid` | `position` 대신: `origin`, `first_edge`, `second_edge`, `counts` [n, m]. 점은 origin + first_edge i/(n − 1) + second_edge j/(m − 1)이고 j가 먼저 변합니다. 개수가 1이면 origin 쪽에 둡니다 |
| `initial_velocity` | 입자: 무리에 하나인 `[x, y, z]`. 전하는 빛의 속력의 10분의 1 이하 |
| `particle_charge`, `particle_mass` | `em.charged_particles3d`: 무리의 입자마다 갖는 값. 전하에는 부호가 있습니다 |
| `particle_diameter`, `particle_density` | `flow.particles3d`: 구마다 갖는 값. 밀도는 유체보다 작을 수 없습니다 |
| `ray_direction` | `em.rays3d`: 무리에 하나인 `[x, y, z]`. 0이나 제곱이 넘치는 크기만 아니면 길이는 자유 |
| `particle_charge` | `flow.particles3d`: `electric_field`가 있으면 꼭 주고, 없으면 거부합니다 |

메시 밖의 출발점은 장을 풀기 전에 무리 이름과 그 안의 번호를 밝혀 거부합니다.

## 벽

`wall_actions`는 경계에 `"escape"`(그곳으로 나감), `"stop"`(그곳에 멈춤), `"reflect"`(속력을 지키며 튐, 광선에는 거울) 가운데 하나를
줍니다. **나머지 바깥 면은 모두 닿은 것을 내보내며**, 메시 태그마다 `I-DEFAULT-BOUNDARY`로 알립니다. 메시 면을 함께 갖는 두
이름은 거부합니다.

## 시각

광선에는 시각이 없습니다. `study`는 기본값인 `{"type": "single"}`입니다. 입자의 `study`는 출력 시각을 담은 `{"type": "transient", "time": {...}}`이고 첫 시각이 출발입니다. 두 시각 사이를
`steps_per_interval`(없으면 1)개의 같은 단계로 나눕니다. 경로는 출력 시각에만 저장하지만 벽은 가는 길의 정확한 점에서
만납니다. 그래서 도착 시각은 출력 시각을 어디에 두는지에 달려 있지 않습니다.

**기본값인 한 단계는 너무 거칠 때가 많습니다.** 매끈한 장에서는 2차 정확도이지만, 푼 전기장은 사면체마다 값이 뛰므로 그
오차는 단계에 비례해서만 줄어듭니다. 전하의 가장 거친 단계가 다음에 해당하면 `steps_per_interval`에
`W-TRACE-LIMITED`를 내고 줄 단계 수를 알려 줍니다.

- 자기장 둘레로 0.1 rad보다 많이 돕니다. 이 한계에서 한 바퀴에 회전 반지름의 약 0.5 %, 0.5 rad에서 12 %가 어긋나고,
  3 rad에서는 반지름보다 크게 어긋납니다.
- 또는 푼 전기장에서 속도가 가장 큰 속력의 0.05보다 많이 바뀝니다. 비유전율 1과 4인 두 층을 정지 상태에서 지나는 전자는
  이 한계에서 도착 속력이 약 1.5 % 안에서 맞고, 0.4가 바뀔 때는 9 % 틀렸습니다. 균일한 전기장은 단계와 상관없이
  정확합니다.
- 또는 전하의 에너지(운동 에너지와 위치 에너지의 합)가 경로를 따라 가장 큰 운동 에너지의 0.03보다 많이 변합니다. 푼
  정전기장에서는 자기장이 있든 없든 이 값이 변하지 않아야 합니다. 한 단계가 얇은 층을 건너뛰면 변합니다. 장은 단계마다
  가운데에서 한 번 읽으므로, 그런 점이 하나도 놓이지 않은 층은 느끼지 못합니다. 이 한계는 첫 경우들을 잰 뒤에 정했습니다.
  층을 놓친 실행은 0.07~0.34, 온전한 실행은 0.02까지였습니다. 그 사이에서는 층을 놓쳐 도착 속력이 1.4 % 틀린 경우는 알리지
  않았고 1.8 % 틀린 경우는 알렸습니다.

이 한계는 틀린 경로를 잡는 것이지 모든 정확도 손실을 잡지는 않습니다. 한 단계가 전하가 지나는 **가장 얇은 층보다 짧은**
실행과 비교하십시오(한 단계의 길이는 속력 곱하기 출력 간격 나누기 `steps_per_interval`). 단계를 두 배로 늘리는 것만으로는 놓친
층이 드러나지 않습니다. 비유전율 1000인 두 층 사이의 진공 0.4 mm를 1, 2, 3, 5단계로 지나게 하자 답은 서로 같았지만 도착
속력이 13.6 % 작았습니다. 이 에너지는 추적한 비상대론 운동의 것입니다. 엔진의 한계인 빛의 속력의 10분의 1에서는 비상대론
운동 에너지 자체가 약 0.8 % 어긋나며, 이 검사로는 보이지 않습니다. 정전 렌즈를 지날 때처럼 들어간 곳과 같은
전위로 나오는 경로도 보이지 않으니, 각이 중요하면 더 고운 실행과 비교하십시오. 항력을 받는 구에는 이런 알림이 없습니다. 항력이 운동에서
에너지를 빼앗으므로 에너지로는 알 수 없고(아래의 `check_steps`는 쓸 수 있습니다), 항력 자체는 정확히 적분합니다. 검토한 전단 유동에서는 한 단계일 때 1 mm에 2 µm, 열 단계일 때 0.1 µm
어긋났습니다. `steps_per_relaxation_time`을 보고 같은 방법으로 늘려 보십시오.

**`"check_steps": true`**는 전하나 구를 모든 단계를 반으로 줄여 한 번 더 추적합니다. 비용은 모두 세 배입니다. 요약에 `largest_half_step_change`를,
필드에 `half_step_change`를 넣고, 자기 크기([재는 법](../galerkin/particle_tracing.md#한계))의 2 %보다 많이 움직인 경로가 있으면 `W-TRACE-LIMITED`를 하나 더 냅니다. 이
열쇠가 없으면 요약과 로그에 단계를 확인하지 않았다고 적습니다. 두 실행이 모두 건너뛰는 얇은 층은 보지 못하며, 푼 장 속의 전하에서는 위의
에너지가 그것을 봅니다.

## `em.charged_particles3d`: 장

- **`prescribed_electric_potential`**: `{경계: 전위}`. 같은 경계를 가진 [`em.electrostatics3d`](em_electrostatics3d.md)
  문서와 똑같이 풉니다. 공유 절점 규칙, 나머지 면의 절연, 재료의 `relative_permittivity`(없으면 1), 절점 100,000개 한도가
  모두 같습니다. 전위가 다른 두 경계가 절점을 함께 가지면 그곳의 전기장은 요소 크기에 반비례해 커지므로, 가장 큰 전기장과
  모서리 가까이 지나는 입자의 궤적은 메시의 값입니다. 나중에 적은 경계에 `W-POTENTIAL-JUMP`가 붙습니다. 두 경계 사이에 틈을
  두십시오.
- **`electric_field`**: 대신 쓰는 균일한 `[x, y, z]`. 둘을 함께 쓸 수 없습니다.
- **`magnetic_flux_density`**: 균일한 `[x, y, z]`.
- 셋 다 없으면 입자는 똑바로 날아갑니다.

비유전율은 푼 장의 모양에만 들어가고, 재료가 입자를 늦추지는 않습니다. 받지 않는 것: 문서로 푼 자기장, 공간 전하, 중력,
유동. 그런 장에는 배열과 함수도 받는 [galerkin을 직접](../galerkin/particle_tracing.md) 쓰십시오.

## `flow.particles3d`: 유동과 힘

```json
"beads": {
  "type": "flow.particles3d",
  "flow_model": "stokes",
  "prescribed_velocity": {"z0": ["0 m/s", "0 m/s", "2 mm/s"], "left": ["0 m/s", "0 m/s", "0 m/s"], "...": "..."},
  "releases": {"beads": {"grid": {"...": "..."}, "initial_velocity": ["0 m/s", "0 m/s", "0 m/s"],
                         "particle_diameter": "20 um", "particle_density": "2500 kg/m^3"}},
  "gravitational_acceleration": ["0 m/s^2", "-9.81 m/s^2", "0 m/s^2"],
  "wall_actions": {"bottom": "stop"},
  "steps_per_interval": 100
}
```

- **`flow_model`**: `"stokes"`나 `"navier_stokes"`. 경계마다 `prescribed_velocity`와 선택으로 `traction`을 줍니다. 같은
  경계 자료를 가진 [`flow.stokes3d`나 `flow.navier_stokes3d`](flow3d.md) 문서와 똑같이 풀고, 미지수 300,000개 한도도
  같습니다. 입자는 그 풀이의 메시에서 P2 유속을 따라 움직입니다.
- **`advection_velocity`**: 대신 쓰는 균일한 `[x, y, z]`. `[0, 0, 0]` m/s는 멈춘 유체입니다. 둘을 함께 쓸 수 없습니다.
- **유체**: 영역마다 재료가 `dynamic_viscosity`와 `mass_density`를 주며, 모든 영역에서 값이 같아야 합니다.
- **`drag_law`**: `"schiller_naumann"`(없을 때, Re ≤ 1000)이나 `"stokes"`.
- **`gravitational_acceleration`**: `[x, y, z]`, 부력을 함께 셈합니다. 없으면 중력이 없습니다.
- **`electric_field`**: 균일한 `[x, y, z]`. 이때는 무리마다 `particle_charge`를 줍니다.

결합은 한 방향입니다. 입자는 유동에도 서로에게도 영향을 주지 않습니다. 부가 질량은 셈하지 않으므로 유체보다 가벼운 입자는
거부하고, 밀도가 유체의 10배에 못 미치면 경고합니다. 받지 않는 것: 자기장, 푼 전기장, 유체의 체적력.

**푼 유동은 층류입니다.** 곧은 원형이나 직사각형 덕트이면 그 Reynolds 수 ρ v D_h / μ(풀린 평균 속도)가 요약의 `duct_flow`에
있고, 2300을 넘으면 `W-LAMINAR-LIMIT`이 물리 항목에서 실제 흐름은 흔히 난류이며 입자의 경로가 추적한 것과 다를 수 있다고
경고합니다. [`flow.navier_stokes3d`](flow3d.md#곧은-덕트의-레이놀즈-수)와 같은 판정이고 같은 수입니다. 다른 꼴은 판정하지
않습니다([층류 한계가 판정하지 않는 것](flow2d.md#층류-한계가-판정하지-않는-것)). 검사 자체가 실패하면 물리 항목의 `W-CHECK-FAILED`가 그렇다고 알리고 경로는 그대로입니다.
**`"stokes"` 유동은 뺀 관성을** [`flow.stokes3d`](flow3d.md) 문서와 같은 방식, 같은 수로 판정합니다(요약의 `inertia_check`).
0.0447을 넘으면 `W-CREEPING-INERTIA`가 흐름이 1 % 넘게 어긋날 가능성이 크다고 하고 `"flow_model": "navier_stokes"`를 쓰라고
합니다. 배포한 침강 덕트에서 `"stokes"`와 `"navier_stokes"` 유동은 덕트 Reynolds 수 2에서 입자를 많아야 0.022 mm, 10에서
0.045 mm, 30에서 0.078 mm 떨어뜨리고, 입자는 평균 3.3, 1.05, 0.64 mm 움직입니다. 경고는 덕트 Reynolds 수 8(0.0388, 조용)과 10(0.0485) 사이에서 시작합니다.

## `em.rays3d`: 매질

```json
"rays": {
  "type": "em.rays3d",
  "surface_normals": "smooth",
  "releases": {"bundle": {"grid": {"...": "..."}, "ray_direction": [0, 0, 1]}},
  "wall_actions": {"z1": "stop"}
}
```

- **굴절률**: 영역마다 재료가 1 이상의 실수 하나로 `refractive_index`를 줍니다. `"physmat:vacuum"`은 1입니다. 광선은 영역
  안에서 곧고, 굴절률이 바뀌는 곳에서 Snell 법칙으로 꺾이며, 꺾일 수 없으면 전반사합니다. 메시 밖에는 매질이 없습니다.
  나가는 광선은 안에서 갖던 방향 그대로 나갑니다.
- **`surface_normals`**: `"facet"`(없을 때)은 평평한 메시 면에서 굴절하며 평면에서는 정확합니다. `"smooth"`는 꼭짓점 법선을
  보간하며 곡면에 씁니다. 광선이 `"facet"`으로 굽은 면을 만나면 `W-TRACE-LIMITED`를 냅니다. 실제 평면이
  얕은 각으로 만나는 곳에서도 나오는데, 그때는 `"facet"`이 맞습니다.
- **`maximum_path_length`**: 나갈 길을 못 찾는 광선을 끝낼 길이. 없으면 메시 대각선의 100배입니다.

받지 않는 것: 분산 모델, 복소·분포 굴절률, 형상의 정확한 법선, 편광, 진폭, 부분 반사. 분포 굴절률과 정확한 법선에는
[galerkin을 직접](../galerkin/ray_tracing.md) 쓰십시오.

## 메시를 만들기 전에 확인하는 한도

입자나 광선 10,000개, 저장 점(입자 × 출력 시각) 2,000,000개, 단계(`steps_per_interval` × 구간 수) 100,000개입니다. 더 큰 문서는
그렇게 만든 키에서 거부합니다(`E-DOMAIN`).

## 결과

`result_format`은 `em.charged_particles3d-result-v1`(`field_layout` `tracing3d-charged-particles-v1`)이나
`flow.particles3d-result-v1`(`tracing3d-drag-particles-v1`)이고, 아래의 광선은 `em.rays3d-result-v1`
(`tracing3d-rays-v1`)입니다. P는 입자 수, S는
출력 시각 수, N은 절점 수, T는 사면체 수, E는 모서리 수입니다.

| 배열 | 모양 | 뜻 |
|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | 메시 |
| `electric_potential`, `electric_field` | (N,), (T, 3) | 푼 장. 풀었을 때만 있음 |
| `advection_velocity`, `pressure`, `edges` | (N + E, 3), (N,), (E, 2) | 푼 유동. 절점 다음에 모서리 중점 |
| `release_index` | (P,) | 입자마다 속한 무리, 요약 `release_names`의 번호 |
| `time` | (S,) | s |
| `position`, `velocity` | (S, P, 3) | m, m/s. 끝난 뒤에는 마지막 상태를 되풀이 |
| `final_status` | (P,) | 어떻게 끝났는지, 요약 `statuses`의 번호 |
| `arrival_boundary` | (P,) | 도착한 곳, `boundary_names`의 번호. 도착하지 않았으면 −1 |
| `end_time` | (P,) | s |
| `reflection_count`, `final_tetrahedron` | (P,) | |
| `step_velocity_change` | (P,) | 전하: m/s, 한 단계에 전기장으로 속도가 가장 크게 바뀐 크기 |
| `step_rotation` | (P,) | 전하: rad, 한 단계에 자기장 둘레로 가장 크게 돈 각, 단계가 얼마나 잘았는지 |
| `steps_per_relaxation_time` | (P,) | 구: 항력 완화 시간 하나에 든 단계 수의 최솟값. 항력은 정확히 적분하므로 1보다 작아도 안정하며, 속도 차이가 처음 생기는 과정을 나누어 보지 못했다는 뜻입니다 |
| `particle_reynolds_number` | (P,) | 구: 유체와의 속도 차이로 셈한 가장 큰 레이놀즈 수 |

광선은 메시, `release_index`, `final_status`, `arrival_boundary`, `reflection_count`, `final_tetrahedron`을 위와 같이
저장하고 다음을 더합니다:

| 배열 | 모양 | 뜻 |
|---|---|---|
| `position`, `ray_direction` | (P, 3) | 끝점(m)과 그곳의 단위 방향 |
| `path_length`, `optical_path_length` | (P,) | m. 뒤의 것은 굴절률을 광선을 따라 적분한 값 |
| `refraction_count` | (P,) | 굴절한 면의 수. 전반사와 거울은 `reflection_count` |
| `facet_normal_count` | (P,) | `"smooth"`에서 면 자신의 법선을 대신 써야 했던 면의 수 |
| `path_position`, `path_offsets` | (V, 3), (P + 1,) | 모든 경로의 꼭짓점. 광선 k는 `path_offsets[k]:path_offsets[k+1]` 행 |

요약의 `arrivals`는 경계마다 벽 동작, `stopped`와 `escaped` 개수, `arrival_time`과 `arrival_speed`(광선은
`optical_path_length`)의 최소·평균·최대를 줍니다. **아무것도 도착하지 않은 곳에서는 0이 아니라 `null`입니다.** `count_by_status`는 끝난 방식마다 세고,
`count_not_arrived`는 벽에 닿지 못한 입자를 셉니다:

| 상태 | 뜻 |
|---|---|
| `completed` | 입자: 마지막 출력 시각에 아직 안에 있음 |
| `stopped`, `escaped` | 벽에 도착 |
| `path_limit` | 광선: `maximum_path_length`에 이름(경고 없음) |
| `interaction_limit` | 광선: 갇힌 광선처럼 면을 1,000번 만남 |
| `reflection_limit` | 입자: 한 단계에 100번 넘게 튐 |
| `speed_limit` | 전하: 빛의 속력의 10분의 1을 넘으려 함. 그 위에서는 풀이가 맞지 않음 |
| `lost` | 메시를 따라가지 못함 |

마지막 넷에는 엔진의 경고가 따릅니다. 속도 차이가 항력 법칙의 범위를 벗어나거나, 밀도비가 10보다 작거나, 매끈한 법선을
면의 법선으로 바꿔야 했을 때도 경고합니다. 엔진 경고는 하나마다 물리 항목의 `W-TRACE-LIMITED` 진단 하나가 되어 요약과
`log.txt`에 남으며, 해당하는 첫 경로의 무리 이름과 번호를 밝힙니다.

Studio는 이 문서를 열어 실행하고 시각에 따른 경로를 전용 화면에 그립니다. 문서를 고치지는 않습니다:
[입자와 광선](workspace.md#입자와-광선).

## 검증

[공개된 문제를 문서로 풀기](verification_documents.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

구현 전에 등록했습니다. `tests/simcase/test_tracing3d.py`.

| 확인 | 한계 | 측정 |
|---|---|---|
| 추적한 모든 배열을 시험이 따로 만든 인수로 엔진을 직접 부른 결과와 비교: 푼 장, 균일장, 직교장, 장 없음, 무리 둘, 영역 둘, meshloom 경로의 이름 붙은 구, Stokes·Navier–Stokes(모서리 사면체를 나눈 메시)·균일 유동, 판·두 거울 사이·메시로 만든 구를 지나는 광선 | 비트 단위로 같음 | 같음 |
| 푼 장과 `em.electrostatics3d`·`flow.stokes3d`·`flow.navier_stokes3d` 문서 | 비트 단위로 같음 | 같음 |
| 두 판 사이의 비행 시간, s = a t²/2 | 1e-6 | 1.3e-8 |
| 41개 시각의 사이클로트론 반지름 m v/(q B) | 1e-10 | 4.4e-15 |
| Stokes 침강 속도 (ρp − ρf) g d²/(18 μ) | 1e-10 | 1.1e-16 |
| 같은 문서를 mm, µm, m로 쓴 결과 | 균일 1e-12, 푼 장 1e-9 | 0, 0 |
| 판의 두 면에서 Snell 법칙: 나가는 점(20 mm 기준), 방향, 광로 길이 | 1e-12 | 1.7e-16, 1.9e-17, 0 |
| 두 유전체 층, E₁ = V/(d₁ + d₂ ε₁/ε₂) | 1e-10 | 1.3e-14 |
| 도착 표와 배열에서 다시 센 값, 개수의 합은 P | 정확히 같음 | 같음 |
| 거부의 코드와 경로, 메시 전 크기 거부 | 전부 | 전부 |
| 푼 유동의 층류 한계(2027-01-02, `tests/simcase/test_laminar_limit_carried_flows.py`): 침강 덕트의 점성을 1–5000으로 나눔(Re 2–10,000), `"stokes"`와 `"navier_stokes"`, 같은 흐름의 `flow.stokes3d` / `flow.navier_stokes3d` 문서와 견줌 | 같은 코드와 Reynolds 수; 2300 위에서 조용한 것 없음 | 비트까지 같음; 2400부터 경고, 2300.0에서는 없음 |
| 같은 것: 기존 시험과 배포 예제; 더한 시간 | 새 경고 없음, 배열 비트 그대로; 실행의 1 % 아래 | 새 경고 0, 배열 같음; 1.6 s 중 2.8 ms(0.17 %) |
| `"stokes"` 유동의 느린 흐름 관성을 `flow.stokes3d`처럼 판정 | 점성 / 1, 43, 1150, 1200에서 같은 수와 코드 | 비트까지 같음 |
| `"stokes"` 유동의 느린 흐름 관성: 그 비용 | 더한 시간이 실행의 1 % 아래 | 1.6 s 중 50 ms(3.1 %): **등록, 미충족**. 그래도 넣었으며, 등록의 "미충족이면 넣지 않음"에서 벗어납니다: 검사는 실행마다 0.05 s이고, 없으면 Stokes 유동의 경로가 말없이 달라집니다 |

유리구(n = 1.5, 반지름 5 mm)는 메시를 메셔가 만들기 때문에 한계 없이 보고만 합니다. 축에서 2.8 mm 안의 광선 16개가 중심
뒤 10 mm 평면에서 정확한 광선과 떨어진 거리의 rms입니다.

| `mesh.element_size` | 사면체 | `"facet"` | `"smooth"` |
|---|---|---|---|
| 2 mm | 2,579 | 772 µm | 85 µm |
| 1.4 mm(예제) | 6,747 | 373 µm | 57 µm |
| 1 mm | 16,964 | 251 µm | 23 µm |

**초점을 볼 때의 정확도.** 같은 유리구에, 주어진 반지름의 둥근 빔 안에 퍼뜨린 광선 60개를 넣었습니다. 초점은 광선들이
자기 중심에서 떨어진 거리의 rms가 가장 작은 평면입니다. 정확한 광선의 초점은 세 빔에서 구 중심 뒤 7.486, 7.444,
7.270 mm이고, 그곳의 점 크기는 0.2, 1.9, 16.0 µm입니다(유리구 자체의 구면 수차). `"smooth"` 법선의 결과:

| `mesh.element_size` | 초점 위치 오차, 빔 0.5 / 1 / 2 mm | 초점 거리에 대한 비 | 점 크기, 빔 0.5 / 1 / 2 mm |
|---|---|---|---|
| 2 mm | −173 / −165 / −169 µm | 2.2–2.3 % | 0.8 / 3.5 / 17.2 µm |
| 1.4 mm | −55 / −82 / −93 µm | 0.7–1.3 % | 0.7 / 2.8 / 18.0 µm |
| 1 mm(반지름의 5분의 1) | −32 / −36 / −44 µm | 0.4–0.6 % | 0.5 / 2.0 / 16.3 µm |

그러므로 요소가 반지름의 5분의 1이면 초점 위치는 0.6 % 정도까지 읽고, 점 크기나 수차는 2 µm 정도보다 작게 읽지
마십시오. 세 메시는 정확한 점 크기에 0.1~2 µm를 더합니다. 초점은 어느 메시에서나 짧게 나왔습니다. **`"facet"` 법선으로는 곡면의 초점을
볼 수 없습니다.** 같은 메시에서 점 크기가 158~488 µm이고 초점이 0.2~2.2 mm 짧습니다. 마이크로미터보다 작은 것을 볼 때는
[galerkin](../galerkin/ray_tracing.md)에 정확한 법선을 주십시오. 이것은 유리구 하나에서 잰 값이며 다른 모양의 한계가
아닙니다.

엔진 자체의 물리는 엔진 문서에서 검증합니다: [입자](../galerkin/particle_tracing.md#검증),
[광선](../galerkin/ray_tracing.md#검증).
