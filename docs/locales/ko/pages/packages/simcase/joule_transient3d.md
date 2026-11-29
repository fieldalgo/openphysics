# 3D 구성 요소의 과도 Joule 가열(`joule.transient3d`)

[English](../../../../../packages/simcase/joule_transient3d.md) | **한국어**

[문서 홈](../../index.md)

`joule.transient3d`는 형식 0.3 문서에서 버전 1 형상 블록의 `3d` 구성 요소 하나에 대해, 직류 전도
−∇·(σ(T)∇V) = 0으로 가열되는 과도 열전도 C ∂T/∂t − ∇·(k∇T) = J·E를 풉니다. 전기 전도도는 온도에 따라 바뀔 수
있고([`joule.temperature2d`](electric_joule.md#재료-영역-온도-의존-joule-가열)의 `linear_resistivity` 모델), 구간마다
음함수로 풉니다. galerkin의 [`solve_transient_joule_heat_3d`](../galerkin/transient_joule_heat3d.md)가 구간 끝 온도와
σ가 안정될 때까지 전기 풀이 하나와 열 단계 하나를 Picard 반복으로 되풀이합니다. 형상, 메시 경로, 경계 이름과 전기
키는 [`joule.steady3d`](joule_steady3d.md)의 것이고, study와 열 이력은 `thermal.transient3d`의 것입니다. Studio는
아직 이 종류를 열지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Insulated temperature-dependent bar",
  "geometry": {"version": 1, "components": {"bar": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "rod", "thickness": 0.2, "material": "rod"}]}]}}},
  "materials": {"rod": {
    "electrical_conductivity": {"model": "linear_resistivity", "reference_conductivity": "10 S/m",
                                "reference_temperature": "300 K",
                                "resistivity_temperature_coefficient": "0.25 1/K",
                                "valid": {"temperature": ["298 K", "320 K"]}},
    "thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
  "physics": {"joule": {
    "type": "joule.transient3d",
    "prescribed_electric_potential": {"z0": "2 V", "z1": "0 V"},
    "initial_temperature": "300 K",
    "electric_potential_window": ["0 s", "1 s"],
    "iteration": {"temperature_tolerance": "1e-10 K"}}},
  "mesh": {"element_size": "0.025 m"},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.25, 0.5, 0.75, 1, 1.5, 2]}}
}
```

```python
from simcase import Document, run
result = run(Document.load("heater3d.json"))
result.time, result.temperature          # (S,) s와 (S, N) K
result.inward_current()["z0"]            # (S-1,) A, 구간마다 값 하나, 모델 안쪽이 양
result.totals()["relative_energy_residual"]
result.save("out/")
```

`simcase.solve_joule3d(doc, mesh)`는 정상 종류처럼 `build_joule3d_mesh`의 메시에서 `joule.transient3d` 문서를 풉니다.

## 키

[`joule.steady3d`](joule_steady3d.md#키)의 모든 키, 그리고:

| 키 | 뜻 |
|---|---|
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`: 증가하는 시간 둘 이상 |
| `physics.<name>.initial_temperature` | 첫 study 시간의 균일한 온도 하나, K; 필수 |
| `physics.<name>.electric_potential_window` | `["t_on", "t_off"]`, 둘 다 study 시간. 중점이 창 안에 있는 구간은 `prescribed_electric_potential`을 받고, 그 밖의 구간은 모든 고정 전위 면을 0 V로 둡니다(전류도 Joule 열도 없음). 없으면 모든 구간에서 켜짐. |
| `physics.<name>.iteration` | 필수: `temperature_tolerance`(K, 필수), `relaxation_factor`(1, 완화 없음), `relative_tolerance`(1e-10), `iteration_limit`(100), `joule.temperature2d`와 같음; Picard만 |
| `materials.<m>.electrical_conductivity` | 상수, 또는 `{"model": "linear_resistivity", "reference_conductivity", "reference_temperature", "resistivity_temperature_coefficient", "valid": {"temperature": [lo, hi]}}`: σ(T) = σ_ref / (1 + α (T − T_ref)) |
| `materials.<m>.volumetric_heat_capacity` | 모든 영역에, J/(m³ K); 필수 |

완전히 단열된 물체도 받습니다(고정 온도나 대류가 필요 없음). `joule.steady3d`의 거부에 더해 이름을 밝혀 거부합니다:
study 시간이 아닌 창 끝, `initial_temperature`와 다른 고정 온도(균일하게 시작함), 모델의 `valid.temperature` 밖의
`initial_temperature`, `volumetric_heat_capacity`가 없는 재료, `iteration.method`, `transient`가 아닌 study, 그리고
겹치는 면에 서로 다른 고정 전위 이름과 열유속·대류 이름(두 필드를 한 메시에서 풀며, 면마다 이름이 하나임). 모델의
검사는 `joule.temperature2d`와 같습니다(범위 밖 기준 온도는 `E-OUTSIDE-VALID`).

검증에서 다음도 거부합니다: `valid.temperature`가 온도 둘이 아닌 모델(`E-VALUE-FORM`). 실행에서 이름을 밝혀
거부합니다: 실행 중 `valid.temperature`를 벗어나는 모델 온도(`materials.<m>.electrical_conductivity.valid.temperature`에서
`E-OUTSIDE-VALID`, 구간과 이른 온도를 밝힘), 그리고 같은 면을 가리키는 이름 둘(`E-CONTRACT`: `pad.z0 and z0 name the
same faces; …: give the fixed potential and the heat condition under one name.`)이나 겹치는 면을 가리키는 이름 둘.

풀기 전에 다음도 거부합니다: study 시간 200개 초과(`study.time`에서 `E-CONTRACT`), 그리고 이력이 구간 × 노드로
2e6개를 넘는 실행(메시 뒤 `study.time`에서 `E-MESH-ESTIMATE`). 이 한계는 이력을 `thermal.transient3d`가 허용하는
메모리인 약 1.1e9 B 근처로 둡니다. `run`, `summary`, `save`에 걸쳐 (구간, 노드)마다 467 B를 측정했습니다(노드 697개
막대, 구간 64개). 온도 의존 전도도가 `iteration.iteration_limit` 안에 수렴하지 않으면
`physics.<name>.iteration.relaxation_factor`에서 거부합니다(`E-LOOP-DIVERGED`): `The temperature-dependent
conductivity did not converge on interval 0 (midpoint 0.125 s) within iteration_limit 100 (…); lower
iteration.relaxation_factor (now 1), for example to 0.5, or shorten the time step.` 전도도가 상수이면 구간마다 한
번만 풉니다.

## 결과

`summary.json`의 `result_format`은 `joule.transient3d-result-v1`, `field_layout`은
`joule3d-p1-node-tet-regions-history-v1`입니다. 열 이력은 `thermal.transient3d`의 키와 모양을 써서, 읽는 쪽 하나가
두 종류를 모두 다룹니다.

- study 시간마다(S개): `time`, `minimum_temperature`, `maximum_temperature`, `stored_heat`, 그리고
  `minimum_temperature_location` / `maximum_temperature_location`(`{"node", "position", "regions"}`의 목록);
- 구간마다(S − 1개, W, 구간 끝): `generated_heat_rate`, `heat_storage_rate`, `outward_heat_rate`,
  `outward_heat_rate_by_boundary`(`prescribed_temperature`, `inward_heat_flux`, `convection` 이름마다),
  `outward_reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate`,
  `heat_rate_imbalance`, `relative_conservation_residual`([`thermal.transient3d`](thermal_transient3d.md#결과)와
  같은 정의: |imbalance|를 다섯 항 크기의 합으로 나눈 값, 그리고 흐름이 전혀 없는 구간(전압이 꺼지고 물체가 단열됨)에서는
  |imbalance|를 C·Θ/Δt로 나눈 값이며 `conservation_scale`(J, C·Θ)를 보고함). 흐름이 0은 아니지만 아주 작기만 한 구간은
  여전히 그 흐름에 대해 읽습니다: 창 뒤에 h = 1e-9 W/(m² K)로 대류하는 창 막대(2.2e-12 W)는 2e-4까지, 1e-12 W/(m² K)
  (2.2e-15 W)에서는 0.19까지 읽습니다;
- `insulated`, `prescribed_nodes`, `reaction_sign`, `outward_sign`, `balance_equation`, `stored_heat_definition`,
  `save_fields`.

전기 값은 `balance`에 구간마다 하나씩 있습니다: `electric_on`(1 또는 0), 고정 전위 이름마다 `inward_current`(A,
모델 안쪽이 양), `inward_electric_power`와 `joule_power`(W), `iteration_count`, 그리고 이름이 정확히 둘일 때
`interval_index`(켜진 구간)와 그 구간의 `potential_difference`(V), `resistance`(Ω)(두 전위가 같으면 `resistance` 없음). `totals`에는
`stored_heat_change`, `joule_energy`, `outward_heat`(J, 구간에 걸친 합. `stored_heat_change`는 절대 저장 열의 차가
아니라 dt × `heat_storage_rate`의 합이며, 그 차의 반올림 오차는 작은 Joule 에너지보다 클 수 있음), `energy_imbalance`,
`relative_energy_residual`, 그리고 전체 이력의 온도 극값이 있습니다.

`fields.npz`:

| 배열 | 모양 | 단위 | 위치, 시간 축 |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m, —, — | 메시 |
| `time` | (S,) | s | study 시간 |
| `temperature` | (S, N) | K | 노드, `time` |
| `stored_heat` | (S,) | J | 영역 전체, `time` |
| `generated_heat_rate`, `reaction_heat_rate`, `heat_storage_rate`, `residual_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` | (S−1, N) | W | 노드, `time[1:]` |
| `electric_potential` | (S−1, N) | V | 노드, `time[1:]` |
| `current_density` | (S−1, T, 3) | A/m² | 사면체 중심, `time[1:]` |
| `electrical_conductivity`, `joule_power_density` | (S−1, T) | S/m, W/m³ | 사면체 중심, `time[1:]` |
| `iteration_count`, `electric_on` | (S−1,) | — | 구간 |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | 고정 전위 노드(켜진 값) |
| `prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | 고정 온도 노드 |

`simcase export`는 아직 이 배치를 받지 않습니다. `fields.npz`를 읽으십시오.

## 검증

미리 정한 검사 JH7(`tests/simcase/test_joule_transient3d.py`), Linux(2026-11-29)에서 첫 측정:

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| JH7 단열 σ(T) 막대 | 창이 없는 위 문서: 0.05 × 0.05 × 0.2 m, 2 V, σ = 10 S/m / (1 + 0.25 (T − 300 K)), k = 2 W/(m K), C = 1000 J/(m³ K), h = 0.025 m, 2 s 동안 구간 8, 16, 32개를 θ + βθ²/2 = P₀t/(C·Vol)와 비교([기준해](../galerkin/temperature_dependent_heater_3d.md#독립-단열-기준해)) | 구간 32개에서 노드 최대 오차 < 0.02 K; 오차 비마다 > 1.8 | 2.96e-2, 1.51e-2, 7.59e-3 K; 비 1.97, 1.98 |

함께 검사(미리 정한 기준 없음): 막대가 데워지면서 전류가 줄어듦; JH7 실행마다 에너지 잔차 ≤ 1e-9(측정 ≤ 9.6e-16);
창 `["0 s", "1 s"]`에서 구간 여덟 개 가운데 마지막 넷은 전류도 Joule 전력도 없고 단열 막대의 저장 열이 그대로임;
`z0`를 300 K로 고정하고 `z1`에서 대류하는 막대가 에너지 수지를 맞추고 경계별 나가는 비율의 합이 전체와 같음.

측정만: 두 층 막대(10 S/m와 산화물 층, 각 0.1 m, h = 0.025 m, 구간 네 개)는 전도도 비 1e21(측정한 가장 큰 비)까지
실행되고 전류가 직렬 공식과 1e-14로 맞습니다. 이는 산화물이 기준 단자에서 먼 끝에 있을 때이고, 산화물이 기준 단자 옆에 있으면 측정한 막대(10 S/m, 0.1 m)에서 비 약
1e5부터 실패합니다. 이름을 밝혀 거부합니다. 1e6부터는 비 문구로, 그 아래에서는 전력 수지 문구로 거부합니다. 실행될 때 에너지 잔차는 측정한 모든 산화물 전도도(1e-2~1e-20 S/m)에서 ≤ 1.3e-15입니다(Joule 에너지 2e-3~2e-21 J,
저장 열 150 J). galerkin의 수지 검사가
실패하면 [`joule.steady3d`](joule_steady3d.md#검증)의 이름 붙은 문구로 거부하고, 그 밖의 galerkin 오류는 물리 항목을
밝힌 galerkin의 `ValueError`입니다.

## 한계

- 균일한 초기 온도 하나, 그리고 모든 고정 온도는 그와 같음.
- 전압은 구간마다 일정합니다(중점에서 취함). 전환 시각을 `study.time`에 넣으십시오. 창은 모든 고정 전위를 함께
  켜고 끕니다.
- σ(T)는 `linear_resistivity` 모델만이고, 결합은 Picard입니다(Newton 없음).
- **도체 옆의 절연체(측정, 기준 없음):** 검증 절의 두 층 막대는 산화물이 기준 단자에서 먼 끝에 있을 때 전도도 비
  1e21까지 실행되고 전류가 직렬 공식과 1e-14로 맞습니다. 산화물이 기준 단자 옆에 있으면 측정한 막대(10 S/m, 0.1 m)에서
  비 약 1e5부터 실패합니다. 이름을 밝혀 거부합니다. 1e6부터는 비 문구로, 그 아래에서는 전력 수지 문구로 거부합니다. 실행될 때 에너지 잔차는 반올림
  수준입니다(1e-2~1e-20 S/m에서 ≤ 1.3e-15). 정상
  종류의 "약 1e6"은 그 세 층에서 측정한 것이며 여기에 그대로 적용되지 않습니다. 기준 단자는 번호가 가장 작은 고정
  전위 노드를 가진 단자이며 사용자가 고르지 않습니다.
- [`joule.steady3d`](joule_steady3d.md#한계)의 한계가 적용됩니다. Studio는 이 종류를 열지 않고, `simcase export`는
  이 배치를 거부합니다.
