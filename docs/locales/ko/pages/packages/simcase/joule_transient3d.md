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
| `physics.<name>.iteration` | 필수: `temperature_tolerance`(K, 필수), `relaxation_factor`(0.5), `relative_tolerance`(1e-10), `iteration_limit`(100), `joule.temperature2d`와 같음; Picard만 |
| `materials.<m>.electrical_conductivity` | 상수, 또는 `{"model": "linear_resistivity", "reference_conductivity", "reference_temperature", "resistivity_temperature_coefficient", "valid": {"temperature": [lo, hi]}}`: σ(T) = σ_ref / (1 + α (T − T_ref)) |
| `materials.<m>.volumetric_heat_capacity` | 모든 영역에, J/(m³ K); 필수 |

완전히 단열된 물체도 받습니다(고정 온도나 대류가 필요 없음). `joule.steady3d`의 거부에 더해 이름을 밝혀 거부합니다:
study 시간이 아닌 창 끝, `initial_temperature`와 다른 고정 온도(균일하게 시작함), 모델의 `valid.temperature` 밖의
`initial_temperature`, `volumetric_heat_capacity`가 없는 재료, `iteration.method`, `transient`가 아닌 study, 그리고
겹치는 면에 서로 다른 고정 전위 이름과 열유속·대류 이름(두 필드를 한 메시에서 풀며, 면마다 이름이 하나임). 모델의
검사는 `joule.temperature2d`와 같습니다(범위 밖 기준 온도는 `E-OUTSIDE-VALID`).

## 결과

`summary.json`의 `result_format`은 `joule.transient3d-result-v1`, `field_layout`은
`joule3d-p1-node-tet-regions-history-v1`입니다. 열 이력은 `thermal.transient3d`의 키와 모양을 써서, 읽는 쪽 하나가
두 종류를 모두 다룹니다.

- study 시간마다(S개): `time`, `minimum_temperature`, `maximum_temperature`, `stored_heat`, 그리고
  `minimum_temperature_location` / `maximum_temperature_location`(`{"node", "position", "regions"}`의 목록);
- 구간마다(S − 1개, W, 구간 끝): `generated_heat_rate`, `heat_storage_rate`, `outward_heat_rate`,
  `outward_heat_rate_by_boundary`(`prescribed_temperature`, `inward_heat_flux`, `convection` 이름마다),
  `outward_reaction_heat_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate`,
  `heat_rate_imbalance`, `relative_conservation_residual`;
- `insulated`, `prescribed_nodes`, `reaction_sign`, `outward_sign`, `balance_equation`, `stored_heat_definition`,
  `save_fields`.

전기 값은 `balance`에 구간마다 하나씩 있습니다: `electric_on`(1 또는 0), 고정 전위 이름마다 `inward_current`(A,
모델 안쪽이 양), `inward_electric_power`와 `joule_power`(W), `iteration_count`, 그리고 이름이 정확히 둘일 때
`interval_index`(켜진 구간)와 그 구간의 `potential_difference`(V), `resistance`(Ω). `totals`에는
`stored_heat_change`, `joule_energy`, `outward_heat`(J, 구간에 걸친 합), `energy_imbalance`,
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

함께 검사(미리 정한 기준 없음): 막대가 데워지면서 전류가 줄어듦; JH7 실행마다 에너지 잔차 ≤ 1e-9(측정 ≤ 3.6e-14);
창 `["0 s", "1 s"]`에서 구간 여덟 개 가운데 마지막 넷은 전류도 Joule 전력도 없고 단열 막대의 저장 열이 그대로임;
`z0`를 300 K로 고정하고 `z1`에서 대류하는 막대가 에너지 수지를 맞추고 경계별 나가는 비율의 합이 전체와 같음.

측정만: 두 층 막대(10 S/m와 산화물 층, 각 0.1 m, h = 0.025 m, 구간 네 개)는 전도도 비 1e21(측정한 가장 큰 비)까지
실행되고 전류가 직렬 공식과 1e-14로 맞습니다. 이는 산화물이 기준 단자에서 먼 끝에 있을 때이고, 산화물이 기준 단자 옆에 있으면 측정한 막대(10 S/m, 0.1 m)에서 비 약
1e5부터 실패합니다. 이름을 밝혀 거부합니다. 1e6부터는 비 문구로, 그 아래에서는 전력 수지 문구로 거부합니다. 에너지 잔차는 Joule 전력이 300 K의 저장 열에 비해 작아질수록
커집니다(1e-2 S/m에서 4.8e-13, 1e-5 S/m에서 1.3e-8, 1e-10 S/m에서 2.2e-4, 1e-12 S/m에서 6.4e-2, 1e-15 S/m부터
1.0. 거기서는 Joule 에너지가 저장 열의 반올림 오차에 묻힙니다). galerkin의 수지 검사가
실패하면 [`joule.steady3d`](joule_steady3d.md#검증)의 이름 붙은 문구로 거부하고, 그 밖의 galerkin 오류는 물리 항목을
밝힌 galerkin의 `ValueError`입니다.

### 독립 참조: 같은 메시 위 scikit-fem

`tests/simcase/test_crosscheck_skfem_joule3d_transient.py`는 `simcase.run`으로 실행한 이 종류를 같은
메시 위 scikit-fem과 비교합니다. 검사는 측정 전에 정했습니다. scikit-fem이 전기 연산자와 열
연산자(일관 열용량, 강성, 대류 면 항)를 조립합니다. 시험이 후방 오일러, 구간 중점 기준 창, 그리고
|ΔT| ≤ 1e-12 K, 상대 σ 변화 ≤ 1e-13까지 도는 감쇠 없는 자체 Picard를 실행합니다. 엔진은 문서의
허용 오차(1e-10 K, 1e-10)로 실행합니다. 계수는 문서에서 가져오고 면은 좌표로 찾습니다. 코드 대
코드 검사이며 수렴 근거가 아닙니다.

| 경우 | 판정(1e-9) | 결과 |
|---|---|---|
| XJT1: 0.1 m 카드 2, 상수 σ 100 / 1 S/m, z0 300 K, z1 대류, 창 [0, 0.5] s와 꺼진 구간 둘 | T 이력, 구간별 V와 줄 발열 밀도, 단자 전류, 저장 열, 발생·대류·반력 열전달률 | 통과(2.7e-10 이하) |
| XJT2: 이 페이지 맨 위의 단열 σ(T) 막대 | 같은 양 | 통과(2.0e-11 이하) |

가장 큰 판정 값인 XJT1 반력 열전달률(발생 열의 2.7e-10)은 300 K에서 열용량 항 M/dt · T의
차이입니다. 고정 노드에서 이 항의 합은 3.7e8 W이고 줄 발열은 31.75 W로, 카드를 2.2e-5 K만
올립니다. 이 항의 반올림 오차만으로도 발생 열의 약 2.5e-9까지 생길 수 있으므로, 그 비에 둔 1e-9
기준은 이 양 자체의 하한보다 낮았습니다. 그 결과 뒤의 결정으로, 고정 온도 면이 있는 경우의 반력
기준은 구간마다 |ΔR| ≤ max(1e-9 · 최대 발생 열, 10 ε S)입니다. S는 참조 행렬로 계산한, 고정
노드 행에서 잔차 항들의 절댓값 합입니다. XJT1은 이 허용치의 7.4e-3을 씁니다. 옛 비는 계속
보고합니다. 다른 XJT1 값은 1.4e-13 이하입니다. 보고만 하는
값: 가장 큰 상승에 대한 이력 차이(XJT1 2.7e-7, 작은 상승 위의 같은 반올림 오차; XJT2 1.7e-11),
각 도구가 저장한 σ를 자기 끝 온도의 모형과 비교한 값(엔진 2.2e-11, 상대 허용 오차 안;
scikit-fem 8.5e-14), Picard 반복 수(기본 완화 0.5의 엔진 14에서 31, scikit-fem 2에서 11). 대류가
있는 두 층 σ(T) 경우는 이 종류의 시험에 정의가 있을 때만 하기로 등록했고, 정의가 없어 실행하지
않았습니다.

## 한계

- 균일한 초기 온도 하나, 그리고 모든 고정 온도는 그와 같음.
- 전압은 구간마다 일정합니다(중점에서 취함). 전환 시각을 `study.time`에 넣으십시오. 창은 모든 고정 전위를 함께
  켜고 끕니다.
- σ(T)는 `linear_resistivity` 모델만이고, 결합은 Picard입니다(Newton 없음).
- **도체 옆의 절연체(측정, 기준 없음):** 검증 절의 두 층 막대는 산화물이 기준 단자에서 먼 끝에 있을 때 전도도 비
  1e21까지 실행되고 전류가 직렬 공식과 1e-14로 맞습니다. 산화물이 기준 단자 옆에 있으면 측정한 막대(10 S/m, 0.1 m)에서
  비 약 1e5부터 실패합니다. 이름을 밝혀 거부합니다. 1e6부터는 비 문구로, 그 아래에서는 전력 수지 문구로 거부합니다. 실행될 때는
  Joule 전력이 저장 열에 비해 작아질수록 에너지 잔차가 커집니다: 1e-2 S/m에서 4.8e-13, 1e-5 S/m에서
  1.3e-8, 1e-10 S/m에서 2.2e-4, 1e-12 S/m에서 6.4e-2, 1e-15 S/m부터 1.0. 그런 실행의 에너지 수지는 저장 열의 반올림
  오차에 묶인 것으로 읽으십시오. 약 1e-11 S/m 아래에서는 아무 정보도 주지 않으며, 실행은 거부되지 않습니다. 정상
  종류의 "약 1e6"은 그 세 층에서 측정한 것이며 여기에 그대로 적용되지 않습니다. 기준 단자는 번호가 가장 작은 고정
  전위 노드를 가진 단자이며 사용자가 고르지 않습니다.
- [`joule.steady3d`](joule_steady3d.md#한계)의 한계가 적용됩니다. Studio는 이 종류를 열지 않고, `simcase export`는
  이 배치를 거부합니다.
