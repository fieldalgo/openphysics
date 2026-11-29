# 3D 구성 요소의 정상 Joule 가열(`joule.steady3d`)

[English](../../../../../packages/simcase/joule_steady3d.md) | **한국어**

[문서 홈](../../index.md)

`joule.steady3d`는 형식 0.3 문서에서 버전 1 형상 블록의 `3d` 구성 요소 하나에 대해 정상 직류 전도
−∇·(σ∇V) = 0을 푼 뒤 정상 열전도 −∇·(k∇T) = J·E를 풉니다. 결합은 한 방향입니다. 사면체마다의 Joule 전력 밀도
J·E가 열 풀이를 가열하고, σ는 온도에 따라 바뀌지 않습니다. 형상, 메시 경로와 경계 이름은
[`thermal.steady3d`](thermal_steady3d.md)의 것이고, 전기 키는
[`joule.steady2d`](electric_joule.md#재료-영역-정상-joule-가열)의 것입니다. 풀이는 같은 메시에서
[`galerkin.solve_steady_electric_3d`](../galerkin/electric_steady3d.md)와 `galerkin.solve_steady_heat_3d`입니다.
Studio는 아직 이 종류를 열지 않습니다.

```json
{
  "openphysics": "0.3",
  "name": "Copper via through a slab (3D Joule)",
  "materials": {
    "slab": {"electrical_conductivity": "1 S/m", "thermal_conductivity": "1 W/(m K)"},
    "copper": {"electrical_conductivity": "100 S/m", "thermal_conductivity": "100 W/(m K)"}
  },
  "geometry": {"version": 1, "components": {"c": {
    "dimension": "3d", "length_unit": "m",
    "domain": {"xmin": -1, "xmax": 1, "ymin": -1, "ymax": 1, "zmin": 0, "zmax": 1},
    "background": {"material": "slab"},
    "features": [{"name": "via", "type": "cylinder", "cx": 0, "cy": 0, "r": 0.3,
                  "zmin": 0, "zmax": 1, "material": "copper"}]}}},
  "physics": {"joule": {
    "type": "joule.steady3d",
    "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
    "prescribed_temperature": {"z0": "300 K"},
    "convection": {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}}},
  "mesh": {"element_size": "0.1 m"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via3d.json"))
result.electric_potential, result.temperature     # 노드마다, V와 K
result.inward_current                             # {"z0": A, "z1": A}, 모델 안쪽이 양
result.balance()["resistance"]                    # 고정 전위 이름이 둘일 때, ohm
result.save("out/")                               # summary.json, fields.npz, model.json, log.txt
```

`simcase.build_joule3d_mesh(document)`는 이 종류가 푸는 메시(`build_thermal3d_mesh`의 메시와 비트 단위로 같음)를
만들고, `simcase.solve_joule3d(doc, mesh)`는 그 메시나 그 메시를 `mesh3d_from_arrays`로 다시 읽은 것에서 풀어
`simcase.run`이 돌려주는 결과를 메시 시간 없이 비트 단위로 같게 돌려줍니다
([이미 있는 메시에서](thermal_steady3d.md#이미-있는-메시에서)).

## 키

| 키 | 뜻 |
|---|---|
| `physics.<name>.prescribed_electric_potential` | `{경계 이름: 전위}`, V. 필수: 하나 이상. |
| `physics.<name>.prescribed_temperature` | `{경계 이름: 온도}`, K |
| `physics.<name>.inward_heat_flux` | `{경계 이름: 열유속}`, W/m², 모델 안쪽이 양 |
| `physics.<name>.convection` | `{경계 이름: {"heat_transfer_coefficient", "ambient_temperature"}}` |
| `materials.<m>.electrical_conductivity` | 재료가 `m`인 모든 영역의 상수 값 하나, S/m, 0보다 큼 |
| `materials.<m>.thermal_conductivity` | 재료가 `m`인 모든 영역의 값, W/(m K) |
| `mesh.element_size` | 필수, `thermal.steady3d`와 같음 |

경계 이름은 그 경로에서 `thermal.steady3d`가 `prescribed_temperature`에 받는 것입니다. extrude 경로에서는 태그,
meshloom 경로에서는 태그, 이름 붙은 경계 선택, provenance 이름 또는 피처 id, builder 경로에서는 태그, 외부 부분
또는 피처 id입니다. 고정 전위가 없는 외부 면은 전기적으로 절연이고, 열 조건이 없는 외부 면은 단열입니다. 이름을
받지 않은 기본 태그는 `I-DEFAULT-BOUNDARY`로 전기 풀이에 한 번, 열 풀이에 한 번 알립니다. 열 풀이에는 고정
온도나 양의 대류 계수가 있어야 합니다.

말로, 코드와 경로를 붙여 거부합니다.

| 경우 | 코드, 경로 | 문구 |
|---|---|---|
| 내부 면의 고정 전위 | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential.<name>` | `Fixed potential needs an outer face; via.z1 is inside.` |
| 면이 노드를 공유하는 고정 전위 이름 둘(실행할 때 메시에서 검사) | `E-CONTRACT`, 두 번째 이름 | `z0 and left share nodes; choose faces that do not touch.` |
| `electrical_conductivity`가 없는 재료 | `E-PROPERTY-MISSING`, `materials.<m>.electrical_conductivity` | `Electrical conductivity is missing for SiO2; an insulator needs a small positive value.` |
| 고정 전위가 없는 연결된 사면체 묶음(실행할 때) | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential` | `The connected group of regions 'via' has no fixed potential.` |
| `heat_source_density` | `E-CONTRACT`, `physics.<n>.heat_source_density` | Joule 문서는 전류로만 가열됨 |
| 0인 상수 전도도 | `E-DOMAIN`, `materials.<m>.electrical_conductivity` | `Electrical conductivity of core is 0 S/m; an insulator needs a small positive value.` |
| 고정 온도도 있는 열유속·대류 이름 | `E-CONTRACT`, `physics.<n>.convection.<name>` | `physics.joule.convection.z0: z0 has a fixed temperature; a convection cannot act on a fully prescribed-temperature face` |

또 거부합니다: 한 면에 `inward_heat_flux`나 `convection` 이름 둘, 온도 의존 전도도 모델, physics 항목의
`electrical_conductivity`나 `thermal_conductivity`, `inward_current_density`와 `inward_current`(아직 받지 않음),
`outward_heat_flux`, `2d` 구성 요소, `{"type": "single"}`이 아닌 study, `results.plots`.

고정 전위가 모두 같으면 답이 뻔한 올바른 문제입니다: 전류도 Joule 열도 없이 풀고,
`physics.<n>.prescribed_electric_potential`에서 `I-NO-CURRENT`를 알립니다(`Every fixed potential is 1 V: no current flows
and nothing is heated.`). 두 Joule 3D 종류가 똑같이 받으므로 0을 지나는 전압 훑기도 실행됩니다.

## 결과

`summary.json`의 `result_format`은 `joule.steady3d-result-v1`, `field_layout`은 `joule3d-p1-node-tet-regions-v1`이고,
형식 0.3 결과가 공유하는 봉투, `mesh_route`, 영역(재료, 사면체, 부피, `electrical_conductivity`,
`thermal_conductivity`), 재료, 주어진 경계 값, 그리고 값 객체로 된 `balance`를 담습니다.

| 키 | 단위 | 뜻 |
|---|---|---|
| `inward_current` | A | 고정 전위 이름마다, 모델 안쪽이 양 |
| `current_imbalance` | A | `inward_current`의 합 |
| `potential_difference`, `resistance` | V, Ω | 고정 전위 이름이 정확히 둘일 때만: 문서 순서로 ΔV = V(첫째) − V(둘째), R = ΔV / `inward_current`(첫째). ΔV = 0이면 `resistance`를 쓰지 않음 |
| `inward_electric_power` | W | Σ V_k I_k, 단자가 공급하는 전력 |
| `joule_power` | W | 사면체에 걸친 ∫ J·E dV |
| `electric_power_imbalance` | W | `inward_electric_power` − `joule_power` |
| `generated_heat_rate` | W | 열 풀이가 받은 노드 Joule 하중 |
| `outward_reaction_heat_rate`, `outward_convective_heat_rate`, `applied_heat_rate` | W | 고정 온도로 나감, 대류로 나감, `inward_heat_flux`로 들어옴 |
| `outward_heat_rate`, `heat_rate_imbalance`, `relative_conservation_residual` | W, W, 1 | 반력 + 대류 − 인가; 그것에서 `generated_heat_rate`를 뺀 값; galerkin의 정규화한 수지 |
| `reaction_heat_rate_by_boundary` | W | `prescribed_temperature` 이름마다, `thermal.steady3d`와 같음 |
| `minimum_temperature`, `maximum_temperature`, `minimum_electric_potential`, `maximum_electric_potential` | K, V | 노드에 걸친 극값 |

`fields.npz`에는 다음이 있습니다.

| 배열 | 모양 | 단위 | 위치 |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | 노드 |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | — | 사면체 |
| `electric_potential` | (N,) | V | 노드 |
| `electric_field`, `current_density` | (T, 3) | V/m, A/m² | 사면체 중심 |
| `electrical_conductivity`, `joule_power_density` | (T,) | S/m, W/m³ | 사면체 중심 |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | 고정 전위 노드 |
| `temperature` | (N,) | K | 노드 |
| `heat_flux` | (T, 3) | W/m² | 사면체 중심 |
| `generated_heat_rate`, `reaction_heat_rate`, `residual_heat_rate`, `outward_convective_heat_rate` | (N,) | W | 노드 |
| `thermal_prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | 고정 온도 노드 |

`simcase export`는 아직 이 배치를 받지 않습니다(지원하지 않는 배치로 거부). `fields.npz`를 읽으십시오.

## 검증

미리 정한 검사 JH1~JH6(`tests/simcase/test_joule_steady3d.py`), Linux(2026-11-29)에서 첫 측정:

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| JH1 비트 동일성 | 위 문서(Joule 문서로 만든 카드 2, builder 경로, 사면체 23,427개)를 `simcase.run`으로, `solve_steady_electric_3d` + `solve_steady_heat_3d` 직접 호출과 비교; `mesh3d_from_arrays`로 다시 읽은 메시에서 `solve_joule3d`도 | V, J·E, T, 단자 전류, 반력 열 비율의 SHA-256이 같음 | 둘 다 같음 |
| JH2 직렬 세 층 | σ = 1, 0.01, 0.5 S/m, 두께 1, 0.5, 1 mm, `z0`–`z1`에 1 V, extrude 경로, h = 0.8과 0.4 mm | 조각별 선형 전위와 노드 최대 \|V_h − V\| ≤ 1e-10 V; I와 ΔV / Σ d_i/(σ_i A) ≤ 상대 1e-9 | 두 크기 모두 통과 |
| JH3a 하나의 공유 조립 | 카드 2, σ_via = 100, σ_slab = 1 S/m, 1 V를 같은 메시에서 k = σ, ΔT = 1 K인 `thermal.steady3d`와 비교 | 상대 ≤ 1e-10 | V와 T − 300 K: 1.2e-12; I와 열 비율: 1.9e-12 |
| JH3b 병렬 공식 | 같은 전류를 ΔV/L (σ_via πr² + σ_slab (A − πr²)) = 31.99 A와 비교 | h = 0.1 m에서 e_I ≤ 1e-2 | 7.5e-3(31.75 A; 다면체 비아) |
| JH4 전력이 들어가는 막대 | z 방향 0.05 × 0.05 × 0.2 m, 2 V, σ = 10 S/m, k = 2 W/(m K), `z0`는 300 K, `z1`은 h = 20 W/(m² K)로 300 K에 대류([기준해](../galerkin/electrothermomechanical_3d.md#독립-기준해)); h = 0.02, 0.01, 0.005 m | I = 0.25 A와 P = 0.5 W ≤ 상대 1e-9; 가장 큰 상승에 대한 노드 최대 온도 오차가 가장 고운 크기에서 ≤ 2 %, 감소 | I와 P는 세 크기 모두 통과; 2.0e-3, 5.9e-4, 1.8e-4 |
| JH5 전력 수지 | 막대 셋과 카드 2 | Σ V_k I_k, ∫ J·E dV, 발생 열, 나가는 열이 상대 ≤ 1e-9로 일치 | 가장 큰 차이 1.8e-13(가장 고운 막대) |
| JH6 거부 | 위의 네 거부와 자체 열원이 있는 Joule 문서 | 문구, 코드, 경로 | 5/5 |

측정만(기준 없음): 아주 작은 전도도의 절연층. h = 0.8 mm의 세 층에서 가운데 층을 σ = 1e-2~1e-6 S/m(전도도 비
1e2~1e6)로 두면 실행되고, 전류가 직렬 공식과 2e-15 안에서, 전력 수지가 5e-11 안에서 맞습니다. σ = 1e-7 S/m
이하에서는 비 1e20까지 galerkin의 전기 전력 수지 검사에서 멈춥니다(`electric solve failed discrete power
balance`). 결과를 쓰지 않습니다. galerkin의 열 수지 수정 뒤 2026-11-29에 측정했습니다. 그 전에는 비 1e4~1e6도 열
수지 검사에서 멈췄습니다. 2026-11-29 전까지 이 실패는 `simcase run`에 맨 `ValueError`로 나왔습니다(`error:
physics.joule (joule.steady3d): electric solve failed discrete power balance`, 종료 상태 1). 이제 이 종류가
이름을 밝혀 거부합니다(`E-CONTRACT`).

- 영역 사이 전도도 비가 1e6 이상일 때, `materials.<전도도가 가장 낮은 재료>.electrical_conductivity`에서:
  `The electrical conductivity ratio between regions is about 1e7 (lower 1 S/m, core 1e-07 S/m); above about
  1e6 the solve does not pass its balance checks. Give the insulator a larger conductivity or treat it as void.`

- 그 비보다 낮은데 전력 수지에서 실패할 때(나쁜 도체가 기준 단자 옆에 있음), 같은 경로에서: `The electric solve did
  not pass its power balance check at a conductivity ratio of about 1e5 (rod 10 S/m, oxide 0.0001 S/m): a poor
  conductor next to the reference terminal can cause this below 1e6. Give the insulator a larger conductivity or
  treat it as void.` (전도도가 하나뿐이면: `… at a single conductivity (lower 1e-12 S/m); report this document.`)
- 열 수지에서 실패할 때, `physics.<n>`에서: `The heat solve did not pass its heat balance check; report this
  document. Joule heat … W against temperatures near 300 K.` galerkin의 열 수지 수정 뒤로는 여기에 이르는 문서가
  알려져 있지 않습니다.

galerkin의 메시지는 거부의 원인으로 이어 붙습니다. 그 밖의 galerkin 오류는 물리 항목을 밝힌 galerkin의
`ValueError`로 지나갑니다. 검사는 `tests/simcase/test_joule_steady3d.py`에 있습니다: 가운데 층 1e-7과 1e-10 S/m에서의
거부; 비 1e2~1e6은 여전히 실행되고 전류가 직렬 공식과 1e-12 안에서 맞음; 모두 1e-12 S/m인 층(300 K 근처에서 Joule
열 약 4e-14 W)이 실행되고 전력 수지가 JH5 기준 안에 있음(측정 3.3e-15); 대체한 열 수지 실패와 전도도 하나에서의
전력 수지 실패를 이름을 밝혀 거부함. `tests/simcase/test_joule_transient3d.py`의 두 층 막대가 비 한계 아래의
거부(1e-4와 1.1e-5 S/m)와 입력으로 1e6인 비(1e-5 S/m)를 봅니다.

## 한계

- σ는 재료마다 상수 하나입니다. 온도 의존 종류는 아직 여기에 없습니다. 결합은 한 방향입니다. J·E가 가열하고
  온도는 σ를 바꾸지 않습니다.
- 단자 전류나 전류 밀도 입력이 없습니다. 고정 전위가 없는 외부 면은 모두 절연입니다. 고정 전위에는 다른 것과
  닿지 않는 면 묶음이 있어야 합니다.
- **도체 옆의 절연체**: 전도도 비 1e6까지는 실행되고 전류가 직렬 공식과 ≤ 2e-15로 맞습니다. 1e7~1e20에서는
  galerkin의 전기 전력 수지를 통과하지 못해 이름을 밝혀 거부합니다(`E-CONTRACT`, 위 문구). 절연 영역의 전도도는
  이웃과 1e6 안으로 두거나 void로 두십시오. "약 1e6"은 세 층의 수치이지 일반적인 한계가 아닙니다. 그 아래에서도
  나쁜 도체가 기준 단자 옆에 있으면 전력 수지에서 실패할 수 있고(위 문구로 이름을 밝혀 거부; [`joule.transient3d`](joule_transient3d.md#한계)의
  두 층 막대는 약 1e5부터 실패), 어느 단자가 기준인지는 사용자가 고르지 않습니다(번호가 가장 작은 고정 전위 노드를
  가진 단자).
- meshloom과 builder 경로는 `thermal.steady3d`처럼 실험 단계입니다. Studio는 이 종류를 열지 않고,
  `simcase export`는 이 배치를 거부합니다.
