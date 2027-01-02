# 3D 구성 요소의 정상 전기 전도(`electric.steady3d`)

[English](../../../../../packages/simcase/electric_steady3d.md) | **한국어**

[문서 홈](../../index.md)

`electric.steady3d`는 형식 0.3 문서에서 버전 1 형상 블록의 `3d` 구성 요소 하나에 대해 정상 직류 전도
−∇·(σ∇V) = 0을 풉니다. 전도만 풉니다. [`joule.steady3d`](joule_steady3d.md)의 전기 풀이에서 열 풀이를 뺀
것입니다. 형상, 메시 경로와 경계 이름은 [`thermal.steady3d`](thermal_steady3d.md)의 것이고, 메시는
`joule.steady3d`가 만드는 메시이며, 풀이는 같은 인자로 부르는
[`galerkin.solve_steady_electric_3d`](../galerkin/electric_steady3d.md)입니다. 형상, 재료, 전위, 메시 블록이
같으면 저장하는 배열이 `joule.steady3d` 문서의 전기 배열과 비트 단위로 같습니다([ES1](#검증)). 명령줄과
Python에서 실행합니다. Studio는 다중물리 쪽에서 3D 사슬의 물리로 실행하며
([작업 공간의 3D 사슬](workspace.md#3d-사슬-전기전도--열--열응력)), 이 유형 하나만으로는 실행하지 않습니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

함께 오는 예제 `electric_strip3d`는 길이 100 mm, 폭 10 mm, 두께 1 mm인 구리 띠의 양끝에 40 mV를 건
것입니다. 전류는 σ A ΔV / L = 232 A, 저항은 0.04 V / 232 A = 0.1724 mΩ, Joule 전력은 9.28 W입니다.

```json
{
  "openphysics": "0.3",
  "name": "A copper strip carries 232 A between two terminals 40 mV apart",
  "geometry": {"version": 1, "components": {"strip": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 1},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "strip", "thickness": 1, "material": "copper"}]}]}}},
  "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m"}},
  "physics": {"dc": {
    "type": "electric.steady3d",
    "prescribed_electric_potential": {"left": "40 mV", "right": "0 V"}}},
  "mesh": {"element_size": "2 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("strip.json"))
result.electric_potential                             # 노드마다, V
result.current_density, result.joule_power_density    # 사면체마다, A/m^2와 W/m^3
result.inward_current                                 # {"left": A, "right": A}, 모델 안쪽이 양
result.balance()["resistance"]                        # 고정 전위 이름이 둘일 때, ohm
result.save("out/")                                   # summary.json, fields.npz, model.json, log.txt
```

`simcase.build_joule3d_mesh(document)`는 이 유형이 푸는 메시를 만들고, `simcase.solve_joule3d(doc, mesh)`는
이 유형의 문서를 그 메시나 그 메시를 `mesh3d_from_arrays`로 다시 읽은 것에서 풀어 `simcase.run`이 돌려주는
결과를 비트 단위로 같게 돌려줍니다([이미 있는 메시에서](thermal_steady3d.md#이미-있는-메시에서), [ES2](#검증)).

## 키

| 키 | 뜻 |
|---|---|
| `physics.<name>.prescribed_electric_potential` | `{경계 이름: 전위}`, V. 필수: 하나 이상. |
| `physics.<name>.preconditioner` | `"diagonal"` 또는 `"amg"`: 큰 모델을 모양과 상관없이 반복으로 풉니다. 없으면 [`joule.steady3d`](joule_steady3d.md#큰-모델을-반복으로-풀기)의 전기 풀이처럼 모양이 정합니다 |
| `materials.<m>.electrical_conductivity` | 재료가 `m`인 모든 영역의 상수 값 하나, S/m, 0보다 큼. 이 항목에 온도를 결합하는 다중물리 문서에서는 `linear_resistivity` 모델이나 physmat 표도 받음([설명](multiphysics_document.md#온도를-따르는-전도도)) |
| `physics.<name>.initial_temperature` | K, 결합된 반복이 시작하는 온도. 그런 반복에서 필수이고, 온도가 결합됐을 때만 받음 |
| `physics.<name>.accept` | `{코드: 까닭}`: 실행의 경고를 확인한 것으로 보아 `run --strict`가 통과합니다. 이 유형의 풀이 자체는 [`W-CONTACT-WITHOUT-AREA`](#변이나-점으로만-닿은-도체)와 [`W-CURRENT-RESOLUTION`](#전류에-비해-거친-메시)을 내고, 굽은 형상의 메시가 `W-CURVED-VOLUME`을 낼 수 있습니다 |
| `mesh.element_size` | 필수, `thermal.steady3d`와 같음 |

경계 이름은 그 경로에서 `joule.steady3d`가 받는 것입니다. extrude 경로에서는 태그, meshloom 경로에서는 태그,
이름 붙은 경계 선택, provenance 이름 또는 피처 id, builder 경로에서는 태그, 외부 부분 또는 피처 id입니다.
고정 전위가 없는 외부 면은 전기적으로 절연이고, 이름을 받지 않은 기본 태그는
`physics.<n>.prescribed_electric_potential.<tag>`에서 `I-DEFAULT-BOUNDARY`로 알립니다. 메시 진단은
`I-THIN-LAYER`를 포함해 [`thermal.steady3d`](thermal_steady3d.md#키)와 같습니다. 이 유형이 읽지 않는 재료
속성(예: `thermal_conductivity`)은 `I-UNUSED-PROPERTY`로 알립니다.

고정 전위가 모두 같으면 답이 뻔한 올바른 문제입니다: 전류 없이 풀고,
`physics.<n>.prescribed_electric_potential`에서 `I-NO-CURRENT`를 알립니다
(`Every fixed potential is 1 V: no current flows.`).

말로, 코드와 경로를 붙여 거부합니다. `joule.steady3d`가 전기 풀이에 대해 하는 거부는 이 유형의 이름으로
똑같이 합니다.

| 경우 | 코드, 경로 | 문구 |
|---|---|---|
| 열 풀이의 키: `prescribed_temperature`, `inward_heat_flux`, `convection`, `initial_temperature`, `iteration` | `E-CONTRACT`, `physics.<n>.<key>` | `electric.steady3d solves the conduction only and takes no <key>; joule.steady3d solves the conduction and the heat` |
| `heat_source_density` | `E-CONTRACT`, `physics.<n>.heat_source_density` | `electric.steady3d solves the conduction only: it has no heat equation and takes no heat_source_density` |
| physics 항목의 `thermal_conductivity`나 `electrical_conductivity` | 그 키에서 `E-CONTRACT` | `… reads no thermal_conductivity`; `electric.steady3d takes electrical_conductivity from materials.<m>` |
| `inward_current`, `inward_current_density` | 그 키에서 `E-KEY-UNKNOWN` | 아직 받지 않음: 고정 전위가 없는 외부 면은 모두 전기적으로 절연 |
| `prescribed_electric_potential`이 없음 | `E-KEY-MISSING`, `physics.<n>.prescribed_electric_potential` | `physics.<n> needs prescribed_electric_potential` |
| `prescribed_electric_potential`이 비어 있음 | `E-KEY-MISSING`, `physics.<n>.prescribed_electric_potential` | `an electric conduction document needs a fixed potential on at least one outer face` |
| 그 경로에 없는 경계 이름 | `E-SELECTION-UNKNOWN`, `physics.<n>.prescribed_electric_potential.<name>` | 그 경로에 있는 이름들 |
| 내부 면의 고정 전위 | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential.<name>` | `Fixed potential needs an outer face; a.z1 is inside.` |
| 면이 노드를 공유하는 고정 전위 이름 둘(실행할 때 메시에서 검사) | `E-CONTRACT`, 두 번째 이름 | `z0 and left share nodes; choose faces that do not touch.` |
| 고정 전위가 없는 연결된 사면체 묶음(실행할 때) | `E-CONTRACT`, `physics.<n>.prescribed_electric_potential` | `the connected group of regions b has no fixed potential.` |
| `electrical_conductivity`가 없는 재료 | `E-PROPERTY-MISSING`, `materials.<m>.electrical_conductivity` | `Electrical conductivity is missing for rod; electric.steady3d needs it (an insulator takes a small positive value).` |
| 전도도 모델이나 온도 표(`linear_resistivity`, `"physmat:copper_vs_temperature"`) | `E-CONTRACT`, `materials.<m>.electrical_conductivity` | 전도도 모델에는 계산할 온도가 있어야 하는데 이 유형에는 온도가 없음 |
| 전도도 0(풀 때) | `E-DOMAIN`, `physics.<n>` | `the electric.steady3d solve needs a finite positive value here (…); check the material values.` |
| `2d` 구성 요소 | `E-CONTRACT`, `geometry.components.<c>.dimension` | `electric.steady3d takes a 3d component; 2d regions take electric.steady2d` |
| `{"type": "single"}`이 아닌 study | `E-CONTRACT`, `study.type` | `study: electric.steady3d supports only {"type": "single"}` |
| `results.plots`가 참 | `E-CONTRACT`, `results.plots` | `electric.steady3d is headless; plots=true is not supported` |
| `mesh.element_count_limit`보다 많은 요소 | `E-MESH-ESTIMATE`, `mesh.element_count_limit` | `thermal.steady3d`와 같음 |
| 다른 형식의 문서(`"openphysics": "0.2"`) | `E-FORMAT`, `openphysics` | `electric.steady3d reads format 0.3 documents only ("openphysics": "0.3")` |

문서의 값을 쓸 수 없는 풀이는 `physics.<n>`에서 [`joule.steady3d`](joule_steady3d.md#키)의 말로, 이 유형의
이름을 넣어 거부합니다.

## 결과

`summary.json`의 `result_format`은 `electric.steady3d-result-v1`, `field_layout`은
`electric3d-p1-node-tet-regions-v1`이고, 형식 0.3 결과가 공유하는 봉투, `mesh_route`, 영역(재료, 사면체, 부피,
`electrical_conductivity`), 재료, 주어진 고정 전위, `current_sign`, 그리고 값 객체로 된 `balance`를 담습니다.
`preconditioner`를 주면 `solver`가 무엇을 요청했는지(`requested`)와, `electric` 풀이에 대해 반복이 쓴
`preconditioner`(없이 분해했으면 null), `iterations`, `factorized`를 적습니다.

| 키 | 단위 | 뜻 |
|---|---|---|
| `inward_current` | A | 고정 전위 이름마다, 모델 안쪽이 양 |
| `current_imbalance` | A | `inward_current`의 합 |
| `potential_difference`, `resistance` | V, Ω | 고정 전위 이름이 정확히 둘일 때만: 문서 순서로 ΔV = V(첫째) − V(둘째), R = ΔV / `inward_current`(첫째). 두 전위가 같거나(전류가 흐르지 않음) 그 전류가 0이면(열린 회로: 두 이름이 서로 닿지 않는 물체에 있음) R은 없습니다 |
| `inward_electric_power` | W | Σ V_k I_k, 단자가 공급하는 전력 |
| `joule_power` | W | 사면체에 걸친 ∫ J·E dV |
| `electric_power_imbalance` | W | `inward_electric_power` − `joule_power` |
| `minimum_electric_potential`, `maximum_electric_potential` | V | 노드에 걸친 극값 |

이름은 3D 종류의 것(`inward_current`)이고, [`electric.steady2d`](electric_joule.md)의 깊이당 이름이 아닙니다.

`fields.npz`에는 `joule.steady3d`의 전기 배열이 같은 이름, 같은 순서, 같은 자료형으로 있습니다.

| 배열 | 모양 | 단위 | 위치 |
|---|---|---|---|
| `node_coordinates` | (N, 3) | m | 노드 |
| `tetrahedra`, `tetrahedron_regions` | (T, 4), (T,) | — | 사면체 |
| `electric_potential` | (N,) | V | 노드 |
| `electric_field`, `current_density` | (T, 3) | V/m, A/m² | 사면체 중심 |
| `electrical_conductivity`, `joule_power_density` | (T,) | S/m, W/m³ | 사면체 중심 |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | (P,) | —, V | 고정 전위 노드 |

`simcase.export`는 아직 이 배치를 받지 않습니다(지원하지 않는 배치로 거부). `fields.npz`를 읽으십시오.

## 검증

미리 정한 검사 ES1~ES7(`tests/simcase/test_electric_steady3d_documents.py`)은 유형을 쓰기 전에 고정했고, Linux
x86-64에서 쟀습니다(2026-12-30). 측정 열은 관찰값이고 각 검사의 게이트는 기준 열입니다.

| 검사 | 사례 | 기준 | 측정 |
|---|---|---|---|
| ES1 `joule.steady3d`의 배열 | 메시 경로 다섯(extrude 두 층, meshloom 상자 둘, builder 경로의 판 속 비아, 일반 곡면 경로의 동축 고리, builder 경로의 구 껍질): 이 유형 대 형상·재료·전위·메시 블록이 같은 `joule.steady3d` 문서. `preconditioner: "diagonal"`을 준 경우도 — 상자 둘(분해)과 노드 14,739개의 두 층(반복으로 풂) | 저장하는 배열 열 개의 SHA-256이 같음. 단자 전류, `joule_power`, `inward_electric_power`가 float로 같음. `preconditioner`를 주면 `solver.electric` 기록도 같음 | 다섯 모두 같고, `preconditioner`를 준 둘도 같음(노드 14,739개에서 반복 1,147회) |
| ES2 엔진을 직접 부른 것 | extrude 두 층과 판 속 비아: `simcase.run` 대 같은 인자로 부른 `solve_steady_electric_3d`, 그리고 만든 메시와 그것을 `mesh3d_from_arrays`로 다시 읽은 메시에서의 `solve_joule3d` | 배열의 SHA-256이 같음. `timing`을 뺀 summary가 같음 | 같음 |
| ES3 P1이 정확히 맞는 경우 | z 방향 0.05 × 0.05 × 0.2 m 막대, 2 V: 균일(10 S/m, I = 0.25 A), 직렬 두 재료(10 S/m 0.12 m와 0.5 S/m 0.08 m), 병렬 두 재료. extrude와 meshloom 경로(병렬은 meshloom), h = 0.02, 0.01, 0.005 m | 노드 최대 \|V_h − V\| / V₀ ≤ 1e-10(직렬은 경계면에서도). 모든 사면체의 전류 밀도와 Joule 전력 밀도(직렬과 병렬에서는 재료마다 제 값), 전류, 전력, 저항의 상대 오차 ≤ 1e-9 | 전위 3.2e-14, 경계면 9.8e-15, 전류 밀도 2.3e-13, Joule 전력 밀도 4.5e-13, 전류·전력·저항 1.8e-13(사례 전체에서 가장 큰 값) |
| ES4 구 껍질 | a = 0.4 m, b = 1 m, 10 S/m, 두 구 사이 1 V, builder 경로: V = V₀ (1/r − 1/b) / (1/a − 1/b), I = 4πσV₀ / (1/a − 1/b) = 83.7758 A. h = 0.2, 0.1, 0.05 m(사면체 2,708, 18,753, 144,919개) | V의 상대 L2 오차와 I의 상대 오차가 줄어듦. 마지막 두 크기에서 각각의 관측 차수 ≥ 1.5. h = 0.05 m에서 I가 5e-3 안 | L2 7.30e-2, 1.44e-2, 3.58e-3(차수 2.34, 2.01). 전류 5.58e-2, 1.09e-2, 2.45e-3(차수 2.35, 2.16) |
| ES5 거부 | 위 표의 경우들과 모르는 키 | 코드, 경로, 문구 | 26/26 |
| ES6 알림 | ES1의 다섯 경로: 이 유형의 알림 대 `joule.steady3d` 실행의 알림 가운데 전도와 메시에 속하는 것. 같은 전위. 이 유형이 읽지 않는 `thermal_conductivity` | (코드, 경로) 집합이 같음. 열 풀이의 알림이 없음. `I-NO-CURRENT`와 `I-UNUSED-PROPERTY` | 다섯 모두 같음 |
| ES7 저장한 결과 | 균일 막대를 저장 | 파일 넷. `physics_type`, `result_format`, `field_layout`. summary와 `balance`의 키 순서. `fields.npz`의 처음 열 배열. `temperature` 없음 | 적은 대로 |

ES4에는 일반 곡면 경로의 게이트가 없습니다. ES1의 동축 고리(a = 0.2 m, b = 1 m, 길이 0.5 m,
I = 2πσLV₀ / ln(b/a) = 19.5198 A)는 h = 0.2, 0.1, 0.05 m에서 L2 오차 3.55e-2, 1.03e-2, 3.00e-3(차수 1.78,
1.78), 전류 오차 2.30e-2, 8.48e-3, 2.50e-3(차수 1.44, 1.76)이었습니다. 이 크기들에서는 2차에 못 미칩니다.
유형을 쓰기 전에 `joule.steady3d`의 전기 풀이에서 같은 차수를 보았고, 그래서 게이트는 builder 경로의 구 껍질에
두었습니다.

전도 자체, 단자 전류, 절연체 옆에서의 동작은 [`joule.steady3d`](joule_steady3d.md#검증)(JH1~JH5)와
[엔진](../galerkin/electric_steady3d.md)에서 검증합니다. ES1에 따라 그 결과가 이 유형에도 성립합니다.

## 다중물리 문서에서

이 유형은 [3D 성분의 같은 사슬](multiphysics_document.md#3d-성분의-같은-사슬)의 전기 구성원입니다. 출력
`joule_power_density`(사면체마다의 W/m³)를 같은 메시의 `thermal.steady3d` 항목의 입력 `heat_source_density`로
넘깁니다. 항목은 단독 문서처럼 적고 풉니다. `electric_potential`과 `current_density`는 저장하지만 결합하지는
않습니다.

## 한계

- 단독 문서에서는 상수 전도도만 받습니다: 재료마다 값 하나. σ(T) 모델에는 온도가 있어야 합니다.
  [`joule.steady3d`](joule_steady3d.md#온도-의존-전도도)가 받고, 이 유형도
  [다중물리 문서](multiphysics_document.md#온도를-따르는-전도도)가 열 항목의 온도나
  [유체가 식히는 도체](multiphysics_document.md#전도도가-온도를-따르는-식힌-도체)의 온도를 줄 때는 받습니다.
- 단자 전류나 전류 밀도 입력이 없습니다. 고정 전위가 없는 외부 면은 모두 절연입니다. 고정 전위에는 다른 것과
  닿지 않는 면 묶음이 있어야 합니다.
- 모든 영역이 전도합니다. `electrical_conductivity`가 없는 재료는 거부합니다(절연체는 작은 양수 값을 받되,
  [`joule.steady3d`가 검사한](joule_steady3d.md#한계) 전도도 비 안에서). 열을 `thermal.conjugate3d` 항목에 넘기는 다중물리 문서에서는
  유체와 그런 재료를 풀이에서 뺍니다([설명](multiphysics_document.md#전류로-뜨거워지고-유체가-식히는-부품)).
- 풀이 거부는 galerkin의 문장을 galerkin이 준 그대로 인용합니다. 그 문장은 문서의 경로와 재료 대신 솔버의 인자와
  영역을 댈 수 있습니다.
- 종류의 문장 둘은 이 유형에서도 Joule을 댑니다. 2D 광학 흐름의 단계 함수(예: `simcase.build_mesh`)를 이 유형의
  문서에 부르면 `build_mesh is an EM 2D stage; use run(document) for joule.steady3d`로 거부합니다. 이 유형에서도
  부를 것은 `run(document)`입니다. 그리고 문서에 `results` 블록이 없으면 `summary.json`과 `simcase explain`이
  기본값의 까닭을 `structural default of Joule documents`로 적습니다.
- `solve_joule3d`는 다른 경로의 메시를 거부합니다. extrude 경로에서는 `joule.steady3d`와 다른 3D 종류처럼 메시를
  구성 요소의 층과도 견줍니다. 노드의 상자, 영역 이름, 영역마다의 높이와
  부피입니다([견주는 것](thermal_steady3d.md#문서와-견주는-것)). 두 배 긴 막대의 메시와 다른 길이 단위의
  메시는 두 값을 SI로 적어 거부하고, 영역 이름이 다른 메시는 그 이름을 적어 거부합니다(`E-CONTRACT`). 상자와 판이 같은 메시는 요소 크기가 달라도
  받습니다. meshloom 경로와 builder 경로에서도 다른 물체의 메시는 거부합니다.
- 일반 곡면 경로에서는 해 본 크기들에서 관측 차수가 2보다 낮았습니다(위 검증).
- meshloom과 builder 경로는 `thermal.steady3d`와 마찬가지로 실험적입니다. Studio는 이 유형을 3D 사슬의
  물리로만 실행하고, `simcase.export`는 이 배치를 거부합니다.

### 변이나 점으로만 닿은 도체

변이나 점으로만 닿은 두 도체, 또는 돌아와 자기 자신과 그렇게 닿은 한 도체에는 전류가 지날 공통 넓이가 없습니다. 그래도 선형
요소는 거기서 절점을 나누어 쓰므로 전류를 흘려 보내며, 그 크기는 메시에 따라 다릅니다. 그러면 실행이
`physics.<name>.prescribed_electric_potential`에서 `W-CONTACT-WITHOUT-AREA`로 두 영역과 자리를 알립니다. 그런 답의 전류와
일률은 쓰지 마십시오. 거기서 둘이 겹치거나 면을 나누게 그리거나, 사이에 틈이나 절연체를 두십시오. 접촉을 지나는 전류가 단자 전류의 10분의 1 이하이면
메시지가 그 몫을 말하며, 전류와 일률은 그 몫보다 더 벗어나지 않습니다(패드와 다리가 있는 막대 40개에서는 몫의 10분의 1까지). 그때도 접촉 가까이의 전류 밀도는 쓰지 마십시오. 답 자체는 경고가 없을 때와
같습니다. 열 항목에서 같은 코드는
[그렇게 지나는 열](thermal_steady3d.md#모서리나-꼭짓점으로만-닿은-물체)을 말합니다.

- 절점마다, 그리고 변마다 그것을 담은 사면체들이 그것을 담은 면으로 이어져 있어야 합니다. 둘보다 20배 넘게 덜 통하는 재료는
  둘을 잇지 않습니다.
- 전류가 건너가는 접촉만 알립니다. 도체들이 이어진 단자 전류의 1 %를 넘을 때입니다. 절점에서 한쪽 사면체들이 전류 수지에
  보태는 만큼이 다른 쪽에서 건너온 전류입니다. 빈 곳에서 변으로 닿은 절연체는 그 1e-12만, 같은 전위의 두 도체는 아무것도
  건네지 않습니다. 옆 모서리에 패드, 끊긴 띠, 블록이 닿은 막대의 전류는 그 몫이 0.7 %일 때 0.2~0.3 %, 4~7 %일 때 0.2~3 %
  어긋났습니다.
- 단자도 봅니다. 도체가 단자의 끝에 변이나 점으로만 닿고 거기서 단자의 면은 20배 넘게 덜 통하는 것 위에 있으면, 요소가 그 도체로 전류를
  흘려 보냅니다. 그렇게 받는 전류를 접촉을 건너가는 전류와 같이 세어, 도체와 경계의 이름으로 알립니다. 경계가 거기서 그 도체의 면을 갖게
  하거나 그 앞에서 끝나게 하십시오.
- 그런 단자 전류 가운데 가장 작은 것이 잣대이므로, 큰 회로 옆의 작은 회로는 자기 전류로 잽니다. 가장 큰 전류의 백만분의 1보다
  작은 단자는 잣대로 쓰지 않습니다. 그런 회로의 접촉은 알리지 않을 수 있습니다.
- 20배라는 배수는 정확한 답이 있는 사례에서 정했습니다. 두 전극 사이 바둑판의 두 칸은 √(σ₁σ₂) × 두께로 통합니다. 전류는 다음만큼
  크게 나왔습니다(칸 1 mm).

  | σ₁/σ₂ | 0.5 mm | 0.25 mm | 0.125 mm | 0.0625 mm | 경고 |
  |---|---|---|---|---|---|
  | 3 | 2.2 % | 0.9 % | 0.4 % | 0.1 % | 없음 |
  | 10 | 18 % | 10 % | 5.5 % | 3.1 % | 없음 |
  | 20 | 41 % | 26 % | 16 % | 11 % | 없음 |
  | 30 | 61 % | 41 % | 27 % | 19 % | 있음 |
  | 100 | 165 % | 121 % | 90 % | 70 % | 있음 |
  | 1e6 | 250배 | 204배 | 170배 | 146배 | 있음 |

  **경고가 없다고 맞는 것은 아닙니다.** 이 검사의 검토에서, 알리지 않으면서 표의 약 두 배로 어긋나는 경우가 나왔습니다. 한쪽이
  19배 덜 통하고 다른 쪽이 빈 곳이면 0.25와 0.125 mm에서 56 %와 34 %, 5배면 13 %와 6 %입니다. 5배 덜 통하는 것이나 빈 곳
  옆에서 도체들이 모서리로 만나면 메시 두 개를 견주십시오.
- `joule.steady3d`와 [다중물리 문서](multiphysics_document.md#3d-성분의-같은-사슬)의 3D 사슬도 같은 말로 알리며, 반복에서는 한
  번만 알립니다. 열이 `thermal.conjugate3d` 항목으로 가는 문서는 거부합니다.
- **2D**(`electric.steady2d`, `joule.steady2d`, `joule.temperature2d`, 다중물리 문서의 2D 사슬)에서는 절점의 삼각형들이 그 절점을
  담은 변으로 이어져 있어야 하고, 점으로 닿은 것만 그런 접촉입니다. 20배와 1 %는 거기서도 맞습니다. 같은 바둑판(칸 1 mm)을
  삼각형으로 풀면 전류가 다음만큼 크게 나왔습니다.

  | σ₁/σ₂ (2D) | 0.5 mm | 0.25 mm | 0.125 mm | 0.0625 mm | 경고 |
  |---|---|---|---|---|---|
  | 3 | 1.9 % | 0.7 % | 0.3 % | 0.1 % | 없음 |
  | 5 | 5.5 % | 2.4 % | 1.3 % | 0.5 % | 없음 |
  | 10 | 16 % | 8.9 % | 5.6 % | 2.7 % | 없음 |
  | 20 | 38 % | 24 % | 17 % | 9.5 % | 없음 |
  | 30 | 57 % | 38 % | 28 % | 17 % | 있음 |
  | 100 | 156 % | 114 % | 92 % | 66 % | 있음 |
  | 1e6 | 241배 | 196배 | 172배 | 142배 | 있음 |

  모서리에 귀 둘과 블록이 닿은 막대는 그 몫이 0.6 %일 때 0.1 %, 1.6~1.9 %일 때 0.3 %, 23~28 %일 때 4.5~5.3 % 어긋났습니다.
- **시간에 따라 풀 때**(`joule.transient3d`, `thermoelectric.transient3d`)는 전류가 있는 구간을 모두 그 구간의 전도도와 전류로 보고,
  가장 큰 몫을 한 번 알립니다. 전압이 꺼진 구간은 알리지도 가리지도 않습니다. 구간마다의 몫이 10 % 넘게 다르면 가장 나쁜 구간을
  메시지에 적습니다.
- **제베크 효과가 있으면**(`thermoelectric.steady3d`, `thermoelectric.transient3d`) 온도 차도 전류를 흘리므로, 단자 전압이 같아도
  접촉을 알립니다. 전류가 단자를 지나지 않고 물체 안을 돌면 그 도는 전류가 잣대입니다. 접촉 저항(`contact`)을 둔 경계의 절점은 보지
  않습니다. 그런 경계 위에 놓인 넓이 없는 접촉은 알리지 않습니다.
- **요소 하나 길이의 변.** 3D에서 요소 하나 길이의 변으로 닿으면 건너간 전류를 잴 절점이 따로 없습니다. 그 옆을 흐르는 두 전류 가운데
  작은 것으로 대신하므로, 거의 건너가지 않는데도 알릴 수 있습니다. 메시를 더 잘게 하면 가려집니다.
- Studio의 CAD 스터디도 접촉 옆을 다른 바디가 채울 때 [알립니다](cad_document_v17.md#13-넓이-없이-닿은-도체). 사이가 비어 있으면 거기서는
  전류가 0으로 맞게 나옵니다.
- **다른 종류.** 전기 준정적 문서, `flow.mhd_duct2d`, `thermal.mhd_duct2d`, 전기화학 문서도 같은 판정으로 알립니다.
  [전기 준정적, 액체 금속, 전기화학의 전류](contact_without_area_currents.md)를 보십시오.
- 항목의 `accept`로 확인한 것으로 표시합니다.

### 전류에 비해 거친 메시

선형 요소는 저마다 전류 밀도 하나를 가집니다. 전류가 모서리를 돌거나, 좁은 목으로 몰리거나, 작은 단자에서 퍼지는 곳에서는 요소가
전류를 따라가지 못합니다. 전압을 주었으면 전류와 일률이 크게 나옵니다. 저항이 어림으로 약 2 % 넘게 틀리면 실행이
`mesh.element_size`에서 `W-CURRENT-RESOLUTION`으로 경고합니다. 경고문은 어림한 오차, 오차가 가장 많이 나는 자리, 오차를 줄일 요소
크기를 말합니다. 다시 풀지 않으며 답은 경고가 없을 때와 같습니다. `electric.steady2d`, `joule.steady2d`, `joule.steady3d`와 다중물리
문서의 사슬과 반복도 같은 말로 알리고, 반복에서는 한 번만 알립니다.

- **무엇으로 판정하나.** 정확한 답에서는 한 요소의 면으로 나간 전류가 모두 이웃으로 들어가고, 절연된 면으로는 나가지 않습니다. 푼 답에서는
  면마다 조금씩 잃습니다. 잃은 전류 밀도 j와 그 면에 닿은 요소의 높이 h로 h j²/σ를 모두 더해 줄 전력의 4배로 나눈 것이 어림입니다. 4와 한계
  2.25 %는 무작위 도체 한 묶음에서 정하고 다른 묶음에서 세었습니다.
- **얼마나 맞나.** 꺾임, 목, 구멍, 층, 덩어리, 탭이 있고 단자가 셋까지인 무작위 도체 650개를, 같은 메시를 두 번에서 다섯 번 고르게 쪼개어 외삽한
  값과 견주었습니다.

  | 확인 | 판정선 | 2D | 3D |
  |---|---|---|---|
  | 일률이 5 % 넘게 틀림: 경고 | 95 % 이상 | 46개 중 46 | 39개 중 39 |
  | 일률이 1 % 아래로 틀림: 경고 | 2 % 이하 | 148개 중 0 | 117개 중 0 |
  | 그 사이: 경고 | 정하지 않음 | 139개 중 61 | 161개 중 90 |

  열에 아홉은 어림이 참 오차의 0.7~1.3배였습니다. 정확한 답이 있는 직각 꺾임과 목(등각 사상)에서는 차이가 3분의 1 안이었습니다.
- **권하는 크기.** 경고가 난 문서 207개를 그 크기로 다시 풀면 201개에서 오차가 5 % 아래였습니다. 메시 전체에 대한 값입니다. 그 자리의
  모양에 더 작은 `element_size`를 주거나 `mesh.controls`를 쓰면 비용이 덜 듭니다.
- **도체가 모서리로 만나는 곳에서는 어림이 작습니다.** 잘 통하는 두 도체가 모서리로만 만나고 그 옆이 20배까지 덜 통하면(위의 바둑판), 오차가 다른 곳보다
  훨씬 느리게 줄어 어림도 권하는 크기도 모자랍니다. 검토에서 한 칸이 빈 1 mm 바둑판으로 재니, 실제 36 %를 7.3 %로(19배, 0.125 mm), 6.8 %를 3.7 %로(10배,
  0.025 mm) 말했고, 더 고운 메시의 3.1 %와 4.4 %에는 말이 없었습니다. 그런 곳은 메시 두 개를 견주십시오.
- **길쭉한 요소.** 전류 방향으로 30배 긴 요소로 만든 메시에서는 오차가 1 % 아래인데도 경고한 경우가 검토에서 나왔습니다. 이 문서들의 메시는 그런 요소를 만들지
  않으며, 요소가 20배까지 긴 직사각형에서는 경고가 없었습니다.
- **단자가 셋 이상일 때.** 어림은 전체 일률의 것입니다. 큰 단자 옆에 있는 작은 단자의 전류는 더 많이 틀릴 수 있습니다: 그런 문서 84개 가운데 31개에서 단자 하나가 5 % 넘게(많아야 24 %) 틀렸는데 말이 없었습니다.
- **보지 못하는 것:** 메시가 곧은 변으로 그린 원과 공의 모양(`W-CURVED-VOLUME`), 서로 닿은 두 단자 사이에서 바뀌는 전압. 도체가 넓이 없이 닿은 곳에서는
  `W-CONTACT-WITHOUT-AREA`만 냅니다.
- **시간:** 풀이가 0.1초를 넘는 문서에서 풀이 시간의 4 % 이하입니다.
