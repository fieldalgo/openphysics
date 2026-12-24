# 유체-구조 문서 (`fsi.steady2d`, `fsi.transient2d`)

[English original](../../../../../packages/simcase/fsi2d.md)

`fsi.steady2d`와 `fsi.transient2d`는 비압축성 점성 유체와 탄성 고체의 상호작용을 차원 `2d`인 버전 1 구성요소 하나에서
깊이 1 m당으로 풉니다. 풀이는 galerkin의 [`solve_fsi_steady_2d`와 `solve_transient_fsi_2d`](../galerkin/fsi.md)입니다.
- 고체는 평면 변형률의 St. Venant–Kirchhoff이고 P2 삼각형을 씁니다.
- 유체는 Taylor–Hood P2–P1 삼각형의 Navier–Stokes이며, 고체를 따라 움직이는 유체 메시(ALE) 위에서 풉니다.
- 둘은 분할 반복으로 연성합니다. 정상 상태는 Aitken 완화, 과도 상태는 IQN-ILS(또는 Aitken)입니다.

문서는 정상 유동 종류([`flow.navier_stokes2d`](flow2d.md))의 영역 경로를 씁니다. physics 항목이 고체 영역의 이름을
주고, 나머지 재료 영역은 모두 유체입니다.

```json
{
  "openphysics": "0.3",
  "name": "Flexible flap clamped to the floor of a channel (2D steady fluid-structure interaction)",
  "geometry": {"version": 1, "components": {"channel": {
    "dimension": "2d", "length_unit": "m", "depth": null,
    "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.5},
    "background": {"material": "fluid"},
    "features": [{"name": "flap", "type": "rect", "x": 0.5, "y": 0, "w": 0.04, "h": 0.2, "material": "rubber"}]}}},
  "materials": {
    "fluid": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "0.05 Pa s"},
    "rubber": {"youngs_modulus": {"value": "2 kPa", "accept": {"W-MAGNITUDE": "a model soft solid"}},
               "poisson_ratio": 0.3}},
  "physics": {"fsi": {
    "type": "fsi.steady2d",
    "solid_regions": ["flap"],
    "prescribed_velocity": {"bottom": ["0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"],
                            "left": ["0.1 m/s", "0 m/s"]},
    "prescribed_displacement": {"bottom": ["0 m", "0 m"]},
    "displacement_probes": {"tip": ["0.52 m", "0.2 m"]},
    "force_boundaries": {"flap": ["interface"]}}},
  "mesh": {"element_size": "0.05 m", "controls": [{"select": "flap", "element_size": "0.02 m"}]},
  "study": {"type": "single"}
}
```

`examples/simcase/fsi_flap_steady.json`입니다. 한 스레드에서 약 3초가 걸립니다. 유체 삼각형 1,659개와 고체 삼각형
84개이고, 연성 반복은 8회입니다. 끝점은 하류로 15.8 mm 움직입니다.

`examples/simcase/fsi_flap_startup.json`은 같은 판에 고체 밀도(10 kg/m³)를 더한 `fsi.transient2d`입니다. 유입 속도는
시간표를 따라 정지 상태에서 0.2초 동안 0.1 m/s까지 오르고, 0.02초 간격 20단계를 한 스레드에서 약 35초에 풉니다. 끝점
탐침과 판·바닥의 힘 이력이 출발 과정을 보여 줍니다. 이 예제는 `W-FSI-INTERFACE-POWER`를 냅니다([경계면 일률
점검](#경계면-일률-점검) 참고).

## 입력

- **형상과 메시:** `flow.navier_stokes2d`의 영역 경로에 있는 `2d` 구성요소 하나이며, 메시 설정(`mesh.element_size`,
  `mesh.controls`)도 같습니다. 빈 특징은 장애물이고 그 경계는 `outer`입니다.
- **`solid_regions`:** 영역 이름(특징 이름 또는 `background`)의 목록입니다. 나머지 재료 영역은 모두 유체이며, 재료로부터
  추론하는 것은 없습니다. 거부하는 것:
  - 목록이 없거나 비어 있음(`E-KEY-MISSING`);
  - 빈 특징처럼 재료 영역이 아닌 이름(`E-SELECTION-UNKNOWN`);
  - 모든 영역이 고체(`E-CONTRACT`).
- **역할마다 재료 하나:** 유체 영역은 한 재료를, 고체 영역은 다른 한 재료를 씁니다. 엔진이 역할마다 상수 한 벌을
  받기 때문입니다. 그렇지 않으면 `materials`에서 `E-CONTRACT`입니다.
- **재료:**
  - 유체는 `mass_density`(kg/m³)와 `dynamic_viscosity`(Pa s)를 숫자로 줍니다. physmat의 유체 기록은 온도 표이고 엔진은
    상수를 받으므로, `physmat:` 유체는 이름으로 거부합니다.
  - 고체는 `youngs_modulus`, `poisson_ratio`((−1, 0.5) 안)를 주고, `fsi.transient2d`에서는 `mass_density`도 줍니다. 이
    성질을 가진 `physmat:` 기록(상온)도 됩니다.
  - 빠진 성질은 `E-PROPERTY-MISSING`이며, 추정하는 값은 없습니다.
- **유체 경계:** `prescribed_velocity {이름: 벡터}`. `fsi.transient2d`에서는 성분이 [과도 유동 종류](transient_flow.md)의
  형식을 따른 시간표일 수 있습니다. 두 이름이 함께 가진 점은 먼저 쓴 이름의 값을 받습니다. 예제처럼 벽을
  입구보다 먼저 쓰면 입구의 두 모서리는 벽의 0을 받습니다. 모서리가 잃은 양은 그 옆의 점들이 나르므로, 두 종류 모두 모든 시각에
  유입량은 U H입니다([유동 종류](transient_flow.md)와 같음). 지정 속도가 고체와 만나는
  점에서는
  경계면의 미끄럼 없는 값이 이깁니다(고정된 모서리는 움직이지 않음). 그래서 유연한 벽이 입구 변에서 시작해도 되며, 요약은
  이런 점을 `interface` 아래에 셉니다. `fsi.transient2d`에서 고체가 움직일 수 있는 이런 점은 거부합니다
  (`prescribed_velocity.<이름>`에서 `E-CONTRACT`). 그곳에서 고체를 고정하세요. 나머지 유체 변은 응력이
  없습니다. 알림(`I-DEFAULT-BOUNDARY`)은 지정 속도가 덮지 않은 메쉬의 유체 변으로 정하므로, `prescribed_displacement`에만
  적힌 변이나 선택이 일부만 덮는 변도 알립니다. 경계면은 움직이는 미끄럼 없는 벽입니다. 엔진이 받지 않으므로 `traction`은 이름으로
  거부합니다.
- **고체 경계:** `prescribed_displacement {이름: 벡터}`, 상수입니다. 하나 이상이 필요하고, 연결된 고체 조각마다 하나가
  있어야 합니다. 어떤 지정 변위도 잡지 않는 조각은 떠 버리므로 거부합니다(`E-CONTRACT`). 조각이 여럿이어도 받으며, 엔진은
  이들을 한 계로 풉니다.
- **양쪽에 걸친 이름:** `outer` 같은 경계 이름은 유체 삼각형과 고체 삼각형에 모두 닿을 수 있습니다. 각 키는 자기 쪽 변에만
  작용합니다. `prescribed_velocity`는 그 이름의 유체 변에, `prescribed_displacement`는 고체 변에 작용합니다. 키의 쪽에
  변이 없는 이름은 거부합니다(`E-SELECTION-UNKNOWN`). 요약의 `boundary_edges_used`가 키마다 받은 변의 수를 줍니다.
- **같은 변의 두 이름:** 변과 그 위의 선택은 어느 키에서든 함께 쓸 수 있으며, 공유하는 변에 같은 값(SI 단위로 비교)을
  주어야 합니다. 다른 값은 뒤에 쓴 이름에서 두 이름을 모두 밝혀 거부합니다(`E-CONTRACT`). 이름의 순서가 값을 정하지
  않습니다. 한 점만 공유하면 위의 규칙을 따릅니다.
- **`interface`라는 이름:** 유체–고체 변은 이 종류가 직접 `interface`로 표시하므로, 그 이름의 선택이나 `boundary_tags`
  태그는 그 geometry 경로에서 거부합니다(`E-CONTRACT`). 이름을 바꾸세요.
- **고체 체적력:** `body_force_density`(기준 부피당 N/m³), 상수 벡터이며 `fsi.transient2d`에서만 받습니다. 정상 엔진은
  받지 않으므로 `fsi.steady2d`는 이름으로 거부합니다.
- **시작:** 과도 문서는 정지 상태에서 시작합니다. `initial_velocity`, `initial_displacement`,
  `initial_solid_velocity`는 이름으로 거부합니다.
- **갇힌 유체:** 바깥 변이 모두 지정 속도인 유체는 압력 수준이 정해지지 않아 고체가 받는 하중이 임의가 됩니다.
  `fsi.transient2d`에서는 경계면이 움직이면 해도 없습니다. 두 종류 모두 풀이 전에 거부합니다(`prescribed_velocity`에서
  `E-CONTRACT`). 경계 하나는 응력 없이 두세요.
- **받지 않는 것:** `fluid_region`, `solid_region`, `element_order`, `coordinate_system`, 그리고 physics 항목에 쓴 재료
  상수는 이름으로 거부합니다.

### 풀이 설정

키는 엔진의 것이고 기본값도 엔진의 것입니다.

| 키 | `fsi.steady2d` | `fsi.transient2d` |
|---|---|---|
| `relative_tolerance` | 1e-8 | 1e-6 |
| `iteration_limit` | 50 | 100 |
| `mesh_stiffness` | `"area"` 또는 `"uniform"` | 같음 |
| `coupling` | 거부(Aitken만) | `"iqn-ils"`(기본) 또는 `"aitken"` |
| `reuse_steps`, `restarts` | 거부 | 8, 2 |
| `spectral_radius` | 거부 | 없으면 엔진 기본(Newmark 평균 가속도), [0, 1]의 숫자면 일반화 알파 |
| `consistent_start` | 거부 | 없으면 엔진 기본, `true` 또는 `false` |
| `save_every` | 거부 | 1 |

`spectral_radius`와 `consistent_start`는 문서가 줄 때만 엔진에 넘깁니다. 그래서 엔진 기본값이 나중에 바뀌면 그런 문서의
결과도 바뀝니다. 요약의 `engine_options`가 쓴 값을 기록하며, 문서가 주지 않은 곳에는 `"engine default (absent)"`라고
적습니다.

- **`fsi.transient2d` study:** `{"type": "transient", "time": [...]}`, 등간격(엔진의 규칙)이며 최대 20,001개 시각입니다.
  `fsi.steady2d`는 `{"type": "single"}`을 받습니다.

## 출력

- **`displacement_probes {이름: [x, y]}`:** 판 끝처럼 고체의 기준 형상 안의 점입니다. 요약은 한 번(정상) 또는 모든
  시각(과도)의 변위를 줍니다. 고체 밖의 점은 풀이 전에 거부합니다.
- **`force_boundaries {이름: [태그]}`:** 태그들의 합집합에 유체가 가하는 힘이며 깊이 1 m당(N/m)입니다. 고체의 젖은
  경계는 태그 `interface`이므로, 고정된 물체의 항력과 양력은 `["outer", "interface"]`입니다. 힘은 엔진의 일관된 잔차
  (`fluid_boundary_force`, `fluid_boundary_force_history`)에서 오며, 엔진이 경계면 힘을 정의하는 방식을 따릅니다. 태그가 목록에
  없는 처방 속도 면(경계면 포함)과 공유하는 절점에서는 그 면의 이산 견인력을 뺍니다, F = −Σ(R − B). 그래서
  `["interface"]`의 힘은 연성의 `interface_force` 합과 같습니다. 과도 힘에는 체적력 항이 없고, 유체 체적력은 제공하지
  않습니다. 과도 힘의 k번째 행은 `time[k + 1]`에 속합니다.
- **정상 요약:** `coupling_iterations`, `coupling_history`, `interface_force_per_depth`(경계면의 알짜 힘).
- **과도 요약:**
  - 단계마다 `coupling_iterations`, `coupling_restarts`, `coupling_last_change`;
  - 모든 시각에 `fluid_kinetic_energy_per_depth`, `viscous_dissipation_per_depth`,
    `outflow_kinetic_energy_flux_per_depth`, `interface_power_per_depth`(`solid`와 `fluid`);
  - 아래 점검의 수 E인 `interface_work_mismatch`.
- **필드(`fields.npz`),** 이름은 레지스트리의 것을 씁니다.
  - `node_coordinates`: 기준 메시 전체의 꼭짓점. `fluid_node_map`과 `solid_node_map`은 각 쪽 꼭짓점이 그 안에서 몇
    번인지 주고, `fluid_triangles`, `fluid_edges`, `solid_triangles`, `solid_edges`는 각 쪽 꼭짓점 번호를 씁니다.
  - 유체: `velocity`(P2: 그 쪽 꼭짓점 다음 변 중점), `pressure`(꼭짓점);
  - 고체: `displacement`(P2, 기준 메시);
  - `position`: 유체 필드가 놓인 움직인 유체 꼭짓점(정상이면 한 번, 과도이면 보관 시각마다);
  - 과도: `time`, `kept_time_index`, `solid_velocity`.
- **필드 보관(`fsi.transient2d`):** `save_every` N은 `time[0]`, N번째 시각마다, 그리고 마지막 시각의 필드를 보관합니다.
  이력은 모든 시각에 보관합니다. 요약과 로그에는 "M of S instants keep fields (every N)"라고 적힙니다. 압력은
  `time[0]`에 값이 없으므로 `pressure`는 첫 시각 뒤의 보관 시각을 담습니다.
- **크기:** 보관할 필드는 풀이 전에 추정합니다. 2 GiB를 넘으면 `physics.<이름>`에서 `E-DOMAIN`으로 거부하고 추정값을
  알립니다. `save_every`를 늘리거나 study 시각을 줄이거나 메시를 성기게 하세요.

## 메시와 경계면

- 영역 메시는 엔진의 두 영역 `fluid`와 `solid`로 다시 이름 붙입니다. 경계면은 유체 삼각형과 고체 삼각형이 함께 가진
  변들이며, 유체와 변을 하나도 나누지 않는 고체 영역은 거부합니다.
- 세 꼭짓점이 모두 지정 속도 변이나 경계면 위에 있는 유체 삼각형은 무게중심에서 나눕니다. flow2d가 지정 속도의 모서리에서
  하는 것과 같습니다. Taylor–Hood는 삼각형마다 유체 Dirichlet 경계 밖에 속도 절점이 하나 있어야 하기 때문입니다. 요약이
  그 수를 줍니다.
- 두께가 삼각형 하나인 고체 영역(안쪽 꼭짓점이 없음)은 거부하지 않고 알립니다. 그 특징에서 `I-FSI-THIN-SOLID`입니다. P2
  삼각형은 두께 방향으로 2차 변위를 가지므로 굽힘은 표현되지만, 두께 방향 응력은 거칩니다.
- 풀이 전에 두 필드의 미지수와 작업량을 출력합니다. 과도 실행이면 단계 수 × 약 4회 연성 반복(엔진 실행의 IQN-ILS)이고,
  반복마다 유체 분해 하나와 고체 분해 하나입니다.

## 실패

수렴하지 않는 연성, 고체나 유체 Newton의 실패, 삼각형을 뒤집는 유체 메시 이동은 `physics.<이름>`에서 `E-DOMAIN`으로 엔진의 말대로
거부합니다. 정상이면 반복 수와 마지막 변화를, 과도이면 단계, 시각, 원인, 사용한 재시작을 알립니다. 실패한 실행은 아무것도
쓰지 않고, 일부 이력도 보고하지 않습니다.

정지 상태에서 시작해 정상해에 닿기에는 너무 빠른 흐름이나 애초에 정상이 아닌 흐름은 유체 반복에서 실패하고, 거부하는 말이
문서에서 바꿀 수 있는 것을 알려 줍니다. 채널 높이로 잰 레이놀즈수 66–144에서 실패한 채널 속 판 아홉 개 가운데 여덟 개는 유입
속도를 0.4배로 줄이면 수렴했고, 아홉 개 모두 `fsi.transient2d`로 시동 20단계를 풀었습니다. 모든 칸을 반으로 줄여 풀린 것은
하나였습니다.

## 경계면 일률 점검

Newmark 규칙에서는 고체의 가속도가 단계마다 번갈아 바뀌는데, 위치의 차이로 얻는 유체의 경계면 속도는 이를 따르지
않습니다. [엔진 쪽 설명](../galerkin/fsi.md)은 이로 인한 경계면 전달의 에너지 결함을 기록하며, 그 원인은 밝혀지지
않았습니다. 두 쪽이 주고받는 일이 어긋나도 실행은 그럴듯해 보일 수 있으므로, 모든 과도 결과를 점검합니다. W_s와 W_f를
저장된 두 경계면 일률(같은 유체 힘에 고체 속도를 곱한 것과, 유체가 쓴 메시 속도를 곱한 것)이라 하고 시각들에 사다리꼴
규칙을 쓰면, 경계면 일 어긋남은

E = 모든 t에 대한 |∫₀ᵗ (W_s − W_f) dt|의 최댓값 / max(∫ |W_s| dt, ∫ |W_f| dt)이며, 두 적분은 실행 전체에 걸칩니다.

한 단계에서 다음 단계로 상쇄되는 교대는 세지 않고, 주고받은 일이 표류하면 셉니다. E > 5e-2이면
`W-FSI-INTERFACE-POWER`(`physics.<이름>`)를 냅니다. 요약은 E를 `interface_work_mismatch`로 줍니다. 이 척도는 아래
실행 뒤에 등록된 척도를 대신했습니다(사후, [등록 뒤 바뀐 점](#등록-뒤-바뀐-점) 참고).

E는 같은 유체 힘으로 만든 두 일률을 비교하므로, 잘못된 견인력 부호나 양쪽에 똑같이 곱해진 힘은 보지 못합니다. 단위
시험(K7)은 저장된 상태에서 유체의 경계면 일률을 경계면 자유도에 대한 이산 운동량 잔차의 반력으로 다시 계산해 저장된
일률과 비교합니다. K3에서 둘은 가장 큰 값의 1.6e-16 안에서 일치합니다.

엔진의 경계면 전달이 고쳐질 때까지는 더 작은 시간 간격이 실행을 더 나쁘게 만들 수 있습니다. 판에서는 그렇지
않았지만(간격을 반으로 줄이자 E가 4.76e-3에서 2.11e-3으로 내려감), 더 작은 간격만으로 점검을 대신하지 마세요.

측정 결과(2026-12-23, 스레드 하나, 사후):

| 실행 | E | 경고 |
|---|---|---|
| `fsi_flap_startup.json`(20단계) | 4.76e-3 | 아니오 |
| 같은 것, `spectral_radius` 0.8 | 4.68e-3 | 아니오 |
| 같은 것, `consistent_start` true | 4.79e-3 | 아니오 |
| 같은 것, 둘 다 | 4.91e-3 | 아니오 |
| 같은 것, `relative_tolerance` 1e-9 | 4.76e-3 | 아니오 |
| 같은 것, 시간 간격 절반(40단계) | 2.11e-3 | 아니오 |
| 같은 것, `relative_tolerance` 1e-2 | 0.21 | 예 |
| K3의 판-공동(아래) | 1.16e-2 | 아니오 |
| K3, `relative_tolerance` 1e-2 | 3.45e-2 | 아니오 |
| K3, `relative_tolerance` 1e-1 | 1.48 | 예 |
| 엔진의 사례 M, p = 0.7(에너지 증가) | 0.853 | 예 |

건전한 실행들에서 판 끝의 변위는 x에서 그 값의 3e-4, y에서 1 % 안에서 일치합니다. 경고가 나면 에너지를 믿기 전에
`relative_tolerance`를 조이고, 시간 간격과 `spectral_radius`를 바꿔 탐침을 비교하세요.

## 비용

2.1 GHz 4-vCPU Xeon의 한 스레드에서 정상 예제(삼각형 1,743개)는 약 3초, 과도 예제(20단계)는 약 35초, 곧 단계당 1.7초이며
단계당 연성 반복은 4.6회입니다. 삼각형 5,333개 문서 메시의 정상 FSI1 벤치마크는 약 20초입니다. 성긴 메시에서 수십 단계의
짧은 과도 해석은 몇 분 안에 끝납니다. FSI2와 FSI3는 그렇지 않습니다. 엔진 기록에 따르면 가장 성긴 메시의 FSI3(Δt = 0.002로
1.5초)은 몇 시간이 걸립니다. 이 종류는 긴 실행을 거부하지 않고 비용을 출력합니다.

## 검증

기준은 2026-12-22에 코드보다 먼저 등록했고, 같은 날 수정안을 더했습니다. 시험은 `tests/simcase/test_fsi2d.py`에 있으며,
K2, K8의 풀이, 사례 M의 K7은 느린 시험입니다.

| 사례 | 기준 | 측정 |
|---|---|---|
| K1: 두 예제(과도 예제는 3단계로 줄이고 `spectral_radius` 0.8, `consistent_start`, `save_every` 2)를 시험 자체 메시에서 직접 작성한 엔진 호출과 비교 | 모든 배열과 이력이 같은 바이트, 아니면 1e-12 안 | 통과 |
| K2: FSI1(Turek, Hron, Razzaq, Wobker, Schäfer 2010, 표 2)을 B1 크기 문서 메시(삼각형 2,096개, 막대는 B1보다 고움)에서, 포물선 유입은 엔진에 직접 줌 | u_y(A) 3%, u_x(A) 5%, 항력 1.0%, 양력 5% 안 | u_x −0.62%, 항력 −0.08%, 양력 −1.35%; u_y +5.88%, **등록, 미충족**(이전의 −8.56%는 아래 참조) |
| K3: 엔진의 판 공동 사례 E(형상과 재료)를 문서로, 정지 상태에서 윗면으로 0.1초 동안 0에서 0.1 m/s로 오르는 균일 유입, 10단계 | 에너지 결손 max \|δ\| / E_ref ≤ 2e-2 | 1.2e-4 |
| K4: 위 절들의 거부. 풀이 전 거부는 엔진을 실패하는 대역으로 바꾸어 확인 | 각각 코드와 경로 | 통과 |
| K5: 정상 예제를 mm, mm/s, g/cm³, MPa로 쓴 것과 SI | 같은 바이트 | 통과 |
| K6: 종류에 넣은 결함 여섯 가지(E와 ν 바꿈, 힘에서 경계면 뺌, 변형된 점에서 탐침, `spectral_radius` 누락, 보관 시각 하나 적음, 역할 바꿈) | 각각 기준 하나를 실패시킴 | 모두 잡힘(K1, K2, 요약 시험 또는 K4) |
| K7: 만든 이력과 엔진의 사례 M(p = 0.7)에서의 경고 | M에서 냄; K3에서 조용함 | M에서 냄(D 0.87, A 0.74); K3에서도 냄(D 5.6e-2, A 0.80): **등록, 미충족**. 사후 척도 E는 M에서 내고(0.853) K3에서 조용함(1.16e-2) |
| K8: Turek–Hron 문서(삼각형 5,333개)에서 이름 `outer`가 양쪽에 걸침 | 유체 엔진은 유체 변 59개, 고체 엔진은 고정 변 5개를 받음; 고정부는 움직이지 않고 59개 변의 유체 속도는 0 | 통과 |
| G: 결정성, 한 프로세스에서 두 번과 새 프로세스 | 같은 바이트 | 통과 |
| 사후(2026-12-23): 정상 예제에서 `["interface"]`의 `force_boundaries` 대 `interface_force`의 합, K1의 3단계 시동에서 저장된 상태로 다시 만든 연성의 단계 힘 대비 | 힘의 1e-12 안 | 반올림까지 같음. 수정 전 정상 예제는 (0.126051, −0.021741) N/m 대비 (0.126052, −0.024504) N/m로 F_y가 12.7% 달랐고, 시동의 마지막 F_y는 −0.041388 N/m 대비 −0.053324 N/m였음 |

- **K2는 문서만으로는 닿을 수 없습니다.** FSI1의 유입은 포물선이고 문서의 지정 속도는 상수입니다. 시험은 종류로 문서의
  메시, 인자, 출력을 만들고 엔진에 포물선을 줍니다. 등록 때의 더 고운 메시(삼각형 5,333개,
  사후, 기준 아님)에서는 네 값이 모두 기준 안입니다. u_x −0.16%, u_y +1.33%, 항력 −0.01%, 양력 +0.35%. 따라서 B1 크기
  메시의 u_y 차이는 원기둥과 채널이 성긴 데서 오는 해상도 효과입니다. K2의 세 요소 크기를 함께 줄이면 오차가 줄어듭니다:

  | 배율 | 삼각형 | u_x | u_y | 항력 | 양력 |
  |---|---|---|---|---|---|
  | 1 (K2) | 2,096 | −0.62% | +5.88% | −0.08% | −1.35% |
  | 0.7 | 3,032 | −0.65% | +5.72% | −0.03% | −0.17% |
  | 0.5 | 5,745 | −0.35% | +2.78% | +0.02% | −0.09% |

  2026-12-23까지 K2의 u_y는 −8.56%였고 잠시 −4.21%였습니다. 둘 다 일부는 16각형인 성긴 원기둥 때문이었습니다. 문서의
  `mesh.controls`가 빈 원기둥에 준 `element_size`가 무시되고 있었습니다. 그때는 항력(−0.6 – −0.9%)과 양력(+3.1, +6.1,
  −2.8%)이 수렴하지 않았습니다.
- **K3의 균형**은 엔진의 이력에 유입의 일률을 더합니다. 윗면에 대한 유체의 힘에 그 속도를 곱한 값의 음수와, 들어오는
  운동 에너지입니다. 경사는 실행 전체에 걸친 직선이며, 0.05초에 꺾임이 있던 첫 형태가 9.4e-2를 준 뒤에 골랐습니다. 그 값은
  꺾임 다음 단계에서 경계 힘의 BDF2 관성 항이 한 시각에만 튀는 것이며, 다음 단계에서 상쇄됩니다(그때 균형은 에너지의
  1e-6).
- **K3에서의 K7**은 등록된 척도의 D(가장 큰 |W_s − W_f|를 가장 큰 |W|로 나눈 값)와 A(그중 단계마다 번갈아 바뀌는
  몫)와 함께 미충족으로 기록합니다. 등록된 척도는 순간 일률을 읽었고, 그 교대는 단계에 걸쳐 상쇄됩니다. D > 1e-2이고
  A > 0.5이거나 D > 5e-2이면 경고했으며, K3의 에너지가 1.2e-4로 닫히는 동안 판의 모든 행(D 5.4e-2에서 6.1e-2)에서
  경고했습니다.

## 등록 뒤 바뀐 점

- `save_every`는 `results`가 아니라 physics 항목의 키입니다(`results.save_every`로 등록). `results` 키는 모든 종류가
  함께 쓰기 때문입니다.
- 모서리 분할은 엔진 시험 메시처럼 모든 경계 태그가 아니라 지정 속도 이름과 경계면을 씁니다(등록 때의 규칙).
- 경고 문구는 현재의 엔진 쪽 설명을 따릅니다. 판에서는 그렇지 않으므로 `spectral_radius` 0.8이 교대를 줄인다고 더는
  말하지 않습니다.
- K3에서 K7이 미충족이 된 뒤, 경계면 일률 점검은 등록된 D와 A 대신 주고받은 일(E > 5e-2)을 읽습니다. 새 척도, 그
  문턱값, 위의 표는 사후입니다. 요약의 `interface_power_mismatch`와 `interface_power_alternation`은
  `interface_work_mismatch`가 되었습니다.
- 유체 압력이 이 종류의 포트이며, 유체 기준 메시의 꼭짓점마다 있습니다.

## 한계

- 유체 재료 하나와 고체 재료 하나, 상수 성질, 평면 변형률, 깊이 1 m당.
- 문서는 정지 상태에서 시작합니다. 포물선 유입 같은 공간 분포는 쓸 수 없습니다.
- 기본인 Newmark 규칙에는 수치 감쇠가 없고, 경계면 일률은 위에서 설명한 대로 번갈아 바뀝니다.
- `prescribed_velocity: {}`도 받습니다. 지정 속도가 없으면(`fsi.transient2d`에서는 체적력도 없으면) 유체를 움직이는
  것이 없어 모든 필드가 0입니다.
- 구성 요소에 쓴 `depth`는 효과가 없습니다. 모든 결과는 깊이 1미터당입니다.
- 분할 연성에는 부가 질량 한계가 있습니다. 움직이는 유체보다 훨씬 가벼운 고체는 연성 반복이 많이 필요하거나 수렴하지
  않습니다.
- 엔진 자체의 한계가 적용됩니다. [galerkin.fsi](../galerkin/fsi.md)를 보세요.
