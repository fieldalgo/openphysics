# meshloom을 거치는 3D 상자, 판 층, 압출, 원통, 구(5단계, 실험 단계)

[English](../../../../../packages/simcase/geometry_engine3d.md) | **한국어**

[문서 홈](../../index.md)

**상태: 실험 단계.** 메셔인 [meshloom](../meshloom/overview.md)의 버전 1은 main `42233693`에서 판정한 대로 수용되었고, 그 뒤의 변경은
판정하지 않았습니다([수용 기록](../meshloom/acceptance.md)).
`simcase.geometry_engine3d`는 [형상 문서 계약](geometry_document.md) 5단계의 슬라이스 1입니다. 계약의
[5단계 컴파일 조건](geometry_document.md#5단계-컴파일-조건2026-11-27-보완)에 따라 `3d` 구성 요소의 `box`
피처와 판 층으로 3D 영역 구성을 만들고 `meshloom.generate3d`로 메시합니다. 슬라이스 2는 사각형·사다리꼴·다각형
프로파일의 `extrude` 피처를, 슬라이스 3은 meshloom builder 모양의 원통과 구를 더하고
([아래](#builder-모양의-원통과-구슬라이스-3)), 슬라이스 5는 프리즘 사이의 일반 원통과 구를 더합니다
([아래](#일반-원통과-구슬라이스-5)). [`thermal.steady3d`](thermal_steady3d.md)가 이를 읽습니다.

## 사용

```python
import simcase

result = simcase.build_mesh3d(document)        # 형식 0.3 문서(dict 또는 simcase.Document)
mesh = result.mesh                             # galerkin.Mesh3D, 미터 단위
mesh.tagged_faces                              # {"x0": (F, 3), ..., "void": (F, 3)}
result.provenance_faces["cap.z1"]              # 그 이름을 가진 모든 면의 (F, 3) 면
result.selections["joint"]                     # ("boundary", (F, 3) 면) 또는 ("region", 사면체)
result.selection_nodes["joint"]                # 선택의 노드 번호
result.complex                                 # 3D 영역 구성(셀, 면, 출처)
```

`build_mesh3d(document, component=None)`은 버전 1 형상 블록이 있는 문서와 그 `mesh` 블록을 받습니다
(구성 요소가 하나이면 이름을 생략할 수 있습니다).

| 키 | 뜻 |
|---|---|
| `mesh.element_size` | 크기를 주지 않은 모든 영역의 크기 |
| 피처나 배경의 `element_size` | 그 피처나 배경 영역의 크기 |
| `mesh.controls` `{"select": <영역 선택>, "element_size": h}` | 선택한 영역의 크기. 나중 항목이 이김 |
| `mesh.controls` `{"select": <영역 선택>, "near": h0, "far": h1, "refinement_distance": d}` | 거리 등급: 선택 위에서 크기 h0이고, 선택에서 멀어질수록 선형으로 커져 거리 d부터는 h1 ([아래](#거리-등급)) |
| `mesh.element_count_limit` | 기본값 600000. 메시하기 전에 추정 T = 6.3 ∫ dV / s³(아래, `E-MESH-ESTIMATE`)와 비교하고, 3으로 나누어 meshloom의 점 상한으로 넘김(meshloom은 삽입한 점을 셈. 2026-12-02 측정에서 사면체 1,000개가 넘는 메시는 점 하나에 사면체 3.07–5.8개였고, 사면체 몇백 개짜리 메시는 그보다 적을 수 있어서, 그런 작은 메시의 수에서 몇 % 안쪽인 한도는 상한에 먼저 걸릴 수 있음). 그래서 점만으로 한도를 넘을 얇은 부분은 정제 전에 meshloom의 thin facet·thin gap·thin strips 검사나 정제가 상한을 넘을 때 거부되고, 오류 문구가 상한의 출처를 말함. meshloom 경로(프리즘, 일반 원통과 구)와 builder 경로에서는 메시한 뒤 만든 사면체 수와 다시 비교: 더 많으면 `build_mesh3d` 안에서 거부하므로(`E-MESH-COUNT`, 사면체 수·한도·추정값을 알림) 아무것도 돌려주거나 풀지 않으며, 한도와 같은 수는 받음 |

영역은 셀들의 가장 작은 크기를 씁니다. 추정은 메시하는 부피에 걸친 T = 6.3 ∫ dV / s³이며,
s = min(h_r, 1.2 lfs)는 얇은 층과 틈에서 더 작아지는 요소 크기입니다. meshloom은 영역마다 크기 하나를
받지만, h보다 가까운 면 근처에서는 세분화가 사면체를 국소 형상 크기 lfs 정도로 작게 만들고 멀어지며 h로
되돌아가므로, 두께 t ≪ h인 층은 h와 상관없이 약 면적 / t²개의 사면체가 듭니다. 엔진은 구성 요소를 모든
x, y 평면과 z 높이의 격자로 자르고, 각 격자선을 따라 lfs를 두 번째로 가까운 메시 면까지의 거리로
잡습니다(너비 t인 틈 안에서는 t/2에서 t 사이, 틈 밖 거리 d에서는 d + t). 세분화가 건너지 않는 빈 공간에서
멈춥니다. 적분은 격자 블록과 축마다 정확하며 세 축을 더합니다. 두 메시 면이 h / 1.2보다 가까운 곳이
없으면 추정은 이전과 같은 6.3 Σ V_r / h_r³입니다. 일반 원통과 구가 있으면 격자가 보지 못하는 곡면 조각도
각자의 두께 t로 같은 방식으로 셉니다. 원통(min(높이, 2r)), 뚜껑과 그 너머 다음 높이 사이의 틈, 포개진 원통 사이의
고리(반지름 방향 틈), 구(2r), 포개진 구 사이의 껍질(가장 좁은 반지름 방향 틈)입니다. 이 추정과 그
`E-MESH-ESTIMATE` 거부는 다른 탐색보다 먼저 오므로, 크기에 비해 너무 얇은 조각은 meshloom을 부르기 전에 거부합니다. 도메인 대각선의 1e-6보다 가까운 면들은 면 하나로
셉니다. 그만큼 얇은 조각(허용 오차 3e-8보다 커서 거부되지 않음)은 meshloom이 돌아오지 않게 할 수 있고,
어떤 개수로도 나타낼 수 없습니다(한계 참고). 계수 1.2는 아래 검사를 재기 전에 따로 만든 보정
집합(얇은 판, 조각, 틈; 만든 수 / 추정 0.75–1.41)에서 맞췄습니다. Studio 카드 1에서 t_ox 2, 5, 10 µm와
h 15, 20, 40 µm일 때 만든 수 / 추정은 0.73–0.86이고(6.3 Σ V_r / h_r³로는 0.92–45), 시드 0–9의 G1 상자
집합에서 0.25 mm일 때 1.04–1.40입니다(`tests/simcase/test_mesh3d_estimate_thin.py`, 2026-11-28).

**더 고운 영역 옆.** meshloom은 크기 h_f인 영역과 더 성긴 영역(h_c)이 나누는 면을 고운 크기로
삼각화하고, 성긴 쪽을 거기서부터 다시 키워 나갑니다. Σ V_r / h_r³는 그 층을 세지 않습니다. 산화막과
비아를 3.4, 2.4, 1.7 µm로 제어한 카드 1은 추정의 2.10, 1.68, 1.42배로 만들어졌고, 1.7 µm에서는 600,000
한도 아래에서 734,088개였습니다(이제 `E-MESH-COUNT`가 메시 뒤에 이를 거부). 추정은 성긴 쪽에
6.3 [a Σ_F A_F (1/h_f² − 1/h_c²) + b Σ_e L_e (1/h_f − 1/h_c,e)]를 더하며 a = 1.54, b = 6.7입니다. F는 크기가
다른 두 메시 영역 사이의 메시 면이고, e는 고운 영역의 그런 면 둘이 같은 평면에 있지 않게 만나는
모서리입니다(h_c,e는 두 성긴 크기 중 작은 값). 영역 경계나 빈 곳에 닿는 면은 세지 않으므로, 크기가
하나인 구성 요소는 추정값이 비트까지 그대로입니다.

a와 b는 자기 보정 집합에서 상대 잔차의 최소제곱으로 한 번 맞추고, 아래 검사를 재기 전에
고정했습니다. 보정 집합은 블록 안에서 4, 8, 16배 세분화한 상자, 성긴 쪽이 5.5 h_c인 블록 안의 같은
상자, 40 µm 스택 안에서 5 µm와 2.5 µm로 제어한 10 µm 판입니다. 맞춘 뒤 그곳의 만든 수 / 추정은
0.879–1.086입니다([연구](../../../../../../studies/mesh3d_estimate_transition_calibration.py)). 처음 시도한
항 하나짜리 형태(면 항만)는 이 사례들에 잘 맞지 않아(0.970–1.677) 검사 전에 바꾸었습니다.

| 검사 | 사례 | 범위 | 만든 수 / 추정(Linux, 2026-11-29) |
|---|---|---|---|
| G-3 | 카드 1, SiO2와 비아를 3.4, 2.4, 1.7 µm로(1.7 µm는 main push에서만) | 0.67–1.5 | 1.059(142,246 / 134,278), 0.976(312,493 / 320,062), 0.936 (734,088 / 784,513) |
| G-4 | 40 µm인 200 µm Si 블록 안의 2 µm짜리 20 µm Cu 상자; 비아만 2 µm로 제어한 카드 1 | 0.67–1.5 | 0.969(17,155 / 17,709); 1.010(19,057 / 18,869) |
| G-5 | 크기가 하나인 모든 구성 요소: Studio 카드, Studio가 제안하는 크기의 카드 1, G-1 사례, 시드 0–199의 G1 상자 집합, 두꺼운 상자(문서 214개), 카드 1의 Studio 크기 제안 | 전과 비트까지 같음 | 같음 |

검사는 `tests/simcase/test_mesh3d_estimate_transition.py`에 있으며, 위의 G-1과 G-2는 바뀌지 않았습니다.
기본 한도에서 산화막과 비아를 1.7 µm로 제어한 카드 1은 이제 메시 전에 거부됩니다(추정 784,513).
builder 모양은 6.3 Σ V_r / h_r³를, 압출 경로는 자기 개수를 그대로 씁니다. 추정값은 추정 메시 시간([메시 시간](#메시-시간))과 함께
`result.diagnostics`에 `I-MESH-ESTIMATE`(정보)로 알립니다. 한도를 넘으면 추정값과 함께 문서를 거부합니다
(`E-MESH-ESTIMATE`). 경계 선택에 거는 크기와 `z_divisions`는 3D 구성 요소에서 이름을 밝혀 거부합니다.

### 거리 등급

영역 선택에 `near`, `far`, `refinement_distance`(양의 길이 셋, 함께)를 주면 선택 위에서 크기가
`near`이고, 선택에서 멀어질수록 선형으로 커져 `refinement_distance`부터는 `far`입니다.
[2D](geometry_engine.md)와 같습니다. `select`는 영역 식을 받습니다. 영역 이름이나 이름 붙인 영역
선택(`"via"`), `{"feature": id}`, `{"material": m}`입니다. `{"region": ...}`으로 감싼 꼴은 구성 요소의
`selections` 블록에 쓰는 것이며 여기에는 쓰지 않습니다. 거리는 선택한 셀까지의 정확한 유클리드
거리이고 셀 안에서는 0입니다. 등급이 여럿이면 최솟값을 씁니다. meshloom은 그 결과를 `h_field`로
받아 영역마다의 크기를 점마다 그 값으로 제한하므로, 한 점의 크기는 그 영역의 크기와 그곳의 모든
등급 가운데 가장 작은 값입니다. 등급이 없는 문서는 이전과 같은 meshloom 호출을 합니다.

```json
"mesh": {"element_size": "40 um",
         "controls": [{"select": {"feature": "via"}, "near": "1.5 um", "far": "40 um",
                       "refinement_distance": "200 um"}]}
```

선택한 셀은 옆면이 축에 나란해야 합니다(상자, 판 층, 직사각형 압출, 또는 나중의 축 정렬 피처가
잘라 남긴 부분). 그런 셀은 블록의 합이고, 블록까지의 거리는 닫힌 식입니다. 이름을 밝혀 거부하는
경우는 다음과 같습니다.

| 경우 | 메시지(따로 적지 않으면 경로는 `mesh.controls[i]`) |
|---|---|
| 세 키를 함께 주지 않음 | `a distance grading needs near, far and refinement_distance together, got [...]`(`E-CONTRACT`, 2D 규칙의 문구) |
| 양수가 아니거나 길이가 아닌 값 | `mesh.controls[i].<key>`에서 물리량 등록부의 메시지(`E-DOMAIN`, `E-UNIT-DIMENSION`). `near`와 `far`는 `element_size`로, 거리는 `refinement_distance`로 읽음 |
| 선택이 아닌 `select`(null, 수, 목록, 선택자 키가 정확히 하나가 아닌 객체) | `expected a region selection, a name or an object with one selector key such as {"feature": id}, got <value>`(`mesh.controls[i].select`의 `E-VALUE-FORM`. `element_size` 제어도 같음). 등급 제어 자체의 거부는 `select`를 포함해 쓰인 값을 문서에 쓰인 그대로(JSON 글: `"SiO2"`, `{"feature": "via"}`, `null`) 보여 주며, 쌍점 뒤 선택자 자신의 문장은 그대로입니다 |
| 선택자가 모르는 이름이나 id | 제어의 색인 아래에 선택자의 문장: `mesh.controls[i]: select "<name>": '<name>' is not a selection, a region or a feature id` |
| `{"region": ...}` 감싸개 | `select {"region": "SiO2"}: the {"region": ...} wrapper belongs to the component's selections block; here write the region's name ("SiO2"), or {"feature": id}, {"material": m} or {"any": [...]}` |
| 경계 선택 | `a distance grading on a boundary selection is not taken yet for 3d components; select a region` |
| 기울어진 옆면이 있는 셀을 선택함(사다리꼴이나 기울어진 다각형 압출, 또는 그것에 잘린 셀) | `a distance grading measures the distance to cells with axis-aligned sides; the selection holds '<provenance>', which has a sloped side` |
| 표본 곡면이 있는 구성 요소(원통, 구) | `a distance grading (near, far, refinement_distance) is not taken yet for a 3d component with a sampled surface`(`E-3D-COMBINATION`) |

2D와 같이 `near`가 `far`보다 커도 거부하지 않습니다.

**거리보다 빠르게 커지는 크기는 거리만큼 커지는 것으로 메시합니다.** (`far` − `near`)가
`refinement_distance`보다 크면 메셔에는 `refinement_distance` = `far` − `near`인 같은 등급을 줍니다.
그래야 선택이 어디에 있든 메셔가 찾습니다(메셔는 크기를 팔진트리에서 표본으로 읽으므로, 그러지 않으면
가파른 등급이 걸린 작은 선택을 놓칠 수 있음). 결과는 그런 항목마다 한 번, `build_mesh3d`와
`estimate_mesh3d`에서 알립니다. `mesh.controls[i]`의 `I-MESH-GRADING-CAPPED`(정보)이며 문구는
"mesh.controls[0]: the grading asks the size to go from 1 um to 40 um over 4 um, 9.75 times faster than
the distance; it is meshed as if refinement_distance were 39 um. A refinement_distance below 39 um gives
the same mesh"입니다. 그 거리로 쓴 문서는 비트 단위로 같은 메시를 주고 알림은 없습니다. `near` ≥ `far`인
등급은 쓴 그대로 줍니다.

**세분화 거리를 짧게 줘도 메시가 더 성기게 되지 않습니다.** 요청 기울기
(`far` − `near`) / `refinement_distance`에 따라, 성격이 다른 세 가지 사실입니다.

- *1 초과, 정확함.* 메셔에는 기울기 1을 줍니다(위 문단). 더 짧은 거리는 모두 비트 단위로 같은 메시를
  줍니다.
- *약 0.33과 1 사이, 근사이며 메셔의 사실.* 메셔는 자기 속도로 성기게 하므로 선택에서 떨어진 곳의
  메시가 요청보다 촘촘하고, 거리를 더 짧게 줘도 조금만 달라집니다. 400 µm 정육면체 안의 20 µm 상자에
  3 / 60 µm 등급을 주면 거리 60 µm(기울기 0.95)에서 사면체 8,681개, 150 µm(기울기 0.38)에서 10,112개가
  만들어집니다. 200 µm 정육면체 안의 20 µm 상자에서 40 µm까지 등급을 줘서 잰, 상자 밖의 평균 변 길이 /
  요청한 크기는 요청 기울기 0.2에서 1.18–1.29, 0.36–0.39에서 0.64–0.87, 0.72–0.78에서
  0.04–0.42입니다(상자 안에서는 어느 기울기에서나 1.28–1.40). meshloom에는 자체 등급 한계가 정의되어
  있지 않습니다.
- *추정의 모형.* 추정은 그런 등급을 모두 기울기 하나, 0.33으로 셉니다. 이는 맞춘 값이며(다음 문단)
  메셔가 보증하는 성질이 아닙니다. 위의 두 메시는 추정이 10,490으로 같습니다.

**선택의 폭은 `near`의 두 배쯤은 되어야 합니다.** 메셔가 선택 둘레에서 확실히 도달하는 셀은 많아야
2.27 `near`이고 그보다 곱지는 않습니다. 그보다 얇은 선택도 받지만, 그 안에서 얻는 크기는 `near`가 아니라
많아야 그 한계쯤입니다(`near` 2 µm로 등급을 준 1 µm 판은 둘레가 2 µm로 메시됨).

**등급이 있을 때의 추정.** T = 6.3 ∫ dV / s³, s = min(h_r, 1.2 lfs, c f_g)입니다. 위 추정에
6.3 ∫ [1 / min(s₀, c f_g)³ − 1 / s₀³] dV를 더한 것이며 s₀ = min(h_r, 1.2 lfs)입니다. f_g는 기울기를
g로 제한하고 고운 쪽 끝에 고정한 등급입니다. `near` ≤ `far`이면 `refinement_distance`를
max(`refinement_distance`, (`far` − `near`) / g)로 바꾼 등급이고, 고운 크기가 `refinement_distance`에서
시작해 그 너머로 이어지는 `near` > `far`이면 그 안쪽 거리 d에서 크기가
min(`near`, `far` + g (`refinement_distance` − d))입니다. c = 1.06, g = 0.33입니다. 적분은 격자 블록 위의
고정된 구적이어서 값이 재현되며, 등급이 없으면 이 항이 없고 추정값은 비트 단위로 그대로입니다. 이것은
추정이 세는 방식일 뿐입니다. 메셔에 주는 것은 문서의 등급이며, 기울기가 1을 넘을 때 위 문단의 한 가지만
바뀝니다.

**세는 일의 양은 문서의 한도로 제한됩니다.** 구적은 셀 하나에 약 10 µs와 0.65 kB가 듭니다(Linux,
2026-11-29. 보고값이며 관문이 아님). 한도를 크게 넘는 문서는 그 셀을 모두 치르게 됩니다. 두 규칙이 이를
제한합니다.

- *셀 한도.* 많아야 2.5 × `mesh.element_count_limit`개의 셀을 적분합니다(기본 한도에서 1,500,000개.
  등록된 문서는 많아야 추정의 2.227배가 필요함). 자르면 그 수를 넘게 되는 단계는 그대로 적분하며, 그때는
  더 거친 값입니다. 이 제한은 한도에 비례합니다. `element_count_limit`을 올리는 호출자는 일의 한도도 함께
  올립니다.
- *보증된 중단.* 단계마다 각 셀에는 그 셀이 더할 값의 하한이 있습니다. 셀 안에서 등급 크기의 상한과
  s₀의 하한으로 구합니다. 그 합으로 추정이 한도를 넘으면 세기를 멈추고, 거부 문구가 이를 알립니다
  (`E-MESH-ESTIMATE`). "component 'stack3d': at least 804967 tetrahedra from the element sizes
  (T = 6.3 sum(V/s^3), s the element size, smaller in thin layers and gaps; the count stopped once it was
  certainly over the limit); the limit is 600000 (mesh.element_count_limit)". 수는 멈춘 순간의 하한이어서
  한도 바로 위에 있습니다. 이 문서, 곧 산화막에 1 / 40 / 150 µm 등급을 준 카드 1의 전체 추정은 약
  290만입니다. 사용자는 "한도를 넘는다"는 것을 알게 되고, "다섯 배 넘는다"는 것은 알 수 없습니다. 멈추지
  않은 거부는 "about N"을 유지하며, 한도 아래의 문서는 결코 멈추지 않습니다. 그 추정은 비트 단위로 전체
  값입니다.

거부에는 자기 문구를 보이는 호출자를 위한 속성 둘이 있습니다. `tetrahedra`는 문구 속의 수이고,
`lower_bound`는 보증된 중단일 때만 True입니다. 이 문서에서 잰 값은 두 규칙이 없을 때 26 s와 1.3 GiB,
둘 다 있을 때 1.2 s와 0.4 GiB입니다. 산화막에 0.5 / 40 / 150 µm 등급을 주면(전체 추정 약 2,000만)
164 s와 7.9 GiB 대 0.4 s입니다. 중단은 시드로 만든 한도 초과 문서 64개(62개에서 중단됨)와 이 문서들에서
전체 값과 대조합니다. "at least N"은 전체 추정을 넘지 않습니다.

c와 g는 따로 만든 보정 집합에서 상대 잔차의 최소제곱으로 한 번, 함께 맞췄고 아래 검사를 재기 전에
고정했습니다([스터디](../../../../../../studies/mesh3d_estimate_grading_calibration.py). 경위와, 어느
수를 어느 고정 전에 보았는지를 적어 둠). 집합은 40 µm인 200 µm 정육면체 안의 20 µm 상자에 near 1, 2,
4 µm와 거리 50, 100, 200 µm로 far 40과 far 20까지 등급을 준 것, 그리고 같은 상자가 스택의 10 µm 층을
지나는 것으로, 21가지입니다. 맞춘 뒤 만든 수 / 추정은 0.786–1.226입니다. 상수 하나에 제한이 없는 첫
형태는 미리 정한 중단 기준(보정 집합에서 만든 수 / 추정 0.67–1.5)에 **실패**했습니다. 0.848–2.052였고
near 4 µm, 거리 50 µm인 경우가 2.052였습니다. 제한을 둔 형태가 단 한 번의 재등록입니다.

| 검사 | 사례 | 대역 | 만든 수 / 추정(Linux, 2026-11-29) |
|---|---|---|---|
| K1–K4 | 고정 전에 재지 않은 보정 확인 집합: 60 µm인 400 µm 정육면체 안의 20 µm 상자, near 3, far 60, 거리 60, 150, 400 µm; 40 µm인 200 µm 정육면체 안의 40 µm 상자, near 2, far 30, 거리 80 µm | 0.67–1.5 | 0.828(8,681 / 10,490), 0.964(10,112 / 10,490), 0.919(42,567 / 46,328), 1.086(78,484 / 72,283) |
| D4(b), 블라인드 | 등급 하나를 더한 Studio 카드 1: `via`에서 near 1 µm, far 40, 거리 200 µm(만든 수는 미리 알았고 추정은 몰랐음); `SiO2`에서 near 3 µm, far 40, 거리 150 µm(만든 적도 추정한 적도 없음). main 단계(`OPENPHYSICS_GEOMETRY3D_FULL=1`) | 0.67–1.5 | 1.040(86,406 / 83,119); 1.218(211,654 / 173,704) |
| D4(b), **블라인드 아님** | `via`에서 near 2와 1.5 µm(far 40, 거리 200 µm)로 등급을 준 카드 1. 이 둘의 추정은 고정 전에 c = 1, 제한 없는 상태로 실수로 보았음 | 0.67–1.5 | 1.029(34,767 / 33,786); 1.008(47,156 / 46,776) |
| D4(a) | 1.5 / 40 / 200 µm인 카드 1에서 만든 크기: 한 점에서 목표의 두 배 안에 있는 사면체의 평균 변 길이를 목표 min(h_r, f_g)로 나눈 값. 비아 중심과 그 아래 50, 150 µm | 0.64–1.92 | 1.375, 1.224, 1.349 |
| D6 | 등급 둘과 영역 크기가 최솟값으로 합쳐짐: 40 µm인 400 µm 정육면체에 4 / 40 / 200과 5 / 40 / 200 µm로 등급을 준 상자와 `element_size` 4 µm인 상자. 각 점에서 가장 작은 후보가 다음 후보의 1/3.5 이하 | 0.64–1.92 | 1.424, 1.219, 1.568 |
| D4(c), D4(d) | 한도를 넘는 등급 문서; 같은 문서에서 등급 항을 0으로 강제한 경우 | 메시 전에 `E-MESH-ESTIMATE`; 메시 뒤에 `E-MESH-COUNT` | 적은 대로 |
| D5 | 등급 없음: meshloom 호출과 추정; 등급 메시를 새 프로세스 둘에서 | 같은 호출과 비트 단위로 같은 추정; 같은 SHA-256 | 적은 대로 |

대역 0.64–1.92는 meshloom 자체의 등급 기준(1.281 × [0.5, 1.5], [meshloom](../meshloom/overview.md))이며
재기 전에 정했습니다. D4(a)와 D6는 요청 기울기가 0.2 이하여서 g에 기대지 않습니다. 그 집합의 검사 하나 더, K5(크기가 다른 영역 옆의 등급: 2 / 40 / 100 µm 등급을 준 20 µm 상자와 10 µm인 둘째 상자)는
1.036(20,673 / 19,960, 2026-12-01)입니다. 등급 항과 더 고운 영역 옆을 세는 항은 그대로 더합니다. 두 항이
같은 부피에 함께 작용하면 합이 그 부피를 두 번 세므로, 합은 어느 한 항만 쓴 값보다 작지 않습니다. 이는 두
항에 대한 말이며 메시에 대한 말이 아닙니다(여기서 추정은 만든 수보다 3.5 % 적음). 검사는
`tests/simcase/test_mesh3d_distance_grading.py`와 `tests/simcase/test_mesh3d_estimate_grading.py`에 있습니다.


등급의 main 단계 검사(블라인드 D4(b) 사례, 가시성 시험의 배치 20개 전부, 작업 한도의 문서 64개와 전체 값,
[thermal.steady3d](thermal_steady3d.md)의 X3)는 `OPENPHYSICS_GEOMETRY3D_FULL=1`일 때만 정의됩니다. main push와
수동 dispatch가 CI 작업 `geometry3d-full-grading`에서 실행합니다. 이 쪽의 그 수들은 그 스위치로 로컬에서 실행한 값입니다. 나머지는 풀
리퀘스트에서 실행합니다.

`simcase.mesh3d_route(document, component=None)`는 구성 요소를 메시할 경로를, 추정도 메시도 없이 해석한 형상만으로
알려 주므로 추정이 거부되어도 답합니다. 단독 `layers` 피처는 `"extrude"`(meshine 압출기), meshloom builder 모양의
원통과 구는 `"builder"`, 그 밖은 `"meshloom"`(프리즘, 일반 원통과 구)입니다. `estimate_mesh3d`(그 `route`)와 3D
종류가 쓰는 하나의 규칙이며, 파서가 거부하는 문서는 파서의 `GeometryError`를 그대로 냅니다.

`simcase.DEFAULT_ELEMENT_COUNT_LIMIT`는 `mesh.element_count_limit`가 없는 문서의 사면체 한도,
`simcase.TETRAHEDRA_PER_VOLUME`은 추정에 쓰는 요소 크기 세제곱당 사면체 수, `simcase.point_cap(limit)`은 사면체 한도에
해당하는 meshloom의 `max_points`입니다. Studio의 CAD 메시 경로도 같은 세 값을 써서 거부와 상한이 이 엔진과 같습니다.

`simcase.estimate_mesh3d(document, component=None)`는 메시하지 않고 추정만 줍니다.
`component`, `tetrahedra`(정수로 반올림한 T), `limit`(적용되는 `mesh.element_count_limit`),
`seconds`(추정 시간, 2 s에 추정 사면체당 0.26 ms를 더한 값, [메시 시간](#메시-시간)),
`diagnostics`(`build_mesh3d`가 더하는 것과 같은 `I-MESH-ESTIMATE`)를 가진
`Mesh3DEstimate`입니다. `build_mesh3d`가 meshloom 전에 돌리는 것을 그대로 돌리므로, 메시를
막는 거부는 모두 같은 문구로 추정도 막습니다: 한도를 넘으면 `E-MESH-ESTIMATE`, 메셔 허용
오차보다 작은 조각은 `E-CONTRACT`, 그리고 `E-3D-COMBINATION` 등. Studio는 한도를 넘는 문서를 메시 프로세스를
시작하기 전에 거부하려고 이것을 부릅니다([3D 보기](studio_3d.md#메시)).
`build_mesh3d`가 `meshine.extrude` 경로로 돌려 거부하는, 판 `layers` 피처 하나만 가진 구성 요소는 그 경로의
개수, 곧 3 × 발자국 삼각형 × 물질이 있는 하위 층을 받습니다(`route` `"extrude"`). 발자국의 하한
A / (0.468 h²)가 삼각형 10,000개 이하이면 2D 발자국을 메시해 정확한 개수를 줍니다(0.8 mm의 E1은 만든 메시와 같은
7,680개를 약 20 ms에, 0.4 mm는 49,152개를 약 40 ms에; `count` `"exact"`). 그보다 크면 그 하한을
"at least N tetrahedra (extrude route; the exact count is known after the footprint mesh)"로 줍니다(`count`
`"lower bound"`; 0.468 h²는 meshine 세분이 남기는 가장 큰 삼각형, 외접원 반지름 ≤ 0.6 h). 어느 쪽이든 한도는
메시 전에 거부합니다. 하한만 알고 그것이 한도 아래이면 `build_thermal3d_mesh`가 발자국 메시 뒤, 압출 전에 정확한
개수를 확인하고 같은 문구의 `E-MESH-ESTIMATE`로 거부하므로, 한도를 넘는 메시는 만들어지지 않습니다. 이 경로의
초는 대략입니다(이 경로는 사면체당 시간을 따로 둡니다: `EXTRUDE_SECONDS_PER_TETRAHEDRON`, 재지 않음). 그 메시지는 아래와
같은 반올림으로 초의 3분의 2부터 초까지의 범위를 줍니다(*meshing takes roughly 12 s to 18 s*, 두 끝이 같게 읽히면
*roughly 2 min*). 그 밖에는 `route`가 `"meshloom"`이나 `"builder"`, `count`가
`"estimate"`입니다.

meshloom은 simcase의 의존성이 아닙니다. 없으면 `build_mesh3d`와 그것으로 메시를 만드는 3D 종류는 메시 전 거부들
다음에 이름으로 거부합니다(2026-12-07 추가; 그전에는 맨 `ModuleNotFoundError`). 표시와 같은 꼴입니다:
`geometry.components.<name>`에서 `E-CONTRACT`, “component '<name>': meshing it needs meshloom, which is not
installed (install it with pip install "openphysics[cad]")”. `estimate_mesh3d`는 builder 경로와 일반 원기둥·구에서 같은 문구로
거부합니다(그 곡면을 meshloom으로 샘플링하므로). 프리즘에서는 아무것도 샘플링하지 않으므로 개수를 그대로 줍니다.

`simcase.geometry_engine3d.evaluate3d(model, component=None)`은 `simcase.geometry_document.parse`로 읽은
모델의 영역 구성만 돌려줍니다. 압출 경로로 메시되는, `layers` 피처 하나만 가진 구성 요소는 거부합니다. 표시용(Studio)
`simcase.display_complex3d(model, component=None)`은 그런 구성 요소를 포함해 meshloom 경로가 받는 모든
`3d` 구성 요소의 정확한 영역 구성, 곧 meshloom 경로가 만들 구성을 돌려줍니다. 아무것도 메시하지 않으며
`build_mesh3d`가 하거나 거부하는 것을 바꾸지 않습니다. `model`은 `simcase.parse_geometry`가 돌려주는 것이고,
`3d` 구성 요소가 정확히 하나이면 `component`를 생략할 수 있습니다(옆의 2d 발자국은 괜찮음). 모르는 이름, `2d`나
축대칭 구성 요소, `3d` 구성 요소가 없거나 여럿인데 이름을 생략한 경우는 이름을 밝혀 거부합니다
(`geometry.components.<name>`에서 `E-CONTRACT`).


### 메시 시간

엔진과 Studio가 meshloom과 builder 경로의 메시 단계에 밝히는 시간은 요소 개수로 낸 추정이며, 상한도 실행 전체의
시간도 아닙니다(실행은 풀이도 합니다): 2 s에 추정 사면체당 0.26 ms를 더합니다(`mesh3d_estimate.mesh_seconds`,
`START_SECONDS`, `SECONDS_PER_TETRAHEDRON`). 2 s는 메시 작업을 시작하고 결과를 읽는 시간입니다. 메시지에는 상수가
없습니다: *meshing takes about N s (estimated from the element count; a document whose count is under-estimated,
or a slower machine, can take longer)*, 1분부터는 *about N min*. 엔진의 메시지, Studio, 형상 실험 페이지는 한 규칙으로
시간을 씁니다(`mesh3d_estimate.mesh_time_text`와 페이지의 `meshTimeText`, 둘 다 사례 표 하나
`tests/simcase/mesh_time_text_cases.json`을 따름). 올림하므로 추정보다 작게 보이지 않습니다: 60 s 미만은 초 단위,
60 s부터는 분 단위이므로 1분부터는 말이 추정의 두 배까지 될 수 있습니다(60.1 s는 *about 2 min*; 6.36 µm의 카드 1인
157.4 s는 *about 3 min*).

**한 기계에서 잰 결과.** 아래는 목표가 아니라 한 기계에서 날짜와 함께 본 결과이며, 시간은 기계와 그 부하에 따라
달라집니다. Intel Xeon 2.30 GHz, 4 vCPU, 코어당 스레드 하나인 클라우드 컨테이너에서 기록된
연구(`studies/mesh3d_time_bound_study.py`, 결과는 `studies/mesh3d_time_bound_results.json`: Studio 카드 1과 2를 추정
사면체 약 8,000개부터 580,000개까지, 위의 G-3과 G-4 문서, 모두 Studio의 메시 작업으로 세 번씩; main ddaf0df9,
2026-11-29)는 추정을 넘는 실행을 찾지 못했습니다: 추정은 가장 느린 반복의 1.34–2.66배(중앙값 2.34)였습니다. 연구의
3배 이하, 중앙값 2.5 이하라는 목표는 잰 뒤 이 데이터에서 고른 것이며 어떤 시험도 확인하지 않습니다. 이전의 추정
사면체당 0.6 ms는 그 기계에서 잰 시간의 2.5–6.1배였습니다.

**들어맞지 않는 곳.** 추정은 개수에 기대므로 개수가 낮으면 추정도 낮습니다. 연구에서 가장 빠듯한 경우인, 산화막과
비아를 3.4 µm로 둔 G-3(36.9 s 대 27.5 s, 여유 1.34)은 만든 수 / 추정 1.06이었습니다. 문서에 기록된 가장 높은 만든 수 /
추정(1.40, G-2)에서는 그 여유가 약 1.0으로 떨어지고, 개수 시험이 받아들이는 범위(G-3과 G-4는 1.5까지, G-1과 G-2는
2.0까지) 안에서는 1 아래로 내려갑니다. 더 느리거나 부하가 걸린 기계도 더 걸립니다. 부분들이 개수가 보지 못할 만큼
얇은 조각에서 만나는 문서(저장소의 `slow_patch` 시험 문서: 추정 약 3 s)는 추정을 훨씬 넘겨 돕니다. meshloom 버전과
상관없이 시험(`tests/simcase/test_studio_mesh3d_process.py`)이 확인하는 것은, 작업이 추정의 두 배를 넘고 최소 8 s가
지나도 *taking longer than the estimate*가 켜진 채 메시 중이며, Cancel이 2 s 안에 끝내고 프로세스와 파일을 남기지 않는다는
것입니다. 아무도 취소하지 않을 때 어떻게 끝나는지는 meshloom 버전에 따라 다릅니다: 기록된 실행에서는 몇 분 동안 돌고
끝난 메시로(main 1ba1ab0c, 114 s), 또는 개수 거부로(main f3af49fd, 아래 표) 끝났습니다.
잇는 면 없는 얇은 틈은 meshloom의 "thin gap" 메시지로 곧바로 거부됩니다. 연구 밖에서 Studio의 메시 작업으로 한 번
잰 결과(이 변경을 담은 main f3af49fd, meshloom 커널 sha256 e5e240fe…, 같은 종류의 기계, 한 번에 작업 하나,
2026-11-29; `studies/mesh3d_time_outside.py`, 출력은 `studies/mesh3d_time_outside_results.jsonl`):

| 문서 | 경로 | 추정 사면체 | 추정 (s) | 만든 사면체 | 걸린 시간 (s) | 결과 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| `thin_gap`(시험 문서) | meshloom | 7,083 | 3.84 | — | 0.675 | 곧바로 거부("thin gap") |
| 상자 안의 구(2 m 안에 r 0.5 m, h 0.1 m) | builder | 50,400 | 15.1 | 42,873 | 5.231 | 안 |
| 배포된 카드 2 | builder | 25,200 | 8.55 | 23,427 | 3.332 | 안 |
| G-2 상자 묶음, 시드 0–9, 0.25 mm | meshloom | 2,822–9,677 | 2.73–4.52 | 3,946–12,225 | 1.372–3.034 | 안(만든 수 / 추정 1.03–1.39) |
| `slow_patch`(시험 문서) | meshloom | 2,782 | 2.72 | — | 116.627 | **넘음**: 사면체 612,598개에서 개수 거부로 끝남(한도 600,000) |

압출 경로는 따로 대략적인 사면체당 0.4–0.6 ms를 둡니다(`EXTRUDE_SECONDS_PER_TETRAHEDRON`, 재지 않음).

## 만드는 것

- **프리즘.** 모든 `box`, 모든 판 층(`material`이 있고 `footprint`가 없는 층), 사각형·사다리꼴·다각형
  프로파일의 모든 `extrude`는 수직 프리즘입니다. 판 층은 정확한 z 높이 사이에서 도메인 x–y 범위를 덮으며,
  셀 이름은 압출 경로처럼 `region`, 없으면 재료 이름입니다. 압출의 프로파일은 그대로 2D 엔진에 들어가므로
  유도된 점(사다리꼴 꼭짓점, 기울어진 변의 교점)은 정확한 유리수로 남습니다.
- **나중 피처가 이김.** 모든 프리즘의 발자국을 경계를 모두 남긴 채 [2단계 엔진](geometry_engine.md)에
  한 번 넣습니다. 그래서 잘게 나뉜 2D 셀마다 그 셀을 품는 프리즘의 정확한 집합이 붙습니다. 구성 요소를
  서로 다른 모든 z 높이에서 자르면, 판 구간 안에서 셀의 영역은 그 셀을 품는 마지막 활성 프리즘의 것이고,
  없으면 배경입니다. 이는 계약의 판 구간별 규칙, 곧 그 판 구간에서 활성인 프리즘을 2단계 엔진으로 푼 "나중
  피처가 이김" 배열과 같습니다. 셀은 2D 셀 하나 × 판 구간
  하나이며, `material: null`이면 빈 공간입니다. `em.driven3d` 문서에서는 이 빈 공간이 완전 도체이고, 날카로운
  모서리에서 메시를 잘게 합니다([도파관 안의 금속](em_driven3d.md#도파관-안의-금속)). 다른 종류는 그러지 않습니다.
- **면.** 수평면은 위아래 영역이 다르거나 한쪽이 도메인 밖인 곳에, 수직면은 2D 곡선 양쪽의 영역이 다른
  곳에 있습니다. 빈 공간 셀 둘 사이, 빈 공간 셀과 바깥 사이의 면은 메시하지 않고 목록에도 없습니다.
  양쪽과 출처가 같은 면은 평면 안에서, 그리고 판 구간을 건너 합칩니다. 경계가 꼭짓점에서 자기와 만나는
  수평면은 사각형(축 정렬 경계)이나 2D 셀로, 꼭짓점에서 꼬인 2D 셀은 제 꼭짓점 위의 삼각 분할 가운데 가장
  작은 높이가 가장 큰 것으로 나눠([압출](#압출슬라이스-2)), meshloom이 받는 모든
  루프가 단순하게 합니다. 기울어진 옆면은 2D 곡선 하나와 판 구간 연속마다 수직 사각형 하나입니다. 모든 2D
  꼭짓점에서 나누고 수평면도 기울어진 변 위의 꼭짓점을 모두 지니므로, 반올림한 뒤 기울어진 변 안에 점을
  넣을 일이 없습니다.
- **출처.** 면은 그 면을 품는 표면의 모든 부분을 가집니다. 그 피처가 이웃 셀을 가졌는지와 상관없습니다.
  `<box>.x0` … `<box>.z1`, `domain.x0` … `domain.z1`, 판 층은 `<id>.<layer>.bottom`,
  `<id>.<layer>.top`, 옆면 `<id>.<layer>.domain.x0` … `<id>.<layer>.domain.y1`, 압출은 뚜껑
  `<id>.bottom`, `<id>.top`과 옆면의 프로파일 부분 이름(계약 A4: 사각형과 사다리꼴은 `left`, `right`,
  `y0`, `y1`, 다각형은 `e1` … `eN` 또는 `edges` 이름)입니다. 판 층 옆면 이름은 계약의
  `<id>.<layer>.domain.<side>`에 3D 도메인 면 이름을 쓴 것으로, 2D 이름은 층 뚜껑(`<id>.<layer>.bottom`,
  `.top`)과 겹치기 때문입니다. `meshine.extrude`는 출처를 내지 않으므로 두 경로가 이 이름을 다르게 쓸 수
  없습니다. 수직면은 그 판
  구간에서 활성인 프리즘의 부분만 가집니다.
- **태그.** 도메인 면 위의 외부 면은 `x0`–`z1`, 그 밖의 외부 면(빈 공간 셀과 맞닿은 면)은 `void`입니다.
  `boundary_tags`가 이름을 바꾸며, 먼저 맞는 항목이 이깁니다.
- **선택**은 계약의 [선택자 규칙](geometry_document.md#선택자-규칙동결)을 따릅니다. `{"boundary": "z0"}`(태그),
  `{"boundary": "domain.z0"}`와 `{"boundary": "cap.z1"}`(출처 이름), `{"boundary": "cap"}`(출처가 그 피처를
  가리키는 모든 면), `{"boundary": {"between": [a, b]}}`, `{"boundary": {"of": a}}`, `{"region": name}`,
  `{"region": {"feature": id}}`, `{"region": {"material": m}}`. 아무것도 고르지 않는 이름 있는 선택은
  `optional`이 아니면 거부합니다. 어떤 영역도 고르지 않는 `mesh.controls` 항목도 `optional` 선택을 가리키지 않으면
  거부합니다. 거리 grading은 전과 같고, `element_size` 제어는 `mesh.controls[i]`의 `E-CONTRACT`입니다(전에는
  받아들이고 아무 크기도 주지 않았습니다).
  모두 빈 곳인 선택에 준 `element_size`도 거부합니다(`mesh.controls[i].element_size`의 `E-CONTRACT`). 빈 곳은 메시하지 않기
  때문입니다. 그 둘레를 촘촘히 하려면 `near`, `far`, `refinement_distance`를 주십시오.
  빌드가 풀지 못하는 선택이나 경계 태그(모르는 이름이나 피처, 자기 자신을 가리키는 선택, 아무것도 고르지 않는
  선택)는 자기 경로 `geometry.components.<name>.selections.<selection>` 또는
  `geometry.components.<name>.boundary_tags[i].select`에서 거부합니다. 빌드 안에서 경로 없이 나는 그 밖의
  거부(내부 거부)는 `geometry.components.<name>`에 놓입니다.

## 압출(슬라이스 2)

사각형·사다리꼴·다각형 프로파일의 `extrude`는 `zmin`과 `zmax` 사이의 프리즘입니다. 상자, 판 층과 자유롭게
섞이며, 나중 피처가 이깁니다.

- **정확한 점.** 프로파일은 그대로 2단계 엔진에 들어갑니다. 유도된 점(사다리꼴 꼭짓점, 기울어진 두 변이
  만나는 곳, 다른 프로파일의 기울어진 변 위에 놓인 꼭짓점)은 넘기기 전까지 pm 단위의 정확한 유리수로 남고,
  넘길 때 한 번만 반올림합니다(규칙 H1).
- **기울어진 옆면.** 기울어진 옆면은 2D 곡선 하나와 판 구간 연속마다 수직 사각형 하나이며, 모든 2D 꼭짓점에서
  나눕니다. 기울어진 곡선의 끝점은 그 끝점이 닿는 축 정렬 면의 꼭짓점으로 남으므로, 사각형은 다른 면과 변
  전체로 만납니다.
- **부분 이름(계약 A4).** 뚜껑은 `<id>.bottom`과 `<id>.top`입니다. 사각형과 사다리꼴 옆면은 `y0`, `right`,
  `y1`, `left`입니다(프로파일의 `bottom`과 `top`은 뚜껑과 겹치지 않도록 `y0`과 `y1`이 됨). 다각형 옆면은
  `e1` … `eN` 또는 `edges` 이름입니다.
- **꼬인 셀.** 경계가 꼭짓점에서 자기와 만나는 2D 셀은 단순한 루프가 아니므로 하나로 넘길 수 없습니다. 경계가
  축 정렬이 아니면, 제 꼭짓점 위의 삼각 분할 가운데 가장 작은 높이(2 넓이 / 가장 긴 변)가 가장 큰 것으로
  나눕니다. 셀의 다각형에서 정확한 동적 계획법으로 찾으며, 구멍이 하나이면 가능한 모든 다리로 잇고 가장 좋은
  것을 남기므로 모든 삼각 분할 가운데 최적입니다. 처음 찾은 귀(ear)를 자르면 입력에 없는 가는 조각이 남을 수
  있습니다. 가장 작은 조각이 13 µm인 셀에서 두께 0.33 pm인 것이 그랬습니다. 구멍이 둘 이상이면 구멍마다 가장 짧은
  유효한 다리로 잇습니다(그 다리들을 담는 삼각 분할 가운데 최적). 다리는 앞선 다리를 가로지르지 않고, 양 끝 모두에서
  자기가 쓰는 꼭짓점 자리의 안쪽 각 안에 놓입니다. 다각형에서는 앞선 다리가 끝나는 곳에서, 구멍에서는 두 피처가 한
  꼭짓점에서 닿아 한 구멍 고리가 그 꼭짓점을 두 번 지나는 곳에서 꼭짓점이 되풀이됩니다.
  `tests/simcase/test_geometry_engine3d_pinched_cells.py`에서 확인합니다. 꼭짓점을 나눠 가진 삼각형 둘과 삼각형
  몇 개가 있는 슬래브(시드 집합 40개, 전체 단계에서 400개), 한 꼭짓점을 두 번 지나는 구멍 고리가 다른 구멍 옆에
  있는 손으로 쓴 문서 4개, 공유 꼭짓점이 다리의 가장 가까운 끝이 되도록 만든 집합과 격자 위에서 닿는 다각형
  집합(시드 5개씩, 전체 단계에서 300개씩)입니다. 시드로 만든 슬래브, 손으로 쓴 문서와 공유 꼭짓점이 가장 가까운 문서에서는 영역별 부피를
  정확한 값과 비교합니다. 격자 문서에서는 전체 부피를 확인합니다. 손으로 쓴 문서와 공유 꼭짓점·격자 문서에서는
  삼각형의 방향, 셀 내부에 포함되는지, 내부끼리 겹치는지, 셀을 빈틈없이 덮는지도 독립적으로 검사합니다. 구멍이 하나인 꼬인 셀이 가장 비쌉니다. 모든 다리를 시도하고 다리마다 동적 계획법 전체를 돌립니다
  (2026-12-01 관찰: 다각형 구멍을 둘러싼 다각형 벽과 구멍에 닿는 작은 돌기, 꼭짓점 67개, 한 번 만드는 데 방향 판정
  76,673,196번과 66초).
- **허용 오차 미만.** 계약의 허용 오차 미만 거부는 유도된 꼭짓점을 정확하게 잽니다. 입력에 대각선의 3e-8보다
  작은 조각이 있는 집합(흔히 다른 프로파일의 변에서 pm 미만 떨어진 꼭짓점)은 넘기기 전에 이름을 밝혀
  거부합니다.

다음은 2026-12-04에 다리 규칙을 바꾸기 전(main `5caf77fcc`)과 후의 `display_complex3d` 결과를 비교한
표입니다. ‘같음’은 기록한 층 높이와 셀·면 필드의 다이제스트가 같다는 뜻입니다. 대조군은 `e35a8101`의
`many_holes`(구멍 수 여섯 종류, 시드 100–139)와 `plate`(다섯 종류, 시드 0–39)입니다.

| 문서 | 전체 | 같음 | 이전에 거부, 이제 생성 | 양쪽에서 생성하나 달라짐 | 새로 거부 |
|---|---:|---:|---:|---:|---:|
| 고정된 슬래브 구성 4개 | 4 | 2 | 2 | 0 | 0 |
| 꼭짓점에서 닿는 삼각형이 있는 슬래브 | 400 | 307 | 93 | 0 | 0 |
| 손으로 쓴 문서 | 4 | 0 | 4 | 0 | 0 |
| 공유 꼭짓점이 가장 가까운 다리 끝 | 300 | 145 | 155 | 0 | 0 |
| 격자 위에서 닿는 다각형 | 300 | 174 | 126 | 0 | 0 |
| 분리된 구멍이 있는 슬래브 | 240 | 240 | 0 | 0 | 0 |
| 분리된 구멍이 있는 판 | 200 | 200 | 0 | 0 | 0 |

## 다른 피처와 함께 쓴 발자국 층(슬라이스 5b)

다른 피처와 함께 놓인 `layers` 피처의 발자국 층은 그 층의 정확한 z 범위에 걸친 수직 프리즘의 "나중 피처가
이김" 묶음이며, 목록 순서에서 `layers` 피처의 자리에 놓입니다. 첫 프리즘은 도메인 x–y 범위를 덮고 발자국의
배경을 받습니다. 이어서 발자국 피처마다 발자국 자신의 순서대로 프리즘 하나가 옵니다. 각 프리즘은 그 영역에
대한 층의 `map` 항목, 없으면 그 영역 자신의 재료(null이면 빈 공간)를 받고, 이름은 명시한 `region`, 없으면
재료 이름입니다. 이는 `geometry_document.layer_stack`이 압출 경로의 셀에 이름을 붙이는 방식과 같습니다.

- **묶음인 까닭.** 이 묶음의 "나중 피처가 이김"은 발자국 자신의 2D 배열과 같으므로, 그 판 구간은 압출기의
  영역 × 층 표와 같습니다. 새 배열 코드가 필요 없고, 프리즘은 압출과 같은 경로를 지납니다.
- **이름.** 뚜껑은 `<id>.<layer>.bottom`과 `.top`, 배경의 옆면은 `<id>.<layer>.domain.<side>`, 발자국 피처의
  옆면은 2D 부분 이름으로 `<id>.<layer>.<발자국 피처 id>.<part>`입니다(사각형은 `bottom`, `right`, `top`,
  `left`, 다각형은 `e1` … `eN` 또는 `edges`). 셀은 `<id>.<layer>`를 지닙니다.
  둘은 깊이로 구별됩니다. 뚜껑 이름은 점으로 나뉜 부분이 셋, 옆면 이름은 넷이므로 `<id>.<layer>.bottom`은
  층의 뚜껑이고 `<id>.<layer>.<feature>.bottom`은 사각형의 옆면입니다.
- **받는 것과 거부하는 것.** 발자국은 `finalize: "later_wins"`의 사각형·사다리꼴·다각형 피처를 받습니다.
  원이나 경로, 선분, `finalize: "imprint"`는 이름을 밝혀 거부합니다(`layers` 피처에서 `E-3D-COMBINATION`).
- **혼자일 때.** 혼자인 발자국 묶음은 `meshine.extrude` 경로를 유지하며, `display_complex3d`는 예전처럼 이를
  거부합니다.

## builder 모양의 원통과 구(슬라이스 3)

피처가 pm 값에서 `meshloom.builder`의 공개 구성 하나와 정확히 맞는 `3d` 구성 요소는 그 builder가
`mesh.element_size`로 메시합니다. builder의 입력을 그대로(`max_points` = `mesh.element_count_limit` / 3, 올림)
`meshloom.generate3d`에 넘기므로 메시는 비트까지 builder의 메시이며, 태그는 그 뒤에 문서의 출처 이름으로
바꿉니다.

| 문서 | builder | 출처 |
|---|---|---|
| 재료가 있고 `zmin`·`zmax`가 도메인의 것이며 x–y에서 도메인 안에 엄격히 있는 `cylinder` 하나, 재료가 있는 배경(판) | `via_in_slab`(C4) | `<id>.side`, `<id>.bottom`과 `<id>.top`(`domain.z0`, `domain.z1`과 함께), `domain.x0` … `domain.z1` |
| 재료가 있고 도메인 안에 엄격히 있는 `sphere` 하나, 재료가 있는 배경 | `sphere_in_box`(C5) | `<id>.surface`, `domain.x0` … `domain.z1` |
| `sphere` 하나, 배경 `material: null`(도메인은 경계만 줌) | `sphere`(C1) | `<id>.surface` |
| 가장 바깥 것부터 적은 동심 구(나중 피처가 이겨 껍질이 됨), 배경 `material: null`, 가장 안쪽은 `material: null`(구멍) 가능 | `nested_spheres`(C11) | 각 구의 `<id>.surface` |

도메인 면 위의 외부 면은 그 면의 태그(`x0`–`z1`), 나머지는 `void`입니다. 경계면은 상자처럼 영역 쌍으로
키를 둡니다. 곡면은 builder가 표본화하며(고리와 측지 표본화는 meshloom에 있음), 표본화한 곡면마다 그 피처에서
`I-SURFACE-SAMPLED`(정보)로 알립니다. 출처 이름, 종류, pm 단위의 정확한 매개변수, m 단위의 h,
`meshloom.__version__`과 `kernel_version()`을 붙인 builder, builder 점에서 읽은 표본화(고리당 점 수 m과 고리 z
높이, 시상 한계 r(1 − cos(π/m)), 또는 측지 빈도 n), 곡면 위 메시 노드가 정확한 매개변수에서 벗어난 V5 측정값을
담습니다. `result.complex`는 `None`입니다. 표본화한 곡면의 정확한 구성은 아직 만들지 않으며, `evaluate3d`와
`display_complex3d`는 그런 구성 요소를 이름을 밝혀 거부합니다(`geometry.components.<name>`에서
`E-3D-COMBINATION`). 그런 구성 요소는 `simcase.display_shapes3d`가 그립니다([표시 모양](#표시-모양)).

크기는 하나만 받습니다. 표본화한 곡면이 있으면 피처나 배경의 `element_size`, `mesh.controls` 크기,
`selections`, `boundary_tags`를 뒤 슬라이스까지 이름을 밝혀 거부합니다.

허용 오차 아래 거부도 여기에 적용되며, 넘기기 전, 닿음과 가로지름 줄기 뒤에 돕니다. 가장 작은 정확한 틈(C4는
비아 곡면에서 도메인 옆면마다, C5는 구에서 도메인 면마다, C11은 이웃한 반지름의 차)이 대각선의
`MESHER_RELATIVE_TOLERANCE`(3e-8)보다 작으면 `geometry.components.<name>`에서 `E-CONTRACT`와 파서의 문장으로,
나중 피처 이름을 밝혀 거부합니다. C1과 C11의 도메인은 빈 공간의 경계만 주므로(그곳에서 builder는 상자를 메시하지
않음) 구와 도메인 사이 거리는 검사하지 않습니다.

### 표시 모양

`simcase.display_shapes3d(model, component=None)`는 `Display3D`를 돌려줍니다. builder 모양 구성 요소를
Studio 3D 보기에 그리기 위한 표시 모양이며 메시와는 따로입니다. 아무것도 메시하지 않고 `build_mesh3d`가 하거나
거부하는 것을 바꾸지 않습니다. 구성 요소는 `display_complex3d`처럼 고릅니다. 어느 builder도 받지 않는 것은
`recognise`의 문구 그대로 거부하고(피처를 밝힌 `E-3D-COMBINATION`, 닿음·가로지름 줄기 포함), 원통도 구도 없는
구성 요소는 `display_complex3d`를 가리키며 이름을 밝혀 거부합니다(`E-CONTRACT`).

`Display3D`는 `component`, builder `shape`, `domain`(pm), `length`(표시 길이 ℓ = 영역 대각선 / 200, pm),
`faces`, `regions`, `note`, `section(axis, at_pm)`을 가집니다. `faces`와 `regions`는 속성 형식
`simcase.geometry_display3d.DisplayFace`와 `DisplayRegion`을 담습니다(`simcase.__all__`에는 없으며, 그 필드가
Studio가 읽는 계약입니다).

- `DisplayFace`: `index`, `shape`(`plane`, `cylinder`, `sphere`), 평면이면 `axis`(0–2)와 `coord`(pm), 곡면이면
  `None`, `names`(정렬: 그 면이 대신하는 메시 삼각형의 출처 이름), `tag`(`x0` … `z1`, 그 밖은 `void`, 내부면은
  `None`), `exterior`, `minus`와 `plus`(영역 이름. 평면의 minus 쪽은 좌표가 작은 쪽이고, 곡면의 minus 쪽은
  **바깥**, plus 쪽은 **안**이어서 `via.side`는 background | via로 읽힘), `area`(m², 정확한 면의 넓이),
  `segments`(고리의 n, 구의 f, 직사각형은 0), `vertices`((V, 3) float64 pm, 평면에서는 축 좌표가 정수 `coord`와
  정확히 같음), `triangles`((T, 3) int64), `edges`((E, 2, 3) float64 pm, 윤곽).
- `DisplayRegion`: `name`, `material`, `void`, `volume`(m³, 정확한 물체의 부피), `faces`(그 영역이 한쪽에 있는
  면의 id).

`section(axis, at_pm)`(axis는 `"x"`, `"y"`, `"z"` 또는 0–2)은 dict를 돌려줍니다: `segments`((S, 2, 3) float64
pm), `faces`(선분마다 면 id), `regions`(평면이 만나는 void가 아닌 영역). 영역 밖의 평면은 거부합니다.

| 모양 | 면(이름 집합) |
|---|---|
| C4 `via_in_slab` | 옆면 직사각형 넷 `domain.x0` … `domain.y1`, z0에서 고리 {`domain.z0`}와 원판 {`<id>.bottom`, `domain.z0`}, z1도 같음, `<id>.side`(background \| via) |
| C5 `sphere_in_box` | 직사각형 여섯과 `<id>.surface`(내부) |
| C1 `sphere` | `<id>.surface`(외부) |
| C11 `nested_spheres` | 반지름마다 구 하나 `<id>.surface`, builder가 붙인 대로 내부 또는 외부 |

면마다 이름 집합이 그 면이 대신하는 메시 삼각형의 이름 집합과 같아서, 고른 면이 메시의 이름을 줍니다. 표시
규칙(채택 설계 §4.3): 곧은 모서리의 평면은 정확합니다. 원통 옆면은 내접 n각형 고리 둘이며
n = min(256, max(48, ⌈2πr/ℓ⌉)), 원판은 같은 n각형의 부채, 고리는 그것과 직사각형 사이의 띠이고 모든 꼭짓점이
정확한 평면 위에 있습니다. 구는 빈도 f = min(64, max(8, ⌈1.05 r/ℓ⌉))의 정이십면체 측지 격자(꼭짓점 10 f² + 2개)이며
모든 꼭짓점이 구 위에 있습니다. 단면은 정확합니다. 원통을 z로 자르면 n각형, x나 y로 자르면 ±√(r² − d²)의 두
선이고, 구를 d < r에서 자르면 ρ = √(r² − d²)의 원이며 ρ에서 같은 규칙의 n으로 그립니다. 모양은 표시용으로
그리며 메시는 자기 크기 안에서 이를 따릅니다. 검사: [3D 보기](studio_3d.md#검사).

## 일반 원통과 구(슬라이스 5)

원통이나 구가 있으면서 builder 모양 넷 중 어느 것과도 맞지 않는 `3d` 구성 요소는 `simcase.geometry_curved3d`가 만들고,
프리즘처럼 `meshloom.generate3d`로 메시합니다. builder 모양과 맞는 구성 요소는 그 경로를 그대로 씁니다(G7).

**받는 것.** 모든 검사는 반올림 전에 pm 정수에서 정확하게 하며, 계약의
[5단계 컴파일 조건](geometry_document.md#5단계-컴파일-조건2026-11-27-보완)을 따릅니다.

- **프리즘 사이의 원통.** 원통이 걸친 판 구간마다 원판은 프리즘의 소유 셀 하나 안에 엄격히 놓입니다. 소유 셀은
  마지막 활성 프리즘(또는 배경)이 하나인 셀입니다. 원판은 도메인 안에도 엄격히 놓입니다. 원통은 도메인의 z
  범위로 잘리며, 도메인 밖에 완전히 있는 원통은 부분이 없고, 원판이 도메인의 한 옆면 바깥에 완전히 놓인 원통도
  바깥의 상자처럼 부분이 없습니다(판만 메시됨).
- **고리.** 원통의 `zmin`과 `zmax` 사이에 엄격히 있는 판 구간 경계는, 그 높이에서 양쪽 영역이 바뀌는 곳에서
  옆면의 고리가 됩니다(예: 원통 안의 상자 윗면).
- **뚜껑.** 뚜껑은 면 하나 안에 놓이거나 어떤 면에도 놓이지 않습니다. 뚜껑 너머 판 구간에서도 원판의 소유자가
  하나입니다. 원판 위 수평 출처는 뚜껑에서, 그리고 원판 안에 면이 있는 모든 높이에서 하나입니다.
- **두 원통.** z 범위가 겹치면 서로 떨어져 있거나(d > r1 + r2) 엄격히 포개져 있습니다(d < |r2 − r1|). 범위가
  닿기만 하면 뚜껑끼리 쌓은 같은 원판이어도 됩니다. 뚜껑끼리 쌓은 같은 원판들은 기둥 하나를 이루어 옆면 하나로
  표본화하므로, 둘이 나누는 고리는 두 원통에서 같은 점입니다(동축은 포개진 원통입니다).
- **구.** 구의 경계 상자는 프리즘의 어떤 면, 원통의 옆면이나 뚜껑과도 만나지 않습니다. 원통 안에서는 그 입체
  안에 엄격히 놓입니다. 상자 위 소유자는 하나입니다. 두 구는 서로 떨어져 있거나 엄격히 포개져 있습니다.
- **나중 피처가 이김.** 원판과 구 안의 점은, 그 점을 품은 주 프리즘(또는 배경)과 모든 원통과 구 가운데 목록
  순서로 마지막 피처의 것입니다. 나중 피처가 덮은 원통이나 구는 표면이 없습니다(어떤 면에도 이름을 남기지
  않음).

**정확한 구성.** `result.complex`는 `simcase.geometry_curved3d.CurvedComplex3D`입니다. 담는 것은 다음과
같습니다.

- 프리즘 구성의 면(고리가 만나는 곳에서는 원판을 뺀 면);
- 원통 옆면 조각(`<id>.side`, 두 영역과 원통이 같은 동안 판 구간을 가로질러 합침);
- 원판과 고리 띠 면(주 면의 이름에 `<id>.bottom`, `<id>.top`을 더해 가짐);
- 구(`<id>.surface`).

곡면의 minus 쪽은 바깥입니다. `volume_of_region(name)`은 정확하며 a + bπ pm³입니다. `evaluate3d`와
`display_complex3d`는 이 구성을 돌려주고, `display_shapes3d`가 이를 그립니다([아래](#일반-원통과-구의-표시슬라이스-5-display)).
인터페이스는 다음과 같습니다.

| 속성 | 뜻 |
|---|---|
| `faces` | `CurvedFace`: `kind`(`plane`, `cylinder`, `sphere`), `provenance`, `minus`/`plus`(소유자; `minus_region`, `plus_region`은 영역 이름, 빈 곳이나 바깥이면 None), `exterior`, `tag`, `area`(정확한 (a, b), a + bπ pm²), `sides` |
| `cells` | 영역마다 `RegionCell` 하나: `index`, `region`, `material`, `void`, `feature_index`(피처 순서로 첫 소유자, 배경은 −1) |
| `faces[i].sides` | (minus, plus)를 `cells` 색인의 집합으로, 바깥이면 빈 집합: 프리즘 구성의 면 인터페이스이므로 그것을 위해 쓴 코드(Studio의 메시 작업)가 곡면 구성도 그대로 읽습니다 |
| `region_names()` | 빈 곳이 아닌 영역을 피처 순서로, 배경은 마지막에: 프리즘 구성의 순서와 같음 |
| `volumes`, `volume_of_region(r)`, `volume_m3(r)` | 정확한 영역 부피 (a, b), a + bπ pm³; `volume_m3`는 m³ |
| `feature_volumes` | 피처마다 그 피처가 지니는 정확한 부피, 피처 색인(배경은 −1)별 (a, b), a + bπ pm³(`Fraction`) |
| `coarsened` | 전체 규칙으로 그렸으면 None, 아니면 삼각형 예산을 넘어 모든 원을 그 아래로 그린 상한 N(일반 경로; 크기 참고) |

**표본화.** 표본화한 곡면마다 그 피처에서 `I-SURFACE-SAMPLED`로 보고합니다.

**줄어드는 부피.** (3D만. 2D의 원은 변 16개일 때 넓이를 가장 많이, 2.55 % 잃고 `I-CIRCLE-SIDES`로 알립니다.)
메시의 절점은 곡면 위에 있고 면은 평평하므로, 원통과 구는 메시에서 그린 것보다 작습니다. 그 위에서 더한 열, 전하,
질량도 그만큼 모자랍니다. 물체나 구멍이 2 % 넘게 줄면 `W-CURVED-VOLUME`이 충분히 작은 요소 크기와 함께 알립니다. builder 형상도 같습니다. 답이 부피보다 더 많이 잃는 곳에서는 문턱이 낮습니다: 유체가 흐르는 원통은 유량이 두 배로
줄어 1 %, 전류가 유도되는 원통과 구는 손실이 많게는 두 배와 5/3배로 줄어 1 %와 1.2 %입니다. 광선이 지나는 구와 원통의 초점 거리는 부피의 1/3과 1/2만큼 줄어 문턱이 6 %와 4 %입니다.
막대(역학과 압전에서 옆면 밖에 아무것도 없는 원통)는 1 %부터 알립니다. 굽힘·비틀림 강성은 부피의 두 배, 축 강성과 질량은 부피만큼 줄고, 경고가 둘을 나눠 적습니다.
속이 빈 막대는 함께 작아지는 구멍까지 넣어 판단합니다. 단면적이 맞을 수도, 그린 것보다 클 수도 있습니다. 같은 종류의 물질(고체 블록,
유체, 도체) 속에 든 원통은 2 %입니다. 다른 종류에서는 구멍을 세지 않습니다: 막대를 둘러싼 관이나 속이 빈 도체는 경고가 말하는
것보다 덜 잃습니다.
구멍의 면을 곡면으로 푸는 종류([유한변형 소성](mechanics_finite_plasticity3d.md))에서는 그 곡면이 잃는 몫입니다: 면 20개에서 3.0 %, 80개에서 0.22 %.

| 반지름 ÷ 요소 크기 | 0.9 이하 | 1 | 2 | 3 | 5 |
|---|---|---|---|---|---|
| 구 | 39.5 % | 12.7 % | 5.9 % | 3.4 % | 1.5 % |
| 원통 | 7.5 % | 7.5 % | 1.9 % | 0.86 % | 0.48 % |

- **원통 옆면.** meshloom의 `builder.cylinder_side`가 옆면 조각의 연속 구간마다 h_s = 양쪽 영역 크기 중 작은 것으로,
  그 구간의 높이에 고리를 두어 표본화합니다. 고리마다 점은 m = 8·ceil(2πr/(8 h_s))개이며, 구간이 얇으면
  meshloom이 늘립니다. 진단은 m, 고리 z 높이(pm), 처짐 한계 r(1 − cos(π/m))를 줍니다.
- **구.** `builder.sphere_patch`가 빈도 n = ceil(1.0515 r/h_s)로 표본화합니다. 진단은 n을 줍니다.
- **얇은 포개진 틈.** 표본화한 곡면은 정확한 곡면보다 처짐만큼 안쪽에 놓입니다. 그래서 틈이 얇으면 포개진
  쌍의 바깥 곡면이 안쪽 곡면을 가로질렀고, meshloom이 넘겨받은 것을 거부했습니다(`InvalidPLC`,
  `RecoveryError`). 쌍은 부모 원판 안의 원판(층마다), 부모 구 안의 구, 가장 안쪽 원통 안의 구입니다. 쌍마다
  가장 좁은 틈 t를 중심 어긋남까지 넣어 정확히 구합니다. 이제 두 곡면 모두 s_p = min(h, 1.2 t)로 표본화합니다.
  h는 틈 영역의 크기이고, s_p가 h_s보다 작을 때만이며, 옆면은 틈의 z 범위와 겹치는 구간만입니다. 이것이 추정이
  그 틈을 세는 크기입니다. 그러면 처짐 s_p²/(8R) ≤ 0.18 t²/R가 t보다 작습니다. 이때 진단의 h_s는 s_p이고, 얇은
  포개진 틈의 것이라고 밝힙니다. 표본화하기 전에 추정이 요소 한도에 비해 너무 얇은 틈을 거부합니다. 넘겨받는
  것마다 prepare가 안쪽 표본점이 모두 바깥 표본 곡면의 내접 반지름 원통이나 공 안에 엄격히 놓이는지 확인합니다.
  이 조건은 충분조건이지 필요조건이 아니며, 표본기가 만드는 것에서는 늘 성립합니다. 성립하지 않으면 안쪽 피처에서
  `E-3D-COMBINATION`으로 거부합니다("cylinders 'a' and 'b' are t mm apart, closer than their sampling
  (sagitta mm) can keep apart"). 얇은 포개진 틈이 없는 문서는 전과 같이 표본화합니다.
- **공통 항목.** 진단은 정확한 매개변수(pm), h_s(pm), 표본기, `meshloom.__version__`, `kernel_version()`, 그 곡면 위
  메시 노드의 측정한 V5 편차도 담습니다.
- **잠근 삼각형.** 삼각형은 잠겨 있어(`locked_facets`) 세분화가 그 위에 점을 더하지 않습니다.
- **평면 facet의 고리.** 평면 facet은 고리를 바깥 고리(원판과 고리 띠)나 구멍(원판 둘레의 면)으로 받습니다.
- **볼록하지 않음.** `cylinder_side`는 이웃 고리를 반 칸씩 돌리므로, 표본화한 옆면은 m각기둥이 아닙니다.
  반각기둥(antiprism)을 쌓은 것으로, 이웃 고리 사이 띠마다 볼록하지만 전체로는 볼록하지 않습니다. r 0.125–0.5
  mm, 고리 구간 1–3개에서 표본점 832–14,272개가 어떤 옆면 삼각형의 평면 바깥에 엄격히 놓입니다(정확, 2026-11-29).
  그래서 G1c의 표본 판정은 띠마다 검사합니다.

**크기와 이름.** 피처와 배경의 `element_size`가 영역 크기를 줍니다. 표본화한 곡면이 있으면 `mesh.controls`,
`selections`, `boundary_tags`는 뒤 슬라이스까지 거부합니다. 메시 면은 위의 출처 이름을 가집니다.
`result.facet_faces[i]`는 구성 면 i의 메시 면을 담습니다(`face_of_facet`은 항등). 외부 면은 프리즘 경로처럼
태그를 받습니다. 추정은 정확한 부피로 6.3 (Σ V_r/h_r³ + 프리즘 구성의 얇은 층 항 + 얇은 곡면 조각의 항 + 표본 곡면의 점진 항)이며, 곡면을 표본화하기 전에 확인합니다. 점진 항은 표본 곡면이 만드는 요소를 셉니다.
meshloom은 잠긴 표본 곡면을 그 곡면의 변 길이 s로 삼각형화하고, 양쪽을 그쪽의 크기까지 점점 키웁니다. #471의 고정된 전이
상수에 h_f = s를 넣어, 항은 TRANSITION_FACE Σ A (1/s² − 1/h_side²) + TRANSITION_EDGE Σ L (1/s − 1/h_side)입니다.
표본 곡면마다(A는 정확한 넓이) s < h_side인 쪽마다, 그리고 옆면 구간의 양 끝 고리마다(L은 그 길이) 셉니다.
s는 옆면 구간의 현 2πr/m 또는 구의 변 1.0515 r/n이며, 표본화하지 않고 표본기의 계산으로 구합니다. h_side는 추정이
그쪽 조각에 주는 크기입니다. 고리 띠나 껍질은 그 틈, 원판이나 공은 그 지름, 그 밖은 h입니다. 중심이 어긋난 틈은
여기서도 얇은 항에서도 국소 두께 t = R − r − d cos θ로, 각도에 대한 닫힌 꼴 적분으로 셉니다. 이 항이 없을 때는
d/피치 0.1인 7 × 7 비아 배열의 추정이 사면체 19,266개였고 실제로는 805,111개였습니다. 지금은 985,651입니다.
0.01 mm 떨어져 포개진 원통은 사면체 1,465,302개를 만든 뒤에 개수 한도로 거부되었습니다. 이제는 메시하기 전에
거부합니다. `thermal.steady3d`는
이 경로를 `"meshloom"`으로 받고, builder 경로처럼 태그, 부분, 피처 id로 경계를 부릅니다.

**거부**(`E-3D-COMBINATION`, 나중 피처의 `features[i]`에서): 계약의 줄기, 그리고 계약은 허용하지만 이
슬라이스가 아직 받지 않는 두 경우(2026-11-29 결정; 계약의 뜻이 아니라 슬라이스 5의 보수적 규칙)입니다.

| 경우 | 메시지 |
|---|---|
| 프리즘 옆면을 가로지르는 원통 | `cylinder '<a>' crosses the side <b>.<part> between z = <z0> and <z1> <unit>; a cylinder must lie inside or outside every side it spans` |
| 프리즘 옆면에 접하는 원통 | `cylinder '<a>' touches <b>.<part> at one line; move it inside or away` |
| 면에 일부만 놓인 뚜껑 | `cap <a>.<bottom\|top> lies partly on <b>.<part>; a cap lies inside one face or on none` |
| 가로지르는 두 원통 | `cylinders '<a>' and '<b>' cross between z = <z0> and <z1> <unit>; they must be disjoint, nested or stacked cap to cap` |
| 면이나 원통과 만나는 구 | `sphere '<a>' touches or crosses <b>.<part>; a sphere lies strictly inside one region` |
| 프리즘이나 원통을 품는 구 | `sphere '<a>' contains '<b>'; stage 5 takes spheres inside one region only` |
| 원판 안에 완전히 든 프리즘(아직 받지 않음) | `box '<b>' lies inside cylinder '<a>''s disk; a prism inside a cylinder is not taken yet` |
| 한 영역의 두 프리즘 이음매에 걸친 원판이나 구(아직 받지 않음) | `cylinder '<a>' lies across the joint of '<b>' and '<c>', which share the region '<r>'; a cylinder across two prisms of one region is not taken yet`(구도 같음) |
| 일반 원통이나 구 곁의 사다리꼴·다각형 압출 | `extrude '<name>' has a <trapezoid\|polygon> profile; beside a cylinder or sphere that meshloom's builder shapes do not cover, a 3d component takes only boxes, slab layers and rect extrudes` |
| 일반 원통이나 구 곁의 발자국 묶음(`layers` 피처에서) | `layers '<name>' has footprint layers; beside a cylinder or sphere that meshloom's builder shapes do not cover, a 3d component takes only boxes, slab layers and rect extrudes` |

다른 피처와 함께 쓴 발자국 층은 계속 거부합니다(슬라이스 5b). H1 반올림 검사는 원통의 끝을 포함합니다. 허용
오차 아래의 틈은 나중 피처를 대며 계약의 `E-CONTRACT` 문장으로 거부합니다. 틈은 원과 옆면, 두 원, 고리 높이,
구와 면·원통·다른 구 사이의 틈입니다.

## 일반 원통과 구의 표시(슬라이스 5-display)

`display_shapes3d`는 builder 모양이 아닌 원통이나 구를 가진 구성 요소를 정확한 `CurvedComplex3D`에서 모양
`"general"`로 그립니다. `build_mesh3d`의 메시 검사(메셔 허용 오차, 원통 끝의 규칙 H1, 메시하기에 너무 작은 조각;
Studio 검사는 모양을 이루면서 이를 `mesh` 부분에서 알림)가 아니라 `geometry_curved3d.analyse`의 검사를 하므로,
`build_mesh3d`가 거부하는 것을 그릴 수 있습니다. `analyse`가 거부하는 것은 같은 코드, 경로, 문구로 거부합니다(D7).
그 밖에는 정확히 다음만 거부하며 `GeometryError` 말고는 아무것도 내지 않습니다.

- `build_mesh3d`의 코드, 경로, 문구로, 그릴 수 없는 것: 모든 셀이 빈 공간인 구성 요소; 한 double로 반올림되는 두
  프리즘 값; 메셔 허용 오차보다 가까운 겹쳐 든 쌍(그때만 표시가 `build_mesh3d`의 메시 전 검사를 돌려 그 첫 거부를 냄);
- 표시 자신의 것, 구성 요소에서 `E-CONTRACT`, 세는 두 한도(크기 참고): 모든 원을 변 12개나 겹침이 요구하는 가장
  적은 변으로 그려도 삼각형이 200,000개를 넘음; 한 평면에서 겹침이 올린 변이 16,000개를 넘음;
- 표시 자신의 것, 구성 요소에서 `E-CONTRACT`: meshloom이 설치되지 않음; meshloom의 컴파일된 커널이 없음;
  meshloom의 facet 삼각분할이 절대 좌표와 국소 좌표에서 모두 거부하는 평면(“face <names> cannot be triangulated
  for display in absolute or in local coordinates (<meshloom의 문구>)”, 평면 참고);
- 표시 자신의 것, 그 면에서 변이 가장 많은 원의 원통(`geometry.components.<c>.features[<i>]`; 원이 없는 면이면
  구성 요소, 오늘은 그런 문서가 없음)에서 `E-CONTRACT`:
  double로 그리면 뒤집힌 삼각형이 생기는 평면(“cylinder '<name>' lies too far from the origin for its details in
  doubles: face <names> would be drawn folded. Move the geometry toward the origin or use a smaller length unit.”).

그러므로 세는 두 한도와 마지막 두 거부를 빼면 `build_mesh3d`가 받아들이는 모든 문서를 그립니다. 문구는 `build_mesh3d`에 더 앞선
까닭이 없을 때 그것과 같습니다. build는 메시 블록을 먼저 읽으므로, 메시 옵션이 잘못된 문서에서 build는 그것을,
표시는 자기 까닭을 적습니다. 아무것도 메시하지 않습니다.

- **면.** 구성 면마다 `DisplayFace` 하나를 구성의 순서로 둡니다. 표시 면 i는 구성 면 i이므로, 메시의 면
  id(`result.facet_faces`)가 표시의 면 id입니다. `names`는 구성 면의 출처, `minus`와 `plus`는 영역 이름(곡면의 minus
  쪽은 바깥), `area`는 정확한 면의 넓이(m²)입니다.
- **평면.** 정확한 다각형입니다. 곧은 변은 정확하고, 원(원판, 고리 띠, 구멍)은 builder 모양과 같이 내접 n각형
  n = min(256, max(48, ⌈2πr/ℓ⌉)), ℓ = 대각선 / 200입니다. 예외는 하나입니다. 겹쳐 든 한 쌍(중심 거리 d에서
  d + r_i < r_o이고 z 범위가 한 평면을 공유하는 안쪽 원)의 바깥 원은 그 기둥의 모든 면과 단면에서
  최소한, 활꼴 높이 r_o (1 − cos(π/n))가 틈 g = r_o − r_i − d(g의 정확한 아래쪽 값
  (R² − D) / (R + ⌊√D⌋ + 1), R = r_o − r_i, D = dx² + dy²로, 겹쳐 든 모든 쌍에서 양수)의 절반 이하인 가장 작은 n을 써서 그 n각형이
  안쪽 원을 g/2 이상 비켜 가게 합니다. 겹침은 정확한 pm 정수로 판단하며((r_o − r_i)² > dx² + dy²), 이 최솟값은 아래
  크기 예산보다 우선합니다. `build_mesh3d`는 대각선의 3e-8보다 작은 틈을 거부하고 그 n은 약 π √(r_o / g)이므로,
  받아들이는 모든 문서에서 약 12,900보다 작습니다. 정확한 틈이 그 허용 오차보다 작은 쌍(정확히 판단)은 그릴 수 없으므로, 그때만 표시가
  `build_mesh3d`의 메시 전 검사를 돌려 그 첫 거부를 그 코드, 경로, 문구로 냅니다. meshloom의 facet 제약 Delaunay 삼각분할
  (`meshloom._core.triangulate_facet`, 비공개 진입점: 일반 원통과 구의 표시는 meshloom의 컴파일된 커널이 필요하며 없으면
  이름을 밝혀 `E-CONTRACT`로 거부함; builder 모양의 표시는 필요 없음)로 삼각형을 만듭니다. 삼각분할은 꼭짓점의 m 단위
  부동소수점을 받으며, 그 값이 엇갈려 거부하면(원점에서 멀면 부동소수점이 좌표의 간격으로 반올림됨, 4e18 pm에서 512 pm)
  같은 점을 정확한 정수 원점(면 범위의 가운데)에 대한 값으로 바꾼 뒤 부동소수점으로 만들어 다시 삼각분할합니다. 꼭짓점은
  절대 부동소수점 그대로입니다. 그다음 평면마다 그린 대로 검사합니다. 그린 부동소수점 꼭짓점에서 모든 삼각형의 방향을
  정확히 판정하며(오차 한계와 함께 부동소수점 행렬식, 아니면 정확한 유리수), 뒤집힌 삼각형이 있는 면은 이름을 밝혀
  거부합니다(위 참고). 부동소수점 간격이 쌍의 틈보다 거칠면 그린 n각형이 엇갈리며, 그것을 바르게 그릴 방법은 없습니다.
  거부하는 것은 뒤집힌 삼각형뿐이며, 부동소수점 간격 때문에 넓이가 0으로 무너진 삼각형은 그립니다. 모든 꼭짓점은 면의
  정수 평면 위에, 원의 꼭짓점은 그 원 위에 놓이며, 그 좌표에서의 부동소수점 간격 안에서 그렇습니다(원점에서 멀면 그린
  꼭짓점이 그 간격으로 반올림됨).
- **곡면.** 원통 옆면 조각은 그 z 범위에서 같은 n각형 고리 둘이고, 구는 f = min(64, max(8, ⌈1.05 r/ℓ⌉))의 측지
  격자입니다.
- **크기.** 그리기 전에 그릴 삼각형 수를 셉니다. 평면은 V + 2H − 2(V 고리 꼭짓점, H 구멍; 삼각분할이 점을 더하지
  않음), 원통 조각은 2n, 구는 20 f²입니다. 200,000(`geometry_display3d.DISPLAY_TRIANGLES`)까지는 위 규칙대로입니다.
  넘는 구성 요소는 변을 줄여 그립니다. 모든 원의 n을 하나의 상한 N 아래로 내리며, N은 [12, 256]에서 수를 예산 안에
  들이는 가장 큰 값입니다(겹쳐 든 쌍의 바깥 원은 필요한 n을 유지). `Display3D.coarsened`는 N이고 줄인 것이 없으면
  None입니다. 구는 f를 유지합니다. 답의 넓이와 부피는 다각형의 것이 아니라 정확한 값 그대로입니다. 모든 원을 변 12개나
  겹침이 요구하는 가장 적은 변으로 그려도 예산을 넘으면, 변이 가장 많은 원과 그것을 요구하는 쌍을 밝혀 거부합니다(구성
  요소에서 `E-CONTRACT`). 그런 구성 요소는 `build_mesh3d`가 메시할 수 있어도 Studio 폼에서 보거나 메시할 수 없습니다
  (10 × 10 × 1 mm에 r 0.2 mm 구 400개: 바닥에서 삼각형 512,012개). 세는 두 번째 한도: 한 평면에서 겹침이
  규칙보다 올린 원의 변은 모두 합쳐 16,000개까지입니다(`geometry_display3d.NESTED_SIDES`). 이를 넘는 면은 그 면, 합계,
  가장 큰 값을 밝혀 거부합니다. 이 한도는 변을 셀 뿐 그리는 시간을 묶지 않으며, 그 시간은 점보다 빨리 늘어납니다. 벽
  가까운 쌍이 한도 아래인 문서도 그리는 데 1~2분 걸릴 수 있고, 여러 층을 지나는 벽 가까운 쌍 하나는 삼각형 예산으로
  거부될 수 있습니다([한계](#한계) 참고). 올린 원이 없는 문서는 이 한도에 닿지 않습니다. 1 mm 간격, r 0.2 mm 비아의 4층에서 잰 값: 비아 100개는 전체
  규칙으로(삼각형 72,642개), 400개는 N = 32로(194,442개, 24.2 s 대신 12.5 s) 그립니다. 고리 꼭짓점이 256개 이상인
  평면의 삼각분할은 평면, 정확한 고리, n을 열쇠로 면 64개와 64 MB까지의 캐시에 잠금으로 지켜 두므로(Studio는 스레드
  풀에서 그림), 같은 구성 요소를 다시 그리면(Studio의 단면 요청) 0.3 s와 1.6 s가 걸립니다.
- **영역.** 구성의 영역마다 정확한 부피(m³)의 `DisplayRegion` 하나입니다. `Display3D.feature_volumes`는 구성의
  `feature_volumes`입니다. 피처마다 지니는 정확한 부피를 피처 색인(배경은 −1)별 (a, b), a + bπ pm³로 줍니다.
  builder 모양에서는 비어 있습니다.
- **단면.** `section(axis, at)`은 builder 모양처럼 정확합니다. 평면은 곧은 변과 원에 대한 홀짝 규칙으로 닫힌
  집합으로서 자릅니다. 평면 위에 놓인 변은 윤곽의 선분이므로, 프리즘 경로처럼 모든 축의 도메인 양면이 윤곽을 줍니다.
  영역은 프리즘 경로처럼 닫힌 평면이 그 영역과 넓이가 양인 집합에서 만날 때 나열합니다. 평면이 그 내부를
  지나거나, 그 면 하나를 품거나(두 영역의 경계면이면 둘 다 나열), 도메인 경계에 놓이면(그 안쪽 영역) 그렇습니다.
  원통 옆면에 접하는 평면(x나 y = c ± r)은 닿는 수직선 하나, 곧 폭 0인 선분을 줍니다.
  원통이나 구에 접하는 평면은 그것과 선이나 점에서만 만나므로 거기서는 그 영역을 나열하지 않으며, builder
  모양에도 같습니다.

Studio는 검사의 덮임 말고는 바꾸지 않고 이런 구성 요소를 그립니다([3D 보기](studio_3d.md#원통과-구)).

## meshloom에 넘기기

- **좌표(규칙 H1).** pm 값 k마다 `float(Fraction(k, 10**12))` 미터가 되며 한 번만 반올림합니다. 그래서
  축에 정렬된 평면의 점들은 double 하나를 공유하고 평면은 정확하게 남습니다. 유도된 유리수 점도 한 번만
  반올림합니다. 기울어진 사각형의 점들은 수직선 둘 위에 있으므로 double에서도 평면으로 남습니다. 한 축의
  서로 다른 두 값이 같은 double로 반올림되면 둘 다 밝혀 거부합니다. 압출이 있으면 유도된 것을 포함한 모든
  2D 꼭짓점을 세며, 그 점을 지나는 가장 작은 부분 이름으로 부릅니다.
- **패싯.** 면 하나가 평면 패싯 하나이며, 바깥 루프가 먼저입니다. 패싯의 축 정렬 변 위에 놓인 구성의 모든
  점을 그 변에 넣으므로, 두 패싯은 온전한 변이나 점에서만 만나고 직선을 따라 일부만 겹치지 않습니다.
  기울어진 변 안에는 만드는 방식상 점이 없습니다. 패싯마다
  고유 태그(`f<i>`)가 있고, 결과는 그것을 태그와 출처로 되돌립니다.
- **영역.** 유계 성분마다 정확한 내부 점 하나(기울어진 곡선이 있으면 2D 셀의 중간 높이 선에서 가장 넓은
  구간의 가운데, 반올림한 뒤 안쪽인지 확인)를 영역 이름과 함께 줍니다. 닫힌 빈 공간은 `None`이며
  메시하지 않습니다. 도메인 경계에 닿는 빈 공간은 메시 바깥입니다.
- **크기.** `h`는 크기 하나이거나 영역마다 하나입니다.
- **메시 면.** 외부 면은 패싯 태그에서 옵니다. 내부 면은 meshloom의 `interfaces`에서 오며, 축 정렬 평면의
  정확한 일치로, 한 평면에 패싯이 여럿이면 면 중심을 각 패싯 다각형에 정확히 판정해 패싯에 배정합니다.
  기울어진 패싯 위의 면은 반올림한 밑변이 면 중심에 가장 가까운 사각형에 배정합니다(밑변 길이의 1e-9 안).
  `mesh.interfaces`의 키는 정렬된 영역 이름 쌍이며, 첫째에서 둘째로 감깁니다.
- **오류.** meshloom 오류(`InvalidPLC`, `RecoveryError`, `RoundingError`, `RegionError`, `RefineError`,
  `MeshError`)는 오류가 가리키는 패싯의 출처 이름과 피처를 붙여 `simcase.geometry_engine3d.Mesh3DError`로
  다시 알립니다(`.cause`, `.facets`, `.provenance`).

메시는 galerkin이 받는 double에서 meshloom의 보장을 지닙니다. 모든 사면체의 정확한 `orient3d > 0`과
[3D 검증 계획](../meshine/validation3d.md)의 출력 계약입니다.

## 거부하는 것

코드 `E-3D-COMBINATION`, 피처의 `features[i]`에서, 계약의 메시지 줄기로(메시지는 영어로 나옵니다):

- 원 프로파일의 `extrude`: `extrude '<name>' is not taken yet in a 3d component (an extruded circle is a
  cylinder); boxes, slab and footprint layers, rect, trapezoid and polygon extrudes, cylinders and spheres are`. builder 모양이
  아닌 `cylinder`나 `sphere`는 일반 경로로 받습니다([슬라이스 5](#일반-원통과-구슬라이스-5)). 이 목록이 모든 조합을 뜻하지는
  않습니다. 일반 원통이나 구 곁의 사다리꼴·다각형 압출은 여전히 거부합니다([위](#일반-원통과-구슬라이스-5)).
- 도메인 옆면을 가로지르거나 닿는 원통, 도메인 면에 닿거나 가로지르는 구, 서로 닿거나 가로지르는 두 구는 계약의
  고정 줄기로(`cylinder '<a>' crosses the side domain.<s> between z = <z0> and <z1> <unit>; …`, `cylinder '<a>'
  touches domain.<s> at one line; …`, `sphere '<a>' touches or crosses domain.<s>; …`, `spheres '<a>' and '<b>'
  touch or cross; …`). 나머지 줄기는 슬라이스 5의 것입니다([위](#일반-원통과-구슬라이스-5)).
- 다른 피처와 함께 쓴 발자국에 사각형·사다리꼴·다각형이 아닌 피처가 있으면: `layers '<name>': footprint '<fp>'
  has <type> '<f>'; beside other features a footprint layer takes rect, trapezoid and polygon features only`,
  선분이 있으면: `… has segment '<f>'; beside other features a footprint layer takes no segments yet`,
  `finalize: "imprint"`이면: `… uses finalize "imprint"; beside other features a footprint layer takes
  "later_wins" only`
- 같은 double로 반올림되는 두 값: `<a> and <b> round to the same coordinate <x> m (<axis> = <u> <unit> and <w> <unit>)`,
  나중 피처에서 거부합니다. `<u>`와 `<w>`는 적힌 두 값이며 구성 요소 단위의 정확한 십진수입니다(유한 십진수가 없는 값은
  `p/q`). 각 값은 그 값을 자기 값으로 지니는 부분으로 이름 붙입니다. 상자나 판 층의 경계, 도메인 옆면, x 값이면 x가 일정한
  옆면입니다. 그런 옆면이 지나지 않는 꼭짓점(기울어진 변의 모서리, 기울어진 변이 다른 변과 만나는 점)은 거기서 만나는 변을
  `/`로 이어 이름 붙이며, 다른 좌표가 일정한 변은 그 목록에서 빼고, 뺀 변이 있으면 그 변이 꼭짓점의 자리를 말합니다:
  `<변> at <변>`. 예: `B.e2/B.e3 and B.e3 at A.y1 round to the same coordinate 50000.0 m (x = 49999999999999997 pm and
  49999999999999999 pm)`
- `mesh.controls`의 `circle_segment_count`: `mesh.controls: circle_segments on '<select>' is not taken for
  3d surfaces yet; use size`(`mesh.controls[i]`에서)

넘기기 전에, 메시 생성기 허용 오차(구성 요소 경계 상자 대각선의 `MESHER_RELATIVE_TOLERANCE` = 3e-8, 계약의
[격자가 해결하지 않는 것](geometry_document.md#내부-격자-1-pm동결)) 아래인 배열 조각은 파서가 피처 전체를 거부하듯
`geometry.components.<name>`에서 `E-CONTRACT`와 같은 문장으로 거부합니다: `feature '<name>' is <size> pm
across, <ratio> of the component's diagonal, below the mesher tolerance 3e-08; it would vanish in the mesh. …`.
조각은 2D 꼭짓점에서 그 점에서 끝나지 않는 2D 곡선까지의 거리(짧은 곡선, 또는 두 곡선 사이의 얇은 목),
메시되는 수직면이 걸친 판 구간의 높이, 메시되는 수평면의 폭(2 넓이 / 둘레)입니다. 조각을 이루는 부분의
나중 피처 이름을 밝힙니다. 이 검사는 반올림 검사 뒤에 돕니다.

덮인 면 띠도 넘기기 전에 거부합니다. 띠만으로 드는 사면체가 `mesh.element_count_limit`를 넘을 때입니다. 피처의
면이 같은 평면에 놓인 나중 피처의 면 안에서 끝나면(작은 차이로 겹친 두 상자 등), 출처 계약이 덮인 부분에 앞
피처도 적으므로 그 부분은 따로 남는 면, 곧 그 차이만큼 좁은 띠가 되고, meshloom은 그 폭으로 메시해야 합니다. 띠는
메시되는 축 정렬 면으로, 같은 평면에서 경계를 공유하는 이웃이 있고, 양쪽 영역·exterior·태그가 같고 출처만 다르며,
둘 중 좁은 면(폭 2 넓이 / 둘레)입니다. 띠마다 길이 / 폭(넓이 / 폭²)당 사면체 약 60개가 듭니다. 2026-12-02 면 겹침
문서 13개에서 60.6–77.9를 쟀으므로, 60은 메시보다 많이 세지 않습니다. 한도를 넘으면 `build_mesh3d`와 추정이 나중
피처의 `features[i]`에서 `E-MESH-ESTIMATE`로 거부합니다: `component '<c>': <n> face strips about <w> <unit> wide,
<L> <unit> long in all, where feature '<a>' ends inside a face of feature '<b>' (<faces>); meshing them takes
about <T> tetrahedra (60 per length / width), over the limit of <limit> (mesh.element_count_limit). Let the faces
meet without a strip: align them, or overlap by more`. 1e-3 mm 겹쳐 면을 공유하는 두 상자는 254 s 동안 메시된 뒤
`E-MESH-COUNT`로 거부되었는데, 이제 바로 거부됩니다. 한도 아래의 띠는 전처럼 메시합니다. Studio의 builder 검사는 이 문구를 그대로 보여 주고 요소 크기를 제안하지 않습니다. 어떤 크기로도 띠가 싸지지 않기 때문입니다. 경사 면과 일반 원통·구
경로는 검사하지 않습니다.

`layers` 피처 하나만 가진 구성 요소는 `meshine.extrude` 경로(`simcase.geometry_document.layer_stack`,
그대로)를 유지하며 `build_mesh3d`는 이를 거부합니다(`E-CONTRACT`). `em.cavity3d` 문서는 자기 경로와 결과를
유지합니다.

## 검증

사전 등록된 검사이며 `tests/simcase/test_geometry_engine3d.py`(G1–G6, P1)와
`tests/simcase/test_geometry_cavity3d.py`(P4, P5)가 실행합니다.
메시 생성기에 따라 달라지는 G1, P1, P4, P5의 측정은 2026-12-06 Linux x86-64(Python 3.12, BLAS 스레드 하나)에서 main `153f66c`의 소스로 빌드한 meshloom 0.0.2(`_kernel.abi3.so` SHA-256 `8e2f2c69…`)로 다시 했습니다.
다른 행은 2026-11-27 Linux 측정값입니다.

| ID | 사례 | 지표 | 기준 | 측정 |
|---|---|---|---|---|
| G1 | 4 × 3 × 2 격자(mm)에 상자 8개 이하를 놓은 시드 고정 "나중 피처가 이김" 집합 200개(닿음, 중첩, 공유 평면, 도메인 밖 상자, 빈 공간 포함), h = 0.25 격자 단위; 전수 오라클(점을 품는 마지막 상자) | (a) 정확한 중심을 오라클이 다른 영역에 두는 사면체 수; (b) 영역 부피 상대 오차 | (a) 0; (b) ≤ 1e-12 | 200개 모두: (a) 0; (b) 최대 2.8e-16(메시한 집합 199개, 사면체 496–12,664개; 시드 69는 빈 공간 배경 위의 빈 공간 상자 하나라 메시할 것이 없어 이름을 밝혀 거부) |
| G2 | G1 집합과 E1 | 출처 이름 아래 면 중 그 부분의 정확한 표면 밖에 있는 것; 부분 표면 위에 있는데 그 부분을 적지 않은 구성 면; 이름별 메시 넓이와 정확한 면 넓이(1e-12); 정확히 한 태그에 들지 않는 외부 면 | 0 | 0 |
| G3 | 테스트 파일의 모든 메시 | [validation3d](../meshine/validation3d.md)의 V1(출력 double에서 정확한 orient3d ≤ 0)과 V2 | 0; 모두 성립 | 0; 모두 성립 |
| G4 | m, mm, µm, nm로 쓴 E1, h = 0.8 mm | 정규 메시 배열의 SHA-256 | 같음 | 같음 |
| G5 | E1, h = 0.8 mm, 새 프로세스 3개 | SHA-256 | 같음 | 같음 |
| G6 | 위 거부마다 문서 하나 | 코드, 경로, 메시지 안의 이름 | 100% | 100% |
| P1 | meshloom과 `meshine.extrude`를 거친 E1, `refsol.thermal3d.layered_slab`(P1에서 정확)과 비교 | 노드 최대 \|T_h − T\|; 윗면 열률 상대 오차 | ≤ 1e-10; ≤ 1e-9 | 아래 |
| P4 | h = 0.24, 0.12, 0.06 m의 E4를 `galerkin.solve_cavity`로 풀어 `refsol.cavity.rectangular_cavity_modes`와 비교 | 첫 묶음(k² = 2π²인 세 모드)의 k² 상대 오차, 셋 중 최대 | h에 따라 감소; 관측 차수 ≥ 1.5; 가장 촘촘한 메시 < 1e-2 | 1.5e-2, 1.9e-3, 3.8e-4; 차수 2.63; 가장 촘촘한 메시 3.8e-4 |
| P5 | h = 0.24, 0.12, 0.06 m의 E5를 `galerkin.solve_material_cavity`로 풀어 `refsol.material_cavity.slab_loaded_cavity_modes`와 비교 | 첫 네 모드의 k² 상대 오차(오름차순 계산값을 오름차순 기준 근에 대응), 넷 중 최대 | h에 따라 감소; 관측 차수 ≥ 1.5; 가장 촘촘한 메시 < 2e-2 | 1.1e-2, 2.8e-3, 9.0e-4; 차수 1.77; 가장 촘촘한 메시 9.0e-4 |

E1은 두께 1, 0.5, 1 mm(z 높이 0, 1, 1.5, 2.5 mm)인 판 층 셋으로, k = 1, 0.01, 1 W/(m K)이고 도메인은
10 × 10 mm입니다. `z0`에서 T = 0, `z1`에서 T = 1, 옆면은 단열이며 `galerkin.solve_steady_heat_3d`로
풉니다.

P1 측정값:

| 경로 | h (mm) | 사면체 | 최대 \|T_h − T\| | 윗면 열률 |
|---|---|---|---|---|
| meshloom | 0.8 | 4,891 | 1.6e-15 | 1.7e-15 |
| meshloom | 0.4 | 28,284 | 2.3e-15 | 1.4e-14 |
| `meshine.extrude` | 0.8 | 7,680 | 4.8e-15 | 8.8e-14 |
| `meshine.extrude` | 0.4 | 49,152 | 2.2e-15 | 2.1e-15 |

E4와 E5는 형상 문서로 쓴 공동이며 `build_mesh3d`가 메시합니다. 테스트는 그 `Mesh3D`에 galerkin의
공개 공동 solver를 적용하고, 모든 면은 PEC입니다. E4는 도메인이 [0, 1]³ m인 `3d` 구성 요소 하나입니다.
배경은 진공이고 피처는 없습니다. E5는 여기에 x와 y 전체 범위에서 z ∈ [0, 0.5] m를 덮는 `box`를
더합니다. 이 상자가 영역 `slab`(ε_r = 4)이고 나머지는 영역 `background`(진공)입니다. 관측 차수는
세 크기에서 log e를 log h에 대해 최소제곱으로 맞춘 기울기입니다. 두 크기씩 본 차수, 허위 모드 수
(모든 기준 근에서 10%보다 먼 계산 모드), 시간은 보고만 하고 판정하지 않습니다. E5의 기준 근은
k²/π² = 0.6907, 0.6979, 0.6979, 1.0021이고 그다음은 1.4625 두 개입니다.

P4와 P5 측정값(코어 하나, 메시와 풀이 초, 2026-12-06):

| 사례 | h (m) | 노드 | 사면체 | 오차 | 허위 모드 | 메시(s) | 풀이(s) |
|---|---|---|---|---|---|---|---|
| E4 | 0.24 | 243 | 682 | 1.5e-2 | 0 | 0.1 | 0.2 |
| E4 | 0.12 | 1,072 | 3,897 | 1.9e-3 | 0 | 0.5 | 0.4 |
| E4 | 0.06 | 5,867 | 26,122 | 3.8e-4 | 0 | 3.2 | 16 |
| E5 | 0.24 | 270 | 753 | 1.1e-2 | 0 | 0.1 | 0.3 |
| E5 | 0.12 | 1,145 | 4,197 | 2.8e-3 | 0 | 0.6 | 0.5 |
| E5 | 0.06 | 6,189 | 27,775 | 9.0e-4 | 0 | 4.0 | 14 |

두 크기씩 본 차수는 P4가 2.99와 2.27, P5가 1.94와 1.61입니다.

풀 리퀘스트는 소스 시험 부분에서 G1을 200개 가운데 고정 시드 25개(여덟 번째마다)로 돌립니다.
`OPENPHYSICS_GEOMETRY3D_FULL=1`이면 200개를 모두 돌리며, CI job `geometry3d-full`이 main push와 수동 dispatch에서
그렇게 합니다([CI가 돌리는 것](../../development.md#ci가-돌리는-것)). P4와 P5는 그 job에서만
돕니다. 풀 리퀘스트는 h = 0.24 m에서 E4와 E5의 smoke 시험을 돌리며, 각 사례가 메시되고 풀리는지만
확인합니다.

슬라이스 2의 사전 등록 검사(2026-11-27, 2026-11-29 등록)이며
`tests/simcase/test_geometry_engine3d_extrude.py`가 실행합니다.
메시 생성기에 따라 달라지는 G1-P와 F의 관측값은 2026-12-04 Debian 13 x86-64에서 다시 측정했습니다.
커널은 main `5caf77fcc`의 소스로 빌드한 meshloom 0.0.2(`_kernel.abi3.so` SHA-256 `d0c2ed08…`)입니다.
다른 행은 2026-11-29 Linux 측정값입니다.

| ID | 사례 | 지표 | 기준 | 측정 결과 |
|---|---|---|---|---|
| G1-P | 4 × 3 × 2 mm 도메인(프로파일은 0.5 mm 격자)에 상자, 판 층, 사각형·사다리꼴·다각형 압출 8개 이하를 놓은 시드 고정 "나중 피처가 이김" 집합 200개, h = 0.25 mm; 전수 오라클(정확한 다각형 내부 판정, 마지막 프리즘이 이김) | (a) 정확한 중심을 오라클이 다른 영역에 두는 사면체 수; (b) 영역 부피 상대 오차 | (a) 0; (b) ≤ 1e-12 | (a) 0. 198개가 메시되었으며 사면체 수는 583개(시드 161)부터 35,502개(시드 83)까지입니다. (b) 최대 3.9356e-15(시드 139). 회귀 검사는 시드 15와 141이 모두 빈 공간이어서 이름을 밝혀 거부되는지 확인합니다. |
| G2, G3 | G1-P의 모든 메시 | 출처 면이 그 부분의 정확한 표면 위에 있음(기울어진 부분은 대각선의 1e-12 안); 부분 표면 위의 구성 면은 모두 그 부분을 적음; 외부 면마다 태그 하나; V1, V2 | 0; 모두 성립 | 0; 모두 성립 |
| G6 | 원 프로파일; 한 double로 반올림되는 유도 좌표 둘 | 코드, 경로, 두 이름 | 100% | 100% |
| A4 | 사각형·사다리꼴·다각형 압출 | 부분 이름; 그 이름의 선택자 | 위에 적은 대로 | 적은 대로 |
| F | pm 단위 다각형 압출 2–3개에 T자 접합(한 프로파일의 꼭짓점이 다른 프로파일의 기울어진 변 위)과 한 직선 위의 기울어진 공유 평면을 둔 시드 고정 집합 60개, 집합마다 120 s 제한의 하위 프로세스 | 메시되어 G1(a), G1(b), V1, V2를 지키거나, 이름 있는 `RoundingError`로 끝나거나, 넘기기 전 허용 오차 미만 거부로 끝나면 통과; 그 밖의 예외나 시간 초과는 실패 | 60개 중 ≥ 30개 통과; 다른 영역에 든 사면체, 1e-12를 넘는 부피 오차, V1/V2 실패가 있는 메시는 하나도 없음(그런 메시는 통과 수와 상관없이 시험을 실패시킴) | 60개 모두 통과했습니다. 55개가 메시되었고 최대 상대 부피 오차는 5.964e-15(시드 51)였습니다. 나머지 5개는 허용 오차 미만으로 거부되었습니다. 회귀 검사는 해당 시드(16, 41, 42, 46, 55), 조각 크기 범위(0.097–0.30 pm), 시드 4의 가장 작은 조각(8.4 µm)을 고정합니다. 시드 4는 전에 meshloom `RefineError` "subfacet … is degenerate in doubles"로 실패했으며, meshloom ea5ca8d9(꼭짓점에서 반올림 범위 안의 facet 점은 그 꼭짓점) 이후 메시됩니다. 이 사례는 `tests/meshloom/test_geometry_defects.py`의 `seed4`에서 검사합니다. |
| T1 | G1-P와 F의 모든 꼬인 셀(42개) | 엔진의 가장 작은 높이를 테스트 파일의 독립 동적 계획법(엔진 코드 없음)과, 꼭짓점 10개 이하인 셀은 모든 삼각 분할의 전수 열거와도 비교 | 정확히 같음 | 정확히 같습니다. 회귀 검사는 셀 42개와 그중 전수 열거한 3개를 확인합니다. |
| T2 | 같은 셀 | 모든 삼각형의 높이가 대각선의 3e-8 이상이거나, 그 집합이 허용 오차 미만 거부로 끝남 | 위반 0 | 0; 한 집합(F 시드 55)이 그 아래이며 거부됨 |
| S1 | 슬라이스 1의 풀 리퀘스트 G1 시드 25개와 E1 | main 기록(`geometry3d_slice1_digests.json`)과 비교한 구성·meshloom 입력 SHA-256 | 같음 | 같음 |

꼬인 셀의 첫 기준, 곧 어떤 삼각형도 평면도의 가장 작은 꼭짓점–곡선 거리보다 얇지 않다는 기준은 실패했고
거두었습니다. 셀 제 꼭짓점 위의 어떤 삼각 분할도 G1-P 시드 175(가장 좋은 것이 500 µm에 대해 300 µm)와 퍼즈
시드 1, 24, 27, 53에서 이를 지킬 수 없습니다. 꼬인 셀이 있는 집합에서 최적값은 그 거리의 0.60–1.89배이며, 회귀 검사는 이 범위의 양 끝값을 확인합니다.
풀 리퀘스트는 G1-P 시드 25개를, `geometry3d-full`은 200개 모두를 돌립니다.

슬라이스 5b의 사전 등록 검사(2026-11-29)이며
`tests/simcase/test_geometry_engine3d_footprint.py`가 실행합니다.
G1-L과 E-L 측정은 2026-12-06 슬라이스 1을 다시 잰 커널(main `153f66c`)로 다시 했습니다.
다른 행은 2026-11-29 Linux 측정값입니다.

| ID | 사례 | 지표 | 기준 | 측정 |
|---|---|---|---|---|
| G1-L | 시드 고정 "나중 피처가 이김" 집합 200개: 층 1–3개의 `layers` 피처 하나(적어도 한 층은 발자국 층)와 그 앞뒤의 상자·압출 1–5개. 발자국은 사각형·사다리꼴·다각형 피처 1–4개의 2D 구성이며, `map`은 때로 한 영역을 null로 보내고 때로 두 영역을 재료로 합칩니다; 4 × 3 × 2 mm, 0.5 mm 격자, h = 0.25 mm; 전수 오라클(마지막 항목이 이김; 발자국 층은 발자국 자신의 2D "나중 피처가 이김"을 `map`으로 답함) | (a) 정확한 중심을 오라클이 다른 영역에 두는 사면체 수; (b) 영역 부피 상대 오차 | (a) 0; (b) ≤ 1e-12 | 200개 모두: (a) 0; (b) 최대 4.5e-15(200개 모두 메시, 사면체 2,295–53,288개) |
| G2, G3 | G1-L의 모든 메시 | G1-P와 같음 | 0; 모두 성립 | 0; 모두 성립 |
| G6 | 다른 피처 곁의 발자국에 둔 원, 호가 있는 경로, 선분, `finalize: "imprint"` | 코드, 경로, 이름 | 100% | 100% |
| S1 | 슬라이스 1의 풀 리퀘스트 G1 시드 25개와 E1; 풀 리퀘스트 G1-P 시드 25개 | main 기록(`geometry3d_slice1_digests.json`, `geometry3d_slice2_digests.json`)과 비교한 구성·넘김 입력 SHA-256 | 같음 | 같음 |
| E-L | 영역이 층마다 한 재료로 가는 발자국 층 셋만의 적층(곧 E1), meshloom 경로와 압출 경로, `refsol.thermal3d.layered_slab` 기준 | 절점 최대 \|T_h − T\|; 윗면 열유량 상대 오차 | ≤ 1e-10; ≤ 1e-9 | 아래 |

E-L 측정값:

| 경로 | h (mm) | 사면체 | 최대 \|T_h − T\| | 윗면 열유량 |
|---|---|---|---|---|
| meshloom | 0.8 | 4,891 | 1.6e-15 | 1.7e-15 |
| meshloom | 0.4 | 28,284 | 2.3e-15 | 1.4e-14 |
| `meshine.extrude` | 0.8 | 9,600 | 2.3e-15 | 1.3e-14 |
| `meshine.extrude` | 0.4 | 59,424 | 1.5e-15 | 2.3e-16 |

E-L2는 보고만 합니다. 같은 적층에서 가운데 층이 패드(4 × 4 mm)를 k = 1로, 나머지를 k = 0.01로 보냅니다.
닫힌 해가 없으며, 두 경로의 윗면 열유량은 h = 0.8, 0.6, 0.4 mm에서 상대적으로 2.5e-2, 5.3e-3, 6.2e-3
차이 나므로 그 차이는 단조롭게 줄지 않습니다. `thermal.steady3d`가 발자국 층만의 적층을 거부하므로 E-L과
E-L2는 P1처럼 `galerkin.solve_steady_heat_3d`를 부릅니다. 풀 리퀘스트는 G1-L 시드 25개를,
`geometry3d-full`은 200개 모두를 돌립니다.

슬라이스 3의 사전 등록 검사(채택한 설계, 2026-11-27)이며
`tests/simcase/test_geometry_engine3d_curved.py`가 실행합니다. C1, C4, C5, C11은
[3D 검증 계획](../meshine/validation3d.md)의 사례를 문서로 쓴 것입니다(m 단위).
G7–G10은 2026-12-06 슬라이스 1을 다시 잰 커널(main `153f66c`)로 다시 쟀습니다.
다른 행은 2026-11-27 Linux 측정값입니다.

| ID | 사례 | 지표 | 기준 | 측정 |
|---|---|---|---|---|
| G7 | h 0.2, 0.1의 C4, 0.24, 0.12의 C5, 0.2, 0.1의 C11을 `generate3d(**builder.<fn>(...))`와 비교 | 노드, 연결, 영역; 바꾼 태그별 면 | 비트까지 같음 | 같음(사면체 2,260–26,445개) |
| G8 | h 0.2, 0.1, 0.05의 C4([−1,1]² × [0,1]을 지나는 r = 0.3) | e_V = \|V_via − πr²L\| / πr²L; 고리 현 s = 2πr/m에 대한 최소제곱 기울기 | 기울기 ≥ 1.8; e_V(가장 고운) ≤ 5e-3 | 기울기 1.99; e_V 1.9e-2, 8.6e-3, 3.1e-3(m = 16, 24, 40) |
| G9 | h 0.2, 0.1, 0.05의 C1(단위 공) | e = \|ΣV − 4π/3\| / (4π/3)(V6); h에 대한 기울기 | 기울기 ≥ 1.8; e(0.05) ≤ 1.5e-3 | 기울기 1.87; e 1.5e-2, 4.6e-3, 1.1e-3 |
| G10 | G7의 메시 | 곡면 위 모든 노드의 V5 δ, 문서의 pm 정확한 매개변수와 비교 | ≤ 1e-15 | 최대 1.9e-16 |
| G2, G3 | G7의 메시 | 출처 면이 부분 위에 있음(곡면은 대각선의 1e-12 안); 외부 면마다 태그 하나; V1, V2 | 0; 모두 성립 | 0; 모두 성립 |
| G6 | builder 모양이 만날 수 있는 줄기마다, 단계로 미룬 구성마다 문서 하나 | 코드, 경로, 이름 | 100% | 100% |
| S1 | 슬라이스 1의 풀 리퀘스트 G1 시드 25개와 E1 | main a5c61f8과 비교한 구성·메시 SHA-256 | 같음 | 같음 |

G8과 G9는 main push와 수동 dispatch에서만 돕니다(`geometry3d-full`).

슬라이스 5는 측정 전에 등록했으며(2026-11-29), `tests/simcase/test_geometry_curved3d.py`가 실행합니다.

G1c의 생성기(`g1c_case(seed)`)는 다음과 같습니다.

- 슬라이스 1의 상자 집합 `g1_case(seed)`에서 시작합니다.
- `random.Random(1_000_000 + seed)`로 원통 1–3개를 피처 목록의 임의 자리에 더합니다. 중심은 1/8 mm 격자, r은
  {1/8 … 6/8} mm, zmin < zmax는 {0, 0.5, 1, 1.5, 2} mm에서 고르며, 확률 0.1로 빈 원통입니다. 확률 0.25로
  받아들인 원통의 원판을 그 뚜껑 위에 쌓습니다.
- 확률 0.5로 구 하나를 더합니다(r은 {1/8 … 4/8} mm).
- 테스트의 독립 판정(정확한 사각형, 원판, 구 검사)이 허용할 때만 남기며, 50번까지 뽑습니다.
- 집합 200개 가운데 원통 1, 2, 3개인 집합이 49, 72, 79개, 구가 있는 집합 107개, 쌓기 105개, 포개기 2개, 고리
  122개, 빈 원통이나 구 35개입니다.

G1c, G10, P6, X1은 2026-12-06 슬라이스 1을 다시 잰 커널(main `153f66c`)로 다시 쟀습니다.
다른 행은 2026-11-29 Linux 측정값입니다.

| ID | 사례 | 지표 | 기준 | 측정 |
|---|---|---|---|---|
| G1c (a) | h = 0.25 mm의 G1c 집합 200개; 정확한 중심점을 품은 마지막 피처를 답하는 판정(정확한 점-상자·원판·공 검사) | 다른 영역에 든 사면체. 곡면의 띠(원통은 z 범위 안의 r cos(π/m) ≤ ρ ≤ r, 구는 표본 다면체의 내접 반지름과 r 사이이며, 그 곡면이 나누는 두 영역 사이에서만)는 뺌; 뚜껑과 평면에는 띠가 없음 | 0 | 200개 모두 0(사면체 678–16,573개); 띠 안의 사면체 모두 합쳐 23개 |
| G1c (a2) | 같은 집합, 원판을 표본 입체로, 구를 다면체로 바꾼 판정(정확한 반공간 검사, 볼록 조각마다: 구의 다면체, 옆면의 이웃 고리 사이 띠마다 두 고리의 볼록 껍질) | 다른 영역에 든 사면체; 조각마다 정확한 볼록성 | 0; 모두 볼록 | 0; 모두 볼록 |
| G1c (b1) | 같은 집합 | 빈 곳이 아닌 영역마다 \|V_mesh − V_exact\|를 (그 영역의 원통에 걸친 Σ 2πr²(1 − cos(π/m)) L + 구에 걸친 Σ 4πr²(r − ρ_in) + 1e-12 V_domain)으로 나눈 값 | ≤ 1 | 최대 0.64 |
| G1c (b2) | 같은 집합 | 빈 곳이 아닌 영역마다 \|V_mesh − V_poly\| / V_domain, V_poly는 원판과 구를 표본 입체로 바꾼 정확한 부피 | ≤ 1e-12 | 최대 4.1e-16 |
| G2, G3, G10 | 모든 G1c 메시와 아래 슬라이스 5 구성 | 출처 면이 부분 위에 있음(곡면은 대각선의 1e-12 안); 구성 면이 놓인 부분을 모두 댐; 평면 이름마다 메시 넓이를 원판을 고리 다각형으로 바꾼 정확한 면과 비교(1e-12); 외부 면마다 태그 하나; V1, V2; 곡면 노드마다 V5 δ | 0; 모두 성립; ≤ 1e-15 | 0; 모두 성립; 최대 1.5e-16 |
| G6 | 슬라이스 5 거부마다 문서 하나(위 표) | 코드, 경로, 이름 | 100% | 100% |
| P6 (main) | m 단위 동축 E6: z ∈ [0, 1]에서 a = 0.5(빈 곳), b = 0.75, c = 1, (a, b)에 k1 = 1, (b, c)에 k2 = 4, 안쪽 T = 301 K, 바깥 300 K, 뚜껑 단열; Q = 2πLΔT / (ln(b/a)/k1 + ln(c/b)/k2) = 13.1617 W; h 0.2, 0.1, 0.05 | e_Q(0.05); 안쪽 고리 현 s = 2πa/m에 대한 e_Q 기울기 | ≤ 1e-2; ≥ 1.5 | e_Q 6.55e-3, 2.80e-3, 8.12e-4(m = 16, 32, 64; 사면체 1,992–96,491개); 기울기 1.51 |
| X1(보고만) | [−1, 1]² 위 두 판 층(k 1과 10, 각 0.5 m)을 지나는 구리 비아(r 0.3 m, k 100), `z0`에 300 K, `z1`에 301 K, h 0.1: 원을 넣은 발자국의 `meshine.extrude`(n = m)와 이 경로 비교 | Q의 상대 차이 | 게이트 없음 | 1.96e-3(37.0511 W, 사면체 45,000개; 37.1236 W, 사면체 24,800개; m = 24) |

슬라이스 1과 3의 검사(G1–G10, S1, P1–P5)는 바뀌지 않습니다.

슬라이스 5가 더하는 다음 구성은 각각 G1c 집합처럼 메시하고 검사합니다.

- 원통 여럿;
- 원통 안의 상자 윗면(고리를 만듦);
- 나중 상자가 한 판 구간에서 가린 원통;
- 동축;
- 두 영역, 그리고 한 영역으로 뚜껑끼리 쌓은 두 원통;
- 상자 사이의 구;
- 원통 안의 구;
- 상자 안에 뚜껑이 놓인 빈 원통.

pull request는 G1c 시드 range(0, 200, 8) 25개와 구성·거부 테스트를 실행합니다. `geometry3d-full`은 시드 200개
전체, P6, X1을 실행합니다.

슬라이스 5-display는 측정 전에 등록했으며(2026-11-29), `tests/simcase/test_geometry_display3d_curved.py`,
`tests/simcase/test_studio_model3d_curved_agreement.py`, `tests/simcase/test_studio_model3d_coverage_general.py`가
실행합니다. 검사 둘은 결과를 본 뒤 기록된 결정으로 다시 등록했으며, 처음 등록은 실패로 적습니다.

| ID | 사례 | 지표 | 기준 | 측정(Linux, 2026-11-29) |
|---|---|---|---|---|
| D1(처음 등록) | W5 문서 넷과 G1c 시드 0, 8, 16에서 Studio의 검사, 표시, 메시 추정, 메시, 실행 | 모두 받거나, 모두 같은 코드·경로·문구로 거부 | 7/7 | 정의상 실패: mesh 블록이 없는 W5 문서 둘은 검사가 받는데 추정이 거부함(결정 2026-11-29-openphysics-geometry-stage5-slice5-display-d1-after-result) |
| D1′ | 같은 일곱; mesh 블록이 없는 문서는 검사의 `mesh` 부분이 메시에 대한 답이며, 경로는 엔진 거부에서 비교(Studio의 추정·메시 응답에는 경로가 없음) | D1과 같음 | 7/7 | 7/7(PR: 시드 0에서 메시와 실행; main: 일곱 모두) |
| D2 | G1c PR 시드 25개 | 메시 출처 삼각형 가운데 그 출처와 이름이 같은 표시 면 정확히 하나에 들지 않는 것 | 0 | 0 |
| D3 | 같음 | 표시 면 넓이와 정확한 면 넓이, 영역 부피와 `volume_m3`(상대) | ≤ 1e-15 | 최대 1.76e-16; n각형 넓이 부족은 보고만: 최대 2.85e-3 |
| D4 | 같음 | 정수 평면 밖의 평면 꼭짓점, 정확한 곡면에서 1e-12 ℓ보다 먼 곡면·원 꼭짓점 | 0 | 0 |
| D5(처음 등록) | G1c PR 시드마다 축마다 시드 고정 평면 3개 | 정확한 교선 밖의 선분 끝; 단면 영역과 시드 고정 점 200개에서의 판정 | 0; 같음 | 0; 평면 225개 중 8개에서 실패: 무작위 점이 작은 실제 영역을 놓침 |
| D5′ | 같은 평면; 판정 점에 자른 원통·구의 중심과 자른 상자마다 증인 점을 더함(결정 2026-11-29-openphysics-geometry-stage5-slice5-display-d5-after-result); 거의 접하는 평면과 접하는 평면 | D5와 같음 | 0; 같음 | 0; 평면 225개와 접하는 경우 6개에서 같음(고치기 전에는 닫힌 범위 규칙이 접하는 평면에서 영역을 나열함) |
| D6 | C1, C4, C5, C11 | main c358762와 비교한 `display_shapes3d`의 SHA-256 | 같음 | 같음 |
| D7 | 슬라이스 5 거부 문서 11개 | `display_shapes3d`와 `build_mesh3d`가 같은 코드·경로·문구로 거부 | 100% | 100% |
| D5-L(리뷰 수정 D-6) | G1c PR 시드 25개, 모든 축의 모든 피처 좌표에 놓은 평면(상자 경계, 원통 z 끝, 중심과 중심 ± r, 구 중심과 중심 ± r, 도메인 양면): 평면 591개 | 단면 영역을 정확한 판정기(도메인 안쪽 양쪽에서 본 각 피처의 평면 위 한쪽 극한, 나중 피처가 이김, 평면 분기점 격자의 증인 점)와, 곡면이 없는 영역은 기반 구성의 프리즘 경로 영역과도 비교 | 0; 같음 | 평면 591개에서 0; 같음 |
| D-9(리뷰 수정) | G1c PR 시드 25개, 모든 축의 도메인 양면(평면 150개) | (a) 원이 없는 표시 평면마다 덮는 구간을 그 기반 면에 대한 프리즘 경로 규칙과 비교; (b) 다른 선분의 끝이나 내부와 만나지 않는 선분 끝(1e-12 ℓ) | 0; 0 | 0; 0 |
| D-7(겹쳐 든 원판) | 시드 고정 문서 200개: 바깥 원통 r_o ∈ [0.3, 1] mm와 안쪽 원통 r_i ∈ [0.05, 0.3 r_o], 틈은 [3e-8 대각선, 1e-3 r_o]에서 로그 균등, 현의 가운데 쪽(100개) 또는 무작위 방향(100개), z 전체나 절반; 틈/r 10배 간격 1e-1 … 1e-6; 2 mm 바깥 원과 1e-4 mm 떨어진 0.2 mm 안쪽 원 | `build_mesh3d`의 메시 전 경로가 받아들이는 모든 문서를 그림: 예외; 바깥 다각형 안에 엄격히 들지 않는 안쪽 고리 꼭짓점(정확한 방향 판정); 원에서 벗어난 고리 꼭짓점(1e-12 ℓ) | 0; 0; 0 | 200개 모두 받아들여 그림(고치기 전 108개가 예외); 0; 0; 가장 큰 n 5,104(정확한 규칙과 g/2 여유로는 7,224) |
| D-11(리뷰 수정) | 1 mm 간격, r 0.2 mm 비아의 판 층 4개(비아 100개와 400개); r 0.2 mm 구 400개; 바닥과 전체 규칙 그림의 가운데로 예산을 둔 G1c 시드 8, 16, 24 | 그린 삼각형 수를 예산·추정과 비교; 줄여 그린 표시에서 D2(이름과 면 id), D3(표시가 지닌 정확한 넓이와 부피), D4(그린 꼭짓점) | 비아 100개는 전체 규칙; 400개는 200,000 안으로 줄임; 구는 거부; D2–D4는 등록대로 | n 48에서 72,642; N 32에서 194,442, 추정과 같음; 512,012에서 거부; D2–D4 성립 |
| D-14(리뷰 수정) | 상자 옆면에서 1 pm 떨어진 원통; 두 상자 사이의 허용 오차 미만 조각; 도메인 옆면에서 1 pm 떨어진 builder 비아; 한 double로 반올림되는 원통 끝과 프리즘 값; 한 double로 반올림되는 두 프리즘 값; 모든 셀이 빈 공간 | `build_mesh3d`는 모두 거부; 표시는 앞의 넷을 그리고 뒤의 둘을 `build_mesh3d`의 코드, 경로, 문구로 거부; 다른 예외 없음(D-7 탐색에서도) | 적은 대로 | 적은 대로(고치기 전에는 반올림 쌍이 “the facet's outer loop is collinear”로 멈추고 빈 구성 요소는 아무것도 그리지 않음) |
| N1(겹쳐 든 쌍) | 고정한 겹쳐 든 쌍 300개(4 × 3 × 2 mm에 150개, 4 × 4 비아 배열에 150개), 틈은 [1e-4 pm, 1e-3 r_o]에서 로그 균등, 둘에 하나는 삼각형 예산을 낮춤(`OPENPHYSICS_GEOMETRY3D_FULL=1`이면 300개 모두, 아니면 5개에 하나) | `GeometryError` 아닌 예외; `build_mesh3d`의 것(같은 코드, 경로, 문구)도 이름 붙은 표시 한도도 아닌 표시 거부; 바깥 다각형 안에 엄격히 들지 않는 안쪽 고리 꼭짓점 | 0; 0; 0 | 0; 0; 0(그림 55개, 줄임 6개, 가장 큰 n 6,791; 245개는 `build_mesh3d`의 문구로 거부) |
| N2(면 한도) | 올린 원이 없는 D-7·D-11 집합과 G1c PR 시드 25개(`OPENPHYSICS_GEOMETRY3D_FULL=1`이면 D-7 모두, 아니면 8개에 하나); 한 면에 벽 가까운 쌍 8개와 16개; 12층을 지나는 허용 오차의 쌍 하나 | 면 한도 전에 기록한 배열과 비교; n 표와 비교한 면 한도의 문구와 수; 삼각형 예산의 문구 | 같음; 적은 대로; 적은 대로 | 같음; 올린 변 30,784와 43,536에서 0.01 s에 거부(전에는 그리는 데 88.7 s와 121.9 s); 삼각형 예산으로 거부 |
| N3(면 캐시) | 캐시의 `get`과 `move_to_end` 사이에 스레드 전환을 강제한 면 캐시의 스레드 넷; 160 MB의 면을 그림 | 예외; 지닌 바이트 | 0; ≤ 64 MB | 0; ≤ 64 MB |
| 덮임 | C4와 C11의 Studio 검사를 main과 비교; 일반 문서(나중 원통이 지나는 상자, 나중 상자가 덮은 상자와 구) | 덮임 JSON이 main과 같음; 정확한 지닌 부피와 몸체 부피; full, partial, none을 모두 만남 | 같음; 1e-15 | 같음; 그대로 |

### 저장된 참조(슬라이스 6)

두 경우에 메시와 풀이를 따로 둔 저장 참조가 있습니다. 메시는 Gmsh(4.15.2, GPL-2.0-or-later)가
만들며, `gmshio.gmsh_command()`로 별도 프로세스를 띄워 실행하고 생성기는 import하지 않습니다. 풀이는 scikit-fem 12.0.2(BSD-3-Clause)입니다. 기록은
`tests/simcase/reference_values/skfem/`에 있고 `studies/geometry3d_slice6_reference_values.py`가 씁니다.
`tests/simcase/test_reference_geometry3d_slice6.py`가 기록을 읽으며 참조 도구는 import하지 않습니다. 각 값은
비율 2의 Richardson으로 외삽하고(믿는 차수 1.0–4.5) 오차 추정 e_R을 함께 둡니다. 기준은 max(3 e_R, 설계값)이며,
3 e_R이 설계값 이하일 때만 그 등급의 기준이 됩니다.

| 경우 | 양 | 외삽한 참조(h = 0.2, 0.1, 0.05 m에서) | 우리: h = 0.2, 0.1, 0.05 m에서 상대 오차 | 기준 | 결과 |
|---|---|---|---|---|---|
| HS1: 1 m 판(k 1)을 지나는 0.6 m 상자 비아(k 100) 위에 0.2 m 확산판(k 400), 2 m × 2 m; z0 300 K, z1 301 K | Q, z1을 지나는 열전달률 | 38.452068 W(차수 1.62, e_R 8.9e-5) | 5.5e-3, 2.1e-3, 8.4e-4(차수 1.36) | 0.2에서 5e-2(풀 리퀘스트, 회귀 감시); 0.05에서 1e-2, 단조, 차수 ≥ 1.0(main) | 통과 |
| HS1, 비아에 1e3 W/m³, z0 300 K | Tm, 비아 위 평균 온도 상승 | 3.0829054 K(차수 1.61, e_R 1.2e-5) | 8.6e-3, 2.8e-3, 8.3e-4(차수 1.69) | Q와 같음 | 통과 |
| 같음 | ΔT_max, 가장 큰 상승 | 4.555087 K(차수 1.61, e_R 1.2e-4) | 5.5e-4, 7.7e-4, 8.0e-5 | 모든 수준 ≤ 1e-2(회귀 감시) | 등록한 단조성과 차수는 실패; 감시는 성립 |
| C9: [0,1]³ 안의 블록 [0.25,0.75]² × [0,0.5], εr 4, PEC | 첫 네 k² | 두 수준뿐(0.12, 0.06 m) | 비교하지 않음 | 없음 | 기준이 될 수 없음 |

- **ΔT_max**는 Q와 같은 기준으로 등록했습니다. main 등급에서 참조의 분해능보다 큰 두 수준인 0.2와 0.1 m 사이에서
  오차가 커졌습니다(차수 −0.49). 세 부호 있는 오차는 모두 음수이고, 최댓값의 노드는 수준마다 옮겨 갑니다. 증명한
  기구가 아니라 우리의 해석입니다: P1 노드 최댓값은 표본값이고, 참조의 P2 수열은 단조입니다. 기준은 바꾸지
  않았습니다. ΔT_max는 회귀 감시가 되었고, Tm은 우리 값을 하나도 계산하기 전에 새로 등록했습니다.
- **C9**는 기준이 될 수 없습니다. 등록한 가장 고운 수준 h = 0.03 m는 돌리지 않았습니다: 16 GB 기계에서 분해
  메모리가 31–40 GB 필요하다고 예측했습니다. 첫 시도(COLAMD)는 약 20분, 4.3 GB에서 끝나지 않은 채 멈췄습니다.
  대체 수준 h = 0.04 m(미지수 79,067개)는 80 % 메모리 규칙으로 13,331 MB에서 멈췄습니다. 두 수준으로는 외삽이 없고,
  3 e_R(7.1e-2–7.6e-2)이 모든 설계값보다 큽니다. 세 번째 수준에는 더 큰 기계(0.03 m에 45–55 GB로 추정)나 완전한
  희소 분해가 필요 없는 참조가 필요합니다.
- HS1의 **선형 풀이**는 정규 후방 오차 1e-12 이하에서 멈추며, 마지막 실제 상대 잔차가 반올림 수준의 10배
  안에 있어야 합니다. 이 기준은 "실제 상대 잔차 ≤ 1e-12"를 대신합니다. float64는 0.05 m의 HS1-T에서 그 값을
  보증할 수 없습니다(반올림 수준 1.08e-11).
- main 등급은 Linux에서 `OPENPHYSICS_GEOMETRY3D_FULL=1`로만 돌며, CI에서는 main push와 수동 dispatch 때
  main 전용 job `geometry3d-full-curved-builders`의 한 단계로 돕니다. 풀 리퀘스트는 h = 0.2 m에서 5e-2만
  확인하므로, main 등급이 잡는 변화(저장된 참조가 1 % 움직이는 것 등)는 풀 리퀘스트의 실행을 통과하고 다음
  main 전용 실행에서 실패합니다.
- 기준은 비아가 옆으로 0.2 m(폭의 1/3)까지 잘못 놓인 것을 알아내지 못합니다: Q, Tm, ΔT_max가 거의 바뀌지
  않습니다. 위아래로 잘못 놓이면 Q와 개수로 세는 z0 열전달률이 잡아냅니다.
- 기록을 일관되게 다시 만들어도(수준 하나를 바꾸고 차수, 외삽, e_R, 해시를 다시 계산해도) 외삽한 값이 기준 안에
  머무는 한 모든 테스트를 통과합니다. 2026-12-01에 저장된 외삽 값을 비율로 바꿔 캐시한 우리 결과에 대어 잰
  결과, Q나 Tm이 약 0.2 % 이상(Q는 −0.1 %에서도), ΔT_max가 1 % 움직이면 main 등급에서 실패하고, 5 %
  움직이면 한 방향에서만 풀 리퀘스트 등급에서 실패합니다(Q와 ΔT_max는 낮아질 때, Tm은 높아질 때). 그보다
  작은 변화는 기록을 다시 만들어 비교하는 생성기의 비교 모드만 잡아내며, 그 모드를 자동으로 돌리는 작업은
  없습니다.

## 한계

- 실험 단계입니다. 메시 품질은 meshloom의 것이며, meshloom의 버전 1은 main `42233693`에서 판정한 대로 수용되었고 그 뒤의 변경은 판정하지
  않았습니다([수용 기록](../meshloom/acceptance.md)).
- 일반 원통과 구가 있을 때 추정은 어떤 모양에서는 높습니다. 아래 수치는 시험 집합에서 잰 만든 수 / 추정입니다
  (2026-11-29–2026-12-01, main f3af49fd에서 빌드한 커널. 대역 집합과 G1c/141, G1c/69는 2026-12-06 main `153f66c`의
  커널로 다시 쟀고 적힌 자릿수까지 같습니다. 아래 독립 확인의 값은 다시 재지 않았습니다). 그 집합에서는 2배보다 더 낮은 적이 없지만, 다른 문서는
  이 범위보다 낮을 수 있습니다:
  - 배열과 동심 원통: 0.81–0.91.
  - 동심 구: 0.60–0.62. 표본 삼각형의 평균 변이 추정의 1.0515 r/n의 1.144배이므로(n = 2–88에서 잼), 점진 항이
    구를 실제보다 잘게 셉니다.
  - 중심이 어긋나 포개진 쌍: 틈 0.02–0.05 mm에서 원판 0.56–0.62, 구 0.50–0.51. 틈이 0.035–0.065 mm인 어긋난 쌍의
    3 × 3 배열은 0.46을 쟀습니다. 표본기는 쌍의 두 곡면을 둘레 전체에서 가장 좁은 틈의 크기로 표본화하지만,
    추정은 틈을 국소 두께로 셉니다.
  - 점진 항이 대부분을 차지하는 작은 문서: h 0.25 mm, r 0.125 mm인 G1c 집합 가운데 가장 크게 바뀐 여덟 개가
    0.33–0.73을 쟀습니다. 가장 낮은 것은 G1c/141의 1,342 / 4,126 = 0.33(이 항이 없을 때는 2.8배 낮았음)과
    G1c/69의 678 / 1,618 = 0.42입니다.
  - 이 집합 밖에서, 독립 검사(2026-12-01)는 어긋난 쌍의 배열 0.429와 0.419, 어긋난 구 0.497, h 0.5 mm의
    중심 맞춘 원판 0.695를 쟀습니다.
  - 그래서 이 모양들 모두에서 `E-MESH-ESTIMATE`가 메시가 한도 안에 들 문서를 거부할 수 있습니다.
    `mesh.element_count_limit`를 올리면 메시되며, 만든 메시는 메시한 뒤에도 한도와 비교합니다(`E-MESH-COUNT`).
- 구성은 한 영역의 셀 사이에 면을 두지 않으므로, 다른 피처의 영역에 합친 피처에는 메시가 맞지 않습니다. 그런
  영역의 일부를 고르는 이름 붙인 영역 선택(합친 상자의 `{"feature": ...}`)은 무게중심이 그 안에 있는 사면체를
  고르며, 이는 정확하지 않습니다. 0.8 mm에서 층의 영역에 합친 2 × 3 × 1 mm 상자는 사면체 165개를 받고, 그중
  36개가 옆면을 가로지르며, 부피가 상자보다 5.03e-2 큽니다(`tests/simcase/test_thermal3d_region_keys.py`가 고정).
  열원 키는 그런 나눔을 거부합니다.
- `I-THIN-LAYER`(정보)는 두께 방향 요소가 둘보다 적은 메시 영역을 하나씩 알립니다. meshloom 경로에서는
  두께를 그 축 방향 사면체 폭의 중앙값으로 나눈 값, 압출 경로에서는 정확한 하위 층 수를 씁니다. 일반 원통과
  구가 있으면 영역의 상자에 그 정확한 범위(중심 ± r)도 넣습니다. 카드 1은
  40, 20, 10 µm에서 `SiO2`와 `via`를 알리며(10 µm 산화막을 지나는 요소가 약 하나이고, 이때 Tmax 상승이
  4–9 % 낮음, [3D 정상 열](thermal_steady3d.md)), 둘을
  3.4 µm로 제어하면 아무것도 알리지 않습니다. 안내 문구는 그 경로에서 실제로 듣는 것을 가리킵니다.
  여기서는 더 작은 `mesh.controls` `element_size`이고, 제어를 받지 않는 `layers` 피처 하나만 있는 구성
  요소에서는 두께의 절반 이하인 `mesh.element_size`나 그 피처의 `element_size`입니다(문구가 그 수를 알려
  줌). 어느 쪽이든 따르면 알림이 사라집니다. 두께는 영역의 축 정렬 경계 상자의 가장 작은 폭이므로,
  일부만 얇은 영역(L자, 껍질)이나 축이 아닌 방향으로 얇은 영역은 찾지 못합니다. 해상도를 보증하지 않는
  보조 정보입니다(`tests/simcase/test_mesh3d_thin_layer.py`).
- 상자, 판 층, 사각형·사다리꼴·다각형 발자국의 발자국 층, 직선 변 프로파일의 압출, z 원통, 구를 받습니다.
  발자국 층은 혼자이면 압출 경로를 씁니다(`display_complex3d`는 거부하고, `thermal.steady3d`는 단독 발자국
  묶음을 거부함). 원의 압출은 원통이므로 거부합니다. builder 모양은
  크기 하나를 받습니다. 일반 경로는 피처와 배경의 크기를 받지만,
  표본화한 곡면이 있으면 `mesh.controls`, `selections`, `boundary_tags`는 아직 받지 않습니다.
- 일반 경로에서 아직 받지 않는 것(슬라이스 5의 보수적 규칙, 2026-11-29 결정; 계약은 허용): 원통의 원판 안에
  완전히 든 프리즘, 그리고 한 영역의 두 프리즘 이음매에 걸친 원판이나 구. 한쪽 뚜껑 곁의 판 구간에서 나중
  피처가 덮은 원통은 그 뚜껑에서 어떤 면에도 이름을 남기지 않습니다.
- 일반 원통이나 구 곁에서는 사각형 압출만 받고, 사다리꼴·다각형 압출은 이름을 밝혀 거부합니다(곡면 곁의
  기울어진 옆면은 뒤 슬라이스). 곡면과 함께인 사각형 압출은 손으로 만든 사례로만 검사합니다. G1c 생성기에는
  압출이 없습니다.
- 일반 원통이나 구 곁의 발자국 층은 이름을 밝혀 거부합니다(슬라이스 5b의 묶음은 상자, 판 층, 압출 곁에서만
  검사함).
- 한 프로파일의 꼭짓점이 다른 프로파일의 기울어진 변 위에 놓이면(T자 접합) 구성에서는 정확하지만 double에서는
  아닙니다. meshloom이 그런 집합을 `RoundingError`로 거부할 수 있으며, 관련 패싯의 출처와 함께 다시
  알립니다([검증](#검증)의 검사 F). main f3af49fd(2026-11-29)에서는 퍼즈 집합 60개 가운데 그런 것이 없으며, 모두
  메시되거나 허용 오차 미만으로 거부됩니다.
- builder 모양에는 정확한 구성이 없습니다. `evaluate3d`와 `display_complex3d`는 이름을 밝혀 거부하고, 3D 보기는
  `display_shapes3d`의 표시 모양으로 그립니다. 일반 곡면 구성 요소에는 정확한 `CurvedComplex3D`가 있고(`evaluate3d`,
  `display_complex3d`, `result.complex`), `display_shapes3d`가 이를 그립니다.
- 둘 다 표시를 위해 그린 것입니다. 그린 고리와 구는 메시의 표본이 아니라 표시 규칙의 n각형과 격자입니다. 원들이
  표시 n각형의 처짐보다 가까운 평면은 삼각분할할 수 없을 수 있습니다. 아래 검사에서는 일어나지 않았습니다.
- 표시의 면 한도(`NESTED_SIDES`, 평면 하나에 올린 변 16,000개)는 변을 셀 뿐 그리는 시간을 묶지 않습니다. 벽
  가까운 겹쳐 든 쌍이 한도 아래인 문서도 그리는 데 1~2분 걸릴 수 있고, 여러 층을 지나는 벽 가까운 쌍 하나는 층마다
  면이 그 올린 원을 되풀이하므로 삼각형 예산으로 거부될 수 있습니다(허용 오차의 1.01배인 쌍 하나가 12층을 지나면
  그렇게 거부됨). 2026-12-01, 2.1 GHz Xeon의 프로세스 하나에서 잰 값:

  | 경우 | 올린 변 4,000개 | 8,000개 | 16,000개 |
  | --- | --- | --- | --- |
  | 면 하나: 올린 구멍 하나가 있는 직사각형 | 0.31 s | 1.09 s | 3.18 s |
  | 같은 면에 올린 구멍 둘 | 2.86 s | 11.07 s | 44.22 s |
  | 같은 면에 올린 구멍 열여섯 | 0.93 s | 3.25 s | 13.22 s |

  | 문서(2 × 1 × 1 mm, r 0.45 mm와 0.1 mm의 쌍 둘, 틈 75 pm, 각각 n 7,696, 한 면에 올린 변 15,392개) | 삼각형 | 시간 |
  | --- | --- | --- |
  | 층 없음 | 92,988 | 85.8 s |
  | 층 둘 | 139,178 | 121.6 s |

  그린 평면에 뒤집힌 삼각형이 없는지 보는 검사(평면 참고)는 삼각형 16,004~16,034개인 면에서 0.8~1.8 ms가
  걸렸습니다(2026-12-01, 다른 실행이 함께 도는 기계에서). 그 면을 그리는 데는 몇 초가 걸립니다.

- 영역마다 크기 하나에, 옆면이 축에 나란한 영역 선택에서 나오는 [거리 등급](#거리-등급)이 더해집니다.
  표면 크기는 아직 없고, 경계 선택에서, 기울어진 옆면이 있는 셀에서, 표본 곡면이 있는 구성 요소에서
  나오는 등급도 없습니다.
- `refinement_distance`가 약 (`far` − `near`) / 0.33보다 짧아도 메시는 거의 또는 전혀 더 성기게 되지
  않습니다([위](#거리-등급)). 메셔가 자기 속도로 성기게 하기 때문입니다. 추정은 그런 등급을 기울기
  0.33으로 셉니다. 만든 수 / 추정은 보정 집합에서 0.79–1.23, 확인 집합에서 0.83–1.09이고, 산화막에서
  등급을 준 카드 1에서는 1.22입니다(추정이 18 % 적음).
- `near`의 두 배쯤보다 얇은 선택은 그 안이 `near`로 메시되지 않습니다(한계는 2.27 `near`).
- **가파른 등급이 걸린 작고 가는 선택에서는 추정이 많이 셉니다.** 등록된 검사의 대역 0.67–1.5를 벗어납니다.
  2026-12-01에 관찰한 만든 수 / 추정은 폭이 `near`의 두세 배인 시드 정육면체에서 0.533–0.695(12개 중 9개가
  0.67 미만), 1 × 1 × 60 µm 막대에서 0.563, 바늘 모양에서 0.592–0.779입니다. 그 결과 메시가 한도에 들어갈
  문서를 `E-MESH-ESTIMATE`가 거부할 수 있습니다(한도 6,000인 문서가 추정 약 6,656으로 거부되었고, 만들면
  사면체 3,554개로 한도의 59 %임). 그런 문서에서는 `mesh.element_count_limit`을 올리십시오. 개수는 메시한
  뒤에 다시 확인합니다. 이 사례들에 맞춰 상수를 다시 맞추지는 않았습니다.
- `I-THIN-LAYER`는 만든 메시를 영역의 사면체에 대한 중앙값으로 잽니다. 등급을 준 선택 근처만 세분된
  층은 면적 대부분이 여전히 요소 하나 두께인데도 알림이 사라질 수 있습니다. 카드 1은 `SiO2`와 `via`를
  알리지만, 비아에서 1.5 / 40 / 200 µm로 등급을 주면 비아에서 먼 산화막이 전과 같이 메시되는데도 둘 다
  알리지 않습니다.
- 추정은 얇은 피처의 등급을 그 피처를 지나는 격자선을 따라서만 봅니다. 따로 떨어진 작은 얇은 상자
  둘레에서는 적게 세고, 두 축이 함께 얇은 곳에서는 많이 셉니다.
- 추정은 도메인 대각선의 1e-6보다 얇은 조각을 세지 않습니다(두 면을 하나로 봄). 허용 오차 3e-8과 그 크기
  사이에서, 잰 두 경우(띠와 틈을 이루는 상자 둘, 아래 862 pm 사례)는 이제 얇은 facet이나 가까운 두 면을 대는
  meshloom `RefineError`로 곧바로 끝납니다. 재지 않은 모양은 여전히 몇 분 동안 세분화할 수 있고, Studio의 메시
  작업은 그때 취소할 수 있습니다.
- 허용 오차보다는 크지만 요소 크기보다 훨씬 얇은 조각은 메시되지 않을 수 있습니다. 면을 862 pm(대각선
  14.4 mm의 6e-8) 어긋나게 둔 상자 둘을 h = 0.8 mm로 메시하면 2026-11-27에는 600 s 안에 끝나지 않았고, 어긋남이
  없는 같은 상자는 약 1초에 메시됩니다. 이제 meshloom은 상한보다 많은 점이 필요한 그런 입력을, 얇은 facet을 대는
  `RefineError`로 곧바로 끝내고, facet으로 이어지지 않은 채 가까운 두 면도 그 두 면을 대며 곧바로 끝냅니다.
  어림이 상한 근처이면 여전히 몇 분 동안 세분화할 수 있습니다([meshloom 한계](../meshloom/overview.md#한계)).
  Studio는 따로 취소할 수 있는 프로세스에서 메시합니다.
- 면과 셀은 2D 셀과 판 구간마다 나열합니다. 구성은 메모리 안의 진단 구조이며 저장 형식이 아닙니다.
- Python: 구성은 정확한 유리수로 순수 Python에서 만듭니다. 프리즘이 많은 구성 요소는 서로 다른 평면과 변의
  수에 따라 커지는 배열을 만듭니다.

## 플랫폼 한계

보고 전용 플랫폼 실행 49446883313에서 기록했고, 사후에 각 플랫폼이 그린 배열을 저장한 진단 실행 49458319049로 확인했습니다. 시험과
비교 대상은 바꾸지 않았으므로 macOS와 Windows에서는 보고 전용 실행에서 실패로 남습니다. N2의 배열 비교
(`tests/simcase/test_geometry_display3d_fixes.py::test_n2_documents_without_a_raised_circle_draw_their_recorded_arrays`)는
`OPENPHYSICS_GEOMETRY3D_FULL` 없이 문서 28개를 그립니다. macOS-15에서는 그중 10개(`vias-4`, `vias-10`과 G1c 시드 8, 56, 72, 104,
144, 160, 168, 176), Windows-2022에서는 9개(`vias-4`, `vias-10`과 시드 8, 16, 56, 104, 160, 168, 176)가 Linux와 다른 삼각형을
그립니다. 이들 모두 정점 수와 삼각형 수는 Linux와 같고, 정점은 최대 4.8e-7 pm(영역 대각선의 8.9e-17, 좌표의 마지막 비트) 다르며,
일부 면(macOS 37면, Windows 85면)에서 삼각형이 다릅니다. 문서 4개(macOS의 시드 48, Windows의 시드 72, 96, 128)는 삼각형이 같고 그 마지막
비트만 다릅니다.
