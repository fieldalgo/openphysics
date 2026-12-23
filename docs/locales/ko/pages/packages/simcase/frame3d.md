# 3D 골조(`mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d`)

[English](../../../../../packages/simcase/frame3d.md) | **한국어**

[문서 홈](../../index.md)

세 문서 유형은 곧은 부재로 된 3D 골조를 JSON으로 쓰고, Python 없이 [galerkin.frame3d](../galerkin/frame3d.md)로 풉니다:

| 유형 | 엔진 | 해석 |
|---|---|---|
| `mechanics.frame3d` | `solve_frame_3d` | 선형 정적 |
| `mechanics.frame_modes3d` | `solve_frame_modes_3d` | 고유진동수 |
| `mechanics.frame_buckling3d` | `solve_frame_buckling_3d` | 하중의 정적 상태에 대한 선형 좌굴 |

골조에는 격자를 만드는 영역이 없습니다. 기하는 이름 붙은 절점·단면·부재로 된 `geometry.frame` 블록입니다. 다른
기하 형태(직사각형, 영역, 버전 1 구성요소, 기계 블록)는 이 유형이 읽지 않고, 다른 유형은 골조 블록을 거부합니다
(`geometry.frame`에서 `E-CONTRACT`). 같은 블록을 읽는 [대변위 골조](frame_large_displacement3d.md)
(`mechanics.frame_large_displacement3d`)는 예외입니다. Studio의 **3D 골조** 화면이 이 유형을 열고 고치고 실행합니다
([작업 공간의 3D 골조](workspace.md#3d-골조)). `simcase.run`과 명령줄은 화면 없이 실행합니다.

```json
{
  "openphysics": "0.3",
  "name": "frame_portal_lateral_load",
  "geometry": {
    "frame": {
      "version": 1,
      "length_unit": "m",
      "nodes": {"A": [0, 0, 0], "B": [0, 0, 4], "C": [6, 0, 4], "D": [6, 0, 0]},
      "sections": {
        "column": {"shape": "i", "height": "300 mm", "flange_width": "150 mm",
                   "flange_thickness": "10.7 mm", "web_thickness": "7.1 mm"},
        "beam": {"shape": "rectangle", "width": "200 mm", "height": "400 mm"}
      },
      "members": {
        "left": {"start": "A", "end": "B", "section": "column", "material": "physmat:structural_steel",
                 "orientation": [0, 1, 0]},
        "top": {"start": "B", "end": "C", "section": "beam", "material": "physmat:structural_steel",
                "orientation": [0, 1, 0]},
        "right": {"start": "D", "end": "C", "section": "column", "material": "physmat:structural_steel",
                  "orientation": [0, 1, 0]}
      }
    }
  },
  "physics": {
    "frame": {
      "type": "mechanics.frame3d",
      "held": {"A": ["ux", "uy", "uz", "rx", "rz"], "D": ["ux", "uy", "uz", "rx", "rz"]},
      "nodal_loads": [{"node": "B", "force": ["10 kN", "0 kN", "0 kN"]},
                      {"node": "C", "force": ["10 kN", "0 kN", "0 kN"]}]
    }
  }
}
```

이것은 `examples/simcase/frame_portal_lateral_load.json`입니다. x–z 평면의 포털로, 밑단은 힌지이고 가로 하중
H = 20 kN을 위쪽 두 모서리에 H/2씩 나눠 줍니다.

**`held`가 잡는 것.** 절점마다 0으로 잡을 것을 적습니다:
- `["clamped"]`는 여섯 성분 ux, uy, uz, rx, ry, rz를 모두 잡습니다;
- `["pinned"]`는 세 병진 ux, uy, uz를 잡으므로, 절점은 여전히 모든 축으로 돌 수 있습니다;
- 성분 목록은 정확히 그 성분들을 잡습니다.

포털의 밑단은 `["ux", "uy", "uz", "rx", "rz"]`를 잡습니다. y축으로만 도는 힌지입니다. `["pinned"]`만 주면 평면 골조 전체가
A–D 선을 축으로 돕니다. 이것은 기구이며, 엔진이 자유 운동을 밝혀 거부합니다.

다른 예제:
- `frame_cantilever_tip_load.json`: 끝에 하중을 받는 외팔보;
- `frame_column_buckling.json`: 32개로 나눈 핀 기둥, Engesser 전단 보정을 더한 Euler 하중;
- `frame_beam_modes.json`: `physmat:structural_steel`로 된 양단 핀 보의 고유진동수.

```python
from simcase import Document, run
portal = run(Document.load("frame_portal_lateral_load.json"))
portal.solved                       # galerkin의 FrameResult
portal.arrays()["bending_moment"]   # (M, S, 2) N m, 각 부재 국소 축의 (My, Mz)
portal.summary()["end_forces"]["left"]["end"]
```

## 골조 블록

| 키 | 뜻 |
|---|---|
| `version` | 1 |
| `length_unit` | 절점 좌표의 단위(모든 기하 블록과 같음) |
| `nodes` | `{이름: [x, y, z]}`, `length_unit`의 맨 숫자. 둘 이상이어야 하고, 두 절점이 한 위치에 있으면 안 되며, 모두 어떤 부재가 써야 합니다. 이름에 `#`은 쓸 수 없습니다. 숫자는 피코미터 격자에 저장합니다. 1e-3 pm 이상 옮겨진 숫자가 있으면 골조 문서는 `W-PM-ROUNDING`을 하나 내며, 그 수와 가장 큰 이동을 그 경로에서 말합니다(숫자마다 하나씩 내던 경고는 다른 경고를 묻었습니다) |
| `sections` | `{이름: {"shape": ..., ...}}`, 아래 참고 |
| `members` | `{이름: {...}}`, 아래 참고 |
| `subdivision_count` | 부재마다 이만큼 같은 길이의 galerkin 부재로 나눕니다(없으면 1). 결과가 이 값에 따라 수렴하므로 고유진동·좌굴에서는 꼭 줘야 합니다 |

**단면.** 치수마다 단위가 붙은 양을 씁니다. `shape`가 galerkin 생성자를 고릅니다:

| `shape` | 키 |
|---|---|
| `rectangle` | `width`(국소 y 방향), `height`(국소 z 방향) |
| `circle` | `radius` |
| `tube` | `tube_outer_radius`, `tube_inner_radius` |
| `i` | `height`, `flange_width`, `flange_thickness`, `web_thickness` |
| `general` | `cross_section_area`, `second_moment_of_area` [Iy, Iz], `torsion_constant`, `shear_correction_factor` [κy, κz], 선택 `section_points` [[y, z], ...] |

다른 모양의 키는 그 키를 받는 모양을 밝혀 거부하고(`E-KEY-UNKNOWN`), 빠진 키는 `E-KEY-MISSING`입니다. general이 아닌
모양은 부재 재료의 `poisson_ratio`로 κ를 계산합니다.

**부재.**

| 키 | 뜻 |
|---|---|
| `start`, `end` | 절점 이름. 국소 x̂는 start에서 end로 향합니다 |
| `section` | 단면 이름 |
| `material` | 지역 `materials` 레코드나 `physmat:<이름>` |
| `orientation` | [x, y, z], 무차원. 부재를 가로지르는 부분이 국소 ŷ가 됩니다. 보에는 꼭 줘야 하고, 트러스 부재에는 거부합니다 |
| `released` | 국소 축의 `ux`, `rx`, `ry`, `rz`로 된 `{"start": [...], "end": [...]}`: 힌지나 미끄러지는 끝 |
| `kind` | `beam`(없으면) 또는 `truss` |
| `subdivision_count` | 이 부재만의 분할 수 |

나눈 부재의 내부 절점은 `<부재>#1` … `<부재>#(n−1)`로 이름 붙고, 결과 배열에서 문서 절점 뒤에 옵니다. 해제는 첫 조각의
시작과 마지막 조각의 끝에 둡니다. 어떤 절점이 끝점이 아닌 부재 위에 놓여 있으면 거부하지 않고 경고합니다:
`W-NODE-ON-MEMBER`가 절점과 부재를 밝힙니다(부재는 그 절점과 이어지지 않고 힘도 전하지 않습니다). 이으려면 부재를 그
절점에서 끝내고 거기서 다른 부재를 시작합니다. 단면의 가장 작은 치수의 10분의 1(부재 길이의 천분의 일까지) 안이면 부재 위의
절점으로 보므로, 반올림한 좌표도 잡습니다. 두 부재가 스쳐 지나갈 뿐이면 경고를 `accept`로 받습니다.

## 재료

이 유형들은 `youngs_modulus`, `poisson_ratio`, `shear_modulus`, `mass_density`, `linear_expansion_coefficient`를 지역
레코드나 physmat 이름에서 읽습니다. physmat 이름(`physmat:structural_steel`, `physmat:aluminum_6061_t6`, ...)이면
physmat이 상수로 주는 E, ν, 밀도, 열팽창을 씁니다.
- G는 레코드가 `shear_modulus`를 주면 그 값, 아니면 E/(2(1 + ν))입니다.
- 보는 G나 ν가 필요합니다. general이 아닌 단면은 ν가 필요하고, 트러스 부재는 E만 있으면 됩니다.
- `mass_density`는 고유진동과 중력에, `linear_expansion_coefficient`는 온도 하중에 필요합니다.
- 빠진 물성은 부재의 `material` 경로에서 거부하고(`E-PROPERTY-MISSING`), 모델이나 표로 준 물성도 거부합니다(부재는
  상수 하나를 받음).
- `shear_modulus`는 이 세 유형만 읽고, 다른 유형은 이름을 밝혀 거부합니다.

## 물리 항목

| 키 | 유형 | 뜻 |
|---|---|---|
| `accept` | 모두 | `{"W-NODE-ON-MEMBER": "이유"}`: [이 쪽의 경고](#실행이-자기-답에-대해-알리는-것) `W-NODE-ON-MEMBER`, `W-FRAME-SUBDIVISION`, `W-SMALL-STRAIN`을 인정함 |
| `held` | 모두 | `{절점: ["clamped"] 또는 ["pinned"] 또는 성분 목록}`, 0으로 잡음 |
| `springs` | 모두 | `{절점: {"uz": "5 kN/mm", "ry": "2 kN m"}}`: 전역 축의 탄성 지지(병진 N/m, 회전 rad당 N m). 잡거나 지정한 성분에는 거부 |
| `prescribed` | 정적, 좌굴 | `{절점: {"uz": "2 mm", "ry": "0.01 rad"}}` |
| `nodal_loads` | 정적, 좌굴 | 전역 축의 `[{"node": n, "force": [..], "moment": [..]}]`, 절점마다 한 항목 |
| `member_loads` | 정적, 좌굴 | 부재 하중 목록. 각각 `axes`가 `"global"`(없으면) 또는 `"local"`: 선·온도 하중 `{"member": m, "line_force_density": [..], "temperature_change": ΔT, "temperature_gradient": [dT/dy, dT/dz]}`; 선형·부분 선 하중 `{"member": m, "from": d₁, "to": d₂, "line_force_density": [..], "line_force_density_end": [..]}`(`from`과 `to`가 없으면 부재 전체, `line_force_density_end`가 없으면 균일); 집중 하중 `{"member": m, "distance": d, "force": [..], "moment": [..]}`, 0 < d < L. 거리는 부재 시작에서 잰 길이입니다. 한 부재의 하중은 더해집니다 |
| `gravitational_acceleration` | 정적, 좌굴 | [x, y, z]: 부재마다 전역 축의 ρ A g |
| `station_count` | 정적 | galerkin 부재마다 결과를 보고하는 점 수(없으면 11) |
| `mode_count` | 고유진동, 좌굴 | 꼭 줘야 함 |
| `torsional_buckling` | 좌굴 | 축력 비틀림 항(없으면 `true`) |
| `accept` | 좌굴 | `{"W-BENDING-BUCKLING": "이유"}`: 아래 경고를 인정함 |

벡터는 양 문자열 목록(`["10 kN", "0 kN", "0 kN"]`)이나 태그 배열(`{"values": [10, 0, 0], "unit": "kN"}`)로 씁니다.
- 국소 선 하중은 부재 자신의 축(`galerkin.frame3d.member_axes`)으로 전역 축으로 바꿉니다. 그래서 국소 하중, 전역 하중,
  중력이 한 부재에 함께 걸릴 수 있습니다.
- 트러스 부재는 가로 선 하중을 받지 않으므로, 자중은 양 끝 절점에 ρ A g L/2씩 둡니다.
- 여러 조각으로 나눈 부재에서 집중 하중은 그것이 놓인 조각에, 또는 놓인 내부 절점에 들어갑니다. 부분·선형 하중은 조각의 끝에서
  잘리고, 그 점의 값은 보간합니다.
- 고유진동은 하중을 받지 않습니다.
- 좌굴 문서에는 하중이 적어도 하나 있어야 하고, 어떤 부재도 압축하지 않는 하중은 엔진이 거부합니다.
- **좌굴은 축력만 봅니다.** 하중이 굽히거나 비트는 골조는 훨씬 낮은 하중에서 옆으로 휘며 비틀려 좌굴할 수 있는데, 이 풀이는 그것을
  뺍니다([빠진 것](../galerkin/frame3d.md#모델)). 공개된 문제의 L자 띠판은 0.680 N에서 좌굴하는데 이 문서는 1.648 N을 줍니다.
  모멘트가 하중 계수를 약 1 % 넘게 바꿀 수 있으면 실행이 `W-BENDING-BUCKLING`으로 경고합니다(물리 항목의
  `"accept": {"W-BENDING-BUCKLING": "이유"}`로 인정). «좌굴할 것이 없다» 같은 거부에도 하중이 안전하다는 뜻이 아니라고 적습니다.
  이런 골조는 이 항을 가진 [`mechanics.buckling3d`](mechanics_buckling3d.md)로 고체 형상을 푸십시오.

## 결과

결과 형식은 `mechanics.frame3d-result-v1`, `mechanics.frame_modes3d-result-v1`,
`mechanics.frame_buckling3d-result-v1`이고, 배치는 모두 `frame3d-member-v1`입니다. 실행하면 `summary.json`,
`fields.npz`, `model.json`, `log.txt`를 저장합니다. N은 절점 수(문서 절점 먼저), M은 galerkin 부재 수, S는 계산점
수입니다.

| 배열 | 모양 | 뜻 |
|---|---|---|
| `node_coordinates` | (N, 3) | m |
| `member_connectivity`, `member_of_element` | (M, 2), (M,) | 절점 번호, 각 galerkin 부재의 문서 부재 |
| `frame_transform` | (M, 3, 3) | 부재마다 x̂, ŷ, ẑ 행 |
| `displacement`, `rotation` | (N, 3) | 전역 축 |
| `position` | (M, S) | 계산점이 galerkin 부재 시작에서 떨어진 거리 |
| `station_displacement`, `station_rotation` | (M, S, 3) | 계산점에서 요소의 정확한 장, 전역 축 |
| `normal_force`, `shear_force`, `torsional_moment`, `bending_moment` | (M, S), (M, S, 2), (M, S), (M, S, 2) | 국소 축, +x̂ 면 |
| `normal_stress`, `section_point_offsets` | (ΣP, S), (M + 1,) | 부재마다 단면점의 σ(행 `offsets[m]:offsets[m+1]`) |
| `reaction_force`, `reaction_moment`, `applied_force`, `applied_moment`, `spring_force`, `spring_moment` | (N, 3) | 전역 축 |

고유진동은 `frequency`, `mode_displacement`, `mode_rotation`, `modal_mass`, `torsion_energy_fraction`을 저장합니다. 좌굴은
`load_factor`, `buckling_displacement`, `buckling_rotation`, `torsion_energy_fraction`과 사전 응력 상태의 `normal_force`를
저장합니다.

정적 실행의 **요약**에 담는 것:
- `strain_energy`;
- `maximum_displacement`: 절점**과 계산점**에서 가장 큰 |u|와 그 위치. 절점 변위만으로는 부재 안의 처짐을 놓칩니다.
  균일 하중을 받는 단순 지지 부재 하나는 절점 처짐이 0입니다;
- `end_forces`: 문서 부재마다 시작과 끝의 N, Vy, Vz, T, My, Mz, 국소 축;
- `maximum_normal_stress`: 단면점이 있는 부재마다 부재를 따라 정확한 최대 |σ|와 그 위치·단면점. 계산점에서만이 아니라
  끝이나 σ 이차식의 꼭짓점에서 구합니다. `maximum_normal_stress_not_available`에는 단면점이 없는 부재(`section_points`
  없는 general 단면)를 적습니다;
- `reactions`: 잡거나 지정한 절점의 반력, `springs`: 스프링의 힘과 모멘트, 절점 이름별;
- `equilibrium_residual`: |Σ 가한 하중 + Σ 반력 + Σ 스프링 + Σ 부재 하중|을 크기의 합으로 나눈 값, 힘과 원점에 대한 모멘트
  각각.

고유진동과 좌굴은 진동수·모드 질량 또는 하중 계수와 `torsion_energy_fraction`을 적습니다.

**엔진의 거부**는 galerkin의 이유를 그대로 전하고, 그 이유가 가리키는 부재나 절점의 문서 경로에서 `E-CONTRACT`로
냅니다. 글 안의 부재·절점 번호마다 뒤에 문서 이름을 붙입니다. 예: "member 0 (m): orientation is parallel to the
member", "node 1 (tip)". 기구이면 자유 운동을 밝힙니다.

## 실행이 자기 답에 대해 알리는 것

풀이 뒤에 나오는 경고가 둘 있습니다. 둘 다 결과를 바꾸지 않습니다. `--strict`는 이 경고에서 멈추고, `accept`로 받으면
지나갑니다.

**`W-FRAME-SUBDIVISION`**(모드, 좌굴): 모든 보를 둘로 더 나누면 2 % 넘게 낮아지는 진동수나 하중 배수. 어느 모드인지와
충분한 `subdivision_count`를 말합니다(더 나누어도 어떤 값도 1 % 이상 바뀌지 않는 수). 분할이 모자라면 값은 늘 높게
나옵니다. 분할이 분명히 충분하면 부재마다의 닫힌 추정으로 두 번째 풀이를 건너뜁니다. 무작위 부재 하나 200개, 골조 200개,
좌굴 문서 100개에서 5 % 넘게 틀린 값은 모두 이름이 나왔고, 1 % 안인 문서에는 경고가 없었으며, 경고 없이 남은 가장 큰
오차는 2.6 %였습니다. 굵은 기둥과 가는 가로대의 문살 골조에서는 검토 때 3.6 %가 나왔습니다. 트러스 부재는 나누지 않으며, 그 부재 자신의 휨은 모델에 없습니다.

**`W-SMALL-STRAIN`**(정적): 모든 선형 역학 문서가 [이론이 성립하지 않을 때](mechanics_elasticity3d.md#작은-변형률-이론) 쓰는
코드이고, 골조는 자기 검사로 정합니다. 풀이가 선형이라 처짐이 작을 때만 맞습니다. 풀이 뒤에 회전, 축력이 그 회전에 한
일, 좌굴까지의 여유(강한 축으로 휘는 부재의 옆 좌굴 포함)를 싸게 살핍니다. 그것으로 정해지지 않으면 부재를 8조각 이상으로
나누고 변형된 부재의 평형으로 한 번 더 풉니다(큰 회전, 작은 변형률, 방향이 그대로인 하중). 알리는 것:

- 2.5 % 넘게 달라지는 가장 큰 변위
- 어느 방향으로든 가장 큰 변위의 10 % 넘게 달라지는 변위. 휘거나 돈 부재는 끝을 안으로 당기는데 선형 답에는 그것이 없습니다(검토
  뒤에 정한 한계. 끝 모멘트로 0.3 rad 돈 외팔보는 처짐이 아직 1 % 안에서 맞는데도 여기에 걸립니다).
- 2.5 % 넘게 달라지는, 지지를 움직이는(`prescribed`) 힘이나 모멘트
- 5 % 넘게 틀린 부재 자신의 처짐(부재를 가로지르는 것, 또는 양 끝을 이은 선에서 잰 휨). 골조의 다른 곳이 얼마나 움직이든
  따로 봅니다.
- 부재의 가장 큰 휨 모멘트가 10 % 넘게 작고, 모자란 응력이 그 부재의 가장 큰 수직응력의 5 %를 넘는 경우([아래](#압축을-받는-부재의-모멘트))
- 선형 답 가까이에 평형이 없거나, 평형이 불안정하거나, 하중이 선형 좌굴 하중을 넘은 경우. 그 하중의 0.9배부터는 경고가 좌굴이 가깝다고 말합니다.

선형 답이 틀리는 정도:

| 경우 | 1 % 틀림 | 5 % 틀림 |
|---|---|---|
| 끝 하중 P를 받는 외팔보 | P L²/(E I) = 0.3 | 0.7 |
| 좌굴 하중의 r배인 축력을 받는 보·기둥 | r = 0.01 | 0.05 |
| 양 끝이 안으로 당겨질 수 없는 보 | 처짐이 회전 반지름의 0.2배 | 0.5배 |

따로 푼 엘라스티카와 견준 무작위 외팔보·보·기둥 600개에서 5 % 넘게 틀린 것을 하나도 놓치지 않았습니다.

- **등록 기준 미충족:** 처짐이 1 % 안에서 맞은 문서의 경고는 1 % 이하여야 했는데 114개 가운데 2개(1.8 %)입니다. 하나는 검토 뒤에 더한 «끝이 당겨짐»의 한계에 걸린 것이고,
  하나는 약한 축의 좌굴 하중을 넘은 기둥으로, 평면 참값이 그것을 보지 못한 것입니다.

이 검사가 빼는 것:

- 비틀림 좌굴, 소성, 뒤틀림. 뒤틀림을 빼면 열린 단면(I형)의 옆 좌굴 하중이 실제보다 낮게 나오므로 이 경고는 이를 수 있습니다.
- 가장 큰 변위의 천분의 일보다 작은 부재 처짐(양 끝을 이은 선에서 잰 것은 백분의 일), 그리고 골조에서 가장 큰 것도 아니고 부재의 축력이 자기 좌굴 하중 π² E I/L²의 0.3배를 넘지도 않으면 부재
  길이의 1000분의 1보다 작은 처짐. 이 한계와 부재 하나의 5 %는 보통 건물의 기둥 하나로 경고가 나는 것을 본 뒤에, 0.3은 검토 뒤에 정한 값입니다.
- 축력(인장)이 모멘트를 줄이는 경우. 선형 값이 안전한 쪽입니다.
- 움직이지 않는 지지의 반력과, 좌굴 문서의 정적 상태

두 번째 풀이는 선형 풀이보다 오래 걸립니다. 부재 576개에서 0.2초에 견주어 2.2초, 하중이 큰 부재 2,250개에서 0.6초에 견주어 약
10초입니다. 미지수가 10,000개를 넘고 좌굴 하중을 넘은 골조는 첫 시도 뒤에 바로 경고합니다. 요약의 `timing.wall_time.checks`가 그 시간입니다. 더 나누면
galerkin 부재가 20,000개를 넘는 골조는 문서의 분할 그대로 검사하고, 그 자체가 20,000개를 넘는 골조에는 알림만 냅니다.

### 압축을 받는 부재의 모멘트

축력 N에 처짐을 곱한 것이 기둥의 모멘트에 더해집니다. 좌굴 하중이 P이면 대략 1/(1 − N/P)배입니다. 가는 기둥은 거의 휘지 않아 처짐으로는 알릴 것이 없어도 모멘트가
3분의 1 작을 수 있습니다. 이 검사는 선형 답의 축력을 그대로 쓰고, 그 강성으로 절점을 움직인 뒤(골조의 옆 흔들림), 부재 양 끝을 이은 선에서 잰 거리에 N을 곱해
더합니다. 풀이가 하나 더 들고, 하중의 20배에서도 안정한 골조에서는 들지 않습니다.

- **얼마나 맞나:** 따로 푼 정확한 보-기둥과 견주었습니다. 훨씬 무른 외팔보 옆에 가는 기둥이 있는 무작위 문서 900개에서, 모멘트가 15 % 넘게 작은 121개를 하나도 놓치지
  않았고 5 % 안에서 맞은 443개는 하나도 알리지 않았습니다. 메시지의 숫자는 정확한 값에서 0.9 %p 안입니다. 처짐 규칙만으로는 37개 가운데 7개를 놓쳤습니다.
- **등록 기준 미충족:** 보와 기둥 하나짜리 문서 600개에서도 놓침이 없어야 했는데 261개 가운데 4개를 놓쳤습니다. 넷 모두 보의 한 부분의 선형 모멘트가 정확히 0이고, 맞는 값이
  옆 부분 모멘트의 1 %보다 작습니다.
- **설계 검토가 아닙니다.** 설계 기준은 부재의 초기 휨도 요구하는데, 이 모델에는 없습니다.

## 검증

`tests/simcase/test_mechanics_frame.py`에 구현 전에 등록한 기준이 있습니다:

| 기준 | 확인 | 한계 | 측정 |
|---|---|---|---|
| I1 | 예제마다 모든 배열을 시험에서 따로 만든 `galerkin.frame3d` 호출과 비교 | SHA-256 같음 | 같음(예제 4개) |
| I1b | 국소 선 하중을 엔진 자신의 국소 축 호출과 비교 | 1e-12 | 2.5e-13 |
| I2 | mm, kN, GPa로 쓴 포털을 SI와 비교 | 1e-12 | 0(비트 단위) |
| I3 | `physmat:structural_steel`을 그 숫자로 쓴 지역 레코드와 비교 | 비트 단위 | 같음 |
| E1 | 외팔보 끝 처짐 PL³/3EI + PL/κGA, 끝 회전, 뿌리 모멘트, 반력. 두 평면, 조각 1개와 4개 | 1e-10 | 충족 |
| E2 | 포털: 밑단 반력 H/2와 ±Hh/L, 모서리 모멘트 Hh/2, 굽힘·축력·전단 항을 넣은 단위 하중 적분과 비교한 수평 변위 | 1e-10 | 충족 |
| E3 | 자중 wL⁴/8EI + wL²/2κGA | 1e-10 | 충족 |
| E4 | 예제들과, 절점·국소·전역·중력 하중과 트러스 부재를 섞은 문서의 평형 잔차 | 1e-10 | ≤ 5.4e-14 |
| E5 | 32개로 나눈 기둥을 Engesser의 P_E/(1 + P_E/κGA)와 비교 | 1e-5 | 충족 |
| E6 | 32개로 나눈 양단 핀 보의 진동수를 `refsol.beams`와 비교 | 1e-5 | 충족 |
| D1, D4 | 요약의 최대 변위 5wL⁴/384EI + wL²/8κGA와 최대 응력 (wL²/8) c/I | 1e-10, 1e-12 | 충족 |

거부(`R`)와 부재 위 절점 정보(`R2`)는 코드와 경로까지 시험합니다.
`tests/simcase/test_mechanics_frame_loads.py`는 부재 안의 하중과 스프링을 확인합니다: 문서와 엔진 호출이 같음(모든 배열의
SHA-256), mm와 kN로 쓴 같은 골조(1e-12), 내부 절점에 하중이 있는 나눈 부재를 부재 하나와 비교(1e-10), 평형 잔차(1e-10),
스프링이 있는 고유진동, 거부 12개.
