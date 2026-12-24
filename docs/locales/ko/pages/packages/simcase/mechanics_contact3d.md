# 3D 몸체의 접촉, 마찰 없음 또는 Coulomb 마찰(`mechanics.contact3d`)

[English](../../../../../packages/simcase/mechanics_contact3d.md) | **한국어**

[문서 홈](../../index.md)

`mechanics.contact3d`는 `3d` 구성 요소 하나의 분리된 몸체 사이, 또는 몸체와 강체 평면·구 사이의 마찰 없는 미소 변형
접촉을 풉니다. 풀이는 [`galerkin.contact3d.solve_frictionless_contact_3d`](../galerkin/contact3d.md)입니다: 선형
사면체, 모르타르 면-대-면 결합, 능동 집합. `friction_coefficient`가 있으면 하중 경로를 따라
[`solve_frictional_contact_3d`](../galerkin/contact3d.md#coulomb-마찰)로 풉니다([Coulomb 마찰](#coulomb-마찰)). `sliding: "large"`이면
하중 경로의 행마다 현재 형상에서 두 면을 짝짓습니다. 마찰은 있어도 없어도 됩니다([대미끄러짐](#대미끄러짐)). 종류 이름은 `mechanics_nonlinear3d`이며
[`mechanics.plasticity3d`](mechanics_plasticity3d.md)와 형상, 지지, `prescribed_displacement`를 함께 씁니다. Studio의
[3D 모델](studio_3d.md#접촉-소성-대변형)은 이 종류의 모델을 만들어 실행하고, **File › Open**은 이 종류의 JSON 문서를 그 화면에서 엽니다.

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Rigid sphere pressed into a quarter block",
  "geometry": {"version": 1, "components": {"block": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [{"name": "block", "type": "layers", "z0": 0,
                  "layers": [{"name": "body", "thickness": 4, "material": "polymer"}]}]}}},
  "materials": {"polymer": {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3}},
  "physics": {"indent": {"type": "mechanics.contact3d",
    "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
    "contact": {"ball": {"slave": "z1", "rigid_sphere": {
      "center": ["0 mm", "0 mm", "54 mm"], "radius": "50 mm", "displacement": ["0 mm", "0 mm", "-0.02 mm"]}}}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

`examples/simcase/contact_sphere_on_block.json`입니다: 블록의 4분의 1(`left`, `bottom`에 대칭 roller)을 반지름 50 mm
강체 구로 0.02 mm 누르는 a = 1 mm의 Hertz 사례.

```python
from simcase import Document, run
result = run(Document.load("contact_sphere_on_block.json"))
result.displacement, result.stress                    # 문서 메시에서: (N, 3) m, (T, 3, 3) Pa
result.contact[0].contact_force, result.contact[0].contact_area   # galerkin의 짝별 결과: N, m^2
result.summary()["contact"]["ball"]                   # 힘, 면적, 가장 큰 압력, 능동 절점
```

## 키

| 키 | 뜻 |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio` | `mechanics.elasticity3d`와 같음 |
| `physics.<name>.supports`, `prescribed_displacement` | [`mechanics.plasticity3d`](mechanics_plasticity3d.md#지정-변위)와 같음(하중계수 없음: 한 번 풂) |
| `physics.<name>.traction`, `gauge_pressure`, `body_force_density` | `mechanics.elasticity3d`와 같음 |
| `physics.<name>.contact` | 필수, 짝 1–16개 `{name: pair}` |
| `contact.<pair>.slave` | 한 몸체의 경계: 그 절점이 접촉 압력을 가지는 면 |
| `contact.<pair>.master` | 다른 몸체의 경계(탄성–탄성) |
| `contact.<pair>.rigid_plane` | `{"point": [L, L, L], "normal": [n, n, n], "displacement"?: [L, L, L]}`: 법선은 강체 밖, 종속 면 쪽을 향함(길이 1로 맞춤) |
| `contact.<pair>.rigid_sphere` | `{"center": [L, L, L], "radius": L, "displacement"?: [L, L, L]}` |
| `physics.<name>.friction_coefficient`, `contact.<pair>.friction_coefficient` | 모든 짝, 그리고 한 짝(덮어씀)의 맨 숫자 ≥ 0; 어느 쪽이든 있으면 마찰 실행([Coulomb 마찰](#coulomb-마찰)) |
| `physics.<name>.load_factors` | 마찰이나 대미끄러짐일 때: 하중 경로, 유한한 하중계수 1–200개; 없으면 `[1]` |
| `physics.<name>.sliding` | `"small"`(기본: 기준 형상에서 두 면을 한 번 짝지음) 또는 `"large"`([대미끄러짐](#대미끄러짐)) |
| `physics.<name>.load_path` | 마찰이나 대미끄러짐일 때: 행의 표, `load_factor`와 `translation.<pair>`([대미끄러짐](#대미끄러짐)); `load_factors`와 함께 쓰지 않음 |
| `mesh.element_size` | 필수 |

짝마다 `master`, `rigid_plane`, `rigid_sphere` 중 정확히 하나를 줍니다(없으면 `E-KEY-MISSING`, 둘이면
`E-CONTRACT`). 강체 면의 `displacement`는 평행 이동입니다(없으면 그대로). 이름으로 거부: `element_order`(선형
사면체만), `load_steps`(마찰이면 `load_factors`를 줌), 마찰 없는 미소 미끄럼 실행의 `load_factors`나 `load_path`(한 번 풂),
`yield_stress`, 물리 항목에 둔 E·ν, `force`, `gravitational_acceleration`, `plane`, `absolute_pressure`(`E-ABSOLUTE-AS-LOAD`), 모든 열 키.

`simcase.contact3d_supports`, `simcase.check_contact3d`, `simcase.solve_contact3d`는 `mechanics.plasticity3d`의
도우미와 같게 동작합니다.

## 몸체와 면

- **몸체.** 메시의 절점으로 이어진 부분이 가장 작은 절점 순서대로 엔진의 몸체입니다(떨어진 상자 둘인 구성 요소는
  둘). 각 몸체는 자기 영역과 면을 가진 `Mesh3D`가 되고, 결과는 문서 메시의 절점과 사면체로 되돌립니다. 몸체마다 자기
  지지와 지정 변위로 강체 운동 여섯을 잡아야 합니다. 접촉으로만 잡힌 몸체는 `mechanics.elasticity3d`의 강체 운동 규칙이
  (그 몸체 이름으로) 거부합니다. 그런 몸체는 지정 변위로 미세요.
- **접촉 면.** 종속 면이나 주 면은 정확히 한 몸체의 면을 골라야 하고("… lies on 2 separate bodies"), 둘은 다른 몸체에
  있어야 하며("… self contact is not supported"), 접촉 면에는 견인력·게이지 압력이 없어야 합니다. 면은 엔진에 넘기기
  전에 사면체 바깥쪽으로 감깁니다.
- **강체 평면.** 삼각형 둘: 종속 절점 무게중심을 평면에 내린 점을 중심으로, 그 무게중심에서 가장 먼 종속 절점까지
  거리의 두 배를 반변으로 하는 정사각형이라 종속 면을 덮습니다.
- **강체 구.** 종속 면은 x, y, z에 수직인 평면 면 하나여야 하고(roller처럼 메시에서 판단), 중심은 그 면이 바라보는
  쪽에 있어야 합니다. 종속 면을 향한 덮개는 종속 면의 외접 직사각형을 `element_size` 하나만큼 넓힌 영역에서 간격
  `element_size / 4` 이하의 정사각 격자로 나눕니다: 네 모서리가 중심 축에서 R sin 60° 안에 있는 칸만, 칸마다 삼각형
  둘, 구 위로 들어 올림. 덮개 밖의 종속 절점에는 승수가 없습니다. 예제의 덮개는 삼각형 3,362개입니다.
- **처음 관입 없음.** 종속 절점이 강체 면 뒤로 구성 요소 크기의 10⁻⁹보다 깊이 들어가 있으면 `E-DOMAIN`으로 거부합니다:
  "the rigid surface starts … m inside the slave; place it on or outside the slave's surface and move it by its
  displacement". 접촉은 틈이 있거나 맞닿은 채로 시작할 수 있습니다.

## 실행

풀이 전에: 크기 상한(변위 미지수 50,000, `E-MESH-COUNT`: 엔진은 몸체마다 자유 강성을 인수분해하고 능동 승수마다
조밀 열을 가집니다; 엔진 문서는 자유 미지수 45,000에서 1.8 GB를 쟀습니다), 지지와 지정 변위, 강체 운동 규칙, 하중
규칙, 위의 접촉 면 규칙. 그 뒤 몸체마다 `ElasticBody3D`(영역별 E·ν, 정렬한 지정 변위, 그 면의 견인력, 체적력)와
짝마다 `ContactPair3D`로 `solve_frictionless_contact_3d`를 부릅니다. 문서 실행과 직접 호출은 바이트까지 같은 결과를
냅니다.

풀이의 거부: galerkin의 `ContactConvergenceError`(능동 집합이 50번 안에 자리 잡지 않거나 앞 집합으로 돌아옴) →
`physics.<name>.contact`에서 `E-DOMAIN`; 그 `ValueError`(주 면 투영이 종속 면에서 겹침 등) → 거기서 `E-CONTRACT`;
유한하지 않은 결과 → `E-DOMAIN`.

**메시가 놓친 접촉.** 하중이 두 면을 종속 절점 사이에서 서로 눌러 넣는데 짝의 접촉력이 0이면 실행을 거부합니다:
`physics.<name>.contact.<pair>`에서 겹침을 적은 `E-DOMAIN`. 그 밖에 힘 없이 겹치거나 접촉을 일부만 찾거나 두 면이 마주 보지 않으면 같은 자리에 경고 **`W-CONTACT-MISSED`**를, 접촉 영역에 요소가 모자라면 **`W-CONTACT-COARSE`**나 **`W-CONTACT-PRESSURE`**를 냅니다([아래](#접촉-영역의-요소-수)). 두 접촉 경계의
요소 크기를 함께 줄이십시오([한계](../galerkin/contact3d.md#한계)). `physics.<name>.accept`에 코드와 이유를 적지 않으면
`simcase run --strict`는 셋 다 종료 코드 3으로 끝냅니다.

### 접촉 영역의 요소 수

요약의 짝마다 있는 `elements_to_edge`는 접촉 영역의 가운데에서 가장자리까지 든 요소 수입니다(접촉이 없거나, 종속면 전체나 주면을 마주 보는 절점이
모두 닿으면 `null`). 두꺼운 블록을 강체 구로 누르면 푸아송 비 0.35까지 다음과 같습니다.

| 가장자리까지의 요소 | 힘 | 최대 압력(헤르츠 대비) | 알림 |
|---:|---:|---:|---|
| 1 | 10~50 % 큼 | 0.9~3.1배 | `W-CONTACT-COARSE` |
| 2 | 6~11 % 큼 | 1.4~2.3배 | `W-CONTACT-COARSE` |
| 3 | 2~5 % 큼 | 1.3~1.6배 | `W-CONTACT-PRESSURE` |
| 4 | 2 % 큼 | 1.2~1.4배 | `W-CONTACT-PRESSURE` |
| 6 | 1 % | 1.1~1.2배 | 없음 |

푸아송 비가 0.45와 0.49이면 선형 사면체 자체도 너무 뻣뻣합니다. 요소가 3.5개일 때 힘은 여전히 4~12 %(검토에서는 16 %까지) 컸고, 최대 압력은 헤르츠의
1.7~2.4배였습니다.

- **`W-CONTACT-COARSE`**: 가장자리까지 요소가 3개보다 적거나, 접촉 영역의 폭이 종속 절점 세 개보다 좁음. 힘도 틀릴 수 있습니다.
- **`W-CONTACT-PRESSURE`**: 접촉 자체의 힘은 5 %쯤 안에서 맞지만(0.45와 0.49는 위를 보십시오) 최대 압력은 맞지 않음. 가장자리까지 요소가 3~6개이거나, 최대 압력이 그 절점 둘레의 평균보다
  12 % 넘게 높은 경우입니다. 뒤의 것은 이웃한 절점의 압력이 번갈아 높고 낮은 것으로, 푸아송 비가 0.5에 가까울 때 생깁니다. 힘,
  다가간 거리, 접촉 넓이만 쓴다면 이 코드를 `accept`하십시오.
- **표면 아래**: 접촉 폭의 절반 깊이까지 두 물체의 요소도 셉니다. 표면이 아무리 고와도 그 깊이까지 2층이 안 되면 `W-CONTACT-PRESSURE`,
  1층이 안 되면 `W-CONTACT-COARSE`입니다. `elements_to_edge`는 표면만 셉니다.
- **두 탄성체**: 두 표면 가운데 성긴 쪽을 셉니다. 메시가 서로 다르면 요소가 3~6개일 때 최대 압력이 헤르츠의 2.8배까지 나왔고, 성긴 주면에 고운
  종속면을 댄 경우에는 힘이 10 % 틀리기도 했습니다. 두 표면에 같은 요소 크기를 주십시오. 강체 주면은 세지 않습니다. 주면의 단단함은 셈에
  들어가지 않습니다. 아주 단단하고 평평한 주면은 메시가 성겨도 답이 거의 달라지지 않지만 똑같이 셉니다. 힘 1 %, 압력 5 % 안에서 맞는 검토의 49건 가운데
  경고한 것이 주면을 세기 전의 15건에서 20건으로 늘었습니다.
- **세지 않는 것**: 물체의 다른 곳에서 일어나는 굽힘. 그 때문에 힘이 더 틀릴 수 있습니다. 좁은 블록이 넓은 종속면을 누르면 접촉 옆에 열린
  절점이 없어 `elements_to_edge`가 `null`이고, 블록 모서리의 매우 높은 압력은 알리지 않습니다. 그 압력은 메시를 잘게 할수록 커집니다.

**예제는 가장자리까지 2.8개입니다.** 힘은 잔 메시보다 10 %쯤 크고, 최대 압력은 헤르츠의 1.8배입니다. 이 예제에서 최대 압력을
읽지 마십시오. 문서를 쓰는 법을 보이는 예이며, `accept`에도 그렇게 적었습니다.

## Coulomb 마찰

```json
"physics": {"indent": {"type": "mechanics.contact3d",
  "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
  "contact": {"ball": {"slave": "z1", "rigid_sphere": {"center": ["0 mm", "0 mm", "54 mm"], "radius": "50 mm",
                                                       "displacement": ["0 mm", "0 mm", "-0.02 mm"]}}},
  "friction_coefficient": 0.5,
  "load_factors": {"values": [0.25, 0.5, 0.75, 1, 0.5]}}}
```

물리 항목이나 어느 짝에든 `friction_coefficient`가 있으면 마찰 실행입니다. 계수가 없는 짝은 물리 항목의 값을, 그것도
없으면 0을 씁니다. 하나도 없으면 위의 마찰 없는 실행이 그대로입니다.

`load_factors`는 하중 경로입니다: 하중계수 s에서 모든 견인력, 게이지 압력, 체적력, 지정 변위, 강체 면 변위가 문서
값의 s배이므로, 위 경로는 구를 네 걸음에 누르고 반쯤 다시 들어 올립니다. 하중계수마다 `ContactLoadStep3D` 하나이고,
미끄럼은 앞 하중계수의 수렴 상태부터 재므로 결과는 경로에 따라 다릅니다. 하중계수는 줄어들 수 있고(제하) 1에서 끝날
필요가 없습니다. 따로 나뉜 단계(누른 뒤 전단)는 하중계수 하나 × 하중이 아니므로 쓸 수 없습니다.

실행은 위의 풀이 전 검사를 하고, 하중계수마다 걸음을 만들어 `solve_frictional_contact_3d(steps,
friction_coefficient=[짝마다 값 하나])`를 부릅니다. 문서 실행과 직접 호출은 바이트까지 같은 결과를 냅니다. galerkin의
`ContactConvergenceError`(한 걸음의 Newton 반복이 50번 안에 자리 잡지 않음)는 `physics.<name>.contact`에서 `E-DOMAIN`이고
그 걸음의 하중계수를 적습니다. 그 밖의 `ValueError`는 거기서 `E-CONTRACT`입니다.

결과는 `mechanics.contact3d-friction-result-v1`, 배치 `contact3d-friction-p1-node-tet-regions-v1`입니다: 마찰 없는
배치의 배열을 마지막 하중계수에서 주되 `displacement`와 `reaction_force`는 하중계수마다 주고, 다음을 더합니다.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | 문서의 하중계수 |
| `displacement`, `reaction_force` | (K, N, 3) | m, N | 하중계수마다(시간 축 `load_factor`); 마지막 행이 경로의 끝 |
| `contact_state` | (M,) | | 마지막 하중계수에서: 0 열림, 1 고착, 2 미끄럼(`contact_active`는 열림이 아니면 1) |
| `contact_normal` | (M, 3) | 1 | galerkin의 절점 단위 법선, 종속 면 밖으로 |
| `tangential_traction` | (M, 3) | Pa | 절점 접선 승수: 종속 면의 마찰 견인력은 Σ λ_T,j φ_j |
| `slip` | (M, 3) | m | 주 면에 대한 종속 면의 접선 운동, 경로 전체의 합 |

요약에는 `load_factors`; 짝마다 `friction_coefficient`, `stick_area`, `maximum_tangential_traction`, `stick_nodes`,
`slip_nodes`; `steps`(하중계수마다 Newton 반복 수, 상보성 잔차, 짝마다 접촉력과 고착·미끄럼 수)가 더해집니다. 위
예제 경로: 승수 절점 145개, Newton 반복 3, 10, 49, 12, 22번; 셋째 걸음의 49는 엔진 한도 50에 가깝습니다.

## 대미끄러짐

```json
"physics": {"slide": {"type": "mechanics.contact3d",
  "sliding": "large",
  "friction_coefficient": 0.3,
  "prescribed_displacement": {"z1": {"x": "6 mm", "y": "0 mm", "z": "0 mm"}},
  "contact": {"base": {"slave": "z0", "rigid_plane": {"point": ["0 mm", "0 mm", "0 mm"], "normal": [0, 0, 1]}}},
  "load_path": {
    "load_factor": {"values": [0, 0.25, 0.5, 0.75, 1]},
    "translation": {"base": [["0 mm", "0 mm", "0.003 mm"], ["0 mm", "0 mm", "0.003 mm"], ["0 mm", "0 mm", "0.003 mm"],
                             ["0 mm", "0 mm", "0.003 mm"], ["0 mm", "0 mm", "0.003 mm"]]}}}}
```

`examples/simcase/sliding_block_on_plane.json`입니다: 6 × 5 × 3 mm 블록의 윗면을 x 방향으로 한 길이만큼 옮기는 동안,
그 아래의 강체 평면이 행마다 3 µm 올라 블록을 누릅니다. `sliding: "large"`는 문서를
[`solve_large_sliding_contact_3d`](../galerkin/contact3d.md#대미끄러짐)로, 마찰 계수가 있으면
`solve_large_sliding_frictional_contact_3d`로 보냅니다: 짝짓기, 법선, 틈, 모르타르 적분을 현재 형상에서 계산하고
행마다 준평활 Newton으로 풉니다. 변형률은 작다고 봅니다. 블록의 모서리가 날카로워 최대 접촉 압력에는 끝이 없습니다. 1, 0.67, 0.5 mm
요소에서 3.0, 4.0, 5.4 MPa입니다. 힘이나 가운데 밑의 압력을 읽으십시오.

| `sliding` | 마찰 | 풀이 |
|---|---|---|
| `"small"`(기본) | 없음 | `solve_frictionless_contact_3d`, 한 번 풂(그대로) |
| `"small"` | `friction_coefficient` | 행을 따라 `solve_frictional_contact_3d`(그대로) |
| `"large"` | 없음 | 행을 따라 `solve_large_sliding_contact_3d` |
| `"large"` | `friction_coefficient` | 행을 따라 `solve_large_sliding_frictional_contact_3d` |

**행.** `load_path`는 [`mechanics.contact2d`](mechanics_contact2d.md)처럼 표입니다: `load_factor`는 한 행의 모든
견인력, 게이지 압력, 체적력, 지정 변위와 강체 면 자신의 `displacement`에 곱해지고, `translation.<pair>`는 행마다 강체
면의 절대 평행 이동(x, y, z)을 줍니다(곱하지 않음). `load_factor`가 없는 표는 모든 행의 계수가 1이고, `load_factors`는
`load_factor`만 있는 표의 줄임이며, 둘 다 없으면 계수 1인 행 하나입니다. 모든 열은 행마다 값 하나입니다(1–200행).
평행 이동 표는 마찰 있는 미소 미끄럼 실행도 받으며, 그 결과 형식은 그대로입니다. 이름으로 거부: 주면이 몸체인 짝이나
없는 짝의 평행 이동(몸체는 `prescribed_displacement`로 옮김), 같은 면 자신의 `displacement`와 함께 준 평행 이동,
`load_factor`와 `translation` 밖의 열, 마찰 없는 미소 미끄럼 실행의 하중 경로.

**경로를 덮는 강체 면.** `sliding: "large"`에서 강체 평면과 구 덮개의 격자는 경로 전체에서 종속 면이 닿을 수 있는
범위를 덮습니다: 종속 절점, 행마다 그 절점을 행의 계수 × 종속 몸체 지정 변위의 각 극값만큼 옮기고 그 행에서 면의 움직임(표의
평행 이동, 없으면 행의 계수 × 면 자신의 `displacement`)만큼 되돌린 점, 이 모든 점을 ±x, ±y, ±z로 요소 크기 두 개만큼 늘린 점. 평면은 그 점들 위에 [몸체와 면](#몸체와-면)의
정사각형이고, 덮개는 그 점들의 직사각형 위 격자입니다. 미소 미끄럼은 종속 면만 덮는 지금의 면을 씁니다. 법선이 종속
면에서 멀어지는 쪽을 향하는(어느 면도 마주하지 않는) 강체 평면은 `contact.<pair>.rigid_plane.normal`에서
`E-CONTRACT`로 거부합니다. 문서 실행과 같은 면으로 엔진을 직접 부른 결과는 바이트까지 같습니다.

**진단.** 엔진은 경로를 푼 뒤 짝마다 검사합니다([그 한계](../galerkin/contact3d.md#대미끄러짐의-한계)): 주면이 종속
몸체 안에 있는데 어느 행에서도 힘이 없는 짝은 거부하고(`physics.<name>.contact.<pair>`에서 `E-DOMAIN`), 그 밖에 접촉한
종속 절점이 없는 곳에서 주면이 종속 몸체 안에 있으면 **`W-CONTACT-MISSED`**, 종속 절점 하나 폭의 영역이 힘의 절반
넘게 받으면 **`W-CONTACT-COARSE`**를 짝에 행과 함께 냅니다. 몸체가 전체로 0.005 rad 넘게 돌거나 요소가(부피 기준 95번째
백분위) 0.03 rad 넘게 돌면 `physics.<name>.contact`에 **`W-CONTACT-ROTATION`**을 냅니다: 풀이는 변형률에 선형이므로
그 응력과 접촉력은 믿을 수 없습니다(엔진 문서에서 0.1 rad 굴린 바퀴의 수직력은 31 % 크고, 두께만큼 휜 양단 고정
띠는 약 40 % 작음). `simcase run --strict`는 `physics.<name>.accept`가 사유와 함께 코드를 받아들이지 않으면 각각에
대해 3으로 끝납니다.

**행별 지정 변위.** `load_path.prescribed_displacement.<key>`는 행마다 그 키가 잡는 각 성분의 절대 변위를 줍니다(잡는
성분마다 길이 하나, x, y, z 순서). 강체 면의 `translation`과 같은 방식입니다. 키는 `prescribed_displacement`에 있어야
하고 거기서 잡는 성분을 정하며, 그 값은 열이 대신하므로 0이어야 합니다(0이 아니면 "the column … replaces this value:
write 0"으로 거부). `sliding: "large"`가 필요합니다: 미소 미끄럼은 행이 몸체를 얼마나 옮기든 기준 형상에서 한 번
짝짓습니다. 한 절점의 한 성분을 열과 다른 키나 지지가 함께 잡고 어느 행에서 값이 다르면 그 행과 두 키 이름으로
거부합니다. 강체 면이 덮는 범위는 열의 값을 그대로 씁니다. 행의 하중계수가 곱해지는 것:

| 행의 `load_factor`가 곱해짐 | 곱해지지 않음(행마다 절대값) |
|---|---|
| 견인력, 게이지 압력, 체적력, 문서의 `prescribed_displacement`, 강체 면 자신의 `displacement` | `load_path.translation.<pair>`, `load_path.prescribed_displacement.<key>` |

**두 탄성 몸체.** 주면이 몸체인 짝도 대미끄러짐을 합니다: 두 면을 현재 형상에서 짝짓습니다. 움직이는 몸체의 잡힌 면에
열을 주어 누른 뒤 옮깁니다. 두 몸체는 닿은 채 시작할 수 없습니다: 면을 함께 쓰는 두 상자(안쪽 면)와 0.01 mm 떨어진
상자(얇은 틈)를 메시가 거부합니다. 요소 크기의 10분의 1 이상의 틈을 두고(0.6–2.5 mm에서 0.2 mm로 됨) 첫 행들이
닫게 하십시오. 한 몸체가 다른 몸체의 가장자리 너머로 미끄러지면 그 면이 모서리 위에서 휘고, 휜 법선을 따른 접촉
압력이 마찰 없이도 접선력을 줍니다: 10 mm 블록 둘을 가장자리 너머 6 mm 옮기면 수직력의 0.5 %, 가장자리를 넘지 않으면
약 1.5 × 10⁻⁴이며 요소 크기와 함께 줄어듭니다; 두 몸체의 힘과 모멘트는 반올림 수준에서 맞습니다. 무른 몸체를 종속으로
두십시오: 단단한 쪽을 종속으로 둔 200 : 1 쌍(μ 0.3, 더 넓은 아래 블록 위 T1의 네 행)은 17, 11, 8, 6번 반복하고 `W-CONTACT-COARSE`를 냈고,
반대로 두면 9, 8, 4, 3번이었습니다(엔진 상수를 쌍마다 잡기 전에는 21, 22, 8, 9와 13, 9, 5, 5, 아래). 비용 한계는 몸체 쌍 양쪽의 면을 셉니다(아래).

**자리 잡지 않는 행.** galerkin의 `ContactConvergenceError`(한 행의 Newton 반복이 50번 안에 자리 잡지 않고, 고정한 자름
위상으로 다시 푼 것도 실패)가 첫 행이면 `physics.<name>.contact`에서 `E-DOMAIN`입니다: 자리 잡은 행이 없습니다. 뒤의
행 k이면 엔진이 이미 푼 행을 그 검사와 함께 돌려주고, 실행은 `physics.<name>.contact`에서 **`E-PATH-STOPPED`**로
끝납니다: "the path stopped at row k (load factor s) …; the converged rows 0 to k − 1 are kept with this error". 오류는
그 행들을 `partial`로 지닙니다: 실패 없이 푼 경로의 같은 행과 비트까지 같고(k행으로 자른 문서와는 다름, 그 강체 면은
짧은 경로로 크기를 정하므로), 요약에 `complete: false`와 `stopped: {"row", "rows"}`가 있으며 가장자리 검사도 그
행들에 돕니다. `simcase run`은 부분 파일을 쓰고 Studio는 그 행들로 실행을 멈춤으로 끝냅니다. 행을 늘리거나(행마다
걸음을 짧게) 메시를 다듬으십시오. 강성이 아주 다른 두 몸체는 2026-12-24 전에는 잘 자리 잡지 않았습니다: 위 블록보다 1e4배 단단한 아래 블록에서는 첫 행이 전혀 자리 잡지 않았습니다(아래 T3b). 이제 엔진은 상보 상수를 쌍마다, 그 쌍의 무른 몸체에서 잡고, 1e6배 차이 나는 블록도 자리 잡습니다; 접촉면에 무른 층이 붙은 단단한 몸체는 여전히 자리 잡지 않을 수 있습니다(상수는 몸체마다 가장 큰 영률을 따름): 그 층을 따로 몸체로 두십시오.

**결과.** `mechanics.contact3d-path-result-v1`, 배치 `contact3d-path-p1-node-tet-regions-v1`; 마찰이 있으면
`mechanics.contact3d-path-friction-result-v1`, 배치 `contact3d-path-friction-p1-node-tet-regions-v1`. 모든 행이 모든
장을 줍니다(시간 축 `load_factor`; K행, N절점, T사면체, P짝, 짝 순서대로 모든 짝의 종속 절점 M개):

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `load_factor` | (K,) | 1 | 행의 계수 |
| `translation` | (K, P, 3) | m | 행마다 짝의 평행 이동(표가 옮기지 않는 짝은 0) |
| `displacement`, `applied_force`, `reaction_force`, `contact_force` | (K, N, 3) | m, N | |
| `strain`, `stress` | (K, T, 3, 3) | 1, Pa | |
| `von_mises_stress` | (K, T) | Pa | |
| `contact_node_ids`, `contact_pair_index` | (M,) | | 모든 짝의 모든 종속 절점과 그 짝 |
| `contact_paired` | (K, M) | | 그 행이 절점을 주면과 짝지으면 1(가중치가 엔진의 하한보다 큼) |
| `contact_active` | (K, M) | | 접촉 중이면 1 |
| `contact_pressure`, `gap` | (K, M) | Pa, m | 짝짓지 않은 곳은 0 |
| `contact_state` | (K, M) | | 마찰이 있으면: 0 열림, 1 고착, 2 미끄럼 |
| `contact_normal`, `tangential_traction`, `slip_increment`, `slip` | (K, M, 3) | 1, Pa, m, m | 마찰이 있으면: 현재 절점 법선, 접선 승수, 그 행의 객관적 미끄럼, 경로 전체의 미끄럼 합 |

요약에는 `sliding`, `load_factors`, 마지막 행에서 짝마다 힘·면적·최대 압력·절점 수(마찰이면 고착·미끄럼 수, 고착 면적,
최대 접선 견인력), 그리고 `steps`가 더해집니다: 행마다 계수, Newton 반복 수, 상보성 잔차, `stopped_at_floor`와
`fixed_topology`(잔차의 반올림 하한에서 멈췄는지, 고정한 자름 위상으로 다시 풀었는지), 짝마다 강체 평행 이동, 힘,
면적, 절점 수.

예제: 절점 296개, 사면체 1,026개, 종속 절점 74개; Newton 반복 9, 4, 2, 1, 1번; 누른 뒤 옮긴 행마다 (−9.9153, 0,
33.0512) N, |Q/N| = 0.3, 절점 65개 미끄럼, 뒤쪽 9개 열림; 스레드 하나로 약 5초, 경고 없음.

### 강체 면 옆의 종속 면

풀이 뒤 주면이 강체인 짝마다, 행마다(마찰 없는 미소 미끄럼은 한 번의 풀이) 종속 절점의
현재 위치에서 그 행의 면 움직임을 뺀 점이 면 조각의 발자국 밖이면서 면이 이어졌다면 그 위나 뒤에 있으면 그 절점은
면 *옆*에 있습니다: 평면 전체나 구 전체까지의 부호 있는 거리가 구성 요소 크기의 10⁻⁹ 이하이거나, 그 행이 그 절점을
접촉으로 둡니다(풀이는 접촉 절점을 면에서 약 10⁻¹⁰ m 떨어뜨려 두므로 거리만으로는 반올림이 정함). 평면의 발자국은 변의
10⁻⁹만큼 키운 정사각형이고, 구의 발자국은 덮개의 남긴 삼각형을 구의 축에 수직인 평면에 투영한 것으로 무게중심 좌표가
−10⁻⁹까지 안이어서, 두 칸이 함께 쓰는 변에서 빠지는 점이 없습니다. 그런 절점이 하나라도 있으면
`physics.<name>.contact.<pair>`에 **`W-CONTACT-SURFACE-EDGE`**를 내며 행과 행마다 면 옆의 종속 절점 수를 밝힙니다.
대미끄러짐이면 그곳의 힘이 빠지고(면의 가장자리는 실제 가장자리가 아님) 그 행들에서 짝 전체의 힘을 믿을 수 없습니다.
미소 미끄럼이면 기준 형상에서 짝지으므로 결과는 가장자리 없는 면의 것입니다; 검사가 조용해도 긴 움직임이 옳다는 뜻은
아니며 결과는 기준 짝짓기의 것으로 남습니다. 정사각형은 볼록하므로 일부가 밖인 종속 면에는 언제나 밖에 있는 절점이
있지만, 덮개의 칸들은 볼록하지 않아 면 하나가 모든 절점을 안에 둔 채 칸의 홈에 걸칠 수 있습니다. 주면 몸체는 검사하지
않습니다(그 가장자리는 실제). `simcase run --strict`는 `accept`가 사유와 함께 받아들이지 않으면 3으로 끝납니다.

## 결과

`mechanics.contact3d-result-v1`, 배치 `contact3d-p1-node-tet-regions-v1`.

| 배열 | 모양 | 단위 | |
|---|---|---|---|
| `displacement`, `applied_force`, `reaction_force`, `contact_force` | (N, 3) | m, N | 문서 메시의 절점 |
| `strain`, `stress` | (T, 3, 3) | 1, Pa | 사면체별 |
| `von_mises_stress` | (T,) | Pa | |
| `contact_node_ids`, `contact_pair_index`, `contact_active` | (M,) | | 짝마다 이어 붙인 종속 승수 절점: 절점, 짝(문서 순서), 마지막 능동 집합이면 1 |
| `contact_pressure` | (M,) | Pa | p_h = Σ λ_j φ_j의 절점 승수 λ_j, 압축이 양; 비능동이면 정확히 0 |
| `gap` | (M,) | m | 변형 뒤 가중 간격을 ∫ φ_j로 나눈 값 |

요약에는 `bodies`(몸체마다 영역), `force_imbalance`(가한 힘, 반력, 접촉력의 합), 짝마다 종속·주 면, 종속·주
몸체, 강체 삼각형 수, `contact_force`, `contact_area`(galerkin의 값: p_h > 0인 짝지은 면적),
`maximum_contact_pressure`, `multiplier_nodes`, `active_nodes`, 그리고 `active_set_iterations`,
`complementarity_residual`(N m)이 더해집니다. `rounding`의 `checked`는 false이고 인쇄되는 보고에도 적습니다. 접촉 풀이는
[가늘고 긴 물체의 반올림](../galerkin/contact3d.md#한계)을 추정하지 않습니다.

예제: 절점 1,305개, 사면체 6,144개, 능동 집합 반복 3번 뒤 능동 절점 7개, 1.8 s(스레드 하나); 4분의 1의 접촉력
9.478 N, 몸체 평형 4 × 10⁻¹⁴ N.

## 검증

기준은 구현 전에 등록했습니다(2026-12-19). 마찰의 기준도 같은 날 그 구현 전에 등록했습니다. 시험:
`tests/simcase/test_mechanics_contact3d.py`(48개, 스레드 하나로 약 19 s).

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| I1 | 예제를 시험이 직접 만든 몸체, 태그, 구 덮개(위 규칙을 시험에 따로 적음)로 부른 `solve_frictionless_contact_3d`와 비교; `mesh3d_from_arrays` 읽어 들인 메시에서도 | 모든 배열의 SHA-256 같음 | 같음 |
| I2 | 같은 몸체를 mm와 m로 | 상대 ≤ 1e-10 | 충족 |
| C-A1 | roller 위 4 mm 블록을 강체 평면으로 4 µm 누름: 모든 곳에서 σ_zz = −Eδ/L, 종속 절점 모두 능동, 압력 Eδ/L, 면적 L² | ≤ 1e-9 | 충족 |
| C-A2 | 0.5 mm 틈을 둔 상자 둘(200, 100 GPa), 위 상자를 0.6 mm 밂: 둘 다 σ_zz = −(d − g₀)/(H₁/E₁ + H₂/E₂), 압력과 힘 | ≤ 1e-9 | 충족 |
| C-A2b | 사후: 아래 몸체를 강철 상자 둘을 쌓아 만든 C-A2(영역 셋, 몸체 둘). 등록한 결함 주입(몸체마다 같은 번호 영역의 재료)이 몸체와 영역 순서가 같은 C-A2를 통과해서 더함 | ≤ 1e-9 | 충족; 그 결함을 잡음 |
| C-A3 | 위 상자를 0.3 mm 밂(틈이 남음): 승수 모두 0, 위 상자는 −0.3 mm 평행 이동, 아래 상자는 정지 | 정확한 0; ≤ 1e-12 | 충족 |
| L3 | C-A1을 같은 변위를 윗면에 지정한 `mechanics.plasticity3d`(σ_y 매우 큼)와 비교 | ≤ 1e-9 | 충족 |
| H1 | Hertz: 면적에서 낸 접촉 반지름 sqrt(4A/π)가 측정 힘 P에 대한 Hertz 반지름 (3PR/(4E*))^(1/3)에서 2h 안 | h = a/2(시험), a/3, a/4(연구)에서 ≤ 2h | 0.084 h, 0.048 h, 0.090 h |
| H2 | r < a인 종속 절점에서 승수와 Hertz 분포 p₀ sqrt(1 − r²/a²)의 상대 L2 차(연구) | a/2에서 a/4로 줄어듦 | 0.80, 0.60, 0.49 |
| — | 이름·값·메시 거부(풀이 전), 엔진 오류 사상 | 코드와 경로 | 충족 |
| F-I1 | 마찰 0.5, 경로 [0.25, 0.5, 0.75, 1, 0.5]의 예제를 시험이 직접 만든 걸음으로 부른 `solve_frictional_contact_3d`와 비교; 읽어 들인 메시에서도 | 모든 걸음의 모든 배열 SHA-256 같음 | 같음 |
| F-I2 | 같은 것을 mm와 m로: 변위, 압력, 접선 견인력, 미끄럼 | 상대 ≤ 1e-10 | 0(동일) |
| F-A1 | 6 × 5 × 3 mm 블록(E 1 GPa, ν 0.3, μ 0.3)을 강체 평면 위에 두고 윗면을 s(D_t, 0, −D_n)만큼(D_n = 3 µm, 정확한 옆면 견인력) s = 0.5, 1에서 움직임: 문턱 D_t* = μ(λ + 2G)D_n/G 아래(D_t = 0.99 D_t*)에서 모든 절점 고착; 균일 상태의 변위, 응력, 압력, 접선 견인력, 0인 미끄럼 | ≤ 1e-9 | 1.4e-13 |
| F-A2 | 같은 것을 1.01 D_t*, x에서 30°로: 모든 절점 미끄럼, \|λ_T\| = μλ_N, 전단 방향으로 미끄럼 s(\|D_t\| − D_t*) | ≤ 1e-9 | 1.5e-13 |
| F-L1 | 마찰 0(하중계수 하나)을 마찰 없는 문서와 비교: 변위와 압력, 같은 능동 집합 | ≤ 1e-10 | 4.4e-15 |
| F-P1 | 물리 항목 0.1, 짝 0.3의 F-A2를 물리 항목 0.3과 비교 | 모든 배열 비트 동일 | 동일 |
| — | 마찰 없는 문서: 실행 26개의 모든 배열과 요약을 키 이전 코드와 비교 | SHA-256 같음 | 26/26, Haswell·SkylakeX OpenBLAS 커널에서도 |
| — | 마찰 거부(마찰 없는 `load_factors`, `load_steps`, 음수 계수, 0개·200개 초과·유한하지 않은 하중계수)와 마찰 엔진 오류 사상; `simcase fix`가 `"0.3"`을 `0.3`으로(실행 비트 동일); `simcase explain`이 두 계수(단위 1)와 `load_factors`를 나열 | 코드와 경로 | 충족 |

대미끄러짐: 기준은 그 구현 전에 등록했습니다(2026-12-24, 수정 둘: 강체 면이 덮는 범위, 결과 형식, 비용 한계).
시험: `tests/simcase/test_mechanics_contact3d_large_sliding.py`(18개, 스레드 하나로 약 94 s, 느린 목록의 둘을 빼면
39 s)와 `tests/simcase/test_studio_friction_model3d.py`의 K7.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| K1 | 지금의 미소 미끄럼 문서(예제, 평면, 닫힌·열린 두 몸체, 마찰 예제, 고착·미끄럼·짝 계수 블록, 마찰 0, 놓친 하중계수)를 키 이전 코드와 비교 | 모든 배열과 요약의 SHA-256, 진단이 같음 | 10/10 같음 |
| K2 | 평면을 세 폭만큼 옮기는 동안 하중계수 0.25–1로 누르는 블록, 마찰 없음과 μ 0.3을, 시험이 직접 만든 몸체와 시험에 적은 늘린 평면으로 부른 엔진과 비교 | 모든 행의 모든 배열 SHA-256 같음 | 둘 다 같음 |
| K3 | 계수 1인 네 행에서 평면의 움직임이 전단 블록(6 × 5 × 3 mm, μ 0.3, 윗면 1.2 D_t*)을 균일 상태의 옆면 견인력과 함께 완전 미끄럼으로 밀 때: 변위, 응력, 압력, 접선 견인력, 미끄럼 증분, 미끄럼을 닫힌 꼴과 비교; \|Q/N − μ\| | ≤ 1e-9 | 2.2e-12(압력), 1.7e-16 |
| K4 | `load_path` 세 행은 세 걸음, 둘인 `load_factors`는 두 걸음; 길이가 다른 평행 이동 표는 이름으로 거부 | 개수; 코드와 경로 | 충족 |
| K5 | 양 끝을 고정한 1 × 0.1 × 0.05 m 띠를 구(R 0.3 m)로 두께만큼 누름: `W-CONTACT-ROTATION`; 어느 행도 찾지 못하는 구는 그 짝에서 거부(`E-DOMAIN`); 한 행이 누르고 다음 행이 얕게 떼는 구: 그 짝에 1행을 밝힌 `W-CONTACT-MISSED`; `--strict`는 각각 3, `accept`면 0 | 코드, 경로, 종료 값 | 충족(띠의 요소 회전 95번째 백분위가 경고; 엔진에서 먼저 확인) |
| K6 | 이름으로 거부: 주면이 몸체이거나 없는 짝의 평행 이동, 모르는 열, 마찰 없는 미소 미끄럼의 하중 경로, 면 자신의 변위와 함께 준 평행 이동, 종속 면을 등진 평면 | 코드와 경로 | 충족 |
| K7 | Studio: 예제와 마찰을 뺀 같은 문서를 경로로 실행; 값에 행마다 힘과 평행 이동; 1행과 5행이 결과대로 그려짐; 화면의 단계 표에 힘과 평행 이동 열 | 같음 | 충족 |
| K8 | 기본 pytest에 더하는 시간 60 s 이하 | ≤ 60 s | 약 51 s(띠, 끄는 구, 마찰 있는 K7은 `tools/shards/added/simcase-contact3d-large-sliding.json`에) |
| K9 | 3 µm 누르는 평면 위로 세 폭 옮긴 블록: 모든 행에서 같은 수직력; 잡힌 블록 위로 5 mm 끄는 구(R 10 mm)를 시험이 경로 전체에 적은 덮개로 부른 엔진과 비교하고, 종류가 만든 덮개 가장자리에서 격자 간격 하나 안에 능동 절점이 없음 | ≤ 1e-9; SHA-256 같음 | 3.4e-14; 같음, 없음 |
| K9b | 사후(코드 검토): 잡힌 블록 아래로 18 mm 옮기는 평면을 표의 평행 이동과 면 자신의 `displacement`(하중계수 0.2–1)로 각각 적음 | 모든 행에서 같은 힘, ≤ 1e-9; 모든 절점 짝 | 충족; 고치기 전에는 실패(면 자신의 변위가 범위에 빠져 넷째 행에서 진단 없이 접촉을 잃음) |
| K10 | 주입한 결함: 평행 이동에 하중계수를 곱함; 행을 하나 밀어 씀; 평면을 늘리지 않음; 두 짝 경고의 이름을 바꿈 | 각각 시험 하나 이상 실패 | 3, 6, 3, 1개 실패 |
| — | 비용 한계: 작업 한계를 한 행 넘으면 풀이 전에 거부; 크기 한계의 문구 | 코드와 경로 | 충족 |

경고 `W-CONTACT-SURFACE-EDGE`: 기준은 그 구현 전에 등록했습니다(2026-12-24). 시험은
`tests/simcase/test_mechanics_contact3d_surface_edge.py`(8개, 약 9 s). 처음 돌린 뒤 바꾼 것 둘, 둘 다 사후: 그 행이
접촉으로 둔 절점은 이어진 면 위에 있다고 칩니다(등록한 거리 검사, 크기의 −10⁻⁹ 미만은 접촉 절점을 반올림 부호로
골라 E1a 마지막 행에서 74개가 모두 닿는데 32개만 셈); 등록한 구 사례(도달 범위 결함을 되살려 구를 끎)는 울릴 수
없으므로(덮개가 구와 함께 움직이고 접촉은 그 칸 위에 머묾) 구의 분기는 기하로 검사합니다. 구에서 이 경고가 울린 실제 문서는 아직 없고, 구 분기는 기하로만
검사했습니다.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| E1a | 자기 변위(−18 mm, 0, 3 µm)로 하중계수 0.2–1을 따라 옮기는 평면 위 블록(μ 0.3), 미소 미끄럼 | 시험이 센 행과 수에서 경고 | 1–4행, 74개 중 31, 65, 65, 65(마지막 행의 나머지 9개는 뜸); 힘은 6.61 … 33.05 N 그대로 |
| E1b | 같은 것을 대미끄러짐으로, 코드 검토에서 고친 도달 범위 결함을 되살려 | 힘이 모자란 행만 | 2, 3, 4행(면 옆 33, 74, 74; 짝 없음 24, 74, 74: 면 옆 9개는 일부 덮인 면으로 아직 짝); 지금의 범위로는 조용 |
| E1c | 0.002 rad 기운 평면 | 경고 | 1–4행 |
| E1e | 10 µm 내린 채 옮긴 평면 | 조용 | 조용 |
| — | 구의 분기: 공 안 칸 밖, 두 칸이 함께 쓰는 변 위, 공 밖, 바로 앞의 접촉 절점 | 옆, 아님, 아님, 옆 | 충족 |
| E2 | 검사를 빼면 | 진단 없음 | 없음 |
| E3 | 문서 21개의 거짓 경보: 두 모듈의 시험 문서, 예제 둘, K 문서, 검토의 경로 둘 | 없음 | 없음 |
| E4 | 그 21개의 모든 배열과 다른 진단을 이전 코드와 비교 | 같음 | 21/21 |
| E5 | 검사 시간 | 풀이의 2 % 이하 | 많아야 0.23 % |

두 탄성 몸체, 열, 멈춤: 기준은 그 구현 전에 등록했습니다(2026-12-24, 검토의 변경을 판정 실행 전에 넣음). 시험:
`tests/simcase/test_mechanics_contact3d_two_body.py`.

| | 검사 | 기준 | 측정 |
|---|---|---|---|
| T1 | 0.5 mm 떨어진 두 블록을 열로 누른 뒤 4 mm 옮김, 마찰 없음과 μ 0.3, 시험이 직접 만든 몸체와 걸음으로 부른 엔진과 비교 | 모든 행의 모든 배열 SHA-256 같음 | 둘 다 같음 |
| T2 | 직렬 두 블록(200, 100 GPa)을 틈보다 0.1 mm 더 누른 채 열로 30 mm 함께 옮김: σ_zz = −(d − g₀)/(H₁/M₁ + H₂/M₂), 힘, 압력, 모든 행 | ≤ 1e-9 | 3e-14(예상한 메시 선 겹침 문제 없음) |
| T3 | 30 × 30 mm 블록 위로 6 mm 완전 미끄럼(μ 0.3): 활성 절점마다 \|λ_t\| = μλ_n; 두 몸체의 힘과 원점 모멘트 균형 | ≤ 1e-9 | 충족 |
| T3b | 아래 블록을 1e3, 1e4, 1e5배 단단하게 하고 같은 위 몸체를 강체 평면에 둔 엔진 경로와 비교: 단계마다 8–12배 감소, 마지막 1e-4 이하 | 적은 대로 | **등록하고 미충족**: 1e4와 1e5에서 엔진이 첫 행을 자리 잡지 못하고(첫 행이 2 µm 누르면 1e3에서도), 1e3은 6.3e-4(μ 0.3: 6.5e-4). 사후로 10, 100, 1000에서는 차이가 9.4배, 9.9배 줄고(5.8e-2, 6.2e-3, 6.3e-4; 마찰 6.1e-2, 6.5e-3, 6.5e-4) 시험이 이를 확인함(8–12배, 마지막 1e-3 미만) |
| T4 | T3 경로에서 두 몸체를 30 mm 더 함께 옮김 | 힘 ≤ 1e-9; 이동을 뺀 변위 ≤ 가장 큰 탄성 변위의 1e-9 | 충족 |
| T4b | 열로 강체 평면 위 18 mm(구 아래 6 mm) 옮긴 블록과, 면을 평행 이동으로 옮긴 경우 | 모든 행 같은 수직력 ≤ 1e-9; `W-CONTACT-SURFACE-EDGE` 없음 | 둘 다 충족 |
| T5 | 열의 거부(문서 값 0 아님, 모르는 키, 행 수, 성분 수, 미소 미끄럼, 두 이름이 한 행에서 다른 절점); 하중계수 0.5와 1 대 1 | 코드·경로·문구; 비트 동일 | 충족 |
| T6 | 2행에서 엔진 실패를 주입: 0, 1행을 남긴 `E-PATH-STOPPED`, 실패 없이 푼 경로의 그 행들과 비트 동일; `simcase run`이 씀; Studio는 멈춤으로 끝냄; 남긴 행의 경고 유지; 0행 실패는 `E-DOMAIN` | 적은 대로 | 충족; 사후로 비교 대상은 전체 경로의 행(k행으로 자른 문서는 짧은 경로로 강체 면 크기를 정하므로) |
| T7 | 몸체 쌍 비용 항의 경계 | 한 행 넘으면 거부 | 충족; 항은 양쪽 면을 셈(네 배 고운 주면 위의 거친 종속면이 반복당 1.83 s, 종속 면만으로는 1.49 s) |

조사에서 찾은 멈춤(두 블록, h 1.25 mm, μ 0.3, 4행)은 엔진의 반복 기록과 함께
`tests/simcase/contact3d_two_body_stop_record.json`에 기록으로 둡니다; 그 수렴은 엔진의 일입니다.

사후로 잰 T3b의 원인: 엔진은 상보 함수를 가장 단단한 몸체의 영률로 잡은 상수 c로 맞추므로, c가 강성비와 함께 커지고
선 탐색이 맴돕니다(1e4에서 merit가 50번 반복 동안 5.0 근처에 머묾). 측정 스크립트에서 c를 무른 몸체로 잡으면 1e4와
1e5의 첫 행이 온 Newton 걸음 4번에 자리 잡습니다; galerkin의 미소 미끄럼 마찰 풀이기도 1e3 위에서 같은 식으로 실패하고
같은 식으로 자리 잡습니다. 다음 걸음은 galerkin의 그 엔진 변경이며, 판정 전에 새 사례로 기준을 등록합니다; 위 T3b의
기록은 그대로 둡니다.

그 변경(galerkin, 접촉 쌍마다의 상보 상수) 뒤 등록한 T3b는 충족합니다: 차이는 6.3e-4, 6.3e-5, 6.3e-6(9.99배,
10.00배 감소), 마찰 6.5e-4, 6.6e-5, 6.6e-6(9.99배, 10.00배)이고 첫 행은 4–10번 반복합니다. 시험이 이를 확인합니다
(`tests/simcase/test_mechanics_contact3d_pair_scale.py`).

비용 한계(두 번째 수정에 등록): 대미끄러짐 실행은 주면의 면이 100,000개를 넘거나(강체 면과 주면 몸체의 면; 37,472개까지
측정), 행 수 × 변위 미지수가 2,500,000을 넘거나, 행 수 × (U^1.5 / 10⁶ + 면 / 10⁴ + 몸체 쌍 양쪽 면 / 240)이 250을 넘으면 풀이 전에
`E-MESH-COUNT`로 거부하며, 거부 문구는 걸린 한계와 통과할 행 수를 밝힙니다. 몸체 쌍 항은 두 블록에서 쟀습니다: 같은 메시면
U^1.5 항 밖으로 종속 면 하나, Newton 반복 한 번에 5.9–8.4 ms; 네 배 고운 주면 위의 거친 종속면은 미지수 9,117에서 반복당
1.83 s. 작업 한계는 스레드 하나에서 모든 행의 Newton 반복
한 번에 걸리는 초 수쯤입니다: 측정하니 반복 한 번이 평면에서 약 1.25 × 10⁻⁶ U^1.5 s(미지수 36,000에서 8.6 s), 구
덮개의 면 하나마다 약 10⁻⁴ s 더 걸렸고, 마찰이면 1.6배, 행마다 반복 3–5번이었습니다; 최대 메모리는 U를
따랐고(42,000에서 1.5 GB) 저장한 결과는 미지수·행마다 약 166 바이트였습니다. 어림값입니다: 반복이 50번까지 드는
행이나 고정 위상으로 다시 푸는 행은 열 배까지 걸릴 수 있고, 미지수가 약 5,000보다 적으면 반복 한 번이 어림값보다 오래
걸립니다(2,175에서 측정 0.25 s, 어림 0.13 s). 두 탄성 몸체 사이의 탐색은 그 면 수 밖으로는 어림에 없습니다. 200행 안에서 크기 한계는 작업 한계도 넘는 곳에서만
넘습니다.

기록(기준 아님, 세 크기의 별도 연구 실행, 스레드 하나): δ = 0.02 mm에서 전체 힘은 반공간 Hertz 힘 (4/3) E* R^(1/2) δ^(3/2) =
29.30 N에 대해 h = a/2, a/3, a/4에서 37.91, 36.57, 35.91 N(1.29, 1.25, 1.23배)으로, 등록한 기대(수 %–약 15 %)보다
컸습니다. 블록 깊이가 4a이고 바닥이 잡혀 있으며, 이 크기에서 선형 사면체는 뻣뻣합니다; 비는 h와 함께 줄어듭니다.
가장 큰 승수는 측정 힘에 대한 Hertz p₀의 1.85, 1.68, 1.52배였습니다: 엔진 문서대로 최대값은 위에서 느리게
수렴합니다. 세 크기는 1.8, 4.3, 28.6 s, 많아야 780 MiB였습니다. H1은 2h가 a만큼 큰 h = a/2에서는 판별력이
작습니다.

## 한계

- 엔진의 한계가 그대로 적용됩니다([접촉](../galerkin/contact3d.md#한계)): 미소 변형, `sliding: "large"`가 아니면
  미소 미끄럼(짝은 기준 형상에서 한 번 정함), 자기 접촉 없음, P1만, 몸체는 접촉 없이 잡혀야 함, 최대 압력은 느리게 수렴.
- 대미끄러짐이면 엔진의 대미끄러짐 한계도 적용됩니다([대미끄러짐](../galerkin/contact3d.md#대미끄러짐의-한계)):
  변형률은 작다고 보므로 크게 돌거나 휘는 몸체는 모형 밖입니다(`W-CONTACT-ROTATION`이 알림). Newton 반복은 전역
  수렴이 보장되지 않고, 자리 잡지 않는 행은 그 앞의 행 없이 실행을 끝냅니다. 강체 면은 평행 이동만 하고(회전 없음),
  그 범위는 풀이 전에 경로로 정하며 풀린 운동으로 정하지 않습니다: 접촉 자체가 지정 변위와 평행 이동보다 더 멀리
  옮기는 몸체는 면을 벗어날 수 있습니다: `W-CONTACT-SURFACE-EDGE`가 알립니다([강체 면 옆의 종속 면](#강체-면-옆의-종속-면)).
  상태와 엔진과의 비트 일치이고, 큰 마찰 미끄럼의 곡면 접촉은 엔진에서만 검사합니다.
- 마찰이 있으면 엔진의 마찰 한계도 적용됩니다([Coulomb 마찰](../galerkin/contact3d.md#coulomb-마찰)): 고착과
  미끄럼에 계수 하나, 절점별 Coulomb, 전역 수렴이 보장되지 않는 Newton 반복(자리 잡지 않는 걸음은 거부; 하중계수를
  늘리면 도움이 될 수 있음), 맞지 않는 메시의 가짜 마찰 견인력. 위 문서 검사는 강체 평면 위 균일 상태이고, 부분
  미끄럼(Cattaneo–Mindlin)은 엔진에서만 검사합니다.
- 강체 구는 x, y, z에 수직인 평면 종속 면이 필요하고, 강체 평면은 종속 면 크기로 정한 유한한 정사각형입니다. 다른
  강체 모양은 없습니다.
- Hertz의 반공간은 문서로 쓸 수 없습니다(면이 잡힌 유한 블록). 위 검사는 원거리장이 거의 바꾸지 않는 측정 힘에 대한
  접촉 반지름을 비교하고 힘은 기록만 합니다. 엔진 자신의 Hertz 연구는 정확한 원거리장을 지정합니다.
- **독립 도구의 새 저장값은 없습니다.** 이 층은 새 수치가 없습니다: I1이 문서 실행을 엔진에 묶고, 엔진은 같은
  이산화에서 scikit-fem 12.0.2 저장값과 비교됩니다(검사 S).
