# 정상 3D 유동 문서(`flow.stokes3d`, `flow.navier_stokes3d`)

[English original](../../../../../packages/simcase/flow3d.md)

`flow.stokes3d`는 차원 `3d`인 버전 1 구성 요소 하나에서 비압축성 점성 유체의 정상 크리핑(Stokes) 유동을 풉니다.
풀이는 galerkin의 [`solve_stokes_3d`](../galerkin/stokes3d.md)이며, Taylor–Hood 사면체(2차 P2 속도, 1차 P1 압력)를
희소 LU로 풉니다. 관성이 없으므로 레이놀즈 수가 1보다 훨씬 작을 때 맞습니다. `flow.navier_stokes3d`는 관성을
더합니다(아래).

면 이름: `layers` 물체에서 `left`와 `right`는 x 최소와 최대의 옆면, `bottom`과 `top`은 y 최소와 최대의 옆면, `z0`와 `z1`은 z 최소와 최대의 끝면입니다([3D에서 layers 물체의 면 이름](geometry_document.md#3d에서-layers-물체의-면-이름)).

```json
{
  "openphysics": "0.3",
  "name": "Creeping flow in a square duct (3D)",
  "geometry": {"version": 1, "components": {"duct": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 6},
    "background": {"material": null},
    "features": [{"name": "fluid", "type": "layers", "z0": 0,
                  "layers": [{"name": "fluid", "thickness": 6, "material": "water"}]}]}}},
  "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s"}},
  "physics": {"flow": {
    "type": "flow.stokes3d",
    "prescribed_velocity": {
      "z0": ["0 m/s", "0 m/s", "1 mm/s"],
      "left": ["0 m/s", "0 m/s", "0 m/s"], "right": ["0 m/s", "0 m/s", "0 m/s"],
      "bottom": ["0 m/s", "0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s", "0 m/s"]},
    "traction": {"z1": ["0 Pa", "0 Pa", "0 Pa"]}}},
  "mesh": {"element_size": "0.25 mm"}
}
```

이 문서는 `examples/simcase/flow_duct_stokes3d.json`입니다.

## Navier–Stokes(`flow.navier_stokes3d`)

`flow.navier_stokes3d`는 같은 문서에 `"type": "flow.navier_stokes3d"`와 유체 재료마다 `mass_density`(kg/m³, > 0)를
받아, galerkin의 [`solve_navier_stokes_3d`](../galerkin/navier_stokes3d.md)로 관성이 있는 정상 유동을 풉니다. Stokes
유동에서 Picard 단계로 시작해 정규화 잔차 1e-10까지 Newton 단계를 밟고, 모든 선형계는 희소 LU로 풉니다. 요약에
`newton_residuals`(모든 단계)와 `iteration_count`가 더해지며, Stokes 시작값이 이미 푼 유동은 단계를 밟지 않습니다.
수렴하지 않는 반복은 물리 항목에서 `E-DOMAIN`으로 단계 수와 함께 거부합니다. 속도나 밀도를 낮추거나 점도를
높이십시오. 문서에서 낮은 레이놀즈 수의 해로 이어 풀 수는 없습니다. `examples/simcase/flow_duct_navier_stokes3d.json`은
같은 덕트(길이 8 mm)의 Re = ρUa/μ = 10 입구 유동입니다.

## 입력

- 형상: 차원 `3d`인 버전 1 구성 요소 하나를 `thermal.steady3d`의 경로로 메시합니다. 판 층만 가진 `layers` 특징
  하나는 meshine.extrude 경로(면 이름 `left`, `right`, `bottom`, `top`, `z0`, `z1`), 그 밖은 meshloom 경로입니다.
  `mesh.element_size`가 필요합니다. 유체는 메시된 모든 영역을 채웁니다.
- 재료: 메시된 영역의 재료마다 `dynamic_viscosity`(Pa s, > 0), `flow.navier_stokes3d`는 `mass_density`(kg/m³, > 0)도.
- `prescribed_velocity` `{경계: [ux, uy, uz]}`, 하나 이상. 벽은 `[0, 0, 0]` m/s입니다. 세 성분을 모두 지정합니다.
  미끄럼(자유) 성분은 문서로 받지 않습니다.
- `traction` `{경계: [tx, ty, tz]}`: 경계의 응력 σn(n은 유체 바깥쪽). 계기 압력 p의 압력 출구는 견인력 −p n으로
  풀어 씁니다.
- `body_force_density` `[fx, fy, fz]` N/m³, 상수(중력은 ρg로 풀어 씀).
- 경계 이름은 3D 역학 형식이 받는 것과 같습니다: extrude 면, 면 태그, 선택, 빌더 부품. 한 이름이
  `prescribed_velocity`와 `traction`에 함께 있거나 두 이름이 메시 면을 나누면 거부합니다.
- 어떤 이름도 덮지 않는 바깥 면은 응력 없는 면(견인력 0)이라 유체가 지나갈 수 있습니다. 그런 경계마다
  `I-DEFAULT-BOUNDARY`로 알립니다.
- 연구는 `{"type": "single"}`, `results.plots`는 false입니다.

## 공유 모서리: `prescribed_velocity`의 순서가 정함

두 `prescribed_velocity` 이름이 함께 갖는 점(입구가 벽과 만나는 모서리)은 문서에서 먼저 적힌 이름의 값을 받습니다.
galerkin은 값이 둘인 점을 거부합니다. 뒤의 이름은 그 점에서 앞 이름의 값을 돌려주는 함수로 galerkin에 넘깁니다.
요약은 이름마다 앞 이름에서 받은 점의 수를 셉니다(`corner_points_taken_from`).

**벽을 먼저 적으세요.** 입구를 먼저 적는 것은 벽이 입구의 속도와 나란하고, 입구에 요소가 너무 적어 유량 경고가 날 때만입니다. 함께
싣는 덕트는 입구를 먼저 적었지만 해가 없습니다. 벽이 흐름과 나란해 벽의 모서리가 자기 방향으로만 움직이고, 두 순서의 발달한
유동이 같습니다.

**어느 순서로 적어도 입구는 적은 유량을 흘립니다.** 벽을 먼저 적으면 입구의 모서리가 멈춰 있어, 그것만으로 1 × 1 mm 덕트가
0.5, 0.333, 0.25, 0.167 mm에서 유량의 20.8, 16.7, 10.4, 8.3 %를 잃습니다. 그래서 입구가 가진 점 모두에서 입구에 수직인 속도에
유량을 되돌리는 비율 하나를 곱합니다(위의 크기에서 1.26, 1.20, 1.12, 1.09). 장에도 그 값이 보입니다. 먼저 적은 입구와 자기
방향으로만 움직이는 경계는 전혀 바꾸지 않습니다.

요약의 `prescribed_flow`는 속도에 알짜 유량이 있는 이름마다 바깥 방향의 요청 유량(`requested`), 실제 유량(`actual`), 곱한
비율(`velocity_factor`), 바꾼 점의 수(`corrected_points`)를 적습니다. 입구가 요소 하나일 때처럼 비율이 1.5를 넘어야 하면 곱하지
않고 적은 값을 그대로 둡니다. 이때처럼 유량이 1 % 넘게 다르면 `W-PRESCRIBED-FLOW` 경고를 더합니다. 벽 근처 메시를 촘촘히
하세요. 벽이 입구의 속도와 나란하면 입구를 먼저 적어도 됩니다.

**입구를 먼저 적으면 벽으로 샐 수 있습니다.** 벽의 모서리 점이 입구와 함께 움직이기 때문입니다. 입구의 속도와 나란하지 않은
벽은 모두 유체가 지나갑니다. 0.5 mm 요소의 정사각 덕트에 (1, 0.5, 1) mm/s로 넣으면 벽마다 입구 유량의 4.2, 8.3 %가 들어오거나
나갑니다. 둥근 관도 샙니다. 메시의 벽이 평평한 조각들이고 모두 축과 나란하지는 않아서, 지름 1 mm 관의 0.5, 0.25, 0.167 mm에서
2.7, 0.65, 0.29 %입니다. 지정한 유량이 없는 이름으로 가장 큰 지정 유량의 1 %를 넘게 새면 그 이름에 `W-PRESCRIBED-FLOW`를
더합니다. 그보다 작으면 그 이름의 유량에만 나옵니다. 벽을 먼저 적으면 벽을 지나는 유체가 없습니다.

## 모서리 사면체는 나눕니다

네 꼭짓점이 모두 지정 속도를 가진 사면체에서 Taylor–Hood는 inf-sup 안정성을 잃고 galerkin이 그 사면체를 거부합니다.
지정 경계가 만나는 곳에 생깁니다. 이 종류는 풀기 전에 그런 사면체를 중심에서 넷으로 나눕니다. 면은 나뉘지 않고(메시는
들어맞는 채로) 새 절점은 내부이며 영역은 유지됩니다. 요약이 개수를 주고(`split_corner_tetrahedra`) 결과의 메시는 나눈
메시입니다. 나눔은 결정적입니다.

## 거부

- `2d`나 `axisymmetric` 구성 요소(`flow.stokes2d`, `flow.navier_stokes2d`가 받음).
- `element_order`, `initial_velocity`: 문서는 Taylor–Hood를 Stokes 유동에서 시작해 풉니다. 역학 키 `supports`와
  `gauge_pressure`도 이름으로 거부합니다. `solver`, `relative_tolerance`, `schur_complement`는
  [풀이기 선택](#풀이기-선택)을 보세요.
- 고른 풀이기의 한도(P2 절점당 3, 꼭짓점당 1 미지수)를 넘는 메시: 풀기 전에 `mesh.element_size`에서
  `E-MESH-COUNT`.
- 메시 뒤 galerkin 자체의 거부(모든 면이 지정일 때 0이 아닌 순 유량)는 물리 항목에서 `E-CONTRACT`로, galerkin의
  문장으로 알립니다.

## 풀이기 선택

물리 항목은 `"solver"`를 받습니다.

- `"direct"`(기본값): 이전처럼 희소 LU.
- 형의 반복 풀이기: `flow.stokes3d`는 `"minres-amg"`(AMG 속도 블록을 쓴 MINRES), `flow.navier_stokes3d`와
  `flow.transient_navier_stokes3d`는 `"gmres"`(Newton 단계마다 GMRES).

### 필요한 것과 선택지

- **PyAMG:** 반복 풀이기에 필요하며 `pip install "galerkin[amg]"`로 설치합니다. 없으면 메시 전에
  `physics.<이름>.solver`에서 `E-DEPENDENCY-MISSING`으로 거부하고 그 명령을 알립니다.
- **`relative_tolerance`:** `"minres-amg"`에서만, `max(1e-10, 1e-6 / r)` 이하. 여기서 r은 유체 영역 점도의 최댓값을
  최솟값으로 나눈 비입니다. 재료가 하나면 1e-6이고, r = 1e4부터는 기본값 1e-10이나 그보다 엄격한 값만 받습니다. 더
  느슨한 값은 `physics.<이름>.relative_tolerance`에서 `E-DOMAIN`이며 r과 한도를 밝힙니다.
- **`schur_complement`:** `"gmres"`에서만 받으며 galerkin에 넘깁니다.
- 다른 형의 풀이기, 그냥 `"minres"`, 알 수 없는 이름, `"direct"`와 함께 쓴 이 키들은 이름으로 거부합니다.
- **수렴하지 않으면:** 반복 풀이가 수렴하지 않으면 `physics.<이름>.solver`에서 `E-DOMAIN`이며, galerkin의 문장으로
  알리고 다음 단계로 `"direct"`를 권합니다. 직접 풀이로 넘어가지 않습니다.
- **결과:** 요약은 선형 풀이마다의 반복 수 `linear_iterations`를, Stokes는 `linear_relative_residual`도 줍니다. 결과의
  의미에는 들지 않는 보고 값입니다.

**무엇을 고를까.** 사면체 약 6,000개부터는 반복 경로를, 그 아래는 직접 풀이를 쓰세요. 반복 경로는 약 2,000개(Stokes)나
3,000개(Navier–Stokes)부터 더 빠르고, 약 6,000개부터는 더 빠르면서 더 작습니다. 엔진의 반복 풀이기는 Re 100까지
검증했습니다.

### 크기 한도

| 풀이기 | 한도(미지수) | 측정한 메모리 |
|---|---|---|
| `"direct"` | 300,000(galerkin의 한도) | — |
| `"minres-amg"` | 1,071,949(galerkin의 한도) | 미지수당 약 4.9 KiB |
| `"gmres"`, 정상 | 580,000(측정한 비율로 11 GiB) | 미지수당 약 19.6 KiB |
| `"gmres"`, 과도 | 470,799(galerkin의 한도) | 미지수당 약 22.3 KiB |

- 비율은 15 GiB, vCPU 4개, 2.1 GHz Xeon, BLAS 스레드 하나에서 쟀습니다. 한도는 기계의 메모리에 비례합니다.
- 기계의 메모리를 읽을 수 있으면, 추정이 그 4분의 3을 넘는 반복 실행은 거부합니다. 추정과 비교한 메모리는 풀기 전에
  출력하고 요약에 남깁니다.
- 한도를 넘는 실행은 `mesh.element_size`에서 `E-MESH-COUNT`이며, 메시지는 한도, 추정, 기계를 밝힙니다.

### 경고

- **`W-DIRECT-SOLVE-COST`:** 미지수 60,000개부터의 직접 풀이는 이 경고를 받습니다. 시간과 메모리의 추정, 그리고 더할
  줄 `"solver": "…"`를 그대로 알려 줍니다. 추정은 위 기계에서 맞춘 법칙으로 낸 "약" 값이며, 조밀한 물체에 대한
  것이라 얇거나 긴 물체는 보통 더 쌉니다. 4:1 넘게 늘어난 셀이 있는 메시에서는 반복 풀이를 권하지 않습니다. 반복
  풀이기는 그런 셀에서 검증하지 않았기 때문입니다. 미지수
  73,834개에서 법칙은 Stokes 193 s, Navier–Stokes 988 s를 주며 시간 지수는 2.45입니다. 마지막으로 잰 Stokes 쌍은 2.67을
  주므로, 미지수 약 95,000개 위의 추정은 실제보다 낮습니다.
- **`W-ITERATIVE-STRETCHED-CELLS`:** 반복 풀이기에서 어떤 사면체의 가장 긴 모서리가 가장 짧은 모서리의 4배를 넘는
  메시는 이 경고를 받습니다. extrude 경로의 얇은 층이 흔한 경우입니다. 측정과 한계는 galerkin의 것입니다
  (`galerkin.navier_stokes3d.cell_stretch`, `STRETCH_LIMIT`). 반복 풀이기는 그런 셀에서 검증하지 않았고 수렴하지 못하고
  멈출 수 있으니 `"direct"`를 쓰세요.
- **`W-ITERATIVE-VISCOSITY-CONTRAST`:** 반복 풀이기에서 점도가 1e6배 이상 다른 영역은 `physics.<이름>.solver`에서 이
  경고를 받습니다. 그때는 기본 허용 오차에서도 속도 오차가 직접 풀이 대비 1e-4를 넘게 측정되었으므로(V1a: 1e6에서
  2.1e-4) `"direct"`를 쓰세요. 기준값은 1e7로 등록했고 그 측정 뒤에 1e6으로 옮겼습니다(사후 결정, 2026-12-23).

### 시간과 메모리

이 릴리스의 바탕에서 위 기계로 잰 값이며, 탐침의 덕트(1 × 1 × 8 mm)와 정육면체(1 mm)입니다. 각 칸은 풀이 시간(초)과
최대 메모리(GiB)입니다.

| 모양, 사면체 | 미지수 | Stokes 직접 | `"minres-amg"` | NS 직접 | `"gmres"` |
|---|---|---|---|---|---|
| 덕트, 6,144 | 29,628 | 2.7, 0.47 | 2.3, 0.23 | 44, 0.88 | 25, 0.69 |
| 정육면체, 15,744 | 73,834 | 193, 4.28 | 6.7, 0.40 | 988, 4.70 | 115, 1.50 |
| 덕트, 21,024 | 101,426 | 57, 2.52 | 12, 0.47 | 461, 3.87 | 114, 1.89 |
| 덕트, 49,152 | 220,340 | 30분 넘음 | 36, 1.05 | 30분 넘음 | 436, 4.24 |
| 정육면체, 123,624 | 546,512 | 한도 초과 | 97, 2.54 | 한도 초과 | 1,630, 10.2 |

- 반복 경로의 값은 galerkin의 전처리기에 따라 달라지며, 전처리기가 바뀌면 달라질 수 있습니다.
- 함께 싣는 `flow_duct_navier_stokes3d_gmres.json`은 Navier–Stokes 덕트에 `"solver": "gmres"`를 더한 것입니다.

### 풀이기 선택의 검증(2026-12-23)

기준은 코드보다 먼저 등록했으며, `tests/simcase/test_flow3d_iterative.py`와 `tests/simcase/test_flow3d_solver_keys.py`에
있습니다. 각 차이는 그 양의 가장 큰 크기에 대한 상대값입니다.

| 관문 | 기준 | 측정 |
|---|---|---|
| A1: `"minres-amg"` 대 직접, 덕트 6,144개와 정육면체 2,964개; 속도, 압력, 모든 유량, 모든 벽 전단 응력, 소산 | 각각 ≤ 1e-7 | ≤ 3.3e-9 |
| A2: `"gmres"` 대 직접, 같은 두 메시(느림) | 각각 ≤ 1e-8 | ≤ 9.8e-10 |
| A2b: Re 약 100에서 `"gmres"` 대 직접, 덕트(느림) | 각각 ≤ 1e-8 | ≤ 1.6e-12; GMRES가 Newton 단계를 하나 더 씀(6 대 5) |
| A3: 과도 `"gmres"` 대 직접, 덕트 시동 예제 4단계; 모든 시각의 속도와 압력, 모든 유량과 벽 힘 이력 | 각각 ≤ 1e-8 | ≤ 1.1e-10 |
| C, R: 문턱에서의 비용 경고; 허용 오차, 의존성, 크기 거부; 직접 풀이로 넘어가지 않음 | 적힌 대로 | 통과 |
| W: 요소 크기의 10분의 1 두께 층에서 늘어난 셀 경고, 덕트와 직접 풀이에서는 조용함 | 적힌 대로 | 통과 |
| G: 반복 경로마다 한 프로세스에서 두 번, 새 프로세스에서 한 번 | 같은 바이트 | 통과 |
| D0: `solver`가 없는 문서 | 이전과 같은 바이트 | 통과 |
| V1a(R7): 3 × 2 × 1 mm 상자의 같은 두 층(미지수 19,881개, 첫 실행은 24,273개에서 1.3e-5, 1.8e-6, 1.7e-4), 점도 비 r, 규칙이 허용하는 가장 큰 허용 오차의 `"minres-amg"` 대 직접 | 각각 ≤ 1e-4 | r = 1e2: 1.0e-5; r = 1e4: 3.1e-6; r = 1e6: 2.1e-4, **등록, 미충족** |
| V1b(R7): 규칙을 넘는 허용 오차 | `relative_tolerance`에서 `E-DOMAIN`, 풀지 않음 | 통과 |
| V2(R7, 기준값 사후 1e6): r = 1e6에서 두 풀이기 모두 대비 경고, r = 1e5에서는 조용함 | 적힌 대로 | 통과 |
| V3(R7): 덕트 안 점도 1e4배의 0.25 mm 정육면체, 기본 허용 오차의 `"minres-amg"`(느림) | 각각 ≤ 1e-4 | 거부: MINRES가 5,000번 반복에서 멈춤(잔차 1.8e-8 대 1e-9), 풀이기에서 `E-DOMAIN`; 틀린 장을 돌려주지 않음. **등록, 미충족** |
| V4(R7): r = 1e2, 1e4, 1e6의 층에서 `"gmres"`(느림) | 보고 | r = 1e2: 3.7e-8; r = 1e4와 1e6: 거부, GMRES가 1,000번 반복에서 멈춤; 틀린 장을 돌려주지 않음 |

## 한 번 메시하고 그 위에서 풀기(Python)

`simcase.solve_flow3d(doc, mesh)`는 보관한 메시 위에서 풉니다: `simcase.build_thermal3d_mesh(doc)`의 결과(이 종류가 메시하는
경로) 또는 그 `mesh3d_to_arrays` 배열을 `mesh3d_from_arrays`로 다시 읽은 것. `run`처럼 경계 이름을 붙이고, 모서리 사면체를
나누고, 크기 한도를 검사하며, 결과는 `run`의 배열과 비트 단위로 같습니다(`tests/simcase/test_flow3d_exports.py`).
`simcase.check_flow3d(doc, mesh)`는 풀기 직전까지 같은 일을 하고, 풀이 메시의 `tetrahedra`(나눈 뒤),
`split_corner_tetrahedra`, `velocity_nodes`, `pressure_nodes`, `unknowns`를 돌려줍니다. 아무것도 풀지 않습니다. 다른 경로나
구성 요소의 메시는 둘 다 거부합니다.

Studio의 3D 보기는 두 종류를 이 두 함수로, 분할 뒤 사면체 10,000개까지, 풀이의 메모리와 시간 추정과 함께 실행합니다.
더 큰 문서는 여기서 Python이나 명령줄로 풉니다([Studio: 정상 유동](studio_3d.md#정상-유동스토크스와-나비에스토크스)).

## 결과

`flow.stokes3d-result-v1` 또는 `flow.navier_stokes3d-result-v1`, 필드 배치 `flow3d-taylor-hood-p2p1-v1`:
`node_coordinates` (N, 3), `tetrahedra` (M, 4), `tetrahedron_regions` (M,), `edges` (E, 2), 꼭짓점 다음 모서리
중점의 `velocity` (N + E, 3) m/s, 꼭짓점의 `pressure` (N,) Pa와 그 추정 오차 `pressure_error_estimate` (N,) Pa([압력의 오차](../galerkin/stokes.md#압력의-오차), 경고가 있을 때만 저장).
요약은 추정 오차의 최댓값(너무 크면 `W-PRESSURE-UNCERTAIN` 경고), 이름 붙은 경계마다 바깥 방향 체적 유량(m³/s),
점성 소산(W), 지정 속도 경계마다 벽 전단 응력 크기의 범위, 압력 범위와 그 기준(모든 면이 지정 속도면 평균 0,
아니면 견인력 경계가 정함), 모서리 개수, 요청 유량과 실제 유량(`prescribed_flow`), Navier–Stokes에서는 잔차와 단계 수를 줍니다. `save`는 `summary.json`,
`model.json`, `log.txt`, `fields.npz`를 새 디렉터리에만 씁니다.

## 검증(2026-12-16)

`tests/simcase/test_flow3d.py`, 기준은 구현 전에 등록했습니다:

- 함께 싣는 두 덕트를 `run`으로 푼 결과가 `run`이 푼 메시에서 galerkin을 직접 부른 결과와 비트 단위로 같습니다
  (SHA-256, 두 형식).
- 요소가 정확히 표현하고 대류가 사라지는 닫힌 해, 두 형식 모두: 끝 견인력이 있는 Couette 유동, 윗면이 응력 없는
  정수압 상자, 모든 면을 지정한 강체 병진. 각 척도의 1e-9 안(병진 속도는 1e-10).
- 정사각 덕트(한 변 a, 균일 입구 U, 응력 없는 출구)의 발달 유동을 급수해 Q = k a⁴ G/μ, k = 0.0351443와 비교:
  2 mm ≤ z ≤ 4 mm의 최소제곱 압력 기울기. h = 0.25 mm에서 상대 오차 1.32e-3(등록 ≤ 2e-2), 출구 유량은 입구 유량과 1e-9 안. 등록한 더 고운 단계 h = 0.125 mm(미지수 165,700개, 느린 단계)의 상대 오차는 1.03e-4입니다(등록 ≤ 1e-2이고 거친 단계보다 작을 것). 출구 유량은 1e-9 안입니다. 문서가 쓰는 희소 LU는 이 단계에서 16 GiB에 들어가지 않으므로, 시험은 이 단계만 galerkin의 `minres-amg`(상대 허용 오차 1e-10, 0.9 GiB)로 풉니다. h = 0.25 mm에서 두 풀이의 압력 기울기는 5e-12까지 같습니다.
- Re 10 Navier–Stokes 덕트를 같은 기준과 3 mm ≤ z ≤ 6 mm에서 비교. h = 0.25 mm에서 상대 오차 1.32e-3(등록 ≤ 2e-2), 비선형 4단계. 발달 구간은 대류가 없으므로 이
  검사는 발달 극한을 봅니다. 관성이 있는 입구 유동은 galerkin 직접 호출 비교로만 봅니다.
- 입구 유량(2026-12-23, 구현 전에 등록): 풀린 유량이 v A와 1e-12 안에서 같습니다. 덕트와 둥근 관, 요소 크기 셋, 두 형식,
  어느 이름을 먼저 적든 같습니다(충족). 덕트에서 두 순서의 발달 구간 기울기 차이는 h = 0.25 mm에서 1.8e-7(등록 ≤ 1e-3)이고,
  급수해보다 1.32e-3 큽니다. 뚜껑, 강체 병진, 먼저 적은 입구는 비트까지 전과 같습니다. 보정한 풀이는 시험이 따로 만든 값으로
  galerkin을 직접 부른 결과와 비트 단위로 같습니다.
- 코드와 경로로 본 거부(엔진은 부르지 않음), 저장.

## 한계

- 메시가 통로를 막거나, 가로지르는 셀이 1.5개보다 적거나, 단면의 자유 속도 절점이 4개보다 적으면 `mesh.element_size`에
  `W-CELLS-ACROSS`로 위치를 알립니다. 이 문서의 덕트는 가로지르는 셀이 하나(`element_size` 1 mm)면 압력 강하가 12.5 %, 둘이면 1.6 % 큽니다.
  `flow.transient_navier_stokes3d`와 `thermal.conjugate3d`도 알립니다. 정상 종류는 모든
  절점이 앞서 적은 경계에 속해 유체를 전혀 들이지 않는 입구도 알립니다(가로지르는 셀이 하나이고 벽을 먼저 적은 삼각 덕트).
  알림이 없다고 결과가 정확한 것은 아닙니다. [무엇을 세고 놓치는지](../galerkin/stokes3d.md#한계).
- 정상, 층류, 비압축성, 뉴턴 유체. 경계 자료와 체적력은 상수.
- 둥근 관은 메시에서 다각형이고, 저항은 잃은 단면적의 두 배만큼 커집니다: 반지름이 요소 하나면 +22 %, 둘이면 +4.5 %, 셋이면
  +1.9 %. 단면적의 1 % 넘게 잃은 관은 `W-CURVED-VOLUME`이 충분히 작은 요소 크기와 함께 알립니다.
- `"direct"`에서는 크기에 따라 메모리가 빨리 늘어납니다(h = 0.125 mm 덕트, 미지수 165,700개는 11 GiB 넘게 씀). 반복
  풀이기는 Re 100 위와 4:1 넘게 늘어난 셀에서는 검증하지 않았습니다. 점도 대비가 크면 정확도를 잃거나 멈춥니다. MINRES는
  비 1e6에서 2.1e-4만큼 어긋나고, 두 풀이기 모두 작고 매우 점성이 큰 포함물이나 1e4부터의 비(GMRES)에서 멈춥니다.
- 미끄럼(자유) 속도 성분, 유출 안정화(역류가 있는 응력 없는 출구는 적힌 대로 풂), 레이놀즈 수 연속법은 없습니다.
