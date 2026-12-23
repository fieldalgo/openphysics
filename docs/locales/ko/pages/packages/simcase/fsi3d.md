# 3D 유체-구조 문서 (`fsi.steady3d`)

[English original](../../../../../packages/simcase/fsi3d.md)

`fsi.steady3d`는 비압축성 점성 유체와 초탄성 고체의 정상 상호작용을 차원 `3d`인 버전 1 구성요소 하나에서 풉니다.
풀이는 galerkin의 [`solve_fsi_steady_3d`](../galerkin/fsi3d.md)입니다.
- 유체는 Taylor–Hood P2–P1 사면체의 Navier–Stokes이며, 고체를 따라 움직이는 유체 메시 위에서 풉니다.
- 고체는 기준 형상에서 푸는 P2 초탄성체이고, 법칙은 문서가 정합니다.
- 둘은 분할 Dirichlet–Neumann 반복(기본 IQN-ILS, 또는 Aitken)으로 연성합니다.

[2D 유체-구조 문서](fsi2d.md)의 정상 형식에 해당하는 3D 형식입니다. 3D 과도 형식은 없습니다.

예제는 `examples/simcase/fsi3d_plate_steady.json`(한 스레드로 약 20 s)입니다. 덕트 바닥에 고정한 Richter의 판을
반 영역으로 풀며, 유입은 벤치마크 쌍포물선의 평균이고 메시는 거칩니다. `examples/simcase/fsi3d_layer_pressure.json`은
유체 층을 통해 무른 블록을 누릅니다(약 1 s). 문서 본문은 [영어 원문](../../../../../packages/simcase/fsi3d.md)에
있습니다.

## 입력

- **형상:** 차원 `3d`인 버전 1 구성요소 하나를 [`thermal.steady3d`](thermal_steady3d.md)와 같은 경로로 메시합니다.
  `layers` 피처 하나만 있으면 `meshine.extrude` 경로(태그 `left`, `right`, `bottom`, `top`, `z0`, `z1`)를,
  상자와 돌출은 meshloom 경로(태그 `x0`부터 `z1`, `void`, 선택)를 탑니다. 원기둥이나 구가 있는 구성요소
  (builder, curved 경로)는 이번 판에서 거부합니다. `mesh.element_size`가 필요하며, 요약의 `mesh_route`가 경로를
  알려 줍니다.
- **`solid_regions`:** 영역 이름의 목록입니다. meshloom 경로에서는 상자의 영역이 그 이름이고, extrude 경로에서는
  층의 영역이 그 층의 `region` 키(없으면 재료)입니다. 나머지 재료 영역은 모두 유체이며, 역할마다 재료는 하나입니다.
- **재료:**
  - 유체: `mass_density`(kg/m³)와 `dynamic_viscosity`(Pa s)를 수로 줍니다. `physmat:` 유체는 거부합니다.
    physmat의 유체 기록은 온도 표이고, 엔진은 상수를 받기 때문입니다.
  - 고체: `youngs_modulus`와 `poisson_ratio`를 수로 주거나 physmat 열·기계 기록으로 줍니다.
- **`model`은 반드시 써야 합니다.** 기본값이 없습니다. 엔진(St. Venant–Kirchhoff)과
  [`mechanics.hyperelasticity3d`](mechanics_hyperelasticity3d.md)(Neo-Hookean)의 기본 법칙이 다르기 때문입니다.
  값은 `{"type": "st_venant_kirchhoff"}`, `{"type": "neo_hookean"}`, `{"type": "mooney_rivlin", "c01_fraction": r}`,
  `{"type": "ogden", "terms": [...]}`이며, 뒤의 둘은 `mechanics.hyperelasticity3d`의 규칙을 따릅니다.
  St. Venant–Kirchhoff는 강한 압축에서 안정성을 잃습니다.
- **유체 경계:**
  - `prescribed_velocity {name: value}`: `[x, y, z]`, 또는 적은 성분만 잡고 나머지는 자유로 두는 성분 객체
    `{"x": ..., "z": ...}`입니다. 값은 모두 상수입니다.
  - `traction {name: [x, y, z]}`: σn(Pa)이며, n은 유체 밖을 향합니다.
  - 다른 유체 면은 응력이 없으며 `I-DEFAULT-BOUNDARY`로 알립니다.
  - 경계면은 고체와 함께 움직이는 미끄럼 없는 벽입니다.
- **고체 경계:** `prescribed_displacement {name: value}`이며 같은 두 형식을 받습니다. 고정은 `[0, 0, 0]`입니다.
- **`symmetry [names]`:** 두 매질을 함께 자르는 축 정렬 평면입니다. 그 위에서 유체의 법선 속도와 고체의 법선
  변위를 잡습니다.
- **한 이름, 두 쪽:** 이름은 자기 쪽 면에만 작용합니다. 예제의 `y0`는 유체의 바닥(`prescribed_velocity`)이자 판의
  고정면(`prescribed_displacement`)입니다. 요약의 `boundary_faces_used`가 각 키가 받은 면 수를 줍니다.
- **이름이 만나는 곳:** 완전히 지정된 두 속도 이름이 나누는 P2 점에서는 어느 이름을 먼저 썼든 0인 값이 0이 아닌 값을
  이깁니다. 벽 위 유입면의 모서리는 미끄럼 없음이고, 이름의 순서는 실행을 바꾸지 않습니다. 공유 점에서 서로 다른 0이
  아닌 두 속도는 거부합니다. 요약의 `corner_points_taken_from`이 이름이 내준 점을 셉니다. 한 절점에 두
  변위 이름이 다른 값을 주면 뒤의 이름에서 거부합니다.
- **`displacement_probes {name: [x, y, z]}`**는 고체 기준 형상의 점입니다. **`force_boundaries {name: [tags]}`**는
  면 태그, 조건이 있는 이름, `interface`를 받습니다.
- **연구**는 `{"type": "single"}`이며, `results.plots`는 false여야 합니다.

### 풀이 설정

키는 엔진의 것이며, 빠진 키는 엔진 기본값을 씁니다. 요약의 `engine_options`가 실제로 쓴 값을 기록합니다.

| 키 | 값 | 기본값 |
|---|---|---|
| `coupling` | `"iqn-ils"`, `"aitken"` | `"iqn-ils"` |
| `relative_tolerance` | (0, 1) | 1e-8 |
| `iteration_limit` | ≥ 1 | 50 |
| `mesh_stiffness` | `"volume"`, `"uniform"` | `"volume"` |
| `solver` | `"direct"`, `"gmres"` | `"direct"` |
| `schur_complement` | `"lsc"`, `"pressure_mass"`, `"gmres"`일 때만 | 엔진의 것 |
| `load_steps` | 1–50 | 1 |

## 크기와 비용

풀이 전에 다음을 출력합니다. 유동 미지수(유체 P2 절점마다 3, 유체 꼭짓점마다 1), 고체 미지수, 유체의 가장 큰 변
비, 그리고 메모리와 시간 추정입니다.
- **메모리, `"direct"`:** 엔진의 희소 LU 추정(115,700 미지수에서 9.2 GiB, 제곱으로 늘림), 최소 0.5 GiB입니다.
- **메모리, `"gmres"`:** 0.5 GiB에 유동 미지수당 19 kB를 더합니다.
- **시간:** 하중 단계마다 연성 평가 7번(측정한 가장 많은 연성 반복 6번에 첫 평가 1번)입니다. 한 번은
  `"direct"`에서 45 s × (n / 30,000)², `"gmres"`에서 10 min × (n / 200,000)^1.2입니다.

이 추정은 엔진의 측정에서 왔습니다. 측정표는 [영어 원문](../../../../../packages/simcase/fsi3d.md#size-and-cost)에
있습니다.

**문서가 지키는 한계.** 메시한 뒤, 풀이 전에 `mesh.element_size`에서 `E-MESH-COUNT`로 거부하며, 메시지에 추정을
담습니다. 이 한계를 올리는 문서 키는 없습니다.
- 메모리 추정이 8 GiB를 넘는 `"direct"`(유동 미지수 약 107,900). 엔진 연구의 B2 판재(13.6 GiB 추정)는 거부됩니다.
- 유동 미지수가 400,000을 넘는 `"gmres"`.
- 미지수가 76,000을 넘는 고체. `mechanics_nonlinear3d`의 2차 요소 인수분해 한계입니다.

다음 두 추정은 거부하지 않고 알리기만 합니다.
- 2 GiB를 넘는 `"direct"` 추정은 `W-FSI3D-DIRECT-MEMORY`입니다.
- 30분을 넘는 시간 추정은 `I-FSI3D-LONG-RUN`입니다.

## 출력

- **`displacement_probes`:** 각 점의 P2 변위(m)입니다. 점을 담은 기준 사면체의 형상함수 10개로 계산합니다.
- **`force_boundaries`:** 태그 합집합에 유체가 주는 힘(N, 세 성분)이며, 엔진의 경계면 힘 정의로
  `fluid_boundary_force_3d`가 계산합니다. 태그가 다른 면과 공유하는 절점에서는 그 면의 몫(견인력 하중; 처방 속도 면은
  경계면을 포함해 그 이산 견인력)을 뺍니다. `interface`의 힘은 `fluid_interface_force`의 합입니다. 대칭면으로 자른
  경우 계산한 절반의 힘입니다.
- **`interface_balance`:** 엔진 연구의 F1–F4입니다. F1과 F4는 유체의 절점 경계면 힘 크기의 합에, F2의 반력 부분은
  고체에 걸린 하중 크기의 합에 대한 값이며, 하중이 상쇄되면(유체가 두 물체를 밀어 벌림) 0이 되는 합력에 대한 값이
  아닙니다. F1–F4가 1e-10, 1e-7, 1e-8, 1e-6을 넘으면 `W-FSI3D-BALANCE`입니다.
- **나머지 요약:** 연성 이력, 점성 소산, 압력 범위, 움직인 유체 메시의 가장 작은 부피비, 가장 큰 변위와
  Green–Lagrange 변형률, 변형 에너지, 경계면 힘, `stability: "not checked"`입니다.
- **필드(`fields.npz`):**
  - 유체: 움직인 메시 위의 `velocity`, `pressure`, `position`;
  - 고체: 기준 P2 메시 위의 `displacement`;
  - 양쪽의 경계면 절점과 힘(N).
- **엔진에서 넘어오는 진단:**
  - `W-FSI3D-STRETCHED-CELLS`: 변 비가 4를 넘는 셀 위의 `"gmres"`입니다. 풀이가 멈출 수 있습니다.
  - `W-FSI3D-SQUEEZED-CELLS`: 기준 부피의 0.3 아래로 눌린 사면체입니다.
  - 엔진의 `"direct"` 메모리 경고입니다.
  - 그 밖의 엔진 경고는 `W-FSI3D-ENGINE`이며 엔진의 말로 전합니다.

  실패한 풀이의 거부 메시지도 그 실행의 경고를 담습니다.
- **`I-FSI3D-NO-STABILITY-CHECK`**(정보)는 모든 결과에 있습니다. 연성은 정상 고정점을 찾을 뿐, 그 상태가
  안정한지는 확인하지 않습니다.
- 모든 `W-FSI3D-` 경고는 문서의 진단이므로 `simcase run --strict`는 그 경고에서 3으로 끝납니다(결과는 씁니다).
  `physics.<name>.accept`가 그 코드를 이유와 함께 적으면(`{"W-FSI3D-SQUEEZED-CELLS": "..."}`) 확인한 것으로 봅니다.
- **`W-FSI3D-THIN-SOLID`**(풀이 전, `solid_regions`에서): 엔진의 척도(`thin_cell_ratio_3d`, 대략 셀 길이 / 두께)로 엔진의
  기준(`THIN_CELL_RATIO`, 4.5)보다 납작한 고체 사면체입니다. 이런 P2 사면체는 굽힘에서 잠깁니다. 고정한 판에 그 한 층을
  쓰면 판 처짐의 0.80(척도 6.3)과 0.03(척도 50)에 그쳤습니다. 같은 고체에 대한 엔진 자신의 경고는 진단을 하나 더 만들지
  않습니다. 요약의 `mesh`가 척도(`thin_cell_ratio`)와 두께가 사면체 하나인 영역(`thin_solid_regions`)을 주며, 후자만으로는
  경고하지 않습니다.

## 진행 파일

`simcase.fsi3d.run(document, progress=folder)`는 실행하는 동안 다음을 씁니다.
- `status.json`: `running`, `solved`, 또는 거부 코드·경로·메시지를 담은 `failed`;
- `coupling.jsonl`: 연성 반복마다 한 줄이며, 바로 디스크에 씁니다;
- `load_step_<k>.npz`: 수렴한 하중 단계마다의 상태.

멈춘 실행은 이것들을 남기고 결과는 남기지 않습니다. 그 폴더의 상위 폴더에 결과를 `save`하면, 결과를 다 쓴 뒤 진행
폴더를 지웁니다. `simcase run doc.json -o out`은 `out/progress/`에 씁니다. `simcase.run(doc, on_event=...)`은
반복마다 `coupling_iteration` 이벤트를 보냅니다. 다시 시작하기는 없습니다. 엔진이 시작 상태를 받지 않기 때문입니다.

## 거부

거부 목록은 [영어 원문](../../../../../packages/simcase/fsi3d.md#refused)에 있습니다. 메시한 뒤 풀이 전에 거부하는
것에는 고체 영역이 유체를 여러 부분으로 나누는 경우(3D 유동 풀이기는 연결된 유체 하나를 풉니다; 방마다 문서가 따로
필요), 유체 면이 없는 `force_boundaries` 이름(`E-SELECTION-UNKNOWN`), 공유 P2 점에서 서로 다른 0이 아닌 두 처방 속도가
있습니다. 수렴하지 않는 연성, 뒤집힌
사면체, 유동이나 고체의 실패는 physics 항목에서 `E-DOMAIN`이며, 진행 파일 말고는 아무것도 쓰지 않습니다.

## 검증

기준은 2026-12-23 코드보다 먼저 등록했고, 같은 날 개정 한 번이 있습니다. 시험은 `tests/simcase/test_fsi3d.py`에
있습니다.
- K1: 엔진 배열과 이력이 모두 바이트 단위로 같습니다. `"gmres"`의 층 예제(정지 유체)도 같고 K3 (a)의 닫힌 해와 2.1e-13입니다(3D 유동 풀이기가 연속 방정식을 운동량의 속도 척도로 재기 전에는 E-DOMAIN으로 거부됨).
- K2: 리히터 판을 L1 크기 문서(유동 미지수 25,503)로 풀고 쌍포물선 유입을 엔진에 넘겼습니다. 엔진 자신의 L1 결과
  대비 u_x(A) +2.38 %, 항력 −0.44 %(힘이 잔차를 모으던 나중 점검 L1 전에는 −0.39 %)로, 기준 5 % 안입니다.
- K3 (a): 유체 층 아래 블록의 닫힌 해 대비 오차가 ν 0.3에서 4.4e-14, ν 0.49에서 1.1e-13입니다.
- K3 (b): K2에서 F1–F4가 0, 1.4e-14, 1.0e-11, 2.0e-11입니다.
- K4–K11과 G는 충족했습니다. 표는 [영어 원문](../../../../../packages/simcase/fsi3d.md#validation)에 있습니다.

### 나중 점검

첫 판에 대한 독립 점검 뒤, 그것이 시험하는 수정 전인 2026-12-23에 등록했습니다. 각 시험은 수정 전에 실패했고, 그때 값을
괄호 안에 적습니다.

| 점검 | 기준 | 측정 | 판정 |
|---|---|---|---|
| L1 (a): 단단한 바닥 위 정사각 덕트 (0, 4) × (0, 1) × (0, 1) m, 유입면 700 Pa, 유출 열림, 덮개와 옆면 점착, 셀 0.5 m | `interface`의 `force_boundaries`가 `fluid_interface_force`의 합과 1e-12 안 | 0(수정 전: x에서 153.66 N 대비 119.59 N; 0.25 m에서 168.73 대비 145.52 N) | 충족 |
| L1 (b): 같은 덕트, 셀 0.5와 0.25 m | 각 벽의 x 힘이 p A / 4 = 175 N의 1 % 안 | 0.5 m: 바닥 153.66 N(−12.2 %), 덮개 175.46 N(+0.26 %), 옆면 167.43과 167.30 N(−4.3 %); 0.25 m: 168.73(−3.6 %), 174.25(−0.43 %), 172.20과 171.83 N(−1.6 %, −1.8 %) | **등록, 미충족**(바닥과 옆면) |
| L1, 사후: 옆면이 대칭면인 폭 0.5 m 채널, 나머지는 같음, 셀 0.5 m | 바닥과 덮개가 함께 p A에서 ∫ρ(u·∇)u dx를 뺀 힘을 p A의 1e-3 안으로 짊어짐 | 2.0e-7(수정 전: 345.4 N 중 287.0 N) | 충족 |
| L3: 유체 옆면의 p = 1000 Pa로 벌어지는 두 블록 사이의 정지 유체 층(경계면 합력 0) | F1 ≤ 1e-10, F2 ≤ 1e-9, F4 ≤ 1e-8, `W-FSI3D-BALANCE` 없음; 경계면 u_z가 구속 압축의 1e-6 안 | F2 3.5e-16, F4 7.3e-17; u_z 4.5e-14(수정 전, 합력으로 나눔: F2 3.91, F4 0.809와 경고) | 충족 |
| L5: 블록 두께 0.05 m, 셀 0.5 m인 층 예제(척도 8.45) | 풀이 전 척도와 함께 `W-FSI3D-THIN-SOLID`; 층(2.65)과 판(3.55) 예제는 경고 없음 | 등록대로(수정 전: 얇은 블록과 판 예제에 정보 `I-FSI3D-THIN-SOLID` "굽힘은 표현됨", 실행에서는 엔진 경고가 `W-FSI3D-ENGINE`) | 충족 |
| L4: `W-FSI3D-BALANCE`(패치로 F1을 올림)와 `W-FSI3D-SQUEEZED-CELLS`(엔진의 기준을 가장 작은 부피비 위로 패치)가 있는 층 예제의 `simcase run --strict` | 종료 코드 3; 층 예제 자체와 받아들인 경고는 0 | 등록대로(수정 전: 어느 경고에서나 0) | 충족 |
| L6 (a): 고체 벽 층이 가르는 두 유체 방 | 풀이 전 `solid_regions`에서 이유와 함께 거부 | E-CONTRACT, "the fluid falls into 2 separate parts"(수정 전: 엔진 안 유동 풀이기의 "the mesh must be connected"뿐) | 충족 |
| L6 (b): 유입면을 벽보다 먼저 쓴 판 예제 | 예제(벽 먼저)와 같은 바이트 | 같음(수정 전: F_x +21.8 %, u_x(A) +20.3 %; 가장자리 절점 수정 전 엔진에서도 F_x +21.8 %) | 충족 |
| L6 (c): 유체 면이 없는 `force_boundaries` 이름(층의 밑면) | 풀이 전 거부 | 그 경로에서 E-SELECTION-UNKNOWN(수정 전: 힘이 null) | 충족 |
| L2: L1의 덕트, 셀 0.5 m | F4 ≤ 1e-8, `W-FSI3D-BALANCE` 없음 | 1.0e-15(수정 전: 0.167, 유입면 가장자리의 견인력 하중을 두 번 셈) | 충족 |

덕트의 벽은 네 모서리에서 만납니다. 그곳에서 각 벽의 힘은 다른 벽의 이산 견인력을 빼는데, 두 몫의 합이 그곳 잔차와 같지
않습니다. 셀 0.5 m에서 네 벽은 p A에서 운동량 유속을 뺀 697.8 N 중 663.8 N을, 0.25 m에서는 696.1 N 중 687.0 N을
짊어집니다. 차이는 셀과 함께 줄어듭니다(34 N, 다음 9.1 N). 옆면이 대칭면인 채널에서는 만나는 벽이 없고 균형이
닫힙니다(2.0e-7).

## 한계

- 유체 재료와 고체 재료가 하나씩이고, 물성은 상수이며, 정상 상태만 풉니다.
- 경계값은 상수입니다. 포물선 유입 같은 분포는 쓸 수 없습니다.
- 정상 상태의 안정성은 확인하지 않습니다.
- 엔진의 한계가 그대로 적용됩니다([galerkin.fsi3d](../galerkin/fsi3d.md)).
