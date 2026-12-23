# CAD 문서 버전 11: 선형 구조와 열에서 구조로

[English](../../../../../packages/simcase/cad_document_v11.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 10](cad_document_v10.md) · [버전 6](cad_document_v6.md) · [버전 12](cad_document_v12.md)

**상태: 계약, 구현됨.** 이 문서는 Studio CAD 6단계의 둘째 부분(6b), 곧 버전 10이 만들 수 있는 모든 모델의
정적 선형 탄성과, 열 풀이의 온도를 거기에 넘기는 단방향 연성(열응력)의 계약입니다. 재료, 면 선택, 메시,
스터디, 실행 작업은 버전 10의 것을 그대로 씁니다. Studio와 CAD 작업기는 버전 11을 읽고 검사하며 현재 버전으로
올립니다. [구조 인수 코퍼스](cad_structure_acceptance.md)에 등록한 22건 가운데 21건이 연결되어 돌며, RF8은
14절의 반올림 바닥이 정해질 때까지 등록 상태로 남습니다. 나중에 계약을 고칠 수 있습니다. 고치는 변경은 이 문서와 영어 문서, 영향을 받는 시험을 함께 고칩니다.

버전 11은 [버전 10](cad_document_v10.md)을 넓힙니다. 이 문서가 다시 적지 않은 규칙은 버전 10의 해당 절이
그대로 적용되며, 그것을 거쳐 버전 9부터 4까지도 적용됩니다. 버전 11이 더하는 것:

- 탄성 재료 속성: `young_modulus`, `poisson_ratio`, `thermal_expansion`;
- 스터디 종류 둘: `structural`(구조 조건 아래 정적 선형 탄성)과 `thermo_structural`(같은 풀이에, 같은
  실행의 열 풀이가 주는 온도장의 열변형을 하중으로 더함. 열 풀이는 정상 열, 또는 이름으로 가리킨 과도 열이나
  줄 스터디의 끝 시각);
- **구조** 조건 범주: `fixed`, `displacement`, `symmetry`, `pressure`, `force`;
- 움직이거나 돌 수 있는 모델의 거부, 그리고 변위·von Mises·주응력 장, 반력 합, 힘 균형, 일 검사를 담은
  결과 기록 `cad-structural-v1`.

큰 변형, 바디 사이 접촉, 소성, 직교 이방성 재료, 체적력(중력), 면이나 시간에 따라 바뀌는 하중, 동역학(모드,
과도), 좌굴, 양방향 연성(변형이 열 풀이를 바꿈), 볼트 예압은 이 버전에 없습니다(14절).

**새 버전인 이유.** 버전 10 읽기는 모든 단계에서 모르는 키를 거부합니다. 탄성 속성, 스터디 종류, 조건
종류는 새 키와 값이므로, 이를 쓴 버전 10 파일은 이미 있는 모든 버전 10 읽기가 거부하고, 버전 10이 착지한
뒤에는 그 뜻을 조용히 바꿀 수 없습니다(6a단계가 6b보다 먼저 착지합니다). 버전 11 파일은 버전 10 읽기에서
`CAD_VERSION_NEWER`로 거부됩니다. 버전 10에서 올리기는 버전만 바꿉니다.

## 1. 문서

```json
{
  "format": "openphysics-cad",
  "version": 11,
  "name": "Bracket",
  "unit": "mm",
  "next_id": 14,
  "files": [],
  "workplanes": [],
  "commands": [
    {"op": "sketch", "id": "sketch1", "plane": "XY", "points": [], "lines": [], "arcs": [],
     "circles": [], "constraints": []},
    {"op": "extrude", "id": "extrude2", "sketch": "sketch1", "body": "body3", "operation": "new",
     "depth": 10, "flip": false}
  ],
  "materials": [
    {"id": "mat4", "name": "Aluminium", "thermal_conductivity": 167, "density": 2700,
     "specific_heat": 896, "young_modulus": 69000000000, "poisson_ratio": 0.33,
     "thermal_expansion": 0.0000231}
  ],
  "bodies": [{"body": "body3", "material": "mat4"}],
  "interfaces": [],
  "conditions": [
    {"id": "bc5", "kind": "fixed", "faces": ["body3/extrude2/sketch1/side/left"], "unresolved": []},
    {"id": "bc6", "kind": "force", "fx": 0, "fy": -500, "fz": 0,
     "faces": ["body3/extrude2/sketch1/side/right"], "unresolved": []},
    {"id": "bc7", "kind": "fixed_temperature", "kelvin": 373.15,
     "faces": ["body3/extrude2/sketch1/side/left"], "unresolved": []},
    {"id": "bc8", "kind": "convection", "coefficient": 20, "ambient_kelvin": 293.15,
     "faces": ["body3/extrude2/sketch1/side/top"], "unresolved": []},
    {"id": "bc9", "kind": "symmetry", "faces": ["body3/extrude2/sketch1/start"], "unresolved": []}
  ],
  "studies": [
    {"id": "study10", "name": "Tip load", "kind": "structural"},
    {"id": "study11", "name": "Hot wall", "kind": "thermo_structural", "reference_kelvin": 293.15},
    {"id": "study12", "name": "Warm-up", "kind": "transient_heat", "initial_kelvin": 293.15,
     "time": {"end_s": 120, "steps": 60, "save_every": 10}},
    {"id": "study13", "name": "Stress after warm-up", "kind": "thermo_structural",
     "reference_kelvin": 293.15, "heat": "study12"}
  ]
}
```

스케치는 줄여 적었습니다(옆면이 `bottom`, `right`, `top`, `left`인 100 × 20 mm 직사각형을 10 mm 돌출).
왼쪽 면은 고정되고 373.15 K로 유지됩니다. 500 N 하중이 오른쪽 면을 아래로 당기고, `start` 캡은 모델의
대칭면 위에 있습니다. `study10`은 끝 하중을 풀고, `study11`은 열 조건의 정상 온도와 그 온도가 끝 하중과
함께 만드는 응력을 풀며, `study13`은 `study12`의 데우기와 그 끝 온도의 응력을 풉니다.

키는 보인 순서로 씁니다. 읽기는 버전 10처럼 모든 단계에서 모르는 키를 거부합니다.

## 2. 식별자

버전 10 2절이 적용됩니다.

## 3. 단위

버전 10 3절이 적용됩니다. 물리값은 고정 SI 단위이며, 다른 모든 길이처럼 문서 단위의 길이인 정한 변위만
예외입니다. 새 필드:

| 필드 | 단위 | 범위 |
|---|---|---|
| `young_modulus` | Pa | (0, 10¹³] |
| `poisson_ratio` | 1 | [0, 0.5) |
| `thermal_expansion` | 1/K | [−10⁻⁴, 10⁻³] |
| `reference_kelvin` | K | [1, 2000] |
| `dx`, `dy`, `dz`(변위) | 문서 단위 | 변환 뒤 크기 10⁶ mm 이하, 0 허용 |
| `pa`(압력) | Pa, 고체 안쪽으로 미는 쪽이 양 | [−10¹⁰, 10¹⁰] |
| `fx`, `fy`, `fz`(힘) | N | [−10⁹, 10⁹] |

단위를 바꾸면 이 문서의 것 가운데 `dx`, `dy`, `dz`만 바뀝니다. galerkin이 받는 음의 푸아송 비는 뺍니다.
등록된 재료 가운데 필요한 것이 없고, 입력 실수를 감춥니다.

## 4. 재료

`materials` 항목은 버전 10 속성 뒤에 `young_modulus`, `poisson_ratio`, `thermal_expansion`을 이 순서의
선택 키로 받습니다. 구조 풀이는 모든 바디의 재료에 `young_modulus`와 `poisson_ratio`가 필요하고,
`thermo_structural` 풀이는 `thermal_expansion`도 필요하며, 그 열 풀이는 버전 10이 그 종류의 열 풀이에
필요하다고 한 것이 필요합니다.

## 5. 스터디

버전 11은 종류 둘을 더합니다.

| 종류 | `id`, `name`, `kind` 다음 필드 | 푸는 것 |
|---|---|---|
| `structural` | — | 구조 조건 아래 정적 선형 탄성 |
| `thermo_structural` | `reference_kelvin`, 선택으로 `heat` | 열 풀이, 그다음 구조 조건과 열변형 `thermal_expansion × (T − reference_kelvin)` 아래 정적 선형 탄성 |

- `reference_kelvin`은 모델 전체의 무응력 온도입니다.
- `heat`가 없으면 온도는 열 조건의 정상 열(버전 6 풀이)입니다. `heat`가 있으면 문서의 `transient_heat`나
  `joule` 스터디를 가리키며, 실행이 그것을 먼저 풉니다. 하중은 그 스터디의 `t_end` 온도(과도)나 정상
  온도(정상 줄)입니다. 그런 스터디를 가리키지 않는 `heat`는 그 필드에서 `CAD_ID_UNKNOWN`이고, 다른 종류의
  스터디를 가리키면 `CAD_SCHEMA`입니다. `heat`가 가리키는 스터디는 지울 수 없습니다(`/studies/<i>`에서
  `params` `{study, dependents}`의 `CAD_FEATURE_IN_USE`).
- `structural` 스터디는 구조 조건만 읽고, `thermo_structural` 스터디는 그것과 그 열 풀이가 읽는 조건을
  읽습니다.

## 6. 조건

버전 11은 **구조** 범주를 더합니다.

| 종류 | 값 필드 | 뜻 |
|---|---|---|
| `fixed` | — | 면의 노출된 부분에서 변위 성분이 모두 0 |
| `displacement` | `dx`, `dy`, `dz` 가운데 하나에서 셋 | 그 성분을 정함(전역 축), 나머지는 자유 |
| `symmetry` | — | 면에 수직인 변위가 0. 면은 평면이고 x, y, z 가운데 하나에 수직이어야 함 |
| `pressure` | `pa` | 노출된 부분의 고른 압력, 고체 안쪽이 양 |
| `force` | `fx`, `fy`, `fz` | 면의 노출 면적에 고르게 나눈 총힘 |

구조 조건이 없는 면은 자유(견인력 없음)입니다. 한 면에는 열, 전기, 메시 크기 조건 곁에 구조 조건 하나를 둘
수 있습니다.

- **지지와 하중.** `fixed`, `displacement`, `symmetry`는 **지지**, `pressure`와 `force`는 **하중**입니다.
- **만나는 지지.** 노출된 부분이 만나는(버전 6 8절의 절점 분리 뒤) 두 지지가 공유 절점에서 한 변위 성분에
  서로 다른 값을 정하면, 구조 풀이에서 `CAD_CONDITION_CONFLICT`와 `params.faces`로 거부합니다. 값이 맞는
  만나는 지지(`fixed` 둘, 또는 `fixed`와 `symmetry`)는 허용합니다.
- **대칭 면.** `symmetry` 면은 구조 풀이에서 `CAD_CONDITION_SYMMETRY`와 `params` `{face, reason}`으로
  거부합니다. 작업기 면 표의 면이 `plane`이 아니면 `reason` `not_planar`, 노출된 부분의 절점이 모델 크기의 10⁻⁹
  안에서 x, y, z 가운데 한 좌표를 모두 같이 갖지 않으면 `not_axis_aligned`입니다(축은 PLC 면 조각의 면적
  가중 법선으로 고르며, 작업기는 축에 수직인 평면 면의 점을 그 평면 위에 정확히 둠). galerkin은 직교 좌표 성분만 정하므로 기운 평면에 수직인
  지지는 정확히 둘 수 없으며, 그런 지지는 나중 버전으로 둡니다.
- **면 따라가기**와 **막기**는 버전 6 6절의 것입니다. 노출된 부분이 없는 면의 구조 조건은
  `CAD_CONDITION_INTERFACE`입니다.

## 7. 편집 연산과 실행 취소

버전 10 7절이 새 키에도 똑같이 적용됩니다. `setMaterialProperty`는 탄성 속성 셋을 받고, `applyCondition`,
`replaceCondition`, `removeConditionFaces`는 구조 범주를 받으며(`displacement` 조건은 준 성분만 씀),
`addStudy`와 `editStudy`는 새 종류와 `reference_kelvin`, `heat`를 받습니다. 단위를 바꾸면 `dx`, `dy`, `dz`가
바뀝니다.

## 8. 메시

버전 10 8절이 적용됩니다. 보관한 메시 하나가 모든 스터디에 쓰입니다. 사면체는 선형(P1)이고 응력은 사면체마다
일정합니다.

## 9. 풀이

**거부 순서.** 문서 검사 뒤에 구조 실행은 다음을 검사하며, 각각 문서 순서로 첫 항목을 알립니다.

1. `thermo_structural`이면 버전 10 9절 1–6단계의 열 풀이 검사;
2. 구조 조건의 `CAD_UNRESOLVED`, `CAD_MESH_UNSUPPORTED`, `CAD_CONDITION_INTERFACE`;
3. 만나는 지지의 `CAD_CONDITION_CONFLICT`;
4. `CAD_MATERIAL_MISSING`, 그다음 `young_modulus`, `poisson_ratio`, `thermo_structural`이면
   `thermal_expansion`의 `CAD_MATERIAL_PROPERTY`;
5. 지지의 노출 면이 없는 **구조 묶음**(붙은 접촉 면적으로 이어진 바디)은 `reason` `none`과 `params.bodies`의
   `CAD_STRUCTURE_ANCHOR`. 맞닿았지만 붙지 않은 바디는 서로 다른 묶음이며 각자 지지가 필요함;
6. `CAD_CONDITION_SYMMETRY`(면 표와 PLC로);
7. `CAD_MESH_LIMIT`, 메시, `CAD_MESH_QUALITY`;
8. 열 풀이(`thermo_structural`), 그다음 탄성 풀이: 메시의 연결된 부분의 지지가 강체 운동 여섯을 다 묶지
   못하면(대칭면 하나뿐, 한 선 위의 지지) `reason` `rigid`, `params.bodies`, `params.free`의
   `CAD_STRUCTURE_ANCHOR`, 10절의 검사에 실패하면 `reason` `balance`의 `CAD_STRUCTURE`.

**자유 운동.** `params.free`는 그 부분의 지지가 자유롭게 남기는 강체 운동을, 여섯 운동(x, y, z 방향 병진과
그 부분의 중심(mm)을 지나는 x, y, z축 회전) 위 제약의 영공간 기저로 적습니다. tx, ty, tz, rx, ry, rz 순서의
행 사다리꼴로 줄이고 정규화합니다. 운동마다 `{"kind": "translation", "axis": "x" | "y" | "z"}`,
`{"kind": "rotation", "axis": "x" | "y" | "z", "point_mm": [x, y, z]}`(그 점을 지나고 축에 평행한 선 둘레
회전)이고, 둘로 쓸 수 없는 조합(기운 축 둘레 회전, 나사 운동)은 길이 1로 정규화한
`{"kind": "other", "rotation": [ωx, ωy, ωz], "translation_mm": [x, y, z]}`입니다. 대칭면 z = 0 하나만
있으면 `tx`, `ty`, 그리고 면 위 한 점을 지나는 z축 회전이 남고, 한 선 위의 지지는 그 선 둘레 회전을
남깁니다. Studio는 종류와 축을 말하며 `point_mm`은 골라서 보입니다. `reason` `none` 거부에는 `free`가
없습니다(여섯 운동이 다 자유).

**방정식.** 모든 바디에서 `div σ = 0`, `σ = C(ε(u) − α (T − T_ref) I)`입니다. C는 바디의 `young_modulus`와
`poisson_ratio`로 정한 등방성 강성, α는 `thermal_expansion`(`structural` 스터디에서는 0), T는 열 풀이의 온도,
`T_ref`는 스터디의 `reference_kelvin`입니다. P1 메시에서 사면체의 열변형은 네 절점 온도의 평균을 써서
`σ_e = C(ε_e − α (T̄_e − T_ref) I)`이며, galerkin이 이렇게 계산하고 기록의 응력도 이것입니다. 지지는 노출 면의 절점에서 그 성분을 정하고, 하중은 노출 면에
견인력을 주며, 다른 모든 면과 떨어진 쌍의 가려진 부분은 견인력이 없습니다. 붙은 접촉은 변위를 공유하고(절점
하나), 떨어진 쌍은 아무것도 전하지 않으므로, 맞닿은 떨어진 바디는 하중 아래 겹칠 수 있습니다(이 버전에 접촉
없음). 그런 실행은 거부하지 않습니다. 기록이 떨어진 쌍마다 겹침을 알리고(10절), Studio는 실행 전과 결과에
그 사실을 보입니다.

**하중.** `pressure`는 견인력 `−pa · n`(n은 바깥 법선)이며 P1 면에서 정확합니다. `force`는 견인력 `F / A`이고,
A는 메시 위 조건 면의 노출 면적이므로 가한 힘의 합이 정확히 F입니다.

**엔진 연결.** 버전 10처럼 Studio는 simcase 공개 API로만 엔진에 닿으며, 문서 수준의 `solve_elasticity3d`와
`solve_thermoelastic3d`(형식 0.3 문서)는 쓰지 않습니다. 갈래 C가 `solve_steady_heat3d` 곁에 메시 수준
감싸기를 더합니다.

- `solve_linear_elastic3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None,
  temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)`: galerkin의
  `elasticity3d.solve_elasticity_3d`, 온도가 주어지면 `thermoelasticity3d.solve_thermoelasticity_3d`.
  `(solution, solver_version)`을 돌려줍니다. 풀기 전에 galerkin처럼 메시의 연결된 부분마다 정한 성분이 강체
  운동 여섯을 모두 묶는지 검사하고, 묶지 못하면 `bodies`(그 부분의 영역 이름. galerkin 자신의 문구는 내부
  성분 번호만 말함)가 있는 `ValueError`를 냅니다. 풀고 나서는 10절의 힘 균형과 일을 검사하고, 실패하면
  `balance_error`가 있는 `ValueError`를 냅니다. 이 버전에는 체적력이 없으므로 감싸기도 받지 않습니다.

붙은 바디는 버전 6 8절의 절점 분리 뒤 절점을 공유하므로 galerkin의 `bonded_interfaces`는 쓰지 않습니다. 갈래
C가 이 서명을 확인했습니다(최종 꼴은 15절에 적을 수 있음).

## 10. 결과

**기록.** 구조 실행은 버전 10의 기록처럼 `{"result": "cad-structural-v1", "run", "document", "study",
"settings", "mesh_key", "mesh", "versions", "values", "maps", "field", "surface"}`를 저장하며,
`versions`에는 `analysis_adapter`(이 버전부터 2. 표면이 실제로 절점을 바디마다 정점 하나로 나눈 기록은 3이고, 표면이 없는 기록을 포함해 다른 모든 기록은 2이며, 읽는 쪽은 2와 3을 받음)가 있습니다.

**값.** `structural` 스터디의 `values`는 아래 구조 부분이고, `thermo_structural`은 `{"heat", "structure"}`이며
열 부분은 버전 10이 기록하는 대로 그 열 풀이의 값입니다(정상은 `-v3` 값, 과도는 과도 값).

- `reactions_n`: 지지 조건 ID마다 노출 면의 총반력 `[x, y, z]`(N, 지지가 고체에 주는 힘). 절점의 정한 성분은
  각각 그 절점에서 그 성분을 정하는 문서 순서상 첫 지지에 셉니다. 두 지지가 같은 성분을 정하면 앞선 지지가
  갖고, 서로 다른 성분을 정하면(한쪽 `dx`, 다른 쪽 `dy`) 각자 자기 성분을 갖습니다. 모든 지지의 반력 합은
  전체 반력과 같음;
- `loads_n`: 하중 조건 ID마다 가한 총힘 `[x, y, z]`(N);
- `force_balance_n`: 모든 반력과 하중의 합 `[x, y, z]`, 풀이기 정밀도 안에서 0(이 버전에 체적력 없음);
- `load_time_s`(`thermo_structural`만): 그 온도가 구조에 하중을 주는 열 풀이의 시각. 과도는 `t_end`, 정상은
  `null`;
- `thermal_force_n`과 `thermal_work_j`(`thermo_structural`만): 아래 검사를 위한 열하중의 크기.
  `thermal_force_n`은 사면체 e와 그 절점 a 위 `Σ_e Σ_a V_e |C ε_th,e · ∇N_a|`(열변형이 만드는 절점 힘의 크기),
  `thermal_work_j`는 `Σ_e V_e |C ε_th,e : ε_e|`(열응력이 전체 변형률에 하는 일의 크기);
- `overlaps`: 맞닿은 떨어진 쌍마다 그 접촉 태그(버전 10처럼 `"~a|b"`)로 `{"max_overlap_mm"}`. 풀이 뒤
  그 쌍의 겹친 절점들(버전 6 8절의 절점 나누기가 한 점에 두는 두 절점) 위 `max(0, −(u_b − u_a) · n_a)`의
  최대(n_a는 그 절점에서 바디 a의 바깥 법선으로, 둘레 a 삼각형 법선의 면적 가중 평균), 쌍이 떨어지면 0;
- `bodies`: 바디마다 `volume_mm3`, `max_displacement_mm`(절점 변위 크기의 최대), `max_von_mises_pa`,
  `min_principal_pa`, `max_principal_pa`(사면체 위), 그리고 `structural` 스터디에서만 `strain_energy_j`
  (`½ ∫ σ : ε dV`. `stress_work_j`와 같은 요소 응력으로 구하므로 따로 검사가 되지는 않으며, 보이기 위해
  둠);
- `load_work_j`: 절점 위 `Σ (f_applied + f_reaction) · u`, ½ 없이. 가한 힘은 조건의 하중이며 열변형을 담지
  않음;
- `stress_work_j`: 물리 응력 `C(ε − ε_th)`인 σ와 전체 변형률 ε의 `∫ σ : ε(u) dV`이며, P1 사면체에서
  `Σ V_e σ_e : ε_e`로 정확함. `load_work_j`와 같고(해 자신으로 시험한 이산 평형. 0이 아닌 정한 변위와
  `thermo_structural` 스터디에서도 성립하며, 이때 음수일 수 있음), `structural` 스터디에서는
  `strain_energy_j` 합의 두 배와도 같음(클라페롱). 갈래 C가 두 재료 메시에서 두 등식을 10⁻¹²보다 좋게
  측정했음. galerkin 반복 풀이로 절점 35,721개(자유 성분 약 105,000개)의 상자에서는 일 차이가
  3.6·10⁻¹²(탄성)과 4.3·10⁻¹¹(열탄성), 힘 평형이 7.7·10⁻¹³과 1.4·10⁻¹³이었고, 열탄성 일 차이는 메시와
  함께 자람.

**장.** `field`는 버전 10처럼 메시를 담고 `displacement_m`(절점마다 수 셋), `von_mises_pa`와
`principal_stress_pa`(사면체마다 수 하나와 셋, 주응력은 내림차순), `thermo_structural`이면
`temperature_k`(하중, 절점 배열 하나)를 더합니다. `surface`는 `displacement`(정점마다 m 단위 수
셋, 표면 온도처럼 32비트 부동소수로 묶음. 변형 보기는 `positions`에 배율 × `displacement`를 더해 그림),
`von_mises`, `principal_max`, `principal_min`(정점마다 Pa, 절점 둘레에서 그 바디의 사면체의 부피 가중 평균)과 이 정점 값의 범위
`von_mises_min`, `von_mises_max`, `principal_min_min`, `principal_max_max`(`{"value", "unit": "Pa"}`)를
더합니다. 응력은 접합된 접촉을 건너며 뛰므로, 구조 기록에서 여러 바디의 드러난 면이 함께 쓰는 절점(접촉의 테두리)은
각 바디의 표면 정점 하나씩입니다. 위치, 변위, 온도는 같고 응력은 저마다 제 바디의 것이며, 각 삼각형은 제 바디의 정점을
가집니다. 그래서 표면의 정점은 메시의 절점보다 많을 수 있습니다(그런 기록에서만). `analysis_adapter` 2인 기록은 거기에 정점 하나를
가지며 그 둘레 모든 바디의 사면체 평균을 씁니다. 그리고 `thermo_structural`이면 `temperature`(배열 하나: `load_time_s`의 하중)와 그 `temperature_min`,
`temperature_max`도 더합니다.

**검사.** `force_balance_n`의 어느 성분이 힘 척도의 10⁻⁹를 넘거나, `stress_work_j`와 `load_work_j`가 일
척도의 10⁻⁹보다 더 다르면, 풀이에서 `reason` `balance`와 `params.error_rel`의 비율로
`CAD_STRUCTURE` 거부합니다. 힘 척도는 반력과 하중 크기의 합에 `thermal_force_n`을 더한 것이고, 일 척도는
`|stress_work_j|`, `|load_work_j|`, `thermal_work_j` 가운데 가장 큰 것입니다. 열변형이 없으면 더한 항은 0이고,
있으면 정확해가 무응력인 실행(자유롭게 가열한 막대: 반력, 하중, 일이 모두 반올림 수준)이 반올림만으로
거부되지 않게 합니다. galerkin 자체 잔차 검사가 `|K||u| + |f|`로 척도를 잡는 것과 같습니다. 10⁻⁹ 문턱은
E의 사례 EL3, EL7, TE4의 등록된 모든 메시에서 갈래 C가 잰 값으로 정합니다. 힘이나 일 비율이 1.5·10⁻¹¹을
넘는 실행이 없고(가장 큰 것은 h 4 mm의 EL3 일), 가장 고운 메시(h 0.5 mm의 TE4, 절점 24,309개와 사면체
112,414개)에서 힘 2.8·10⁻¹⁷, 일 9.7·10⁻¹⁴로 여유가 최소 67배입니다(차이는 강성의 조건수 곱하기 반올림
단위만큼 자람). 읽기는 같은 관계(`structural`이면 `stress_work_j = 2 Σ strain_energy_j`도),
기록의 필드, `reactions_n`과 `loads_n`이 문서의 지지와 하중을 정확히 가리키는지를 검사합니다.

**실행과 이력.** 실행은 버전 10 10절처럼 작업이며 단계는 `mesh`, `heat`(`thermo_structural`), `structure`
입니다. `heat`가 가리키는 과도 열 풀이에는 버전 10의 크기 한도가 적용됩니다. 기록의 현재 여부는 버전 10
규칙을 따르며, 구조 스터디는 구조 조건, 탄성 속성, `thermo_structural`이면 그 열 풀이가 읽는 모든 것을
읽습니다. `cadRecordView`가 이를 따릅니다.

## 11. 거부 코드

버전 10의 코드가 적용됩니다. 새 코드와 바뀐 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_STRUCTURE_ANCHOR` | 움직이거나 돌 수 있는 구조 묶음. `params` `{reason, bodies}`, `reason`은 `none`(지지 없음)이나 `rigid`(강체 운동을 자유롭게 남기는 지지, `free`와 함께, 9절) |
| `CAD_STRUCTURE` | 탄성 풀이 실패. `params.reason` `balance`이면 `params.error_rel`이 실패한 힘이나 일 비율(10⁻⁹ 초과 시 거부) |
| `CAD_CONDITION_SYMMETRY` | 정확히 둘 수 없는 대칭 면. `params` `{face, reason}`, `reason`은 `not_planar`나 `not_axis_aligned` |
| `CAD_MATERIAL_PROPERTY` | `young_modulus`, `poisson_ratio`, `thermal_expansion`에도 씀 |
| `CAD_CONDITION_CONFLICT` | 한 성분에 서로 다른 값을 정하는 만나는 지지에도 씀 |
| `CAD_FEATURE_IN_USE` | `thermo_structural` 스터디의 `heat`가 가리키는 스터디를 지울 때에도 씀. `params` `{study, dependents}` |

## 12. 호환성

- **읽기.** 읽기는 버전 1–11을 받습니다. 버전 10 파일은 먼저 버전 10 문법으로 검사하고, 그다음 버전만 11이
  됩니다.
- **저장**은 버전 11을 씁니다. 버전 10 기록(`cad-steady-heat-v3`과 스터디 기록 셋)은 뜻이 그대로이며, 그
  읽기는 버전 10이나 11의 문서를 품은 것을 받습니다.
- **이전 Studio**는 버전 10까지 읽고 버전 11을 `CAD_VERSION_NEWER`로 거부합니다.
- **작업기.** 프로토콜 8과 PLC는 그대로입니다(면 표의 `surface`가 이미 평면 면을 알리고, 대칭 법선은 메시의
  삼각형에서 얻음).

## 13. 누가 무엇을 바꾸는가

| 갈래 | 맡는 것 | 내놓는 것 |
|---|---|---|
| A — 스키마와 편집 | 버전 10과 같음 | Studio와 작업기의 버전 11 읽기, 검사, 저장; 올리기; 3–7절; 10절의 기록 읽기와 새 종류의 `cadRecordView` |
| B — 작업기 | `document.rs` 밖의 `tools/studio_cad/` | 바꿀 것 없음으로 봄. B는 지지와 하중이 열 조건처럼 작업기의 면에 닿는지 검토합니다 |
| C — 풀이 | `cad_study.py`, 새 감싸기 | 거부 순서; 메시 위 지지, 하중, 대칭; 탄성과 열탄성 풀이; 반력, 하중, 에너지, 응력 장; 기록과 그 검사; 작업의 새 단계 |
| D — Studio | 버전 10과 같음 | 탄성 속성; 면의 구조 조건(`displacement`의 성분 선택과 힘 벡터); 새 스터디 종류와 `heat`; 결과: 배율이 있는 변형 보기, von Mises와 주응력 지도, 지지별 반력, 균형과 일 검사 표시; 새 거부를 영어와 한국어로 |
| E — 인수 | 6b단계 코퍼스 | 독립 값을 가진 사례: 인장 막대(δ = FL/(EA)), 외팔보 끝 처짐(전단 보정한 오일러–베르누이, 수렴), 구멍 뚫린 판(Kirsch, 응력 집중 3), 내압 받는 두꺼운 원통(Lamé), 고르게 데운 자유 막대(응력 없음, δ = αLΔT), 고르게 데운 양끝 고정 막대(σ = −EαΔT), 이종 재료 띠(Timoshenko), 전체와 같은 대칭 절반, 패치 시험, 6a단계 평판 온도를 받는 열구조 평판, ν = 0.49의 Lamé, 11절의 거부, 메시 수렴 |

## 14. 검토 질문과 답

- **Q1 (E) 기준 문제와 허용오차.** 답함: 13절의 집합을 유지합니다. P1에서 정확(10⁻⁹): 인장 막대, 자유·구속
  가열 막대(장이 선형이도록 축 방향만의 지지, 곧 성분 하나의 `displacement`), 그리고 패치 시험(선형 장에서
  온 경계를 안쪽에서 재현). 수렴으로: Lamé와 Kirsch(Heywood의 유한 폭 계수). 저장한 2차 값과 이론과의
  비교로: 외팔보와 이종 재료 띠(P1은 굽힘에서 뻣뻣함). 그리고 6a단계 평판의 끝 온도를 하중으로 받는
  `thermo_structural` 사례, P1의 체적 잠김을 등록할 ν = 0.49의 Lamé. 8절은 P1을 유지합니다.
- **Q2 (C) 감싸기.** 답함: 체적력 없는 9절의 서명. 바디 이름을 알리려고 감싸기가 강체 운동을 직접 검사하고,
  균형과 일도 검사합니다.
- **Q3 (C, E) 일 검사.** C의 측정으로 답함(10절): 두 등식이 10⁻¹²보다 좋게 성립하며, 열탄성 저장 에너지는
  뺍니다. E는 `2 Σ strain_energy_j`가 같은 요소 응력으로는 항등식이고, 가장 고운 메시에서 10⁻⁹가 빠듯할 수
  있다고 짚었습니다. 등록된 모든 메시에서 잰 C의 측정이 문턱을 정하며 여유는 최소 67배입니다(10절).
- **Q4 (D) 변위 성분.** 답함: 성분 하나에서 셋을 가진 조건 하나(면마다 구조 조건 하나). Studio는 빠진 성분을
  자유로 보이고, 셋 다 0이면 `fixed`를 권합니다.
- **Q5 (D) 결과.** 답함: 배율은 Studio의 것이며 저장하지 않습니다(기본은 자동, 화면에 표시). 기본 지도는
  von Mises, 지지별 반력은 크기와 함께. 표면에 D가 요청한 주응력과 범위를 더했습니다(10절).
- **Q6 (B) 대칭 법선.** 답함: 메시로 충분하며, 절점 좌표로 판정합니다(6절). 면 표는 그대로입니다.
- **Q7 (모두) `t_end`의 `heat`만.** 답함: 이 버전에서는 그렇습니다. 기록이 그 시각(`load_time_s`)을 적습니다.
  고른 시각이나 가장 나쁜 시각은 나중으로 둡니다.
- **Q8 (모두) 떨어진 바디.** 답함: 허용하고 알립니다. `overlaps`가 떨어진 쌍마다 가장 큰 겹침을 줍니다. 거부하면
  흔한 조립 모델이 막힙니다.
- **Q9 (E) 푸아송 비 범위.** 답함: 이 버전은 [0, 0.5). 음의 비는 열린 항목으로 남습니다.
- **Q10 (C) 자유로 남은 운동.** 답함: 됩니다. 감싸기가 부분마다 여섯 강체 운동 위로 정한 성분의 제약
  행렬을 galerkin 자체 검사처럼 만들고, 그 영공간 기저를 `params.free`로 줍니다(9절).
- **10절에 대한 C의 노트.** 맞닿은 떨어진 쌍은 0을 포함해 모두 `overlaps`에 적습니다. `load_time_s`는
  `t_end`나 `null`입니다. 열변형은 사면체 평균 온도를 쓰므로(9절) 기록의 응력이 galerkin과 정확히 같습니다.
  가장 고운 것을 포함한 E의 등록 메시에서 잰 C의 측정이 10⁻⁹ 문턱을 정합니다(10절). 검사 척도는 열하중을 포함합니다(C의 제안. 읽기가 같은 검사를 하도록 기록이
  `thermal_force_n`과 `thermal_work_j`를 담음).
- **열린 항목: 정확한 일이 0인 해.** 정한 변위로 강체처럼 옮긴 떨어진 바디(E의 겹침 사례)는 반력, 하중, 일이
  반올림 수준이며 열하중 척도가 이를 덮지 못합니다. 그래서 10절의 상대 검사가 그런 실행을 반올림만으로
  거부합니다(실제 실행에서 하중 일 10⁻¹⁷–10⁻¹⁶ J, 응력 일 10⁻²⁹ J로 `error_rel` 1.0). C는 강체 운동의 반올림을
  상계 `|u|ᵀ|K||u|`(일)와 `|K||u|`(힘)의 1·10⁻¹⁸–5·10⁻¹⁸로 쟀고, galerkin 잔차 검사처럼 이 상계의 10⁻¹⁵배
  바닥을 상대 기준에 더하자고 제안합니다. 하중이 있는 실행에서 이 바닥은 일 검사를 인장에서 일의 10⁻¹¹,
  외팔보에서 최대 10⁻⁹만큼 넓힙니다(10⁻⁹ 기준의 최대 두 배). 결정 대기 중이며, 그때까지 그런 실행은 거부됩니다.

## 15. 구현 노트

갈래들이 착지하면서 A, B, C, D 순서로 더합니다.

- **읽기와 쓰기(A 갈래).** `workspace-cad-schema.mjs`(Studio)와 `tools/studio_cad/document.rs`(작업기)는
  같은 검사와 같은 올리기를 하고, 문서 오류마다 같은 코드, 포인터, `params`를 냅니다
  (`tests/simcase/studio_cad_schema.cjs`, 작업기 대상 포함, 그리고 `tests/simcase/test_studio_cad_upgrade.py`).
  버전 10 파일은 먼저 버전 10 문법으로 검사합니다. 구조 조건은 그 `kind`에서, 구조 스터디는 그 `kind`에서
  `CAD_SCHEMA`이고, 탄성 속성은 모르는 키입니다. 그다음 버전만 바뀝니다.
- **검사 순서.** 탄성 속성은 버전 10 속성 뒤에 그 재료와 함께 형을 봅니다. 구조 조건은 그 종류의 키로 형을
  보며, `dx`, `dy`, `dz`가 하나도 없는 `displacement`는 성분의 형을 본 뒤 조건에서 `CAD_SCHEMA`입니다.
  스터디의 `reference_kelvin`과 `heat`는 줄 규칙 뒤에 형을 봅니다. 범위는 피처, 바디 항목, 조건 뒤에 봅니다.
  탄성 속성은 다른 재료 값과 함께, `dx`, `dy`, `dz`(단위를 거친 mm), `pa`, `fx`, `fy`, `fz`는 조건 값과
  함께 보고, 면의 구조 조건은 자기 범주 안에서 겹침을 봅니다. 그다음 스터디마다 문서 순서로
  `initial_kelvin`, `reference_kelvin`, `heat`(`CAD_ID_UNKNOWN`, 다른 종류의 스터디면 `CAD_SCHEMA`), 시간
  격자를 봅니다.
- **편집(A 갈래).** `setMaterialProperty`는 탄성 속성을 받습니다(버전 10 속성 뒤에 씀).
  `applyCondition`과 `replaceCondition`은 주어진 `displacement` 성분을 `dx`, `dy`, `dz` 순서로 쓰며, 바꾸는
  조건의 성분은 합치지 않고 바꿉니다. `removeConditionFaces`는 `structural` 범주를 받습니다. `addStudy`와
  `editStudy`는 새 종류와 `reference_kelvin`, `heat`를 받으며(null은 `heat`를 지움), 종류가 바뀌면 새 종류가
  받지 않는 것을 버립니다. `deleteStudy`는 어떤 `heat`가 가리키는 스터디를 거부합니다(`/studies/<i>`에서
  `CAD_FEATURE_IN_USE`, `params` `{study, dependents}`, 의존 스터디는 문서 순서). 단위를 바꾸면 `dx`, `dy`,
  `dz`가 함께 바뀝니다.
- **이력 비교(A 갈래).** `cadRecordView(doc, study)`는 `structural` 스터디에서 구조 조건과 탄성
  속성(`thermal_expansion` 제외)을 남깁니다. `thermo_structural` 스터디에서는 그 열 풀이가 읽는 것도
  남깁니다. `heat`가 없으면 정상 열의 보기, 있으면 가리킨 스터디의 보기이며, 그 스터디는 `studies`에
  남습니다. 다른 모든 실행은 탄성 속성을 버립니다.
- **작업기(A 갈래 몫).** `cad_replay.DOCUMENT_VERSION`은 11입니다. `cad_heat.upgrade_v6`(C 갈래의 파일)는
  버전 6 문서를 11로 올리고, `-v3` 열 기록은 버전 6부터 11까지의 문서를, 버전 10 스터디 기록은 버전 10이나
  11 문서를 품을 수 있습니다.
- **기록 읽기(A 갈래).** `workspace-cad-heat-record.mjs`의 `isCadStructuralRecord`가 `cad-structural-v1`을
  읽습니다(`isCadStructureType`이 그 종류를 가리키며 `isCadStudyRecord`는 받지 않음). 필드 말고도 다음을
  검사합니다. 스터디가 `structural`이나 `thermo_structural`이고 모든 바디의 재료가 필요한 탄성 속성을 가지는지,
  `reactions_n`과 `loads_n`이 지지와 하중을 정확히 가리키고 `force` 하중이 그 조건의 힘과 같으며
  `force_balance_n`이 그 합이고 힘 척도의 10⁻⁹ 안인지, 두 일이 일 척도의 10⁻⁹ 안에서 같은지(`thermo_structural`이면
  두 척도에 `thermal_force_n`과 `thermal_work_j`가 들어감), `structural` 스터디의 응력 일이 변형 에너지의 두
  배인지, `overlaps`가 떨어진 쌍만 가리키는지, `thermo_structural` 기록의 열 부분이 버전 10처럼 읽히고(줄 열
  스터디면 전기 부분과 함께) `load_time_s`가 열 풀이의 끝 시각이나 null인지, maps가 있으면 사면체마다 주응력이
  내림차순이고 표면 범위가 정점 값의 극값(32비트 정밀도)인지. 시험은 C 갈래의 기록을 읽습니다
  (`tests/simcase/cad_structure_records.json`), 이를 닫힌 식과 비교합니다. 인장 막대의 일, 자유롭게 가열한
  판(응력 없음, 모서리 변위는 `α ΔT` 곱하기 그 거리, 열 일 척도), 두 고정 사이에서 가열한 판(`σ = −E α ΔT`),
  서로를 향해 팽창하는 떨어진 두 판(`2 α ΔT` 곱하기 폭).
- **C 갈래(풀이, `claude/cad6b-solve`: 감싸기 889e808b, 구조 실행 41b10590, 끝 343f86d9).**
  `simcase.solve_linear_elastic3d(mesh, prescribed_displacement, youngs_modulus, poisson_ratio, traction=None, temperature=None, stress_free_temperature=None, linear_expansion_coefficient=None)`는 9절대로 `(solution, solver_version)`을 돌려주며
  `simcase.__all__`에 있습니다. 지지 검사는 메시의 연결 부분(공유 절점으로 이어진 사면체)마다 지정 성분의 행
  `[e_j, r × e_j]`를 만듭니다. r은 부분 중심에서 잰 위치를 가장 큰 크기로 나눈 값입니다. 이 행들의 영공간을
  SVD로 구하며, 가장 큰 특이값의 10⁻⁹을 기준으로 씁니다. `free`는 그 영공간의 행 사다리꼴(피벗 순서 tx, ty,
  tz, rx, ry, rz, 허용차 10⁻¹²)입니다. 압력은 면 법선의 함수인 표면력 `−pa · n`으로, 힘은 조건의 노출 면
  삼각형 넓이 합 A에 대한 `F / A`로 galerkin에 넘깁니다. `loads_n`은 같은 표면력에서 계산합니다. 대칭면의
  축은 PLC 면 조각의 Newell 법선에서 정합니다. `thermo_structural`의 열 부분은 버전 10 풀이를 그대로 쓰고,
  마지막 시각의 온도로 구조에 하중을 겁니다. 20 × 10 × 5 mm 판, h 2 mm에서 다음 경우가 닫힌 해와 10⁻⁹ 안에서
  맞습니다: 인장 막대, 대칭면 위 압력, 자유·구속 가열 막대, 서로 가열되어 겹치는 떨어진 두
  블록(겹침 `2 α ΔT · 5 mm`). 지지가 강체로 옮기는 블록은 거부됩니다(14절 열린 항목).
