# CAD 문서 버전 11: 선형 구조와 열에서 구조로

[English](../../../../../packages/simcase/cad_document_v11.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 10](cad_document_v10.md) · [버전 6](cad_document_v6.md)

**상태: 계획된 계약(검토용 초안).** 이 문서는 Studio CAD 6단계의 둘째 부분(6b), 곧 버전 10이 만들 수 있는
모든 모델의 정적 선형 탄성과, 열 풀이의 온도를 거기에 넘기는 단방향 연성(열응력)의 계약입니다. 재료, 면
선택, 메시, 스터디, 실행 작업은 버전 10의 것을 그대로 씁니다. Studio와 CAD 작업기는 아직 버전 11을 읽거나
쓰지 않습니다. 13절의 갈래가 구현하고, 인수 사례는 갈래와 따로 등록합니다. 나중에 계약을 고칠 수 있습니다.
고치는 변경은 이 문서와 영어 문서, 영향을 받는 시험을 함께 고칩니다.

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
  거부합니다. 작업기 면 표의 면이 `plane`이 아니면 `reason` `not_planar`, PLC 면 조각의 법선이 10⁻⁹ 안에서
  x, y, z를 따르지 않으면 `not_axis_aligned`입니다. galerkin은 직교 좌표 성분만 정하므로 기운 평면에 수직인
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
   못하면(대칭면 하나뿐, 한 선 위의 지지) `reason` `rigid`와 `params.bodies`의 `CAD_STRUCTURE_ANCHOR`, 10절의
   검사에 실패하면 `reason` `balance`의 `CAD_STRUCTURE`.

**방정식.** 모든 바디에서 `div σ = 0`, `σ = C(ε(u) − α (T − T_ref) I)`입니다. C는 바디의 `young_modulus`와
`poisson_ratio`로 정한 등방성 강성, α는 `thermal_expansion`(`structural` 스터디에서는 0), T는 열 풀이의 온도,
`T_ref`는 스터디의 `reference_kelvin`입니다. 지지는 노출 면의 절점에서 그 성분을 정하고, 하중은 노출 면에
견인력을 주며, 다른 모든 면과 떨어진 쌍의 가려진 부분은 견인력이 없습니다. 붙은 접촉은 변위를 공유하고(절점
하나), 떨어진 쌍은 아무것도 전하지 않으므로, 맞닿은 떨어진 바디는 하중 아래 겹칠 수 있습니다(이 버전에 접촉
없음).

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
`versions`에는 `analysis_adapter`(이 버전부터 2)가 있습니다.

**값.** `structural` 스터디의 `values`는 아래 구조 부분이고, `thermo_structural`은 `{"heat", "structure"}`이며
열 부분은 버전 10이 기록하는 대로 그 열 풀이의 값입니다(정상은 `-v3` 값, 과도는 과도 값).

- `reactions_n`: 지지 조건 ID마다 노출 면의 총반력 `[x, y, z]`(N, 지지가 고체에 주는 힘). 두 지지의 면이
  공유하는 절점은 문서 순서로 앞선 지지에 세므로, 모든 지지의 반력 합이 전체 반력과 같음;
- `loads_n`: 하중 조건 ID마다 가한 총힘 `[x, y, z]`(N);
- `force_balance_n`: 모든 반력과 하중의 합 `[x, y, z]`, 풀이기 정밀도 안에서 0(이 버전에 체적력 없음);
- `bodies`: 바디마다 `volume_mm3`, `max_displacement_mm`(절점 변위 크기의 최대), `max_von_mises_pa`,
  `min_principal_pa`, `max_principal_pa`(사면체 위), 그리고 `structural` 스터디에서만 `strain_energy_j`
  (`½ ∫ σ : ε dV`);
- `load_work_j`: 절점 위 `Σ (f_applied + f_reaction) · u`, ½ 없이. 가한 힘은 조건의 하중이며 열변형을 담지
  않음;
- `stress_work_j`: 물리 응력 `C(ε − ε_th)`인 σ와 전체 변형률 ε의 `∫ σ : ε(u) dV`이며, P1 사면체에서
  `Σ V_e σ_e : ε_e`로 정확함. `load_work_j`와 같고(해 자신으로 시험한 이산 평형. 0이 아닌 정한 변위와
  `thermo_structural` 스터디에서도 성립하며, 이때 음수일 수 있음), `structural` 스터디에서는
  `strain_energy_j` 합의 두 배와도 같음(클라페롱). 갈래 C가 두 재료 메시에서 두 등식을 10⁻¹²보다 좋게
  측정했음.

**장.** `field`는 버전 10처럼 메시를 담고 `displacement_m`(절점마다 수 셋), `von_mises_pa`와
`principal_stress_pa`(사면체마다 수 하나와 셋, 주응력은 내림차순), `thermo_structural`이면
`temperature_k`(하중, 절점 배열 하나)를 더합니다. `surface`는 `displacement`(정점마다 수 셋, 변형 보기용)와
`von_mises`(정점마다, 절점 둘레 사면체의 부피 가중 평균)를 더하고, `thermo_structural`이면 `temperature`와 그
`temperature_min`, `temperature_max`도 더합니다.

**검사.** `force_balance_n`의 어느 성분이 반력과 하중 크기 합의 10⁻⁹를 넘거나, `stress_work_j`와
`load_work_j`가 그 크기의 10⁻⁹보다 더 다르면, 풀이에서 `reason` `balance`와 `params.error_rel`의 비율로
`CAD_STRUCTURE` 거부합니다. 읽기는 같은 관계(`structural`이면 `stress_work_j = 2 Σ strain_energy_j`도),
기록의 필드, `reactions_n`과 `loads_n`이 문서의 지지와 하중을 정확히 가리키는지를 검사합니다.

**실행과 이력.** 실행은 버전 10 10절처럼 작업이며 단계는 `mesh`, `heat`(`thermo_structural`), `structure`
입니다. `heat`가 가리키는 과도 열 풀이에는 버전 10의 크기 한도가 적용됩니다. 기록의 현재 여부는 버전 10
규칙을 따르며, 구조 스터디는 구조 조건, 탄성 속성, `thermo_structural`이면 그 열 풀이가 읽는 모든 것을
읽습니다. `cadRecordView`가 이를 따릅니다.

## 11. 거부 코드

버전 10의 코드가 적용됩니다. 새 코드와 바뀐 코드:

| 코드 | 뜻 |
|---|---|
| `CAD_STRUCTURE_ANCHOR` | 움직이거나 돌 수 있는 구조 묶음. `params` `{reason, bodies}`, `reason`은 `none`(지지 없음)이나 `rigid`(강체 운동을 자유롭게 남기는 지지) |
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
| E — 인수 | 6b단계 코퍼스 | 독립 값을 가진 사례: 인장 막대(δ = FL/(EA)), 외팔보 끝 처짐(전단 보정한 오일러–베르누이, 수렴), 구멍 뚫린 판(Kirsch, 응력 집중 3), 내압 받는 두꺼운 원통(Lamé), 고르게 데운 자유 막대(응력 없음, δ = αLΔT), 고르게 데운 양끝 고정 막대(σ = −EαΔT), 이종 재료 띠(Timoshenko), 전체와 같은 대칭 절반, 11절의 거부, 메시 수렴 |

## 14. 검토 질문

- **Q1 (E) 기준 문제와 허용오차.** 13절의 사례가 맞는 집합인지, 어느 것에 2차 요소 비교가 필요한지(P1은
  굽힘에서 뻣뻣함). 8절은 P1을 유지하며, galerkin은 곧은 변 메시에서 P2를 제공합니다.
- **Q2 (C) 감싸기.** 답함: 체적력 없는 9절의 서명. 바디 이름을 알리려고 감싸기가 강체 운동을 직접 검사하고,
  균형과 일도 검사합니다.
- **Q3 (C, E) 일 검사.** C의 측정으로 답함(10절): 두 등식이 10⁻¹²보다 좋게 성립하며, 열탄성 저장 에너지는
  뺍니다. E가 10⁻⁹ 문턱을 확인합니다.
- **Q4 (D) 변위 성분.** 성분 하나에서 셋을 가진 조건 하나인지, 성분마다 조건 하나인지. Studio는 빠진 성분을
  "자유"로 보입니다.
- **Q5 (D) 결과.** Studio가 정하는(저장하지 않는) 변형 배율, 기본 지도인 von Mises, N 단위의 지지별 반력.
- **Q6 (B) 대칭 법선.** 메시 삼각형에서 법선을 얻는 것으로 충분한지, 작업기가 면 표에 평면 면의 법선을
  알려야 하는지.
- **Q7 (모두) `t_end`의 `heat`만.** 과도 열 풀이는 끝 온도로 구조에 하중을 줍니다. 고른 시각이나 가장 나쁜
  시각은 나중으로 둡니다.
- **Q8 (모두) 떨어진 바디.** 접촉이 없으면 맞닿은 떨어진 바디는 하중 아래 겹칠 수 있습니다. 떨어진 쌍이 있는
  구조 실행을 거부할지, 허용하고 결과에 알릴지.
- **Q9 (E) 푸아송 비 범위.** [0, 0.5)는 오그제틱 재료를 뺍니다. 0.5 자체(비압축)는 galerkin이 거부하는
  대로 거부합니다.

## 15. 구현 노트

갈래들이 착지하면서 A, B, C, D 순서로 더합니다.
