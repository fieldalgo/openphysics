# CAD 문서 버전 14: 온도에 따르는 재료와 연성 풀이

[English](../../../../../packages/simcase/cad_document_v14.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 13](cad_document_v13.md) · [버전 11](cad_document_v11.md) · [버전 10](cad_document_v10.md)

**상태: 계획된 계약(검토용 첫 초안).** 이 쪽은 Studio CAD 7b단계, 곧 온도를 거쳐 서로 이어지는 물리의
계약입니다. Studio와 CAD 작업기는 아직 버전 14를 읽거나 쓰지 않으며, 구현은 버전 13이 들어간 뒤에
시작합니다. 13절의 갈래가 구현하고, 인수 사례는 그와 따로 등록합니다. 검토할 질문은 14절에 있으며,
**(사용자)** 표시가 있는 것은 사용자의 결정이 필요합니다. 뒤의 변경이 이 쪽을 고칠 수 있습니다. 고치는 변경은
이 쪽, 영어 쪽, 영향받는 시험을 함께 고쳐야 합니다.

버전 14는 [버전 13](cad_document_v13.md)을 넓힙니다. 이 쪽이 다시 적지 않는 규칙은 버전 13의 해당 절이 그대로
적용되며, 그것을 거쳐 버전 12에서 4까지가 적용됩니다. 버전 14가 더하는 것:

- 재료 속성 셋의 **온도 표**: `electrical_conductivity`, `young_modulus`, `thermal_expansion`은 온도에 대한
  값의 표로 줄 수 있으며, 점 사이에서 선형입니다(4절);
- **양방향 전기-열 연성**: 도체 바디에 전도도 표가 있는 `joule` 스터디는 전기와 열 문제를 고정점(Picard)
  반복으로 함께 풀며, 수렴 판정, 반복 한도, 거부가 있습니다(9절);
- **온도에 따르는 열탄성**: `thermo_structural` 스터디는 각 사면체의 온도에서 `young_modulus`와
  `thermal_expansion`을 계산합니다. 열 풀이는 변위에 따르지 않으므로 한 방향으로 남습니다(9절, *구조에서
  열로 가지 않는 까닭*);
- 연성 실행 기록의 **반복 이력**, 그리고 표가 없는 문서는 버전 13과 같은 기록을 준다는 규칙(10절).

이 버전에 없는 것(14절): `thermal_conductivity`, `density`, `specific_heat`, `poisson_ratio`의 온도 표; 온도
말고 다른 변수에 대한 표; 연성 풀이의 Newton 방법; 변위에서 열 풀이로 가는 되먹임(열탄성 소산, 압력에 따르는
접촉 전도, 열리거나 닫히는 틈을 건너는 열전달); 큰 변형; 소성과 크리프; 표 점의 훑기.

**새 판인 까닭.** 버전 13 읽개는 수가 아니라 객체인 속성을 `CAD_SCHEMA`로 거부하며, 연성 `joule` 실행은
같은 문서의 버전 13 실행보다 더 많은 것을 뜻합니다. 그래서 표가 있는 문서는 버전 13 파일일 수 없습니다.
버전 13이 들어간 뒤에는 그 뜻을 바꿀 수 없습니다. 버전 14 파일은 버전 13 읽개가 `CAD_VERSION_NEWER`로
거부합니다. 버전 13에서 올릴 때는 판만 바뀝니다. 표가 없는 문서는 전과 같은 뜻이며 같은 기록을 줍니다(10절).

## 1. 문서

버전 13의 문서 꼴(부품 문서나 조립체)에 `version` 14입니다. 표를 받는 재료 속성(4절)은 전처럼 수 하나이거나
표 객체입니다:

```json
{"id": "mat4", "name": "Doped silicon", "thermal_conductivity": 150, "density": 2330,
 "specific_heat": 700,
 "electrical_conductivity": {"kelvin": [250, 300, 400, 500], "values": [1200, 1000, 760, 610]},
 "young_modulus": 1.69e11, "poisson_ratio": 0.22,
 "thermal_expansion": {"kelvin": [250, 500], "values": [2.2e-6, 3.4e-6]}}
```

`joule` 스터디는 `coupling`을 가질 수 있습니다(5절):

```json
{"id": "study9", "name": "Heater at 5 V", "kind": "joule",
 "coupling": {"tolerance_k": 1e-6, "iterations": 50, "relaxation": 1}}
```

## 2. 식별자

바뀌지 않습니다.

## 3. 단위

표의 온도는 켈빈이고, 표의 값은 버전 10과 11의 속성 단위(S/m, Pa, 1/K)입니다. 길이 단위를 바꿔도 표는 바뀌지
않습니다. Studio는 다른 온도처럼 °C로 보일 수 있으나, 문서에는 켈빈을 저장합니다.

| 필드 | 단위 | 범위 |
|---|---|---|
| `kelvin` 항목 | K | [1, 5000], 엄밀히 증가 |
| `electrical_conductivity`의 `values` | S/m | 버전 10의 수와 같음: (0, 10⁹] |
| `young_modulus`의 `values` | Pa | (0, 10¹³] |
| `thermal_expansion`의 `values` | 1/K | [−10⁻⁴, 10⁻³] |
| `coupling.tolerance_k` | K | [10⁻¹², 1] |
| `coupling.iterations` | 1 | [1, 200]의 정수 |
| `coupling.relaxation` | 1 | (0, 1] |

## 4. 재료

**온도 표.** `electrical_conductivity`, `young_modulus`, `thermal_expansion`은 수 하나(버전 10과 11) 또는
`{"kelvin": [...], "values": [...]}`를 받습니다. 키는 정확히 이것들이고 이 순서입니다. 온도는 2개에서 64개,
엄밀히 증가하며, 값은 같은 수만큼, 각각 속성의 범위 안(3절)입니다. 두 점 사이에서 속성은 T에 선형이며, 점이
둘인 표는 직선입니다. 다른 속성을 객체로 주면 그 경로에서 `CAD_SCHEMA`로 거부합니다. 이 규칙을 어긴 표는 수와
같이 그 항목의 경로에서 `CAD_SCHEMA`(꼴, 순서, 개수)나 `CAD_RANGE`(값이나 온도)로 거부합니다.

**표 밖.** 속성은 그 표 안에서만 계산합니다. 첫 점보다 낮거나 끝 점보다 높은 온도는 `CAD_MATERIAL_RANGE`(11절)로
거부하며, 재료, 속성, 바디, 찾은 온도, 표의 범위를 부릅니다. 밖으로 늘이거나 끝 값을 지키지 않습니다(질문 Q3
**(사용자)**). 어떤 점 너머에서 상수를 원하는 사용자는 같은 값의 끝 점을 적습니다.

**표를 계산하는 곳.** P1 메시에서 각 사면체의 절점 온도 평균에서 계산하며, galerkin이 전도도 모형
(`galerkin.temperature_joule_heating.ConductivityModel`)을 계산하는 것과 같습니다. `thermal_expansion`의 열
변형률은 값과 온도 차의 곱이 아니라 표의 적분입니다(9절).

**조립체.** 재료와 바디 항목은 버전 13의 것입니다. 표는 그 재료가 지정된 곳마다, 부품 수준 기본값이든 인스턴스
바디이든 똑같이 적용합니다.

**온도가 필요한 것.** 표는 풀이가 온도를 주는 곳에서만 씁니다: `joule` 스터디(`electrical_conductivity`)와
`thermo_structural` 스터디(`young_modulus`, `thermal_expansion`). 도체 바디에 전도도 표가 있는 `electric`
스터디와 바디에 `young_modulus` 표가 있는 `structural` 스터디는 표를 계산할 온도가 없으므로
`CAD_MATERIAL_RANGE` `reason` `no_temperature`로 거부합니다(질문 Q4).

## 5. 스터디

버전 10에서 13의 스터디 종류입니다. `joule` 스터디는 선택 객체 `coupling`
`{"tolerance_k"?, "iterations"?, "relaxation"?}`을 이 순서로 받으며, 각각 선택이고 기본값은 10⁻⁶ K, 50,
1(galerkin의 기본값)입니다. 기본값과 같은 필드는 쓰지 않고, 빈 `coupling`도 쓰지 않습니다. 도체 바디에 표가
없는 스터디에서 `coupling`은 효과가 없으며 Studio가 그렇게 알립니다. 그래도 남기므로 뒤에 표를 더하면 그
설정을 씁니다. 다른 스터디 종류는 `coupling`을 받지 않습니다(`CAD_SCHEMA`).

## 6. 조건

바뀌지 않습니다.

## 7. 편집 연산과 되돌리기

- `setMaterialProperty(doc, id, key, value)`(버전 10)는 4절의 세 속성에 표를 받습니다. 표는 읽개가 검사하고
  수를 대신하며, 수가 표를 대신할 수도 있습니다. `materialTable(doc, id, key)`는 속성의 표를, 수이면 null을
  줍니다.
- `addStudy`와 `editStudy`는 `joule` 스터디의 `coupling`을 받습니다. 기본값으로 정한 필드는 지웁니다.
- 단위를 바꿔도 표와 `coupling`은 바뀌지 않습니다.
- 재료 속성의 훑기(버전 12)는 표를 가진 속성을 `/studies/<i>/parameter`에서 `CAD_SCHEMA`로 거부합니다(표
  점의 훑기는 이 버전에 없음).

## 8. 메시

바뀌지 않습니다. 메시는 표에 따르지 않습니다.

## 9. 풀이

**거부 순서.** 버전 13의 순서에서, 버전 10과 11의 재료 검사 뒤에 메시 전 `CAD_MATERIAL_RANGE`
`no_temperature`(4절)가 옵니다. 표 밖의 온도에 대한 `CAD_MATERIAL_RANGE`와 `CAD_COUPLING`은 메시 뒤 풀이에서
나옵니다.

**연성 줄 풀이(전기 ↔ 열).** `joule` 스터디의 도체 바디에 전도도 표가 있으면, 실행은 온도 T₀에서 시작하는
Picard 반복으로 풉니다(정상: 고른 온도, 곧 스터디의 `fixed_temperature` 값의 평균, 없으면 293.15 K, 질문 Q5;
과도: 앞 구간 끝의 온도):

1. 각 도체 사면체에서 T_k의 평균으로 σ를 계산합니다(4절);
2. 그 σ로 버전 10의 전기 문제를 풀어 사면체마다 줄 열 q_J를 얻습니다;
3. q + q_J로 버전 10의 열 문제를 풀어 T*를 얻고, T_{k+1} = T_k + ω (T* − T_k)이며 ω는 스터디의
   `relaxation`입니다;
4. `max |T* − T_k| ≤ tolerance_k`이고, 반복 사이 도체 사면체에 걸친 σ의 가장 큰 상대 변화
   `|σ_{k+1} − σ_k| / max(σ_{k+1}, σ_k)`가 10⁻⁸ 이하이면 멈춥니다. 수렴한 상태는 T_{k+1}과 그것이 주는 σ와
   V이므로, 기록의 장은 서로 맞습니다.

정상 실행은 문제 전체에 대해 한 번 반복하고, 과도 실행은 galerkin의 `solve_transient_joule_heat_3d`처럼 각 구간
안에서 앞 구간의 온도로부터 반복합니다. `iterations` 안에 수렴하지 않으면 실행은 `CAD_COUPLING` `reason`
`iterations`(11절)로 거부하며 기록을 남기지 않습니다. 버전 10의 모든 열량과 전류(7a에서 고친 대로)는 수렴한
상태에서 구합니다. 기록의 전력 균형(`power_w`와 줄 열)과 열 균형은 버전 10처럼 수렴한 상태에서 풀이기
정밀도로 맞습니다.

**온도에 따르는 열탄성(열 → 구조).** `thermo_structural` 스터디에서는 버전 10과 11의 열 풀이가 먼저 돌며,
그것이 `joule` 열 스터디이면 위와 같이 연성으로 풉니다. 그다음 평균 온도가 T̄_e인 각 사면체 e는
`E_e = E(T̄_e)`와 열 변형률

`ε_th,e = ∫ from T_ref to T̄_e of α(τ) dτ`

를 받습니다. 이것은 구간 선형 표의 정확한 적분입니다(수 α는 버전 11처럼 `α (T̄_e − T_ref)`). `T_ref`는 스터디의
`reference_kelvin`이며, `thermal_expansion` 표 안에 있어야 합니다(아니면 `CAD_MATERIAL_RANGE`). 그다음 버전 11의
탄성 풀이를 이 요소 값으로 한 번 돌립니다. 순간 계수의 적분을 쓰므로 순간 α의 편람 표는 그대로 넣고, 기준
온도에서의 평균(할선) α 편람은 사용자가 바꿔 넣습니다(질문 Q6).

**구조에서 열로 가지 않는 까닭.** 이 버전에서 열 풀이는 변위를 쓰지 않으므로 열과 구조 사이의 반복이 필요
없습니다. 문제가 될 수 있는 되먹임 가운데, 열탄성 열 `−T α (3λ + 2μ) tr(ε̇)`은 정적 스터디에서 사라지고 느린
과도에서는 작습니다. 압력에 따라 바뀌는 접촉 전도와 열리거나 닫히는 틈은 접촉 역학이 필요한데 버전 11에는
없습니다(분리된 쌍은 겹칠 수 있음). 작은 변형률은 기하를 바꾸지 않습니다. 제안: 7b에서는 이 가운데 아무것도
넣지 않습니다(질문 Q2).

**엔진 연결.** 전처럼 simcase의 공개 API로만 이어집니다. C 갈래가 감싸개를 넓힙니다:

- `solve_joule3d_coupled(mesh, prescribed_electric_potential, electrical_conductivity, heat_inputs, tolerance_k, iterations, relaxation)`:
  galerkin의 `solve_steady_electric_3d`와 정상 열 풀이 위의 정상
  Picard로, 수렴한 장과 이력을 돌려줍니다. 과도 스터디에서는 재료마다 `ConductivityModel`을 준 galerkin의
  `solve_transient_joule_heat_3d`입니다. galerkin에는 지금 정상 3D 연성 풀이기가 없으므로 정상 반복은 simcase의
  것입니다(검토가 galerkin 쪽을 원하면 그쪽; 질문 Q7).
- `solve_linear_elastic3d(..., youngs_modulus, ..., thermal_strain)`: 사면체마다의 `E`와 열 변형률입니다.
  galerkin의 `thermoelasticity3d.solve_thermoelasticity_3d`는 상수나 영역마다의 표와 α 하나를 받으므로, 요소마다의
  `youngs_modulus`와 요소마다의 열 변형률이 필요합니다(galerkin 변경, C 갈래).

**비용과 한도.** 연성 정상 실행은 메시 한 번과 반복마다 전기 풀이 한 번, 열 풀이 한 번이 들고, 연성 과도
실행은 각 구간 안의 반복마다 그만큼이 듭니다. 버전 12의 메모리 모형은 바뀌지 않습니다(요소 값 한 벌이 더함).
버전 12의 시간 모형에는 반복 수를 곱합니다. C 갈래가 보통의 반복 수를 잴 때까지(15절) 추정 경로는 반복 5번(정상)
또는 구간마다 3번(과도)을 보통으로, 스터디의 `iterations`를 가장 나쁜 경우로 시간을 줍니다. 둘 다 실행을 거부하지
않습니다(버전 12의 요소와 메모리 한도가 거부합니다).

## 10. 결과

**기록.** 표가 없는 문서의 실행은 버전 13의 기록과 정확히 같은 기록을 줍니다: 같은 결과 이름, 필드, 값, 장이며,
`record.document.version`만 다르고 비트까지 같습니다. 표를 쓰는 실행은 다음을 씁니다:

| 스터디 | 결과 |
|---|---|
| 전도도 표가 있는 `joule` | `cad-joule-v3` |
| 표가 있거나 그 열 스터디가 연성 `joule`인 `thermo_structural` | `cad-structural-v3` |
| `transient_heat`, `electric`, 정상 열, `structural` | 이름 그대로(표가 적용될 수 없음) |

`cad-joule-v3`은 `values`에 키 `coupling` 하나를 `heat` 뒤에 더한 `cad-joule-v2`입니다:

- 정상: `{"iterations", "temperature_change_k", "conductivity_change_rel"}`이며, 뒤의 둘은 반복마다 항목 하나인
  목록(이력)이고 마지막 항목이 허용치 안입니다;
- 과도: `{"iterations", "temperature_change_k", "conductivity_change_rel"}`이며, 각각 구간마다 항목 하나인
  목록입니다: 그 구간의 반복 수와 마지막 반복의 변화량.

`cad-structural-v3`은 `cad-structural-v2`에, 그 열 스터디가 연성 `joule`이면 열 부분에 그 `coupling`을, 구조
부분에 `thermal_strain_min`과 `thermal_strain_max`(사면체에 걸친 `ε_th,e`의 극값)를 더한 것입니다. 읽개는 앞선
이름을 적힌 그대로 읽습니다.

요약(버전 12)은 `coupling.iterations`(정상: 그 수, 과도: 구간마다의 수 가운데 가장 큰 것)를 더합니다. 비교는 같은
스터디의 v3 기록과 v2 기록을 둘 다 표를 쓸 때만 같은 종류로 봅니다(표가 있는 기록과 없는 기록은 다른 종류,
`CAD_COMPARE` `kind`).

## 11. 거부 코드

| 코드 | 뜻 |
|---|---|
| `CAD_MATERIAL_RANGE` | `reason` `range`: 속성 표 밖의 온도(`material`, `property`, `body`, `kelvin`, `range` [첫 점, 끝 점]), 가장 뜨겁거나 가장 찬 벗어난 사면체의 평균, 또는 `thermal_expansion` 표 밖의 `reference_kelvin`; `reason` `no_temperature`: 온도를 풀지 않는 스터디의 표(`material`, `property`, `study`) |
| `CAD_COUPLING` | `reason` `iterations`: 연성 풀이가 수렴하지 않음(`iterations`, `temperature_change_k`, `conductivity_change_rel`, 과도 실행은 처음 실패한 `interval`) |
| `CAD_SCHEMA`, `CAD_RANGE` | 표와 `coupling`에도(3절에서 5절) |

반복 중의 `CAD_MATERIAL_RANGE` `range` 거부는 표를 벗어난 반복값을 부르며, 잘라 낸 값으로 반복을 이어 가지
않습니다.

## 12. 호환

- 버전 14 읽개는 버전 1에서 13을 읽고 판만 바꿔 올립니다.
- 표가 없는 문서는 올린 뒤에도 버전 13의 기록을 비트까지 줍니다(10절). 그래서 6a에서 7a의 인수 사례는 등록한
  값을 지킵니다.
- 새 결과 이름은 버전 14 읽개만 읽습니다. 앞선 읽개는 더 새 기록을 거부하듯 그것을 모르는 이름으로 거부합니다.

## 13. 누가 무엇을 바꾸는가

| 갈래 | 바꾸는 곳 | 무엇 |
|---|---|---|
| A — 스키마와 편집 | `workspace-cad-schema.mjs`, `tools/studio_cad/document.rs`, `workspace-cad-physics.mjs`, 기록 읽개 | 두 읽개에서 똑같은 버전 14 문법; `setMaterialProperty`, `materialTable`, 스터디 연산의 `coupling`; `cad-joule-v3`과 `cad-structural-v3`의 읽개 |
| B — 작업기 | `tools/studio_cad/` | 버전 14 읽기(문서 읽개는 A의 것); 그 밖에는 없음: 기하가 바뀌지 않음 |
| C — 풀이 | `cad_study.py`, `cad_structure.py`, 감싸개, galerkin의 요소마다 열탄성 입력 | 연성 줄 반복, 그 이력과 거부; 요소 E와 열 변형률; 기록; 잰 반복 수 |
| D — Studio | 재료와 스터디 판 | 표 편집(K와 값의 작은 격자와 그림), `coupling` 필드, 결과와 함께 보이는 반복 이력, 새 거부의 영어와 한국어 문구 |
| E — 인수 | 인수 쪽과 사례 | 15절의 기준을 사례로, 그리고 6a에서 7a 코퍼스에서 12절의 비트 동일 |

## 14. 검토할 질문

- **Q1 (사용자) 표의 범위.** 제안: `electrical_conductivity`, `young_modulus`, `thermal_expansion`만.
  `thermal_conductivity` k(T)는 열 풀이 자체를 비선형으로 만들며(galerkin의 3D 열 풀이기는 상수 k를 받음),
  `density`, `specific_heat`, `poisson_ratio`는 덜 중요합니다. 이것들은 뒤 조각에서 따를 수 있습니다.
- **Q2 (사용자) 구조에서 열로.** 제안: 7b에서는 변위에서 열 풀이로 가는 되먹임 없음(9절). 대안은 열탄성 소산(정적과
  느린 문제에서 작음)과 압력에 따르는 접촉 전도(접촉 역학이 필요)입니다.
- **Q3 (사용자) 표 밖.** 제안: 거부(`CAD_MATERIAL_RANGE`). 대안은 끝 값을 지키거나 끝 구간을 늘이는 것인데, 실행을
  덮지 못하는 표를 가립니다.
- **Q4 온도 없는 표.** 제안: `electric`이나 `structural` 스터디는 표를 거부합니다. 대안은 표를 계산할 고른 온도를
  주는 스터디 필드입니다.
- **Q5 정상 반복의 시작.** 제안: 고른 온도, 곧 스터디의 고정 온도의 평균, 없으면 293.15 K. 시작은 반복이 수렴할 때
  반복 수만 바꾸고 수렴한 상태는 바꾸지 않습니다.
- **Q6 순간 α인가 평균 α인가.** 제안: 표는 순간 계수를 담고 `reference_kelvin`부터 적분합니다(9절).
- **Q7 정상 반복이 사는 곳.** simcase의 감싸개(제안, 더 빠름) 또는 과도 반복 옆의 galerkin(다른 앞단과 나눔).
- **Q8 수렴 척도.** 제안: galerkin의 것, 곧 감쇠하지 않은 온도 갱신의 최댓값과 σ의 상대 변화의 최댓값. 잔차 기반
  판정(연성 계의 전기와 열 잔차)은 더 엄격하지만 반복마다 조립을 한 번 더 해야 합니다.
- **Q9 Newton.** 7b에는 제안하지 않습니다. 보통의 금속과 반도체에서는 완화를 둔 Picard가 수렴합니다. 강하게 음인
  σ(T)(폭주에 가까운 서미스터)에는 필요할 수 있습니다.

## 15. 독립 기준과 구현 노트

각 기준은 시험하는 코드와 독립입니다: 닫힌 형식이나 그 1차원 구적, 또는 저장소의 라이선스 규칙(GPL 코드를 읽지
않음, 기본은 저장값)에 따라 외부 도구에서 저장한 값입니다.

- **R1 단열 막대, 선형 σ(T), 과도.** 길이 L, 단면 A인 막대의 모든 면이 열적으로 단열이고, 양 끝에 전압 ΔV,
  σ = σ₀(1 + γ(T − T₀))(점 둘인 표)입니다. 온도는 고르게 남고, `P₀ = σ₀ A ΔV² / L`와 열용량 `C`로
  `C dθ/dt = P₀(1 + γθ)`에서 `θ(t) = (exp(γ P₀ t / C) − 1)/γ`와 전류 `I = σ₀(1 + γθ) A ΔV / L`을 얻습니다.
  뒤 오일러는 시간 간격에 1차로 수렴하고 공간 오차는 0입니다.
- **R2 끝을 잡은 정상 막대, 선형 σ(T).** 같은 막대의 양 끝 면을 T₀로 잡고(전극이기도 함) 옆면은 단열입니다. 전류
  밀도 J는 고르고, `k θ'' = −J²/(σ₀(1 + γθ))`를 한 번 적분하면 θ_m을 가운데 값으로
  `(k/2) θ'² = (J²/(σ₀ γ)) ln((1 + γθ_m)/(1 + γθ))`이며, `L/2 = ∫₀^θ_m dθ / θ'(θ)`, `ΔV = ∫₀^L J/σ dx`입니다.
  J와 θ_m에 대한 스칼라 방정식 둘을 적응 구적과 근 찾기로 10⁻¹²까지 풀면 I와 T(x)를 얻으며, 실행은 온도(L2)와
  전류에서 h에 2차로 수렴합니다.
- **R3 자유 막대, α(T).** 고른 온도 T에서 강체 운동만 막은 바디: 변형률은 모든 방향에서
  `∫ from T_ref to T of α`이고 응력은 0이며, P1에서 정확합니다.
- **R4 고정 막대, E(T)와 α(T), 고른 온도.** 양 끝을 축 방향으로 잡고 옆면은 자유, ν = 0: 축 응력은
  `−E(T) ∫ from T_ref to T of α`이며, P1에서 정확합니다.
- **R5 고정 막대, 선형 온도, E(T).** 양 끝을 축 방향으로 잡고 온도 T₁과 T₂로 두며, 옆면은 단열이고 자유, ν = 0,
  α 상수: 축 힘은 `N = −A α ∫₀^L (T(x) − T_ref) dx / ∫₀^L dx / E(T(x))`이며, 선형 E(T)에서는 닫힌 형식(로그)이고
  h에 2차로 수렴합니다.
- **R6 비트 동일.** 표가 없는 6a에서 7a의 모든 사례는 버전 14로 올려도 등록한 기록을 비트까지 줍니다.
- **외부 도구.** 제안: R1에서 R5에는 필요 없습니다. 연성 풀이의 3D 확인에는 galerkin의 2D 연성 풀이기를
  확인하듯, 같은 Picard 반복을 scikit-fem(BSD)으로 조립해 저장한 값을 씁니다.
