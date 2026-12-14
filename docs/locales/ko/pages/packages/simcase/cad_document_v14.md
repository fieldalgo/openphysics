# CAD 문서 버전 14: 온도에 따르는 재료와 연성 풀이

[English](../../../../../packages/simcase/cad_document_v14.md) | **한국어**

[문서 홈](../../index.md) · [실험 작업 공간](workspace.md#치수-스케치-cad-문서) · [버전 13](cad_document_v13.md) · [버전 11](cad_document_v11.md) · [버전 10](cad_document_v10.md)

**상태: 계획된 계약(검토용 둘째 초안, Q1에서 Q3에 대한 사용자의 답 반영).** 이 쪽은 Studio CAD 7b단계, 곧 온도를 거쳐 서로 이어지는 물리의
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
  `thermal_expansion`을 계산합니다(9절);
- **연성 열탄성(구조 → 열)**: 과도 열 스터디 위의 `thermo_structural` 스터디는 `coupling.thermoelastic`을 둘 수
  있으며, 그러면 열 방정식이 준정적 열탄성 열 `−T₀ β tr(ε̇)`를 받고 열과 구조를 각 구간에서 함께 풉니다(9절).
  정상이나 정적 스터디에서는 이 항이 0이어서 아무것도 바뀌지 않습니다;
- 연성 실행 기록의 **반복 이력**, 그리고 표가 없는 문서는 버전 13과 같은 기록을 준다는 규칙(10절).

이 버전에 없는 것(14절): `thermal_conductivity`, `density`, `specific_heat`, `poisson_ratio`의 온도 표; 온도
말고 다른 변수에 대한 표; 연성 풀이의 Newton 방법; 압력에 따르는 접촉 전도와 열리거나 닫히는 틈을 건너는
열전달(먼저 접촉 역학이 필요함, 14절); 변형된 형상에서의 열 풀이; 관성(탄성파); 큰 변형; 소성과 크리프; 표 점의
훑기.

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

과도 열 스터디 위의 `thermo_structural` 스터디는 되먹임을 걸 수 있습니다:

```json
{"id": "study11", "name": "Quench", "kind": "thermo_structural", "reference_kelvin": 293.15,
 "heat": "study10", "coupling": {"thermoelastic": true}}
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
둘인 표는 직선입니다. 다른 속성을 객체로 주면 그 경로에서 `CAD_SCHEMA`로 거부합니다. 이 규칙을 어긴 표는 이
순서로 처음 찾은 잘못을, 다음 경로에서 거부합니다(P는 `/materials/0/electrical_conductivity` 같은 속성의
경로):

1. P에서 `CAD_SCHEMA`: 빠지거나 모르는 키, 순서가 틀린 키, 목록이 아닌 목록, 온도가 2개보다 적거나 64개보다
   많음, 온도와 같은 수의 값이 아님;
2. `P/kelvin/<k>`나 `P/values/<k>`에서 `CAD_SCHEMA`: 유한한 수가 아닌 항목(처음 k);
3. `P/kelvin/<k>`에서 `CAD_RANGE`: [1, 5000] K 밖의 온도(처음 k);
4. `P/kelvin/<k>`에서 `CAD_SCHEMA`: 앞 온도보다 크지 않은 온도(k는 둘 가운데 뒤의 것);
5. `P/values/<k>`에서 `CAD_RANGE`: 속성의 범위 밖의 값(처음 k).

Studio와 작업기는 같은 코드와 경로를 줍니다.

**표 밖.** 속성은 그 표 안에서만 계산합니다. 첫 점보다 낮거나 끝 점보다 높은 온도는 `CAD_MATERIAL_RANGE`(11절)로
거부하며, 재료, 속성, 바디, 찾은 온도, 표의 범위를 부릅니다. 밖으로 늘이거나 끝 값을 지키지 않습니다(질문 Q3,
사용자의 답). 어떤 점 너머에서 상수를 원하는 사용자는 같은 값의 끝 점을 적습니다.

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
설정을 씁니다.

`thermo_structural` 스터디는 선택 객체 `coupling`
`{"thermoelastic"?, "tolerance_k"?, "iterations"?, "relaxation"?}`을 이 순서로 받습니다. `thermoelastic`(기본 false)은 9절의 연성 열탄성을 켜고, 나머지 셋은
`joule`과 같으며 그 반복에 적용합니다. `thermoelastic` true는 `heat`가 `transient_heat`이나 과도 `joule` 스터디를
부를 때만 효과가 있습니다. 정상 열 풀이에서는 열탄성 열이 0이므로(변형률이 시간에 따라 바뀌지 않음) 실행은 연성
없는 실행이고 그 기록도 그렇습니다. Studio가 그렇게 알립니다. 연성 `joule` 열 스터디를 부르는 스터디는 전기
반복에 그 스터디 자신의 `coupling`을 씁니다. 그러면 반복 하나가 세 장을 함께 돌립니다(9절). 다른 스터디 종류는
`coupling`을 받지 않습니다(`CAD_SCHEMA`).

**`coupling`의 거부.** 읽개는 기본값으로 적은 필드와 빈 `coupling`을 받습니다(쓰는 쪽은 둘 다 쓰지 않음). 이
규칙을 어긴 `coupling`은 이 순서로 처음 찾은 잘못을 거부하며, C는 경로 `/studies/<i>/coupling`입니다:

1. C에서 `CAD_SCHEMA`: 그것을 받지 않는 스터디 종류의 `coupling`, 객체가 아닌 `coupling`, 그 스터디
   종류가 받지 않는 키(`joule` 스터디의 `thermoelastic` 포함), 순서가 틀린 키;
2. `C/<key>`에서 `CAD_SCHEMA`: 틀린 형의 값(`tolerance_k`와 `relaxation`은 유한한 수, `iterations`는 정수,
   `thermoelastic`은 true나 false), 쓰는 순서로 처음 그런 키;
3. `C/<key>`에서 `CAD_RANGE`: 3절의 범위 밖의 값, 쓰는 순서로 처음 그런 키.

Studio와 작업기는 같은 코드와 경로를 줍니다.

## 6. 조건

바뀌지 않습니다.

## 7. 편집 연산과 되돌리기

- `setMaterialProperty(doc, id, key, value)`(버전 10)는 4절의 세 속성에 표를 받습니다. 표는 읽개가 검사하고
  수를 대신하며, 수가 표를 대신할 수도 있습니다. `materialTable(doc, id, key)`는 속성의 표의 사본을, 수이거나
  정하지 않은 속성이면 null을 줍니다.
- `addStudy`와 `editStudy`는 `joule`이나 `thermo_structural` 스터디의 `coupling`을 받아 5절의 순서로 씁니다.
  기본값으로 정한 필드는 지우고, 비게 된 coupling은 쓰지 않습니다. `editStudy`는 null로 지웁니다. 종류를 바꾸면
  새 종류가 받는 coupling 필드는 남기고(`thermo_structural`에서 `joule`로는 `thermoelastic`만 빼고 모두), 받지 않는
  종류에서는 coupling을 버립니다.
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
   `|σ_{k+1} − σ_k| / max(σ_{k+1}, σ_k)`가 10⁻⁸ 이하이면 멈춥니다. 수렴한 상태는 마지막 반복의 상태인
   T* = H(T_k)와 σ(T_k), V(σ(T_k))이므로(galerkin이 돌려주는 대로) 기록의 장은 서로 맞습니다. `power_w`는
   `joule_w`의 합이고 열 균형이 성립합니다. ω < 1이면 완화한 T_{k+1}은 기록하지 않습니다.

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

**연성 열탄성(구조 → 열).** 과도 열 스터디 위에서 `coupling.thermoelastic`이 true이면, 탄성 속성을 가진 모든
바디에서 버전 10의 열 방정식이 준정적 열탄성 열을 받습니다:

`ρc_ε ∂T/∂t − div(k grad T) = q + q_J − T₀ β tr(∂ε/∂t)`, `β = E α / (1 − 2ν)`,
`ρc_ε = ρc − 3 T₀ α β`,

여기서 `ρc`는 재료의 `density`와 `specific_heat`의 곱으로, 다른 모든 스터디처럼 편람의 일정 압력(응력) 열용량으로
읽고, `ρc_ε`는 일정 변형률의 열용량입니다(질문 Q10, 검토의 답). `T₀`는 스터디의 `reference_kelvin`(선형화한 이론; 질문 Q11), `E`와 `α`는 사면체 평균 온도에서의 바디
값(4절), `ε`는 탄성 풀이의 전체 변형률입니다. 관성은 넣지 않습니다(준정적: 구조는 매 시각 평형). 탄성 속성이
없는 바디나 구조가 풀지 않는 부분은 이 열을 받지 않습니다. P1 메시에서 변형률은 사면체마다 상수이므로, 이 항은
사면체마다, 구간마다의 열원 `−T₀ β_e (tr ε_e^(n+1) − tr ε_e^(n)) / Δt`이며, 열 풀이처럼 뒤 오일러입니다.

각 구간에서 실행은 반복합니다(Picard, 엇갈림): 지금의 변형률 추정으로 열원을 두어 열을 풀고, 새 온도로 버전
11의 탄성 문제를 풀며(연성 `joule` 열 스터디 아래에서는 먼저 새 σ로 전기 문제를 풂), 
`max |T* − T_k| ≤ tolerance_k`이고 σ의 가장 큰 상대 변화가 10⁻⁸ 이하(σ에 표가 있을 때)이며 변위 성분의 가장 큰 변화가 가장 큰
변위의 10⁻⁸ 이하(또는 10⁻¹⁸ m 중 큰 것)일 때까지입니다. 구간의 첫 반복값은 앞 구간의 변형률을 쓰므로, 반복은
연성 수 `δ = T₀ β² / (ρc_ε (λ + 2μ))`(알루미늄 약 0.03, 강철 0.01)의 빠르기로 수렴합니다: 실제로는 두세
번입니다. `iterations` 안에 수렴하지 않는 반복은 `CAD_COUPLING` `reason` `iterations`와 그 `interval`로
거부합니다. 처음 변형률은 처음 온도의 것이며 `t_0`에서 한 번 풉니다. 구조를 모든 구간에서 풀므로 기록은 저장하는
모든 시각의 구조를 담습니다(10절).

정상 열 풀이나 `structural` 스터디에서는 변형률이 시간에 따라 바뀌지 않아 이 항이 0입니다. 그러면 연성 스터디는
연성 없는 스터디와 정확히 같습니다. 이 항은 바디가 늘거나 줄 때 열을 들이거나 냅니다: 자유롭게 늘어나는
바디(`tr ε = 3 α θ`)는 연성 없는 실행과 정확히 같이 `ρc`로 데워지고, 팽창이 막힌 바디는 `ρc_ε`로 더 빨리
데워집니다.

**일정 변형률 열용량.** `ρc_ε`는 양이어야 합니다. 평균 온도의 E와 α로 `ρc − 3 T₀ α β`가 양이 아닌 사면체는
`CAD_MATERIAL_PROPERTY` `reason` `capacity`(11절)로 거부합니다: 표가 없는 재료는 메시 전에(바디마다), 표가 있으면
반복 중에(처음 어긴 반복값) 검사합니다. 금속에서 `3 T₀ α β`는 `ρc`의 몇 퍼센트(293 K 알루미늄 약 4 %)이며, 합성
재료만 이 한계에 닿습니다.

**이 버전에서 연성하지 않는 것.** 다른 되먹임 둘을 따져 보았습니다. 변형된 형상에서 열을 풀면 길이와 넓이가
변형률만큼, 약 `α ΔT`(강철 100 K에서 10⁻³) 바뀝니다. 이는 작은 변형률 이론이 이미 빼는 항의 차수이므로, 큰 변형
없이는 일관된 이득이 없습니다(질문 Q2b). 압력에 따라 바뀌는 접촉 전도와 열리거나 닫히는 틈은 먼저 접촉 역학이
필요합니다(질문 Q2c).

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
실행은 각 구간 안의 반복마다 그만큼이 듭니다. 연성 열탄성 실행은 각 구간의 반복마다 탄성 풀이 한 번을 더하고
(E에 표가 없으면 분해를 남겨 두어 뒤 대입만), 그 장은 저장 시각마다 변위 장 하나를 더합니다. 버전 12의 메모리 모형은 바뀌지 않습니다(요소 값 한 벌이 더함).
버전 12의 시간 모형에는 반복 수를 곱합니다. C 갈래가 보통의 반복 수를 잴 때까지(15절) 추정 경로는 반복 5번(정상)
또는 구간마다 3번(과도)을 보통으로, 스터디의 `iterations`를 가장 나쁜 경우로 시간을 줍니다. 연성 스터디의
추정은 `time_s`(보통의 시간)를 그대로 두고 그 뒤에 `"coupling": {"iterations", "iterations_worst", "time_worst_s"}`를
더합니다. 표가 없는 추정에는 이 키가 없어 버전 13의 추정과 바이트까지 같습니다. 훑기의 추정은 점마다 같은 것을 주고,
어느 점이든 연성이면 훑기의 `time_s` 옆에 `time_worst_s`를 둡니다. 둘 다 실행을 거부하지
않습니다(버전 12의 요소와 메모리 한도가 거부합니다).

## 10. 결과

**기록.** 표가 없는 문서의 실행은 버전 13의 기록과 정확히 같은 기록을 줍니다: 같은 결과 이름, 필드, 값, 장이며,
`record.document.version`만 다르고 비트까지 같습니다. 표를 쓰는 실행은 다음을 씁니다:

| 스터디 | 결과 |
|---|---|
| 전도도 표가 있는 `joule` | `cad-joule-v3` |
| 표가 있거나, 그 열 스터디가 연성 `joule`이거나, 과도 열 스터디 위에서 `coupling.thermoelastic`을 둔 `thermo_structural` | `cad-structural-v3` |
| `transient_heat`, `electric`, 정상 열, `structural` | 이름 그대로(표가 적용될 수 없음) |

`cad-joule-v3`은 `values`에 키 `coupling` 하나를 `heat` 뒤에 더한 `cad-joule-v2`입니다:

- 정상: `{"iterations", "temperature_change_k", "conductivity_change_rel"}`이며, 뒤의 둘은 반복마다 항목 하나인
  목록(이력)이고 마지막 항목이 허용치 안입니다;
- 과도: `{"iterations", "temperature_change_k", "conductivity_change_rel"}`이며, 각각 구간마다 항목 하나인
  목록입니다: 그 구간의 반복 수와 마지막 반복의 변화량.

`cad-structural-v3`은 `cad-structural-v2`에, 그 열 스터디가 연성 `joule`이면 열 부분에 그 `coupling`을, 구조
부분에 `thermal_strain_min`과 `thermal_strain_max`(사면체에 걸친 `ε_th,e`의 극값)를 더한 것입니다.
`coupling.thermoelastic`이 있으면:

- `values.coupling`: `{"iterations", "temperature_change_k", "displacement_change_rel"}`(연성 `joule` 아래에서는
  `conductivity_change_rel`도)이며, 각각 구간마다 항목 하나인 목록입니다;
- 열 부분의 `bodies.<body>.thermoelastic_w`: 구간마다 항목 하나인 목록으로, 바디에 걸친 열탄성 열의 비율
  `−∫ T₀ β tr(ε̇) dV`이며 `balance_w`(저장 열의 변화율 더하기 바깥 열량 빼기 생성 열 빼기 열탄성 열)에 들어가고,
  여전히 풀이기 정밀도로 0입니다. 이런 실행에서 `stored_j`는 방정식의 열용량 `ρc_ε`를 씁니다;
- `load_time_s`(`t_end`)에서의 버전 11 구조 값과, 장을 남기면 열 스터디의 저장 시각마다 온도 옆에 변위 장과 응력 장
  하나씩.

`cad-structural-v3`에서 `values`는 이 순서의 `{"electric"?, "heat", "coupling"?, "structure"}`입니다.
`coupling`은 열 스터디가 연성 `joule`이거나 스터디에 `coupling.thermoelastic`이 있을 때 있으며, Joule 이력과
열탄성 이력을 하나로 담은 객체 하나입니다(실행된 반복 고리의 반복 수와 변화량). `young_modulus`나
`thermal_expansion`의 표만 있는 실행에는 `coupling`이 없습니다. `coupling.thermoelastic`이 있고 장을 남기면,
장의 `temperature_k`, `displacement_m`, `von_mises_pa`, `principal_stress_pa`는 각각 저장 시각마다 압축 배열 하나인
목록이고, 그 뒤에 저장 시각 `saved_s`가 과도 열 기록(버전 10 10절)처럼 옵니다. 표면의 `temperature`, `displacement`,
`von_mises`, `principal_max`, `principal_min`도 같은 식의 목록이고, 그 범위(`temperature_min`, `temperature_max`,
`von_mises_min`, `von_mises_max`, `principal_min_min`, `principal_max_max`)는 모든 저장 시각에 걸칩니다. 구조 값은
`load_time_s`에서의 수 하나로 남습니다.

읽개는 앞선 이름을 적힌 그대로 읽습니다.

요약(버전 12)은 열 부분 뒤에 `coupling/iterations`(정상: 그 수, 과도: 구간마다의 수 가운데 가장 큰 것)를,
`cad-structural-v3`에서는 구조 부분 뒤에 `thermal_strain_min`과 `thermal_strain_max`를 단위 없이 더합니다. 비교는 같은
스터디의 v3 기록과 v2 기록을 둘 다 표를 쓸 때만 같은 종류로 봅니다(표가 있는 기록과 없는 기록은 다른 종류,
`CAD_COMPARE` `kind`).

## 11. 거부 코드

| 코드 | 뜻 |
|---|---|
| `CAD_MATERIAL_RANGE` | `reason` `range`: 속성 표 밖의 온도(`material`, `property`, `body`, `kelvin`, `range` [첫 점, 끝 점]), 가장 뜨겁거나 가장 찬 벗어난 사면체의 평균, 또는 `thermal_expansion` 표 밖의 `reference_kelvin`; `reason` `no_temperature`: 온도를 풀지 않는 스터디의 표(`material`, `property`, `study`) |
| `CAD_MATERIAL_PROPERTY` | `reason` `capacity`에도: `ρc − 3 T₀ α β`가 양이 아닌 연성 열탄성 실행(`body`, `material`, `property` `specific_heat`, 찾은 값 `capacity_j_m3_k`, E나 α에 표가 있으면 `kelvin`) |
| `CAD_COUPLING` | `reason` `iterations`: 연성 풀이가 수렴하지 않음(`iterations`, `temperature_change_k`, σ에 표가 있으면 `conductivity_change_rel`, 열탄성을 연성하면 `displacement_change_rel`, 과도 실행은 처음 실패한 `interval`) |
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
| C — 풀이 | `cad_study.py`, `cad_structure.py`, 감싸개, galerkin의 요소마다 열탄성 입력 | 연성 줄 반복, 그 이력과 거부; 요소 E와 열 변형률; 구간마다의 연성 열탄성 반복(구간마다 주는 사면체 열원을 받는 열 단계, 반복마다 탄성 풀이); 기록; 잰 반복 수 |
| D — Studio | 재료와 스터디 판 | 표 편집(K와 값의 작은 격자와 그림), `coupling` 필드(`thermoelastic`과, 정상 열 스터디에서는 효과가 없다는 알림), 결과와 함께 보이는 반복 이력, 시간에 따른 변위, 새 거부의 영어와 한국어 문구 |
| E — 인수 | 인수 쪽과 사례 | 15절의 기준을 사례로, 그리고 6a에서 7a 코퍼스에서 12절의 비트 동일 |

## 14. 검토할 질문

- **Q1 (사용자; 2026-12-14 답: 제안대로) 표의 범위.** `electrical_conductivity`, `young_modulus`, `thermal_expansion`만.
  `thermal_conductivity` k(T)는 열 풀이 자체를 비선형으로 만들며(galerkin의 3D 열 풀이기는 상수 k를 받음),
  `density`, `specific_heat`, `poisson_ratio`는 덜 중요합니다. 이것들은 뒤 조각에서 따를 수 있습니다.
- **Q2 (사용자; 2026-12-14 답: 넣음) 구조에서 열로.** 9절의 준정적 열탄성 열로 넣으며, 과도 열 스터디 위의
  `thermo_structural` 스터디마다 고를 수 있습니다.
- **Q2b 변형된 형상의 열.** 제안하지 않습니다: 길이와 넓이의 변화는 `α ΔT`(10⁻³) 차수로, 작은 변형률 이론이 이미
  빼는 차수입니다. 그래서 일관된 형태는 큰 변형(갱신된 메시, 변형된 면 표, 옮긴 절점에서의 열 풀이)이 필요하고,
  그 전에는 얻는 것이 적습니다. 큰 변형 뒤에 따를 수 있습니다.
- **Q2c 압력에 따르는 접촉 전도.** 범위 밖입니다. 먼저 접합되지 않은 맞닿은 쌍의 접촉 역학이 필요합니다: 탄성
  문제에서 접촉 압력을 푸는 비침투(지금 분리된 쌍은 겹칠 수 있음, 버전 11), 틈의 열림과 닫힘, 그것을 따르는 면
  표입니다. 그다음 전도 법칙 `h(p)`(열린 틈을 건너는 틈 전도 포함)를 자체 측정 기준을 가진 새 계면 상태로
  둡니다. 앞선 조각은 구조만의 마찰 없는 접촉 조각입니다.
- **Q3 (사용자; 2026-12-14 답: 제안대로) 표 밖.** 거부(`CAD_MATERIAL_RANGE`). 대안은 끝 값을 지키거나 끝 구간을 늘이는 것인데, 실행을
  덮지 못하는 표를 가립니다.
Q4에서 Q12에는 2026-12-14 검토에서 받아들인 A 갈래의 답을 붙였습니다(Q10은 첫 초안에서 바뀐 점을 거기 적음).

- **Q4 온도 없는 표.** 제안: `electric`이나 `structural` 스터디는 표를 거부합니다. 대안은 표를 계산할 고른 온도를
  주는 스터디 필드입니다. *답(받아들임):* 제안대로 거부합니다. 고른 온도 필드는 열 스터디 말고 온도를 정하는 둘째 길이
  되며, 그런 온도를 원하는 사용자는 그 온도를 고정한 열 스터디 위에서 `joule`이나 `thermo_structural` 스터디를
  돌립니다.
- **Q5 정상 반복의 시작.** 제안: 고른 온도, 곧 스터디의 고정 온도의 평균, 없으면 293.15 K. 시작은 반복이 수렴할 때
  반복 수만 바꾸고 수렴한 상태는 바꾸지 않습니다. *답(받아들임):* 제안대로입니다. 시작은 어디에도 기록하지 않지만
  문서에서 나오므로 실행은 재현됩니다.
- **Q6 순간 α인가 평균 α인가.** 제안: 표는 순간 계수를 담고 `reference_kelvin`부터 적분합니다(9절). *답(받아들임):*
  제안대로입니다. 순간 계수는 기준 온도에 따르지 않으므로 표 하나가 `reference_kelvin`이 다른 스터디들에 두루
  쓰입니다. 평균 계수는 그것을 잰 기준에 묶입니다. Studio의 표 편집기는 이 계수를 "순간"이라고 부릅니다.
- **Q7 정상 반복이 사는 곳.** simcase의 감싸개(제안, 더 빠름) 또는 과도 반복 옆의 galerkin(다른 앞단과 나눔).
  *답(받아들임):* 7b에서는 simcase의 감싸개이며, 수렴 판정은 galerkin의 것과 똑같이 써서 다른 앞단이 필요로 할 때
  그대로 galerkin으로 옮길 수 있게 합니다.
- **Q8 수렴 척도.** 제안: galerkin의 것, 곧 감쇠하지 않은 온도 갱신의 최댓값과 σ의 상대 변화의 최댓값. 잔차 기반
  판정(연성 계의 전기와 열 잔차)은 더 엄격하지만 반복마다 조립을 한 번 더 해야 합니다. *답(받아들임):* 제안대로
  galerkin의 척도입니다. 기록은 마지막 균형(`balance_w`, `power_w`와 줄 열)도 담으며, 이것이 척도와 따로 수렴한
  상태를 보여 줍니다.
- **Q9 Newton.** 7b에는 제안하지 않습니다. 보통의 금속과 반도체에서는 완화를 둔 Picard가 수렴합니다. 강하게 음인
  σ(T)(폭주에 가까운 서미스터)에는 필요할 수 있습니다. *답(받아들임):* 7b에는 없습니다. 변화가 출렁이면
  `CAD_COUPLING` 거부 문구가 1보다 작은 `relaxation`을 권합니다.
- **Q10 (2026-12-14 검토에서 답함) 연성 모형의 열용량.** `specific_heat`는 모든 스터디에서 한 뜻, 곧 편람의
  일정 압력(응력) 열용량을 지키고, 연성 실행은 `ρc_ε = ρc − 3 T₀ α β`(`ρc − 9 K α² T₀`와 같음, K는 체적 탄성률)를
  일정 변형률 열용량으로 쓰며(9절), 양이 아니면 `CAD_MATERIAL_PROPERTY` `capacity`로 거부합니다. 그러면 자유롭게
  늘어나는 바디는 연성 없는 실행과 정확히 같이 데워집니다. 첫 초안은 `specific_heat`를 일정 변형률 열용량으로
  읽었습니다.
- **Q11 선형화한 온도.** 제안: 열탄성 열의 `T₀`는 `reference_kelvin`(선형 이론)입니다. 지금의 절대 온도를 쓰면
  비선형 형태이며 `ΔT / T₀`만큼 다릅니다. *답(받아들임):* 제안대로 `reference_kelvin`입니다. 선형 이론은 반복의 수렴
  인자 δ를 고정하고 기준 R7에서 R9와 맞습니다.
- **Q12 세 장의 반복 하나.** 제안: 연성 열탄성 스터디 아래의 연성 `joule` 열 스터디는 구간마다 반복 하나에서
  전기, 열, 구조를 돌립니다. *답(받아들임):* 제안대로 반복 하나입니다. 겹친 반복은 구조 반복값마다 전기 문제를 수렴까지
  풀어 얻는 것이 없습니다. 세 장이 함께 쓰는 장은 온도뿐이기 때문입니다.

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
  α 상수: 축 힘은 `N = −A α ∫₀^L (T(x) − T_ref) dx / ∫₀^L dx / E(T(x))`이며, 선형 E(T)에서는 닫힌 형식(로그)이고,
  메시를 모든 방향으로 세분하면 h에 2차로 수렴합니다(C 갈래 측정: h를 반으로 줄일 때마다 오차가 3.75, 3.92,
  3.98배 줄어듭니다). 축 방향으로만 세분하고 단면에 칸이 하나인 막대는 E를 사면체마다 평균 온도에서 잡으므로 대략 1차로 수렴합니다.
- **R6 비트 동일.** 표가 없는 6a에서 7a의 모든 사례는 버전 14로 올려도 등록한 기록을 비트까지 줍니다.
- **R7 자유 바디, 고른 가열, 연성.** 강체 운동만 막은 바디(대칭면 셋), 모든 면 단열, 고른 `heat_source_density`
  q, 상수 속성: 변형률은 모든 방향에서 `α θ`이고 `θ(t) = q t / (ρc)`로 연성 없는 실행과 같으며, 공간에서 정확하고
  시간에 선형이므로 뒤 오일러에서도 정확합니다. 항을 빼면(또는 부호가 틀리면) 연성 실행은 `q t / ρc_ε`(또는
  `q t / (ρc − 6 T₀ α β)`)로 데워지므로, 이 사례는 항을 열용량에 맞대어 확인합니다.
- **R8 한 끝을 잡은 일축 변형 막대.** x 방향 막대의 옆면을 대칭면에 두고(옆 변위 없음), x = 0에서 `u_x = 0`, 끝
  x = L은 자유; 열적으로는 t = 0부터 x = 0을 T₁로 잡고 나머지는 단열, `T_ref`에서 시작합니다. 축 응력은 0이고
  `ε_xx = β θ / (λ + 2μ)`이며, 열 방정식은 `C = ρc_ε (1 + δ) = ρc − 3 T₀ α β + T₀ β² / (λ + 2μ)`로
  `C ∂θ/∂t = k ∂²θ/∂x²`가 됩니다: 확산율이 `k / C`인 연성 없는 급수해,
  `θ = (T₁ − T_ref) [1 − Σ (4/((2n+1)π)) sin((2n+1)πx/(2L)) exp(−k ((2n+1)π/(2L))² t / C)]`.
  실행은 h에 2차, Δt에 1차로 수렴합니다. 합성 재료로 연성을 이산 오차보다 훨씬 크게 확인합니다: `ν = 0.25`,
  `E = 10⁹ Pa`, `α = 10⁻³ /K`, `T₀ = 300 K`, `ρc = 3.8 × 10⁶ J/(m³·K)`이면 `β = 2 × 10⁶ Pa/K`,
  `λ + 2μ = 1.2 × 10⁹ Pa`, `ρc_ε = 2 × 10⁶ J/(m³·K)`(양), `δ = 0.5`이므로, 연성 없는 `ρc = 3.8 × 10⁶`에 견주어
  `C = 3 × 10⁶`입니다.
- **R9 잡힌 바디, 고른 가열.** 모든 변위를 잡고 모든 면은 단열, 고른 `heat_source_density` q: `tr ε = 0`이므로
  항은 0이고 열용량은 `ρc_ε`여서 `θ(t) = q t / (ρc − 3 T₀ α β)`이며, 공간과 시간에서 정확합니다. R8의 합성
  재료로는 연성 없는 것보다 1.9배 빨리 데워집니다. `ρc − 3 T₀ α β ≤ 0`인 재료는 메시 전에
  `CAD_MATERIAL_PROPERTY` `capacity`로 거부합니다.
- **R10 정상과 정적.** 정상 열 풀이 위의 `coupling.thermoelastic`은 바뀌지 않은 이름으로 연성 없는 기록을 비트까지
  줍니다.
- **외부 도구.** 제안: R1에서 R5와 R7에서 R10에는 필요 없습니다. 연성 풀이의 3D 확인에는 galerkin의 2D 연성 풀이기를
  확인하듯, 같은 Picard 반복을 scikit-fem(BSD)으로 조립해 저장한 값을 씁니다.
