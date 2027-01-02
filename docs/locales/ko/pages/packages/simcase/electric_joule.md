# 전기전도·Joule heating 문서

[English](../../../../../packages/simcase/electric_joule.md) | **한국어**

JSON/CLI 규범 원본은 위 영문 문서다. 이 페이지는 같은 계약의 한국어 안내다.
수치 풀이와 기존 허용오차는 [전기전도](../galerkin/electric_steady2d.md),
[단방향 Joule](../galerkin/joule_heating.md),
[온도 의존 Joule](../galerkin/temperature_joule_heating.md) 계약을 따른다.

## 범위·입력

이 절은 직사각형 형식이다. 세 종류 모두
[재료 영역](#재료-영역-전기-정상-전도)도 받는다.
문서는 [형식 0.3](document_format.md)이다. 모든 값이 단위를 함께 쓰고(`"2 S/m"`, `"1 V"`,
`"300 K"`) 키는 레지스트리 물리량 이름이다. 형식 0.2 전기·Joule 문서는 이름을 밝혀
거부한다(`E-FORMAT`). 이름 있는 physics 하나, `study:{"type":"single"}`(기본값), 평면
직사각형 `geometry`를 쓴다. `geometry`에는 `length_unit`(예: `m`, `mm`, `um`),
`depth`(깊이 1 m당 결과면 `null`, `"40 mm"` 같은 길이면 총량이 더해진다), 그 단위의 일반
숫자인 네 `domain` 경계가 있다. `mesh`는 양의 정수 `subdivision_count:[nx,ny]`, `materials`는
`{}`다. 형상 목록·sweep·재메시·추가 열원은 지원하지 않는다. 알 수 없는 키(`E-KEY-UNKNOWN`),
비유한 수, 숫자 대신 boolean, 모서리의 상충 조건은 거부한다. 할당 전 최대 200,000 삼각형을
검사한다. results 기본값은 `save_fields:true,plots:false`이며 plot은 지원하지 않고, Studio는 영역 문서만
실행한다([Studio](#studio-영역-문서)).

physics 항목:

| 키 | 종류 | 값 |
|---|---|---|
| `electrical_conductivity` | `electric.steady2d`, `joule.steady2d` | 양수, 예: `"2 S/m"`(메뉴 `S/m kS/m MS/m S/cm`; `"2 mS/m"`은 밀리지멘스 매 미터라 제안과 함께 거부). 모델 형식은 이름을 밝혀 거부한다: 이 종류에는 평가 온도가 없다 |
| `prescribed_electric_potential.<side>` | 세 종류 모두 | 예: `"1 V"`(메뉴 `uV mV V kV`); `"0 V"`도 써야 한다. 변 하나 이상 |
| `inward_current_density.<side>` | 세 종류 모두 | 선택, 예: `"2 A/m^2"`, **몸체로 들어가는 쪽이 양수**(0.2 `outward_current_a_m2`의 부호를 뒤집은 값). 전위 고정 변과 겹치면 거부한다. 단자 총량(`inward_current`, `inward_current_per_depth`)은 이름을 밝혀 거부한다 |
| `thermal_conductivity` | Joule | 양수, 예: `"1 W/(m K)"` |
| `prescribed_temperature.<side>` | Joule | 0 K보다 큰 절대온도, 예: `"300 K"`, `"26.85 degC"`. 키는 필수이며 대류가 온도를 고정하면 `{}`일 수 있다 |
| `inward_heat_flux.<side>` | Joule | 선택, 몸체로 들어가는 쪽이 양수(0.2 `outward_flux_w_m2`의 부호를 뒤집은 값). 같은 변의 대류와 더해진다 |
| `convection.<side>` | Joule | `{"heat_transfer_coefficient": "4 W/(m^2 K)", "ambient_temperature": "300 K"}` |
| `heat_source_density` | Joule | 이름을 밝혀 거부: 전류가 유일한 열원이다 |
| `electrical_conductivity`(모델) | `joule.temperature2d` | 직사각형에서 필수, 아래 참조. 여기서 상수는 `E-VALUE-FORM` |
| `initial_temperature` | `joule.temperature2d` | 필수, 0 K보다 크고 `valid.temperature` 안 |
| `iteration` | `joule.temperature2d` | 필수, 아래 참조 |

변 이름은 `left,right,bottom,top`이다. 인접 고정 변은 공유 모서리에서 같은 값을 가져야 한다(SI
값으로 비교). 생성한 메시에서도 고정/자연 edge 충돌을 검사한다. 전기 조건이 없는 변은 전기적으로
절연이며 `physics.<name>.inward_current_density.<side>`에 `I-DEFAULT-BOUNDARY`로 한 번 보고한다.
열 조건이 없는 Joule 변은 단열이며 `physics.<name>.inward_heat_flux.<side>`에 보고한다. Joule
문서에는 고정 온도 또는 양의 대류 계수가 필요하다(순수 Neumann은 거부). 완전히 고정된 edge의
자연 경계 하중은 거부한다. 같은 메시의 전기 결과가 유일한 Joule 열원이다. 절대온도(고정·주위·
초기·기준 온도와 `valid` 경계)는 0 K보다 커야 한다(`E-DOMAIN`). 형식 0.2는 0 K를 허용했다.

`joule.temperature2d`는 `electrical_conductivity`를 모델로 준다.

```json
"electrical_conductivity": {
  "model": "linear_resistivity",
  "reference_conductivity": "2 S/m",
  "reference_temperature": "300 K",
  "resistivity_temperature_coefficient": "0.01 1/K",
  "valid": {"temperature": ["290 K", "400 K"]}
}
```

`σ(T) = reference_conductivity / (1 + resistivity_temperature_coefficient (T − reference_temperature))`로
형식 0.2와 같은 식이다. `reference_conductivity`는 양수, `reference_temperature`는
`valid.temperature` 안(`E-OUTSIDE-VALID`)이어야 하고, 범위 양 끝에서 분모와 전도도가 유한한
양수여야 한다. 분모가 선형이므로 이 검사가 구간 전체를 보장한다. 초기·고정·주위 온도는 구간
안이어야 한다(그 값의 경로에 `E-OUTSIDE-VALID`). `reference_resistivity`는 이름을 밝혀 거부하고,
`alpha`와 `conductivity_temperature_coefficient`는 `linear_resistivity`의 알 수 없는 키다. 반복 중
모든 절점 온도의 범위를 기존 솔버가 검사한다. 외삽·잘라내기·임의 함수·표현식 실행·모듈
import는 없다. 미터 단위 메시를 한 번 만들고, 각 삼각형 세 절점을 범위와 비교한 뒤 산술평균
온도에서 σ를 평가한다. 열전도도는 온도에 무관하다.

`iteration`(`temperature_tolerance`에 차원 있는 기본값이 없어서 필수): `relaxation_factor`(Picard용; 기본
0.5, `defaults_applied`에 기록; 레지스트리는 2까지 허용하지만 이 종류는 0 초과 1 이하),
`temperature_tolerance`(필수, 예: `"1e-8 K"`, `"1e-5 mK"`; `"1e-8 degC"`는 제안만 붙여 거부),
`relative_tolerance`(기본 1e-10, 1 이하), `iteration_limit`(기본 100, 양의 정수). 기존 완화
Picard 반복이 **완화 전** 온도·전도도 변화와 전기 재평가를 통한 비선형 열 잔차(≤1e-8)를
검사한다. 정지 조건은 `|ΔT| ≤ temperature_tolerance + relative_tolerance max(|T_i|, |H(T_i)|)`다.
선형 잔차·보존 gate는 바꾸지 않는다. 정규화와 정지식은 위 솔버 계약을 참조한다.

`iteration.method`(선택)는 `"picard"` 또는 `"newton"`이다. 없으면 `"picard"`이며, 이 키가 생기기 전에
쓴 모든 문서의 뜻 그대로다. slot 표 기본값이 없으므로 이 키가 없는 문서는 `defaults_applied`에 아무것도
남기지 않고 결과도 전과 바이트 단위로 같다. `"newton"`은 galerkin `solve_temperature_joule_heat`에
`method="newton"`을 넘긴다. 전위와 온도를 함께 푸는 Newton 걸음(걸음 반감 포함)이며 같은 수렴 검사로
판정한다([Newton 방법](../galerkin/temperature_joule_heating.md#newton-방법)). Newton은 완화를 쓰지
않으므로 `"method": "newton"` 옆에 쓴 `relaxation_factor`는 이름을 밝혀 거부한다(`iteration.relaxation_factor`에서
`E-CONTRACT`). 해석된 문서에는 여전히 기본값 0.5가 있지만 Newton은 쓰지 않으므로, Newton 문서는 이를
`defaults_applied`에 남기지 않는다(요약, `simcase validate --json`, `simcase explain` 모두). Newton 문서의 요약 문구와 실행
로그는 "Newton iteration"이라고 밝힌다(Picard 직사각형의 문구는 그대로이고, 영역 문서는 어느 방법이든 이름을 적는다).
`iteration_limit`는 받아들인 Newton 걸음 수를 제한하며, 걸음 하나는 후보를 최대 31번 평가한다. 그 밖의
값(`"Newton"` 포함)은 `iteration.method`에서 `E-VALUE-FORM`이다. 강한 온도 피드백에서 Picard가 느리거나
`iteration_limit`에 걸리면 `"newton"`을 쓴다([galerkin 계약](../galerkin/temperature_joule_heating.md)이 언제인지
적는다). 기본값은 Picard 그대로이고, 설치 검사는 두 방법을 모두 돌린다.

형식 0.2 키는 새 이름을 알려 주며 거부한다(`E-KEY-UNKNOWN`). 두 outward 입력은 부호를 뒤집은
값을 쓰라고 안내하며, 뜻이 바뀌므로 자동 수정은 없다.

| 형식 0.2 | 형식 0.3 |
|---|---|
| `units.length`, `units.temperature` | `geometry.length_unit`; 다른 값은 모두 단위를 함께 쓴다 |
| `mesh.subdivisions` | `mesh.subdivision_count` |
| `conductivity_s_m` | `electrical_conductivity` |
| `dirichlet_potential_v` | `prescribed_electric_potential` |
| `outward_current_a_m2` | `inward_current_density` = −이전 값 |
| `thermal_conductivity_w_mk` | `thermal_conductivity` |
| `dirichlet_temperature_k` | `prescribed_temperature` |
| `outward_flux_w_m2` | `inward_heat_flux` = −이전 값 |
| `convection.<side>.{h_w_m2k, ambient_temperature_k}` | `convection.<side>.{heat_transfer_coefficient, ambient_temperature}` |
| `conductivity_model`(`type`, `reference_conductivity_s_m`, `reference_temperature_k`, `alpha_per_k`, `temperature_range_k`) | `electrical_conductivity`(`model`, `reference_conductivity`, `reference_temperature`, `resistivity_temperature_coefficient`, `valid.temperature`) |
| `initial_temperature_k` | `initial_temperature` |
| `iteration.{relaxation, temperature_atol_k, relative_tolerance, max_iterations}` | `iteration.{relaxation_factor, temperature_tolerance, relative_tolerance, iteration_limit}` |

## 재료 영역 (전기 정상 전도)

형상에 영역이 있는 `electric.steady2d` 문서(feature나 배경 재료가 있는
[버전 1 형상 블록](geometry_document.md), 또는 평면 `background`와 `shapes`)는
[영역 열](thermal_regions2d.md)과 같은 형상·메시·경계 이름을 쓴다.

- **전도도**
  - `materials.<name>.electrical_conductivity`(양수, 예: `"58 MS/m"`)가 각 영역의 전도도다. 영역이 쓰는 모든 재료에 있어야 한다(`E-PROPERTY-MISSING`).
  - 같은 재료 표에 열 물성(`thermal_conductivity`, `volumetric_heat_capacity`)을 함께 둘 수 있다. 이 실행이 읽지 않는 물성은 `I-UNUSED-PROPERTY`로 보고한다. 재료의 모델 형식은 이름을 밝혀 거부한다(영역 `joule.temperature2d`만 읽는다).
  - 라이브러리 재료(`physmat:...`)는 아직 이 물리의 전기전도도를 주지 않으므로 이름을 밝혀 거부한다. physics 항목에는 `electrical_conductivity`를 두지 않는다.
- **경계 데이터**
  - `prescribed_electric_potential`과 `inward_current_density`는 도메인 변, 형상이 선언한 외부 태그(`boundary_tags` 이름, 빈 공간 feature 경계의 `outer`), 외부 경계 선택을 받는다.
  - 두 영역 사이 경계면 선택은 둘 다 거부한다. 전기 솔버가 외부 절점만 고정하기 때문이다.
  - 다음은 이름을 밝혀 거부한다: 메시 변이 없는 이름, 같은 변에 전류를 준 두 이름, 다른 이름으로 고정된 경계의 변에 준 전류, 공유 절점을 서로 다른 전위로 고정하는 두 경계. 모르는 이름은 `E-SELECTION-UNKNOWN`이다.
- **이름 없는 경계**: 빈 공간 경계를 포함해 이름 없는 외부 경계는 전기적으로 절연이며, 조건 없는 도메인 변은 `I-DEFAULT-BOUNDARY`로 보고한다. 전위는 하나 이상 있어야 한다.
- **메시와 거부**: `mesh`는 영역 열처럼 `{"element_size", "minimum_angle", "element_count_limit", "controls"}`이고 영역 메시 한도가 적용된다. 빈 공간 배경과 축대칭 구성 요소는 거부한다.

**결과**
- 결과 형식은 `electric.steady2d-regions-result-v2`, 필드 layout은 `electric2d-p1-node-cell-regions-v2`이다.
- 필드는 직사각형 필드에 `triangle_regions`를 더한 것이다.
- 요약에는 `region_names`, `regions.<region>.{material, electrical_conductivity}`, `mesh.minimum_triangle_angle`(rad), `balance.outward_current_per_depth.<name>`이 더해진다.
  - 마지막 값은 고정된 경계마다 도체에서 나가는 전류이며(**몸체 밖으로 나가는 쪽이 양수**: 들어가는 쪽이 양수인 0.2 `diagnostics.terminal_reaction_current_a_per_m`의 부호를 뒤집은 값) 단위는 깊이 1 m당 A다.
  - 두 경계가 함께 고정한 절점의 전류는 그곳에 닿은 변의 길이에 비례해 두 경계에 나눈다. 줄 발열 종류도 같다. 2026-12-23까지는
    이름 순서로 먼저인 경계에 모두 세어, 평평한 변에 나란한 같은 단자 둘(각 0.5 mm, 요소 0.25 mm)이 99.9와 72.1 A/m로 나왔다.
    이제는 86.0과 86.0 A/m이다. 둘의 합과, 다른 단자와 만나지 않는 단자의 값은 바뀌지 않았다.
- 같은 메시 변에 전위 이름 둘을 주거나, 고정 전위가 하나도 없는 도체 부분이 있으면 이름을 밝혀 거부한다.
- 영역 결과도 직사각형 결과처럼 VTU로 내보내며, 셀 데이터 `triangle_regions`가 더해진다.

영역 위의 정상 Joule 가열은 [다음 절](#재료-영역-정상-joule-가열)에, 영역 위의 온도 의존 Joule 가열은 [그다음 절](#재료-영역-온도-의존-joule-가열)에 있다.

독립 검증(`tests/simcase/test_electric_regions.py`, 미리 등록한 E1–E7):

| 확인 | 기준 | 결과 |
|---|---|---|
| 직렬 두 층 | 구간 선형 전위, I = V / Σ(L_i / (σ_i h)) | 절점 오차 1e-10 V 이하, 전류 상대 1e-10 |
| 병렬 두 층 | I = V Σ(σ_i h_i) / L | 상대 1e-10 |
| 동축 원형 전극(r = 3, 9 mm, 192각형) | I = 2πσ(V_a − V_b) / ln(b/a) | 메시 0.8, 0.4, 0.2 mm에서 상대 오차 2.0e-3, 6.6e-4, 1.4e-4(마지막 단계 차수 2.3) |
| Joule 전력 | 공급 전력 V·I | 상대 1e-10 |
| 직사각형 문서 | 이 변경 전 결과 | 직사각형 전기·Joule 예제 전부 비트 단위로 같음 |

## 재료 영역 (정상 Joule 가열)

형상에 영역이 있는 `joule.steady2d` 문서는 위의 영역 전기 전도를 풀고, 그 Joule 발열로
[영역 열](thermal_regions2d.md)을 데운다. 메시는 하나다.

- **전도도**
  - 영역이 쓰는 모든 재료에 `electrical_conductivity`와 `thermal_conductivity`가 둘 다 있어야 한다.
  - physics 항목에는 둘 다 두지 않고 `heat_source_density`도 두지 않는다. 열원은 전류뿐이다(다른 열원을 더하는 것은 지원하지 않는다).
- **경계 데이터**
  - `prescribed_electric_potential`과 `inward_current_density`는 영역 전기 전도가 받는 이름(외부 경계만)을 받는다.
  - `prescribed_temperature`, `inward_heat_flux`, `convection`은 영역 열이 받는 이름을 받는다. 그래서 고정 온도는 경계면 선택도 고정할 수 있다.
  - 전위가 하나 이상, 그리고 고정 온도나 양수 대류 계수가 있어야 한다.
- **그 밖**: 축대칭 구성 요소와 빈 공간 배경은 거부하며, 영역 메시 한도가 적용된다.

솔버는 열 하중이 절점마다 Joule 하중과 같은지, 바깥으로 나가는 열이 Joule 전력과 같은지 확인한다.

**결과**
- 결과 형식은 `joule.steady2d-regions-result-v2`, 필드 layout은 `electric-joule2d-p1-node-cell-regions-v2`이다.
- 필드는 직사각형 Joule 필드에 `triangle_regions`를 더한 것이다. 요약에는 `regions.<region>.{material, electrical_conductivity, thermal_conductivity}`, `mesh.minimum_triangle_angle`, 단자 전류가 들어간다.
- 직사각형 Joule 결과처럼 VTU로 내보내며 `triangle_regions`가 더해진다.
- 영역 위의 온도 의존 전도도는 [다음 절](#재료-영역-온도-의존-joule-가열)에 있다.

독립 검증(`tests/simcase/test_joule_regions.py`, 미리 등록한 J1–J7). 오차는 절점 온도 오차의 최댓값을 온도 상승으로 나눈 값이다.

| 확인 | 기준 | 결과 |
|---|---|---|
| 직렬 두 재료, 양 끝 Dirichlet | 구간 이차 T(x), T와 k dT/dx 연속 | 메시 0.25, 0.125, 0.0625 mm에서 2.1e-2, 4.6e-3, 1.1e-3(차수 2.1) |
| 같은 띠, 한 끝 대류 | Robin 끝 조건 | 1.2e-2, 2.7e-3, 6.5e-4(차수 2.1) |
| 같은 온도로 고정한 동축 전극(192각형) | T(r) − T0 = −C (ln r − ln a)(ln r − ln b) / 2, C = σV² / (k ln²(b/a)) | 0.4, 0.2, 0.1 mm에서 3.8e-3, 1.8e-3, 4.9e-4(마지막 단계 차수 1.9) |
| 전력 | 공급 V·I, Joule, 바깥으로 나가는 열 | 상대 1.4e-14까지 같음 |
| 직사각형 문서 | 이 변경 전 결과 | `joule_rectangle`, `joule_temperature`, `electric_rectangle` 필드 해시가 직전 커밋과 같음(작성 때 확인; 시험은 직사각형 경로를 타는지 확인) |

동축 확인은 0.8, 0.4, 0.2 mm로 미리 등록했고 거기서 실패했다. 마지막 단계 차수가 1.03이었다. 가장 큰 절점 오차는 Joule 발열(∝ 1/r²)이 가장 가파른 안쪽 전극 옆(r ≈ 3.3 mm)에 있고, 이 거친 비정렬 메시(h/a ≥ 0.07)에서는 아직 점근 영역이 아니다. 같은 메시에서 정확한 해석 발열로 영역 열만 풀어도 같은 꺾임이 나오므로(1.58, 1.17, 0.1 mm에서 1.99) Joule 결합 탓이 아니고, 원의 변 수를 메시와 함께 늘려도 꺾임이 남으므로(1.10, 1.40, 1.67) 고정된 경계 해상도 탓도 아니다. 같은 메시에서 면적 가중 L2 오차는 고르게 수렴한다(차수 1.60, 1.71, 2.16). 기준값은 그대로이고, 메시 열만 한 단계 더 곱다.

단위·이름 일괄 변경 이후 이 검증은 0.2 문서를 변환한 형식 0.3 문서로 돈다. 변경 전 코드의 0.2
문서와 변환한 문서는 같은 솔버 입력과 같은 저장 바이트를 내므로(`tools/units_batch`) 위 숫자는
모두 그대로다.

## 재료 영역 (온도 의존 Joule 가열)

형상에 영역이 있는 `joule.temperature2d` 문서는 [영역 정상 Joule 가열](#재료-영역-정상-joule-가열)과
같은 형상·메시·경계 이름을 쓰고, `initial_temperature`와 `iteration`은 직사각형 형식과 똑같이 받는다.

- **전도도**
  - 영역이 쓰는 모든 재료에 `thermal_conductivity`(상수)와 `electrical_conductivity`가 있어야 한다. `electrical_conductivity`는 상수(`"2 S/m"`)이거나 직사각형 형식의 `linear_resistivity` 모델이다. 키와 검사는 같다: 양수 `reference_conductivity`, `valid.temperature` 안의 `reference_temperature`, 범위 양 끝에서 양수이고 유한한 전도도.
  - physics 항목에는 두 전도도를 상수든 모델이든 두지 않고(이름을 밝혀 거부) `heat_source_density`도 두지 않는다. 다른 모든 물리는 평가 온도가 없으므로 재료의 모델을 문서를 읽을 때 이름을 밝혀 거부한다(`E-CONTRACT`, 쓰이든 안 쓰이든 모든 재료에서, 그 키를 읽기 전에).
- **온도 범위**
  - `initial_temperature`, 모든 고정 온도, 모든 주위 온도는 모든 모델 재료의 `valid.temperature` 안, 곧 그 교집합 안에 있어야 한다(그 값에서 `E-OUTSIDE-VALID`). 공통 온도가 없는 범위는 교집합을 비게 만드는 첫 재료에서 거부한다.
  - 상수 재료는 범위를 두지 않는다. galerkin은 이를 [0 K, 가장 큰 double] 위의 상수 모델로 받는다(galerkin은 무한 범위를 거부하고, 유한한 온도는 그 끝에 닿지 않는다).
- **그 밖**: 축대칭 구성 요소와 빈 공간 배경은 거부하며, 영역 메시 한도가 적용된다. 반복은 직사각형과 같다. Picard이거나 `iteration.method: "newton"`이면 Newton이며, 같은 옵션·거부·수렴 판정을 쓴다. 반복이 실패하면 솔버의 `JouleConvergenceError`가 이력과 함께 그대로 나간다(CLI는 직사각형과 같은 실패 증거를 출력한다).

솔버는 각 영역의 전도도를 반복값의 요소 평균 온도(저장되는 `evaluation_temperature`)에서 평가한다.

**결과**
- 결과 형식은 `joule.temperature2d-regions-result-v2`, 필드 layout은 `electric-joule2d-temperature-p1-node-cell-regions-v2`이다.
- 필드는 영역 Joule 필드에 `evaluation_temperature`를 더한 것이다. 요약에는 `regions.<region>.{material, electrical_conductivity, thermal_conductivity}`(상수는 값 객체, 모델은 값 객체로 된 `{model, reference_conductivity, reference_temperature, resistivity_temperature_coefficient, valid: {temperature: [lo, hi]}}`), `mesh.minimum_triangle_angle`, 단자 전류, `iterations`가 들어간다.
- 영역 Joule 결과처럼 VTU로 내보내며 절점 데이터 `evaluation_temperature`가 더해진다.

독립 검증(`tests/simcase/test_joule_temperature_regions.py`, 미리 등록한 T1–T7):

| 확인 | 기준 | 결과 |
|---|---|---|
| 직렬 두 `linear_resistivity` 재료(a = +4e-3, −3e-3 1/K), 0.2 V, 양 끝 300 K와 320 K | 재료마다 θ = 1 + a (T − T_ref)가 θ'' = −(a J² ρ0 / k) θ(삼각 또는 쌍곡)를 따르고 T와 k dT/dx가 연속; J는 V = J Σ ρ0 ∫θ의 구간 근 | 메시 0.25, 0.125, 0.0625 mm에서 온도 오차가 상승의 8.5e-3, 2.0e-3, 4.6e-4(차수 2.1), 단자 전류 상대 4.1e-4, 9.4e-5, 2.3e-5 |
| galerkin 직접 호출 | 같은 메시·입력의 `solve_temperature_joule_heat` | 비트 단위로 같음 |
| 전력 | 공급, Joule, 바깥으로 나가는 열 | 상대 4e-14까지 같음 |
| 계수 0, 그리고 상수 재료 | 같은 문서의 영역 `joule.steady2d` | 온도·전위가 같음(차이 0) |
| 직사각형 문서 | 이 변경 전 결과 | `joule_rectangle`, `joule_temperature`의 저장 배열·요약(시간 제외)·모델 해시가 직전 커밋과 같음(작성 때 확인) |
| 제공 예제 `joule_temperature_regions` | 재료 B를 상수 500 S/m로 둔 T1 띠: A의 θ는 T1과 같고, B에서는 k_B T'' = −J² ρ_B(포물선), T와 k dT/dx가 연속, J는 같은 근 | 예제 메시 0.125 mm에서 온도 오차가 상승의 1.9e-3(0.25, 0.125, 0.0625 mm에서 8.4e-3, 1.9e-3, 4.5e-4), 단자 전류 상대 1.3e-6 |

제공 예제는 `joule_temperature_regions`(`python -m simcase example joule_temperature_regions`)다.
mm 단위 2 × 1 mm 띠로, 왼쪽 절반의 `linear_resistivity` 금속(300 K에서 2000 S/m, 0.004 1/K,
유효 범위 250–600 K)과 오른쪽 절반의 500 S/m 저항체가 직렬이고, 300 K와 320 K로 고정한 양 끝 사이에
0.2 V를 건다. 요소 크기는 0.125 mm다(절점 288개, Picard 반복 30회).

### physmat σ(T) 표

재료는 `electrical_conductivity`를 physmat의 전도도 표(구리, 알루미늄, 텅스텐) 하나에서 받고 상수
`thermal_conductivity`는 직접 줄 수 있다:

```json
"materials": {"cu": {"electrical_conductivity": "physmat:copper_vs_temperature",
                     "thermal_conductivity": "400 W/(m K)"}}
```

- **어디서.** `joule.temperature2d` 영역 문서, `joule.steady3d`, `joule.transient3d`: 온도에서 σ를 평가하는
  종류다. 열전 종류도 같은 표를 같은 법칙으로 읽으며, 거부와 요약은 [그쪽의 것](thermoelectric3d.md#온도-표)이다.
  영역이 없는 문서의 physics 항목은 값을 받고 이 참조를 거부한다.
  다른 종류는 이름을 밝혀 거부한다(*"physmat:…" names a temperature table; a conductivity model
  needs an evaluation temperature, …*).
- **무엇을.** 기록의 인쇄 점을 physmat이 주는 대로 읽는다. 비저항 1/σ가 점 사이에서 선형이고 σ는 그
  역수이며 외삽하지 않는다. galerkin은 표 범위 위의 `ConductivityModel`을 받고, 그 값은 physmat 자신의
  평가와 같다. 도함수는 −σ²에 비저항 기울기를 곱한 것으로 Newton이 쓴다.
- **이유와 함께 거부.**
  - 그런 표가 없는 기록: `"physmat:copper"`(σ 없음)나 표에 그 물성이 없는 기록.
  - 참조 옆의 `linear_resistivity` 키(`reference_conductivity`, `resistivity_temperature_coefficient`,
    `valid`, …): σ(T)를 두 번 정의함(`E-CONTRACT`).
- **입력된 범위.**
  - 표 밖의 초기·고정·주위 온도는 풀이 전에 그 값에서 `E-DOMAIN`이다: *initial_temperature: 100.0 K lies
    outside the electrical conductivity table physmat:copper_vs_temperature (materials.cu, as entered),
    which covers 150.0 to 1357.6 K and is not extrapolated*.
  - 풀이가 표를 벗어나면 `materials.<m>.electrical_conductivity`에서 `E-DOMAIN`이며 기록, 범위, 도달한
    온도를 밝힌다. `joule.steady3d`는 반복 번호를, `joule.transient3d`는 시간 걸음도 밝힌다.
- **결과.** 요약의 `regions.<r>.electrical_conductivity`는 `{model: "temperature_table", record, points,
  interpolation, temperature_range, minimum, maximum, relative_uncertainty, source}`이다. 문장 요약은 표
  설명을 찍는다.

검증(`tests/simcase/test_physmat_sigma_reference.py`, 등록, 수정 4·5는 엔진 실행 전):

| 확인 | 결과 |
|---|---|
| J1: mm·degC로 한 번 쓴 2D 띠와 3D 막대, 시험이 직접 만든 표 모형으로 부른 galerkin과 비교 | 온도와 전류/전위 상대 ≤ 1e-12(충족) |
| J2: 20 × 10 mm 구리 띠, 7.5 V/m, 긴 두 변 300 K, k = 400 W/(m K), 정확한 첫 적분과 비교(T_max = 380.7444630125283 K, 실행 전 고정) | h = 1 mm에서 2.35e-1 K, h = 0.5 mm에서 5.54e-2 K(기준 8.07e-2 K, 충족), 차수 2.09 |
| 위의 거부, 요약 필드, 저장·읽기 | 충족 |

J2의 기준은 비저항이 선형인 조각마다 (k/2) T'^2 = E^2 ∫σ dT를 정확히 적분한다. 자체 오차는 1e-6 K
아래다: 두 허용 오차의 구적이 같고 solve_bvp와 7.5e-7 K까지 맞는다. 수정 4는 σ가 T에 선형이라고 보고
T_max(381.0855 K)를 고정했으나, physmat의 표는 비저항에 선형이므로 엔진 결과가 나오기 전에 철회했다.

### 문서에서의 Newton 반복

독립 검증(`tests/simcase/test_joule_temperature_newton.py`, 미리 등록한 N1–N8). 두 방법이 모두
수렴하는 곳에서는 galerkin Newton 시험과 같은 기준으로 맞아야 한다. 온도·전위 2e-8(K, V) 이내,
전도도는 그 every-boundary-kind 시험처럼 상대 1e-10 이내. Picard는 마지막 상대 전도도 걸음이 1e-10
이하일 때 멈추지만 남은 오차는 그 걸음의 q/(1−q)배(q는 걸음마다 줄어드는 비율)이므로, 전도도는
`relative_tolerance` 1e-11인 Picard와 비교한다. 온도·전위는 주어진 그대로의 Picard와도 비교한다.

| 확인 | 기준 | 결과(2026-11-20, Linux) |
|---|---|---|
| `"method": "newton"`을 쓴 `joule_temperature` 예제 | 출하 예제 그대로(Picard, 완화 0.5) | 반복 3 대 26; 차이 9.0e-12 K, 4.6e-12 V, 상대 7.2e-11 |
| 위의 두 재료 띠, 0.125 mm | 같은 문서의 Picard | 반복 3 대 31; 3.0e-10 K, 3.4e-12 V, 상대 8.5e-11 |
| galerkin의 전류 구동 서미스터를 직사각형으로(16 × 4, 1 A/m², a = 7 1/K) | 기본 Picard; 완화 1 Picard | 기본 Picard는 100번에서 멈춤; Newton은 4번에 수렴; 완화 1(63번)과 1.0e-10 K, 6.5e-10 V, 전도도 상대 2.6e-10. 이는 그 Picard 자신의 남은 오차다(한 걸음마다 0.70배로 줄어 약 1.8e-10). 그 `relative_tolerance`를 1e-11로 하면 3.1e-11(사전 등록 검사는 주어진 그대로의 Picard와 전도도를 비교했고, 그 비교는 실패로 여기 기록한다) |
| 같은 서미스터, a = 0.5 1/K | 기본 Picard | 반복 3 대 33 |
| Newton으로 띠의 닫힌 해 | 위와 같음 | 0.25, 0.125, 0.0625 mm에서 온도 오차가 상승의 8.5e-3, 2.0e-3, 4.6e-4(차수 2.1); 가장 고운 메시에서 단자 전류 상대 2.3e-5; 각각 반복 3 |
| `method="newton"` galerkin 직접 호출 | 영역 띠; σ(T)를 따로 쓴 직사각형 예제 | 비트 단위로 같음; 필드 상대 1e-12 이내(전위 1e-12 V), 반복 수 같음 |
| Picard 문서 | 이 변경 전 결과(커밋과 함께 측정, 시험 아님) | 예제와 영역 띠 셋: 저장 배열·요약(시간 제외) 해시가 직전 커밋과 같음 |
| `"method": "picard"`를 씀 | 그 키가 없는 같은 문서 | 배열·요약(시간 제외)이 바이트 단위로 같음, 직사각형과 영역 |
| 거부 | | `"secant"`, `"Newton"`, `1`, `null`, `"newton"` 옆의 `relaxation_factor`, `iteration` 밖의 `method`; 직사각형과 영역 모두 |
| Linux·macOS·Windows 설치 CLI(`tools/wheel_consumers/test_electric_joule_wheel.py`, 설치 검사가 실행) | 같은 메시의 Picard, 출하 예제 둘 | 온도·전위 2e-8(K, V) 이내, 반복 수가 더 적음, `iteration_method` 기록 |
| Newton 자체의 보고(2026-11-21) | 같은 문서의 Picard | `defaults_applied`에 `relaxation_factor` 항목 없음; 문구와 CLI 실패 증거가 Newton을 밝힘; Picard 결과·문구·로그·실패 증거는 바이트 단위로 그대로(직전 커밋과 비교해 측정) |

## Studio (영역 문서)

Studio는 재료 영역이 있는 `joule.steady2d`·`joule.temperature2d` 문서를 `POST /api/joule/validate`와
`POST /api/joule/run`에서 열전도 route와 같은 요청 봉투(`{"doc", "client_revision", "request_seq"}`)로
검증·실행한다. 직사각형 전기 문서, `electric.steady2d` 문서, 다른 물리는 이름을 밝혀 거부한다
(`unsupported_geometry`, `unsupported_physics`). `joule.temperature2d` 문서는 `simcase.run`과 같이 Picard로,
`iteration.method: "newton"`이면 Newton으로 푼다. 이 route는
[Studio 영역 경로](thermal_studio.md#영역-문서)를 단계마다 그대로 따른다. 같은 영역 한도
(`max_shapes`, `max_circles`, `max_polygon_points`, `max_boundary_crossings`, `max_input_vertices`)를
문서를 읽기 전에 검사하고, 작업은 절점·삼각형 상한(`max_nodes`, `max_triangles`)으로 실행하므로 너무
조밀한 메시는 메시 생성 뒤, 풀이 전에 실패한다. 열전도와 Joule 작업은 열전도 route의 활성 작업 한
자리, 바이트 예산, 결과 보존을 함께 쓴다. 작업 실행 시간 한도는 없다. 작업 비용은 메시 비용 × 반복
평가 수다(평가 하나는 전기 풀이 두 번과 열 풀이 한 번, 곧 Picard 한 걸음). Studio는 평가를 최대 500번
허용한다. `iteration.iteration_limit`이 `max_iterations`(500)를 넘는 Picard 문서와, `iteration_limit`이
`max_newton_iterations`(17: 첫 평가와 이후 걸음마다 후보 최대 31개, 1 + 31 × 16 = 497)를 넘는 Newton
문서는 작업 전에 거부한다(`iteration_limit_exceeded`, 413, `iteration.iteration_limit`에서). 그래서 Newton
문서는 `iteration_limit`을 적어야 한다. 문서 기본값(100)이 Studio 상한을 넘기 때문이며, 한도를 적지 않았으면
거부 문장이 그렇게 알린다. Newton 걸음은
전위와 온도를 함께 푸는 희소 연립계도 한 번 푼다. 반복 기록(하나에 약 1 kB)은 64 KiB `metadata_bytes`가
아니라 결과의 `payload_bytes`에 센다. `/api/capabilities`에는 종류마다
블록(`run`, `validate`, `geometry: "regions"`, 결과·payload 형식, 영역 한도, `joule.temperature2d`에는
`max_iterations`와 `max_newton_iterations`)이 있다.

끝난 작업의 결과(`GET /api/jobs/<job>/result`)는 payload `studio-joule-regions-v1`이다. 공개 결과의
모든 배열을 등록부 이름으로(SI, `triangle_regions` 포함, `joule.temperature2d`에는
`evaluation_temperature`), 생산자 요약(수지, 단자 전류, 영역, `joule.temperature2d`의 반복 기록 — Picard
걸음 또는 받아들인 Newton 걸음마다 하나 — 와 Newton이면 `iteration_method`), `length_unit`, `display_length_in_m`을 담는다. 게시 전에 결과/배치 쌍, 각 배열의 형상과 단위를
요약과, 연결과 방향, 고정 절점 ID, 메시 개수, 각 영역의 재료와 열전도율을 문서와 대조한다(어긋나면
`invalid_result`).

오류: 문서·형상·한도 거부는 자기 문장을 유지한다(모델의 `valid.temperature` 밖 온도, 전위 누락, 어떤
전위에도 닿지 않는 도체 부분을 영역 이름으로). 수렴하지 않은 반복은 방법, 반복 횟수, 솔버의 이유를 담은
작업 오류 `not_converged`이다: "the Picard iteration did not converge after N iterations: …" 또는 "the
Newton iteration did not converge after N steps: …". 보이는 이유는 반복 한도, 반복 값이 재료 모델의 유효
범위를 벗어남, 그리고 Newton에서는 온도 결함을 줄이지 못하는 걸음(마지막 후보가 범위를 벗어나 실패했으면
그 문장도. 마지막 후보의 다른 실패는 그 문장 뒤에 고정 문장으로 바꾼다)과 특이하거나 유한하지 않은 걸음을 내는 Newton 연립계다. 반복 안의 다른 오류는 고정 문장을
받는다. 그 밖의 실패는 Studio의 고정 문장으로 답하고 traceback을 로그에
남긴다([보안](../../security.md#브라우저-studio)).

검사(`tests/simcase/test_studio_joule_regions.py`, 사전 등록 J-S1–J-S4): 위의 두 재료 띠의 payload가
같은 문서의 `simcase.run`과 배열마다 비트 단위로 같고 요약도 실행 시간 밖에서 같다(두 종류 모두). 위의
거부, 형상·절점 상한과 공유 작업 자리, 요약과 어긋나는 결과. 약 8,400 절점의 띠는 Linux 한 대에서
8초에 4.9 MB payload를 냈다(payload 한도 16 MiB). Newton 문서(사전 등록 SN1–SN6, 같은 파일): 띠와
작업 공간 기본 문서에 `"method": "newton"`과 `iteration_limit` 17을 준 것이 `simcase.run`과 비트 단위로
같다(Newton 3걸음 대 Picard 31번, 온도는 Picard와 2e-8 K 이내). 17은 받고 18과 기본값 100은 validate와
run 모두 거부한다. `"Newton"`, `"secant"`, `"newton"` 옆의 `relaxation_factor`에 대한 읽기 도구의 거부는
그 문장을 유지한다. 수렴 실패 문장과 보이는 솔버 이유(실제로 실패하는 걸음이 만든 galerkin 자신의 문장 포함), 공유 작업
자리도 검사한다. 작업 공간의
[Joule 가열 애플리케이션](workspace.md#이름-붙은-영역의-joule-가열)이 이 문서를 만들어 실행한다.

## 실행·저장

```sh
python -m simcase example joule_temperature -o model.json
python -m simcase validate model.json
python -m simcase run model.json -o fresh-results
```

Python은 `Document.from_dict`/`Document.load`, `run(document)`,
`ElectricJouleRunResult.save(path)`를 사용한다. `fields`는 소유권이 분리된
숫자 배열 사본, `summary()`는 JSON 호환 사본을 반환한다. 호출자 입력이나 반환
사본 변경은 계산 기록을 바꾸지 않는다. 결과의 `doc`은 별도 snapshot이며 수정하면
저장이 거부된다. EM 전용 `build_mesh`/`solve_point`에는 명시적 거부가 있다.

성공은 `model.json`(작성한 문서), `log.txt`(첫 줄은 범위 줄, 끝은 모든 진단), `summary.json`,
선택적 `fields.npz`를 저장한다. 기존 출력 소유권·실패 정리 기능을 재사용하며 빈 폴더·symlink
포함 기존 경로는 거부한다. 성공 summary를 마지막에 쓰고 중단된 저장에는 `.incomplete`가
남는다. NPZ에는 숫자 배열과 Unicode metadata만 있어 `allow_pickle=False`로 읽는다.

결과 식별자는 `<physics-type>-result-v2`, layout은 `electric-joule2d-p1-v2`다(형식 0.2 식별자
`-result-v1`과 `electric-joule2d-p1-v1`은 은퇴했고 `simcase export`가 이름을 밝혀 거부한다).
값은 모두 SI다.

| NPZ 키 | 위치 | 단위 |
|---|---|---|
| `node_coordinates` | 절점 | m |
| `triangles` | 연결 | (구조) |
| `electric_potential` | 절점 | V |
| `electric_field`(x, y) | 삼각형 무게중심 | V/m |
| `current_density`(x, y) | 삼각형 무게중심 | A/m^2 |
| `electrical_conductivity` | 삼각형 무게중심 | S/m |
| `joule_power_density` | 삼각형 무게중심 | W/m^3 |
| `joule_power_per_depth` | 절점, Joule 하중 | W/m |
| `reaction_current_per_depth` | 절점, 고정 전위가 몸체로 주입하는 전류 | A/m |
| `outward_prescribed_current_per_depth` | 절점, 지정 전류 하중, 밖으로 양수 | A/m |
| `residual_current_per_depth` | 절점 | A/m |
| `electric_prescribed_node_ids`, `prescribed_electric_potential` | 전위 고정 절점 | (구조), V |
| Joule: `temperature`, `heat_flux`, `generated_heat_rate_per_depth`, `reaction_heat_rate_per_depth`, `residual_heat_rate_per_depth`, `outward_prescribed_heat_rate_per_depth`, `ambient_convective_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`, `applied_heat_rate_per_depth`, `thermal_prescribed_node_ids`, `prescribed_temperature` | [열](thermal_steady_boundary2d.md)과 같음 | K, W/m^2, W/m |
| `joule.temperature2d`: `evaluation_temperature` | 절점, σ를 평가한 T_i | K |

돌려주는 열 결과는 H(T_i)이고 σ는 T_i에서 평가한 값이며, 수렴 시 두 온도의 차이는 수렴 기준으로
제한된다.

`summary.json`에는 식별자, `diagnostics` 목록, `defaults_applied`, `resolved_inputs`(입력마다 작성한
글, SI 값, 단위), `extent` 줄, `timing.wall_time`, `field_units`·`field_locations`·`field_shapes`·
`field_components` 표, `mesh`(`nodes`, `triangles`), `study`, `balance`가 있고 값은 모두
`{"value", "unit"}`이다.

| `balance` 키 | 뜻 | 단위 |
|---|---|---|
| `current_imbalance_per_depth` | sum(반력 − 밖으로 지정 하중) | A/m |
| `maximum_residual_current_per_depth` | 자유 절점의 가장 큰 잔차 | A/m |
| `inward_electric_power_per_depth` | 공급 전력 sum(V I) | W/m |
| `joule_power_per_depth` | Joule 발열 적분 | W/m |
| `electric_power_imbalance_per_depth` | 공급 − Joule | W/m |
| Joule: `outward_heat_rate_per_depth` | sum(−반력 + 밖으로 지정 + 밖으로 대류) | W/m |
| Joule: `heat_rate_imbalance_per_depth`, `maximum_residual_heat_rate_per_depth` | 밖으로 − 열원; 자유 절점 최대 잔차 | W/m |
| Joule: `minimum_temperature`, `maximum_temperature` | | K |
| 영역: `outward_current_per_depth.<name>` | 고정 경계마다, 밖으로 양수 | A/m |

`depth`가 있으면 `*_per_depth` 값마다 그 총량(`joule_power`, `outward_current.<name>`, …, 깊이당
값 × 깊이)이 뒤따른다. `joule.temperature2d`는 `iterations`를 더한다. Picard 단계 또는 받아들인 Newton 걸음마다 기록 하나이며
`iteration_count`, `temperature_change`(K), `relative_electrical_conductivity_change`,
`minimum_temperature`, `maximum_temperature`, `maximum_residual_current_per_depth`,
`maximum_residual_heat_rate_per_depth`, `relative_residual`과 그 단계의 수지 열을 담는다. 값마다
단위가 붙으므로 0.2의 `iteration_units` 표는 없어졌고, `units`와 `mesh_length_unit`도 없다. Newton으로
풀면 `iterations` 바로 앞에 `"iteration_method": "newton"`을 쓴다. Picard 요약에는 이 키가 없으며(없으면
Picard) 키가 생기기 전의 바이트를 그대로 유지한다. 이 키는 기존 결과 형식에 더해지는 필드이며 형식
식별자는 그대로다. 이 키를 무시하는 독자는 기록을 이름 없는 방법의 반복으로 읽고, Newton 걸음과
Picard 걸음을 가려야 하는 독자는 이 키를 확인한다. 요약의 `resolved_inputs`는 수량만 담으므로
`iteration.method`는 거기에 없다.

CLI 종료값: 입력 오류 2, 풀이·비수렴·I/O 오류 1, 성공 0.
비수렴·범위 이탈은 Python에서 `JouleConvergenceError`로 이유·완료 이력·마지막
절점 온도를 보존한다. CLI는 이 근거를 stderr에 JSON 한 개로 출력한다: `status:"failed"`,
`reason`, Newton 풀이면 `iteration_method: "newton"`, `iterations`(위 기록), 비유한 값을 `null`로 쓴
`last_iterate: {"temperature": {"unit": "K", "values": [...]}}`, `nonfinite_temperature_count`.
**성공 출력 폴더를 만들지 않으며** 부분 성공으로 반환하지 않는다. 실패 근거는 stderr를 파일로
redirect해 보존한다.

## 전류의 열에 견주어 너무 거친 메시

전류의 열은 절점 사이에서 온도를 휘게 하는데 선형 요소는 곧습니다. 양 끝이 찬 막대를 길이 방향 요소 둘로 풀면 전류가 최대 20 % 많았고, 3D에서는
최고 온도 상승이 최대 25 % 틀렸는데 아무 말이 없었습니다. 이제 정상 Joule 문서(`joule.steady2d`, `joule.temperature2d`,
[`joule.steady3d`](joule_steady3d.md))는 푼 뒤에 경고합니다.

- **`W-SOURCE-RESOLUTION`**(`physics.<name>.prescribed_electric_potential`): 어느 요소 변을 따라 온도가 온도 폭(대류의 주위 온도 포함)의
  1.5 % 넘게 휩니다. 절점의 온도를 그대로 두고 모든 변의 가운데에 대해 열수지를 한 번 더 풀어 구합니다. 대류나 열유속이
  있는 표면의 변도 풉니다. 메시지가 그 값과, `mesh.element_size`에 그대로 쓸 요소 크기를 줍니다.
- **`W-CONDUCTIVITY-RESOLUTION`**(`electrical_conductivity`): 요소는 평균 온도의 σ를 쓰므로 전류가 어림으로 2 % 넘게 틀립니다. 전류를 가로질러
  온도가 많이 바뀌는 곳에서 뜨며, 열이 적어도 뜹니다.

결과는 그대로 돌려줍니다. `physics.<name>.accept`(예: `{"W-SOURCE-RESOLUTION": "<까닭>"}`)는 경고를 확인한 것으로 보아 `run --strict`가 통과합니다.
`joule.transient3d`와 결합 문서는 검사하지 않습니다.

기준은 코드보다 먼저 등록했습니다(2026-12-24). 오차는 요소 안까지 본 온도의 최대 오차를 온도 폭으로 나눈 것과 전류의 상대 오차 가운데 큰 것입니다.
사례는 무작위입니다: 전류와 나란하거나 가로지르는 층 하나~셋, 온도에 따라 늘거나 줄거나 그대로인 저항, 고정 온도와 대류, 직사각형·2D 영역·3D 층.
엔진과 코드를 나누지 않는 1차원 풀이와 견주었습니다. 규칙은 다른 600개로 골랐습니다. 옆면이 식는 막대는 길이 방향 요소 1~24개이고 굵기는 흔히 요소
하나입니다. 공기 중의 전선에 경고가 없던 것을 검토가 찾은 뒤에 따로 판정했습니다.

| 기준 | 사례 | 측정 |
|---|---|---|
| 5 %를 넘는 오차 가운데 경고 없음이 5 % 이하 | 층 구조 539개 | 126개 중 0: 충족 |
| 위와 같음 | 잘록한 도체 93개, 네 배 넘게 고운 메시와 비교 | 38개 중 하나(오차 5.1 %): 충족 |
| 1 % 아래의 오차 가운데 경고가 1 % 이하 | 위의 두 묶음 | 284개 중 0, 5개 중 0: 충족 |
| 위의 두 기준, 옆면에 대류가 있을 때 | 재료 하나~셋의 막대 709개, 핀 방정식과 비교(비오 수 0.004까지) | 경고 없음 92개 중 0(표면의 변을 풀기 전에는 73), 헛경고 512개 중 0: 충족 |
| 권하는 크기로 95 %에서 경고가 사라지고 오차가 5 % 아래 | 층 구조에서 경고한 2D 140개와 3D 61개, 옆면이 식는 막대 173개 | 138개, 58개, 172개: 충족. 다른 모양에서는 재지 않음 |
| 저장되는 값이 그대로 | 사례 가운데 81개(33개는 경고) | 비트까지 같음: 충족 |
| 경고가 뜨는 배포 예제 없음 | Joule 예제 셋 | 충족 |
| 시간 증가 5 % 이하 | 2D와 3D, 사면체 196,608개까지 | 0.4~2.8 %. 전도도가 상수인 3D에서 경고가 뜨거나 가까우면 최대 35 %: **등록했으나 미충족** |

열폭주에 가까우면 작은 오차가 스스로 만든 열로 커집니다. 다음 절을 보십시오.

## 정상 상태가 없는 경우 (열폭주)

전류의 열이 온도와 함께 늘면 정상 상태는 어느 전압이나 전류에서 끝나고, 그 위에서는 온도가 폭주합니다. 전압을 준 문서에서 저항이 온도에 따라
줄 때와 전류 밀도를 준 문서에서 저항이 늘 때 그렇습니다. 선형 요소는 절점 사이의 온도 상승을 잃으므로 그 끝이 실제보다 높습니다. 그 사이의 전압에는 정상
상태가 없는데도 풀이가 평범한 답을 주었고, 층을 지나는 요소가 24개일 때도 그랬습니다.

**`W-THERMAL-RUNAWAY`**(`physics.<name>.prescribed_electric_potential`, 전류를 준 문서는 `inward_current_density`)는 `joule.temperature2d`와
전도도 모델이 있는 `joule.steady3d`를 푼 뒤에 이를 알립니다. 세 가지로 말합니다.

- 이 전압이나 전류에는 *정상 상태가 없는 듯합니다*: 같은 메시의 2차 요소로 그 답에서 시작해 풀면 가까이에 답이 없습니다.
- 답이 정상 상태의 끝에서 약 0.5 % 안에 있어, 입력이나 메시가 조금만 바뀌어도 크게 바뀝니다.
- *정상 상태가 없을 수 있습니다*: 2차 요소로 풀면 답을 찾기 전에 온도가 전도도의 `valid` 범위를 벗어납니다.

결과는 그대로 돌려주고, `accept`가 경고를 확인한 것으로 봅니다. 이 검사는 어림이며 증명이 아닙니다. 온도 상승에 걸쳐 전도도가 적게 바뀌면 하지
않습니다. 먼저 선형 메시에서 끝까지의 거리를 재고, 그 거리가 요소가 감출 수 있는 온도에 견주어 작을 때만 2차 요소를 씁니다. 사면체가 60,000개를 넘으면
선형 메시만으로 판단하고, 요소가 거칠어 알 수 없다고 말합니다. `joule.transient3d`와 결합 문서는 검사하지 않습니다.

기준은 코드보다 먼저 등록했습니다(2026-12-24). 문서는 무작위입니다: 위의 층 구조에 저항이 줄어드는 층이 적어도 하나, 요소 1~24개, 허용오차 1e-7~10 K,
Picard와 Newton. 전압은 엔진과 코드를 나누지 않는 1차원 풀이로 구한 가장 큰 전압 V\*의 0.85~1.08배입니다. 규칙은 다른 550개로 골랐습니다.

| 기준 | 사례 | 측정 |
|---|---|---|
| V\* 위에서 준 답 가운데 경고 없음이 5 % 이하 | 새 문서 608개, 그런 답 50개 | 50개 중 1(요소 하나, V\*보다 0.6 % 위): 충족 |
| 0.97 V\* 이하의 답 가운데 경고가 1 % 이하 | 답 311개 | 311개 중 1(요소 하나): 충족 |
| 첫째 기준, 옆면에 대류가 있을 때 | 전류를 주고 저항이 늘어나는 막대 600개, 닫힌 해와 비교 | 47개 중 0: 충족 |
| 둘째 기준, 옆면에 대류가 있을 때 | 같은 막대 | 214개 중 0: 충족 |
| 0.97 V\* 이하의 답 가운데 경고가 1 % 이하, 옆면에 대류가 있을 때 | 전압을 준 재료 하나~셋의 막대, 핀 방정식과 비교, 답 301개 | 301개 중 5(1.7 %). 모두 요소 하나이고 30~69 % 틀림: **등록했으나 미충족** |
| 저장되는 값이 그대로 | 문서 하나 | 비트까지 같음: 충족 |
| 경고가 뜨는 배포 예제 없음 | Joule 예제 셋 | 충족 |
| 시간 증가 10 % 이하 | 끝에 가까운 문서와, 사면체 1,248~11,520개의 3D 막대 | 막대는 1~10 %, 문서의 가운데 값은 5 %. 그러나 문서의 35 %에서 10 %를 넘고 최대 실행의 4.4배: **등록했으나 미충족** |

전압을 주고 옆면이 식는 막대에서는 V\* 위의 답이 3개뿐이었고 모두 경고했습니다. 첫째 기준을 판정하기에는 너무 적습니다. 전류를 준 막대의 닫힌 해는
J\*² ρ₀ a = h P/A + k (π/L)²이며, P/A는 식는 둘레를 단면적으로 나눈 값입니다.

잘록한 평면 도체 101개(기준은 잘록한 곳에 요소가 6개 넘는 메시의 끝)에서는 V\* 위의 문서 54개가 모두 거부되어 판정할 답이 없었습니다. 0.97 V\* 이하의
답 35개에는 경고가 없었습니다.

판정하지 않기로 한 0.97 V\*~V\*에서는 70개 중 10개에 경고가 떴습니다. V\* 위의 답 50개는 모두 메시 탓이었습니다. 허용오차 1e-8 K로 다시 풀어도 같은 답이
나왔고, 느슨한 허용오차 때문에 나온 답은 없었습니다.

초로 적으면, 가장 나쁜 문서는 푸는 데 0.28초가 걸렸고 검사가 1.3초를 더했습니다(3D, 막대를 따라 요소 8개, V\*보다 1.4 % 위). 가장 많이 더한 시간은 23초짜리
실행에 15초입니다(큰 메시를 반복법으로 풀기 전에는 93초, 답 1,698개에서 경고는 모두 같음. 3D, 막대를 따라 요소 24개, V\*보다 1.3 % 아래). 둘 다 끝에 가까워 2차 요소가 필요합니다.

2차 요소를 쓰지 않아도 되는 조건은 표를 잰 뒤에 좁혔습니다. 선형 메시의 거리가 감춘 몫의 3배 + 0.01보다 클 때입니다(전에는 5배 + 0.03). 이 값을 고른
문서 608개와 새 문서 1,228개에서 두 조건의 경고가 모두 같습니다. 새 문서에서는 V\* 위의 답 96개 중 1개에 경고가 없었고, 0.97 V\* 이하 629개 중 4개, 그 사이
159개 중 20개에 경고가 떴습니다. 위의 시간은 새 문서와 좁힌 조건으로 잰 것입니다. 전도도가 적게 바뀌는 문서에서 검사를 더 건너뛰는 것(상승에 걸친 변화 0.5 대신
0.6)도 재 보았으나 쓰지 않았습니다. 두 묶음 모두에서 V\* 위의 답을 하나씩 더 놓쳤습니다.

전류를 준 경우, 양 끝이 찬 막대의 저항이 ρ₀ (1 + a θ)이면 닫힌 해 J\* = (π/L) (k/(ρ₀ a))^(1/2)가 끝입니다. 요소 2~24개에서 1.01~1.2 J\*의 전류는 모두
경고하거나 거부했고, 0.9 J\* 이하에는 경고가 없었습니다. 요소가 하나이면 이 검사는 놓치고 `W-SOURCE-RESOLUTION`만 뜹니다.

## 점으로만 닿은 도체

영역 문서에서 모서리 점으로만 닿은 두 도체에는 전류가 지날 공통 변이 없습니다. 그래도 요소는 전류를 흘려 보내며, 그 크기는
메시에 따라 다릅니다. 그러면 `electric.steady2d`, `joule.steady2d`, `joule.temperature2d`가
`physics.<name>.prescribed_electric_potential`에서 `W-CONTACT-WITHOUT-AREA`로 경고합니다([언제, 무엇으로 판정했나](electric_steady3d.md#변이나-점으로만-닿은-도체)).
둘이 겹치거나 변을 나누게 그리거나, 사이에 틈이나 절연체를 두십시오. `accept`로 확인한 것으로 표시합니다. 결과는 바꾸지 않습니다.

## 전류에 비해 거친 메시

전류가 모서리, 목, 단자 끝에서 요소가 따라가지 못할 만큼 급하게 꺾이거나 몰리면 `electric.steady2d`와 `joule.steady2d`가
`mesh.element_size`(직사각형은 `mesh.subdivision_count`)에서 `W-CURRENT-RESOLUTION`으로 저항의 어림한 오차, 자리, 쓸 크기를 알립니다([무엇으로 판정하고 얼마나
맞나](electric_steady3d.md#전류에-비해-거친-메시)). `joule.temperature2d`는 이 검사를 하지 않습니다. `accept`로 확인한 것으로 표시합니다. 결과는 바꾸지 않습니다.

## 검증·한계

직접 Python 호출과 결과를 비교하고 별도 1D 저항·발열 slab 해석식으로 단위 변환,
전류·전력·메시 수렴을 확인한다. 잘못된 키, 범위 이탈, 작은 완화에서의 비수렴,
기존 출력과 중단된 저장을 검사한다. 표기·길이 단위 불변성, 깊이 총량, 거부, 결과 이름은
`tests/simcase/test_units_electric_joule.py`가 검사한다. 기존 솔버의 독립 도구 비교는 유지하며
새로운 이산화는 추가하지 않는다.

이 계약은 위의 직사각형과 영역 형식, 단일 study에 한정된다. 경계면 전위, 축대칭 전도, 임의 σ 함수, 기준 전위만 주는 전류 조건, 단자 총량, 과도, 3D,
직사각형 문서의 Studio 실행, 릴리스는 제외한다. 저장한 필드는 `simcase.export`로 ParaView에서 볼 수 있다
([ParaView로 보기](overview.md#paraview로-보기)). 그 내보내기는 저장된 배열을 복사하고 FieldData
`units`와 `conventions` 블록을 더할 뿐 이 계약에 다른 것을 더하지 않는다. 입력 검증 통과는
실제 수치 수렴 보장이 아니다.
