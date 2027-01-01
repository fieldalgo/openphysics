# 직사각형의 headless 과도 열전도

[English](../../../../../packages/simcase/thermal_transient2d.md)

**한눈에 보기**

- **하는 일:** `thermal.transient2d`는 과도 열전도 엔진을 `simcase` 문서 API·CLI·버전 JSON/NPZ 이력에 연결합니다. 고정된 균질 직사각형 하나, P1 삼각형, 일관 질량과 후진 Euler, 초 단위 명시 시간, 균일 또는 affine 초기 Kelvin, 변 상수 또는 표본 Dirichlet 값, 상수 외향 열유속 또는 대류 변(정상 경계조건 계약과 같은 키, 시간에 무관)과 나머지 단열이며, 깊이당 계산입니다.
- **한계:** 시간 의존 열유속·대류, 복사, 가변 또는 영역별 k/c, 적응 시간 간격, Crank–Nicolson, 자동 연성, restart가 없습니다. 초기값을 projection하지 않고 유한한 음의 Kelvin을 clamp하지 않습니다.
- **검증:** 엔진 수치 기준은 galerkin 과도 열전도 검증 계약(아래 링크, 변경 없음)에 있고, 이 페이지는 문서·adapter·설치·저장 검사를 따로 나열합니다. 특정 커밋의 결과는 그 커밋의 CI 실행에서 확인하세요.

## 범위와 근거

`thermal.transient2d`는 기존 과도 열전도 엔진을 `simcase` 문서 API·CLI와
버전이 있는 JSON/NPZ 출력에 연결합니다. 고정된 균질 2D 직사각형에서
`c*dT/dt - div(k*grad T) = Q`를 적합 P1 삼각형·일관 질량·후진 Euler로 풉니다.
형상은 m로 변환하고 요청 시간은 명시적 초입니다. 계산은 단위 면외 깊이당 값입니다. `geometry`에
`background`나 `shapes`가 있는 문서는 대신 [영역 문서 계약](thermal_regions2d.md)을 따릅니다.

이 페이지는 headless 인터페이스를 설명합니다. Generic 광학 Studio route의
열 guard는 유지하며 전용 [정상 Studio](thermal_studio.md)는 별도입니다.
[과도 Studio 통합 가이드](thermal_transient_studio.md)에서 capability·시간view·
구현/검증 상태를 구분합니다. Schema수용만으로 browserroute·renderer가
활성화되지 않습니다.

구현·source 시험·설치 consumer·정확 CI·main 통합은 서로 다른 근거 단계입니다.
코드는 아래 계약을 정의하며 새 시험 결과가 아닙니다. Source 시험 부분집합은
공개 API·설치 배포·전체 수치 gate·플랫폼 수용을 인증하지 않습니다.
특정 커밋은 그 커밋의 명령 종료값·원 로그·artifact를 확인하세요.
엔진만의 통과를 headless 저장·CLI 통과로 승계하지 마세요.

## 엄격한 입력 문서

형식 `"openphysics": "0.3"`을 사용하며 모든 값이 단위를 함께 씁니다([문서 형식](document_format.md)).
평면 직사각형 형상은 `length_unit`(`m`, `mm`, `um` 등)을 선언하고, 네 경계는 그 단위의 숫자이며
정확히 미터로 바뀝니다. `depth`는 `null`(깊이 1 m당)이거나 길이이며, 길이를 주면 총량이 붙습니다.

| 구역 / 필드 | 허용 계약 |
|---|---|
| geometry.domain | xmin/xmax/ymin/ymax만; 엄격히 양의 크기 |
| materials | 빈 객체; 광학 재료나 영역별 계수 없음 |
| mesh.subdivision_count | 정확히 [nx,ny], 양의 JSON 정수; 4.0은 정수 개수가 아님 |
| physics | 이름이 식별자인 thermal.transient2d 항목 정확히 하나 |
| thermal_conductivity | 필수 양의 상수, 예: `"2.5 W/(m K)"` |
| volumetric_heat_capacity | 필수 양의 상수, 예: `"3600000 J/(m^3 K)"` |
| heat_source_density | 부호 있는 상수 Q, 예: `"8 W/m^3"`; 없으면 열원 없음 |
| initial_temperature | 필수: 0 K보다 높은 온도(예: `"300 K"`) 또는 아래의 affine 객체 |
| prescribed_temperature | 필수 변 매핑; 빈 객체는 완전 단열 |
| inward_heat_flux | 선택적 변→부호 있는 상수 매핑, W/m^2, 물체 안쪽이 양; 있으면 경계 layout 선택 |
| convection | 선택적 변→객체 매핑; 정확히 heat_transfer_coefficient(h >= 0)와 ambient_temperature(0 K 초과); 있으면 경계 layout 선택 |
| study | type="transient"와 time만 |
| study.time | `{"unit": "s", "values": [0, 0.1, 0.3]}` 같은 tagged array: 음이 아닌 시간 두 개 이상, 엄격히 증가; 0이 아닌 시작 허용. 또는 [단계로](document_format.md#단계로-적는-연구-시각) |
| results | 불리언 save_fields, plots; 기본값 true, false; plots=true 거부 |

알 수 없는 키(형식 0.2 키는 새 이름과 "did you mean" 포함), 숫자 자리의 불리언, 비유한 값,
공간 변화 열원, shapes, sweep, 혼합 physics는 코드가 붙은 진단과 경로로 거부합니다. 형식
0.2 직사각형 문서는 이름으로 거부하며(`E-FORMAT`), 형식 0.2 영역 문서도 마찬가지입니다
([재료 영역](thermal_regions2d.md)도 형식 0.3을 읽습니다). Reader는 모든 기본값을 `defaults_applied`에 남기며, 빠진 재료 상수,
초기 데이터, 시간 표본을 채우지 않습니다.

온도 초기값은 균일합니다. 유일한 구조화 초기 필드는 다음과 같습니다.

```json
{
  "type": "affine",
  "reference_temperature": "300 K",
  "temperature_gradient": {"unit": "K/m", "values": [5.0, 0.0]}
}
```

의미는 `T0(x,y)=reference_temperature + gx*(x-xmin_m) + gy*(y-ymin_m)`입니다. 원점은 전역
(0,0)이 아니라 SI 영역의 왼쪽 아래 모서리입니다. 기울기는 형상의 length_unit과 관계없이
K/m로 읽습니다. 초기값은 가정한 절점 순서가 아니라 실제 메시 좌표에서 계산합니다. 임의의
절점 배열, 식, 직렬화된 Python callback은 이 문서 형식에 속하지 않습니다.

### 경계 표본과 초기 일치

`left`, `right`, `bottom`, `top`만 허용합니다. 선택한 각 변은 외벽 전체를 덮고 공간적으로
일정한 값을 받습니다. 값은 모든 요청 시각에 반복되는 `"300 K"` 같은 온도이거나, study 시간마다
정확히 하나의 값을 가진 tagged array `{"unit": "K", "values": [...]}`입니다. 요청 시각 표본이며
보간이나 외삽은 없습니다. 지정하지 않은 변은 단열이며, 질량·시간 항이 과도 시스템을 잘 정의되게
하므로 완전 단열에도 인공 Dirichlet 고정이 필요 없습니다.

인접한 지정 변은 모서리 절점을 공유합니다. 전체 표본 수열이 정확히 같아야 하며, 같은 선택은
매핑 순서와 관계없이 하나로 합칩니다. 선택된 각 절점의 초기 온도와 첫 경계 표본은 다음을
만족해야 합니다.

```text
abs(initial_i - d_i(t0)) <= 32*eps*max(1 K, abs(initial_i), abs(d_i(t0)))
```

허용된 초기값은 정확히 보존되며 사영, 덮어쓰기, 잘라내기가 없습니다. 시간에 따라 변하지 않는
변 값도 t0에서 일치해야 합니다. 지정 변을 따라 변하는 affine 초기 필드는 일치 조건을 만족하지
않으면 변마다 상수인 경계로 나타낼 수 없습니다.

단위 일괄 변경부터 모든 절대 입력 온도(초기, 지정, 주변)는 0 K보다 커야 합니다(`E-DOMAIN`).
이전에는 유한한 음수 켈빈 입력을 받았습니다. 계산된 온도는 여전히 0 K 아래로 내려갈 수 있으며
선형 모델은 이를 잘라내지 않습니다. 일관 질량 행렬은 양수성이나 이산 최대 원리를 약속하지
않습니다. 부호 있는 Q로 가열과 냉각을 모두 다룹니다.

**너무 짧은 단계(`W-TRANSIENT-OVERSHOOT`).** 한 단계 동안 열이 요소 하나를 지나지 못하면, 데우기만 하는 물체에도 시작보다 차가운 곳이
나타납니다. 300 K인 10 mm 판(k 1 W/(m K), ρc 1e6 J/(m³ K), 요소 1 mm)의 한 변을 400 K로 올리면 1 ms 단계에서는 262 K까지
내려가고, 0.1 s 단계에서는 300 K 아래로 가지 않습니다. 열원과 유입 열유속에 열을 빼는 것이 없으면 어떤 온도도 그때까지의
시작·지정·주위 온도의 최솟값 아래로 갈 수 없고, 열을 넣는 것이 없으면 최댓값 위로 갈 수 없습니다. 풀이가 온도 폭의
1 %를 넘게 이 범위를 벗어나면 `study.time`에 그 시각과 온도를 담은 경고를 더합니다. 경고는 모든 재료에서 지금 단계에 맞는 요소 변의 길이와, 모든 요소에 충분히 긴 단계(요소마다 가장 긴 변 h로
h² ρc/(6 k), 그 가운데 가장 큰 값)도 말합니다. 그런 단계는 이력에는 너무 길 수 있습니다(다음 경고). 열원이 어디든 있으면 위쪽은 보지 않습니다. 발열층이 있는 한 적층에서
최고 온도가 300.1 K가 아니라 310.4 K로 나왔는데 경고가 없었습니다. 해는 바꾸지 않습니다. 경고가 없다고 단계가 충분히 짧은 것은 아닙니다. 이 판을 50 s 한 단계로 풀면
범위를 벗어나지 않고도 17 K 틀립니다. 다음 경고가 이를 맡습니다.

### 긴 단계의 시간 오차

후진 오일러는 참 이력보다 늦습니다. 늦는 크기는 대략 단계의 절반 × 온도 변화율의 변화율입니다. 풀이는 다시 풀지 않고 자기 단계들에서 절점마다, 시각마다 이 오차를 어림합니다.
가장 큰 어림이 온도 폭(시작·지정·주위 온도 포함)의 2.5 %를 넘으면 `study.time`에 **`W-TIME-STEP`**을 더해 그 시각, 크기(K), 오차를 약 1 %로 줄일 단계를 알립니다.
해는 바꾸지 않습니다. [`thermal.transient3d`](thermal_transient3d.md), 영역 문서, [`joule.transient3d`](joule_transient3d.md#한계), [`thermoelectric.transient3d`](thermoelectric3d.md#과도)도 같습니다. 연성·상변화 문서는 하지 않습니다.

이 어림은 실행 전체의 온도 폭에 견주어 판단합니다. 갑자기 시작한 직후에는, 그때까지 오른 만큼에 견주면 첫 걸음의 온도가 그보다 훨씬 더 틀릴 수
있습니다. 무작위 영역·사각형 문서 150건(2027-01-01)에서 판정한 138건 중 7건은 첫 걸음이 그 이른 상승의 6–18 % 틀렸는데 경고가 없었습니다.
실행 전체 폭으로는 0.5–2 %입니다. 마지막 시각과 실행 중 가장 높은 온도에서 5 % 넘게 틀리고 경고가 없는 것은 143건 중 2건이었고, 둘 다 메시
탓이었습니다. 시작 직후가 중요하면 처음 study 시각들을 촘촘히 주고, 그 간격을 반으로 한 실행과 견주세요. 감쇠의 역방향 오일러 한 걸음은 그 변화의 0.28까지
늦을 수 있습니다(검사가 한 걸음에 쓰는 상한).

`simcase.time_step_error.time_error(time, values, scheme="backward_euler")`는 모든 단계를 담은 저장 이력이면 무엇이든 받아, 값마다 시각마다 어림(계산값 빼기 참값)을 돌려줍니다.
`scheme="bdf2"`는 후진 오일러 한 단계 뒤의 BDF2입니다. 구동이 일정하면 어느 시각의 오차는 그때의 y″ × 그때까지의 Σh²/2이고, y″는 이웃한 단계의 변화율 차로 구합니다.
구동이 바뀌면 어림이 지나치게 큽니다(아래 한계). 가장 느린 감쇠 시간을 알면 `memory`(s)로 주십시오.

단계가 하나면 이웃이 없습니다. 이때 경고는 감쇠를 한 단계로 풀 때의 가장 큰 오차인 변화량의 0.28배를 줍니다.

기준은 코드 전에 등록했습니다(2026-12-24). 사례는 무작위 10 mm 판이나 막대(2D 또는 3D, 재료 하나나 둘)이고, 같은 메시에서 단계를 16배와 32배(3D는 8배와 16배)로 나눈
풀이를 외삽한 값과 견줍니다. 처음 두 묶음 뒤에 어림의 상한을 두 번 고쳤고(사후, post hoc), 표는 새 사례의 값입니다.

| 기준 | 측정 |
|---|---|
| 대류·유속·발열, 단계는 감쇠 시간의 0.02–1배: 가장 큰 어림이 가장 큰 오차의 0.5–2배인 사례 90 % 이상 | 116개 중 112개: 충족 |
| 오차가 1 %를 넘는 시각마다 같은 비교 | 976개 중 953개: 충족 |
| 5 % 넘는 오차는 모두 경고. 갑작스러운 온도, 복사, 온도 표, 단계 하나도 포함 | 119개 중 119개: 충족 |
| 오차 1 % 아래에는 경고 없음 | 38개 중 경고 0개: 충족 |
| 사인으로 바뀌는 지정 온도: 위 두 기준 | 5 % 넘는 11개 중 11개 경고: 충족. 1 % 아래는 없어서 다른 기준은 시험하지 못함. 어림은 오차의 3배쯤까지 |
| 채널의 BDF2 유동: 속도와 벽 힘 오차의 0.5–2배 | 일정한 힘 0.73–1.16, 갑작스러운 유입 0.77–2.9, 시간에 따라 바뀌는 유입 0.7–34: 등록했으나 미충족 |
| 어림에 드는 시간이 풀이의 5 % 이하 | 1 % 이하: 충족 |

- **한계: 구동이 바뀔 때.** 지정 온도가 사인이나 일정한 기울기로 바뀌면 어림이 지나치게 크고 헛경고가 잦습니다. 독립 검토에서는 1 % 안으로 맞는 사인 풀이 32개 중
  30개가 헛경고였고 어림이 오차의 31배까지 컸습니다. 여기서 잰 90개에서는 10개 중 0개, 많아야 3.3배였습니다. 실제 오차가 어림보다 큰 경우도 검토 사례의 9 %쯤 있습니다.
  여기서 잰 표본에서 5 % 넘는 오차를 놓치지는 않았습니다(사후, post hoc). 메시지는 어림이 대개 지나치게 크다고 말합니다. 단계를 더 줄이기 전에 단계 길이가 절반인 풀이와 견주십시오.
- **한계: 빠르게 늘어나는 단계.** 위의 풀이는 단계가 많아야 1.15배씩 늘어납니다. 단계가 1.1–3배씩 늘어나는 무작위 감쇠 600개에서는 55 %에서 어림이 오차의 2배를 넘었고,
  절반보다 작은 경우는 없었습니다(사후, post hoc).
- **켜고 끄는 열원**(`heat_source_window`): 전환 시각은 늘 study 시각이며, 합을 전환마다 새로 시작합니다. 사후(post hoc) 규칙이고, 등록한 뒤 새 3D 사례 120개로 쟀습니다.
  5 % 넘는 오차 19개에 모두 경고했고, 1 % 아래 19개에는 경고가 없었으며(이 규칙이 없으면 14개), 어림의 89 %가 오차의 0.5–2배였습니다. 켜진 동안이나 꺼진 동안이 단계 하나면
  상한만 있어 오차의 22배까지 크고, 그때 메시지는 어림이 대개 지나치게 크다고 말합니다. `time_error`는 이 시각들을 `switches`로 받습니다.
- 유동 기준은 **등록했으나 미충족**입니다. 속도는 바뀌는 유입을 거의 곧바로 따르므로, 오차가 어림의 가정처럼 단계마다 쌓이지 않습니다.
  [유동 문서](transient_flow.md#결과)는 경계로 유량을 지정하지 않을 때만 이 어림을 씁니다. 유입이 바뀌면 단계 길이를 반으로 줄인 풀이와 견주십시오.

### 내향 열유속과 대류 변

`inward_heat_flux`와 `convection`은 [정상 경계 계약](thermal_steady_boundary2d.md)의 키이며 같은
코드가 읽습니다: `{side: "-2 W/m^2"}`(양수는 물체를 가열)와
`{side: {"heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": "300 K"}}`.
`left`, `right`, `bottom`, `top`만 허용하고, 각 조건은 외벽 변 전체를 덮으며, 같은 변의 열유속
하나와 대류 하나는 더해지고, `prescribed_temperature`에도 있는 변은 거부합니다(`natural condition
overlaps a fully prescribed-temperature side`). 엔진은 외향 열유속 g = `0.0 - inward_heat_flux`
(정확한 부호 반전)를 받으며 조건은 `galerkin.transient_heat.solve_transient_heat`와 같이
`q.n = g + h*(T - T_a)`입니다.

값은 상수입니다. tagged array 표본, callback, 복사는 없습니다. 정상 문서와 달리 고정이 필요
없습니다. 질량·시간 항이 시스템을 잘 정의되게 하므로 빈 지정 매핑과 h=0의 문서는 유효한 단열
평판입니다. 두 키 중 하나라도 있으면(빈 매핑이어도) 아래의 경계 결과 쌍
`thermal.transient2d-result-v4` / `thermal2d-transient-p1-node-cell-boundary-v2`를 선택하고, 두 키가
모두 없는 문서는 `thermal.transient2d-result-v3` / `thermal2d-transient-p1-node-cell-v2`를 저장합니다.

과도 Studio 경로는 기본 쌍만 보여 주며 이런 문서를 검증 전에 거부합니다(`unsupported_physics`,
작업 없음). API나 CLI로 headless 실행하세요. 영역 문서는 이 키를 받지 않습니다.

## 완전한 최소 JSON

제공하는 `transient_thermal_uniform` 예제입니다.

```json
{
  "openphysics": "0.3",
  "name": "Insulated constant-source transient heat",
  "geometry": {"length_unit": "m", "depth": null,
               "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
  "materials": {},
  "physics": {
    "heat1": {
      "type": "thermal.transient2d",
      "thermal_conductivity": "2.5 W/(m K)",
      "volumetric_heat_capacity": {"value": "4 J/(m^3 K)",
                                   "accept": {"W-MAGNITUDE": "manufactured solution"}},
      "initial_temperature": "300 K",
      "prescribed_temperature": {},
      "heat_source_density": "8 W/m^3"
    }
  },
  "mesh": {"subdivision_count": [4, 4]},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0.0, 0.1, 0.3]}},
  "results": {"save_fields": true, "plots": false}
}
```

4 J/(m^3 K)의 열용량은 어떤 재료보다 훨씬 작으며, `accept` 주석은 `W-MAGNITUDE` 경고를 숨기지 않고
인정된 경고로 모든 출력에 남깁니다.

독립 수학 기대값은 `T=300+(8/4)*t` K, 영 flux와 영 thermostat 반력입니다.
해석적 기대값이며 이 페이지에서 관측한 출력이 아닙니다.

시간변 변 데이터는 나머지 조건이 호환되는 모델에서
`"left": {"unit": "K", "values": [300.0, 300.2, 300.6]}`으로 지정할 수 있습니다.
각 표본은 해당 요청 시간에 대응하며 두 번째 인접 변을 선택하려면 공유 꼭짓점에서
같은 수열이 필요합니다.

제공하는 `transient_thermal_boundary` 예제(`python -m simcase example transient_thermal_boundary`)는
400 K의 0.05 m × 0.01 m slab이며 `"convection": {"right": {"heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": "300 K"}}`
외에는 단열입니다(k = 50 W/(m K), c = 3.6e6 J/(m³ K), Bi = 0.5). 80 s까지 5 s마다 풀고 저장합니다.
온도장은 x 방향 1차원이며 `refsol.transient_heat_robin`의 대류 slab 급수와 비교할 수 있습니다.
아래 [기준](#한계와-검증-단계)에 측정한 일치를 기록합니다.

## Python API와 이식 가능한 CLI 재현

패키지 설치 후 저장소 루트에서 다음 Python snippet을 실행합니다.
자체 임시 부모를 만들고 UTF-8 JSON을 쓰며 새롭고 서로 다른 출력 경로를 사용합니다.
공개 API와 CLI를 모두 보여주는 예시이며 어느 OS에서 이 명령이 실행됐다는 기록이 아닙니다.

```python
import copy
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from simcase import Document, TransientThermalRunResult, examples, run

work = Path(tempfile.mkdtemp(prefix="openphysics-transient-"))
model = copy.deepcopy(examples.TRANSIENT_THERMAL_UNIFORM)
model_path = work / "model.json"
model_path.write_text(json.dumps(model, ensure_ascii=False), encoding="utf-8")
doc = Document.load(model_path)
result = run(doc, verbose=False)
assert isinstance(result, TransientThermalRunResult)
summary = result.summary()
result.save(work / "api-results")
subprocess.run([sys.executable, "-m", "simcase", "validate", str(model_path)],
               check=True)
subprocess.run([sys.executable, "-m", "simcase", "run", str(model_path),
                "-q", "-o", str(work / "cli-results")], check=True)
print(work)
```

동등한 CLI 진입점은
`python -m simcase example transient_thermal_uniform`,
`python -m simcase validate model.json`,
`python -m simcase run model.json -q -o fresh_results`입니다.
`-o`가 없으면 모델 옆의 `<model-stem>_results`가 출력 기본값입니다.
필드를 저장하지 않더라도 새 경로를 사용하세요.
처리된 문서·JSON·파일 누락 load 오류는 CLI exit2,
처리된 run/save/fresh-output 오류는 exit1, 성공은 exit0입니다.
종료 코드는 정확한 실제 실행에서 관측한 경우에만 실측 근거입니다.

`run(Document, verbose=False)`는 문서를 검증·복사한 뒤 SI 직사각형을 만들고
직렬화 초기·경계 데이터를 표본화해 기존 과도 엔진을 한 번 호출합니다.
`TransientThermalRunResult`는 `doc`, `solution`(galerkin 이름의 엔진 배열), `timings`, `log`와
등록부 이름의 아래 장 배열을 노출합니다.
Run snapshot은 호출자의 원 문서 변경과 격리됩니다. Run 뒤 `result.doc`의 값이
하나라도 바뀌면 name·results 옵션을 포함해 summary/save가 결과를 거절합니다.
모든 옵션은 run 전에 설정하세요. 매핑 순서만 바뀌는 것은 문서 의미 변경이 아닙니다.
직렬화 전에 raw 배열과 metadata를 재검증하며 적대적 코드에 대한 불변성·인증은 아닙니다.
EM 전용 `build_mesh`·`solve_point`는 이 physics를 거절하므로 `run`을 사용하세요.

## Raw 이력과 단위

`result_format="thermal.transient2d-result-v3"`, `field_layout="thermal2d-transient-p1-node-cell-v2"`입니다
(형식 0.2 식별자 `-result-v1`/`-cell-v1`은 은퇴). N은 절점, M은 삼각형, Nt는 요청 시간, D는 정렬된
고유 지정 절점 수입니다.

| 수치 NPZ 키 | Shape | 위치 / 시간축 | 단위 |
|---|---|---|---|
| node_coordinates | (N,2) | nodes / static | m |
| triangles | (M,3) | CCW integer connectivity / static | (구조) |
| time | (Nt,) | requested_times / time | s |
| temperature | (Nt,N) | nodes / time | K |
| heat_flux | (Nt,M,2) | triangle_centroids / time | W/m^2 |
| generated_heat_rate_per_depth | (Nt,N) | nodes / time | W/m |
| reaction_heat_rate_per_depth | (Nt-1,N) | nodes / time[1:] | W/m |
| residual_heat_rate_per_depth | (Nt-1,N) | nodes / time[1:] | W/m |
| heat_storage_rate_per_depth | (Nt-1,N) | nodes / time[1:] | W/m |
| stored_heat_per_depth | (Nt,) | domain / time | J/m |
| thermal_energy_functional_per_depth | (Nt,) | domain / time | J K/m |
| prescribed_node_ids | (D,) | prescribed_nodes / static | (구조) |
| prescribed_temperature | (Nt,D) | prescribed_nodes / time | K |

초기 frame에는 정확히 수용한 T0·그 flux·진단용 f0가 있습니다. 초기 반력·step 잔차·storage rate는
없으며 Nt-1 배열의 시간축은 `time[1:]`입니다(이전의 `rate_time_s`는 없어졌습니다). 빈 지정 매핑에서는
D=0이며 지정 온도 이력은 (Nt,0)입니다.

`inward_heat_flux`나 `convection`이 있으면 식별자는 `result_format="thermal.transient2d-result-v4"`,
`field_layout="thermal2d-transient-p1-node-cell-boundary-v2"`이고 NPZ는 위 열세 배열에 step별 이력 두
개를 더합니다.

| 수치 NPZ 키 | Shape | 위치 / 시간축 | 단위 |
|---|---|---|---|
| outward_prescribed_heat_rate_per_depth | (Nt-1,N) | nodes / time[1:] | W/m |
| outward_convective_heat_rate_per_depth | (Nt-1,N) | nodes / time[1:] | W/m |

엔진의 G(적분한 처방 외향 열유속, 모든 step에서 같음)와 C_n = H*T_n - B(step 끝의 대류 외향 rate)이며
수지는 `storage_n = source_n + reaction_n - G - C_n`이 됩니다. Summary의 `outward_heat_rate_per_depth`는
`sum(G + C_n - reaction_n)`, `heat_rate_imbalance_per_depth`는 이 식의 불균형입니다. 지정 온도 반력의
부호는 그대로입니다.

양의 고정 절점 반력은 열을 주입하고 자유 절점 반력은 0입니다.
외향 열은 Dirichlet thermostat 기여이며 별도로 복원한 경계 flux 적분이 아닙니다.

```text
storage_n = M*(T_n-T_n-1)/dt_n
residual_n = storage_n + K*T_n - source_load_n
reaction_n = residual_n on fixed DOFs; zero on free DOFs
(H_n-H_n-1)/dt_n = sum(source_load_n) + sum(reaction_n)
outward_D,n = -sum(reaction_n)
H_n = 1^T*M*T_n                  [J/m]
V_n = .5*T_n^T*M*T_n             [J K/m; not stored heat]
```

Rate와 H는 면외 깊이당 값이며 실제 두께 m를 곱하면 W와 J입니다.
온도·flux에는 두께를 곱하지 않습니다. H는 상수 열용량의 현열량에 대해 0K를 선택한
기준이며 보편적 절대 enthalpy 모델이 아닙니다. 일반적 H/V 단조성을 주장하거나
직접 요소 flux 적분을 유한 메시의 약형 반력과 같다고 해서는 안 됩니다.

## Summary와 저장 파일

`summary()`는 다음과 같은 JSON 유한 metadata를 반환합니다.

- `name`, `physics_name`, `physics_type`, 결과/layout 식별자, `diagnostics` 목록, `defaults_applied`,
  `resolved_inputs`, `extent` 줄, `mesh`, `study`(그 `time`은 tagged array), `{"value", "unit"}` 꼴의 입력.
- `field_units`(구조 배열은 없음), `field_locations`, `field_time_axes`(정적 배열은 없음),
  `field_shapes`, `field_components`.
- Nt 시간 전체의 `minimum_temperature`, `maximum_temperature`, `generated_heat_rate_per_depth`,
  `stored_heat_per_depth`, `thermal_energy_functional_per_depth`(tagged array `{"unit", "values"}`).
- Nt-1 step의 `heat_storage_rate_per_depth`, `outward_heat_rate_per_depth`,
  `heat_rate_imbalance_per_depth`. 불균형은 sum(storage)-sum(source at step end)-sum(reaction)입니다.
- `prescribed_nodes`, `save_fields`, `timing.wall_time`, 정의 문자열 `reaction_sign`,
  `balance_equation`, `heat_content_definition`, `quadratic_functional_definition`.
- 경계 layout에서는 `inward_heat_flux`, `convection`, Nt-1 step의
  `outward_prescribed_heat_rate_per_depth`, `outward_convective_heat_rate_per_depth`,
  `outward_reaction_heat_rate_per_depth`, `outward_sign`, `natural_condition`을 더하고,
  `outward_heat_rate_per_depth`, `heat_rate_imbalance_per_depth`, `reaction_sign`,
  `balance_equation`은 세 항의 합을 설명합니다.
- `depth`를 주면 각 `*_per_depth` 값 뒤에 그 깊이의 총량이 붙습니다.

시간 측정은 adapter 메시/준비와 solver 호출을 구분하며 전용 호스트 성능 기준선이나
이식 가능한 시간 보장이 아닙니다. Summary 생성은 배열 유한성·차원/인덱스/CCW 형상·
시간 유효성과 문서/재료/시간 일치를 검사합니다. 검증이지 출처 인증이나 독립 물리
증명은 아닙니다.

저장은 UTF-8 `model.json`, `log.txt`, 선택적 `fields.npz`를 쓰고
`summary.json`을 마지막에 씁니다. 임시 `.incomplete` 표시는 보존된 미완료 출력에
남으며 성공하면 제거됩니다. `save_fields=false`이면 JSON/log/summary는 있지만
NPZ는 없습니다. 해석은 계속 전체 이력을 보존하고 summary/save도 배열을 복사·검증합니다.
필드 비활성화는 streaming이나 메모리 상한이 아닙니다. Plot을 생성하지 않습니다.

NPZ에는 수치 장과 비객체 scalar 문자열 `result_format`, `field_layout`,
`metadata_json`이 있습니다. 마지막 항목에는 같은 인코딩 summary
metadata가 들어갑니다. Pickle 없이 읽으세요.

```python
import json
import numpy as np

with np.load(work / "api-results" / "fields.npz", allow_pickle=False) as fields:
    times = fields["time"]
    temperature = fields["temperature"]
    rates = fields["heat_storage_rate_per_depth"]
    metadata = json.loads(str(fields["metadata_json"]))
    assert temperature.shape[0] == len(times)
    assert rates.shape[0] == len(times) - 1
```

저장한 모델과 이력은 조사에 사용할 수 있지만 이 출력에서 solver를 restart/resume하는
loader는 없습니다.

## 출력 소유권·실패·메모리

출력 경로는 존재하면 안 됩니다. 파일·빈/비어 있지 않은 디렉터리·끊어진 symlink를
덮어쓰지 않고 거절합니다. CLI는 해석 전에 새 경로인지 검사하고 save는 공유 정상 저장
소유권 구현으로 자신의 디렉터리를 확보합니다. 저장·정리가 반환될 때까지 호출자가
출력과 임시 인접 pin 경로를 독점해야 합니다. 관측한 외부 파일·디렉터리/파일 교체는
소유 출력으로 오인해 삭제하지 않고 보존합니다. 일반 실패에서는 알려진 소유 데이터만
정리합니다. 앞선 실패 뒤에는 완료 summary를 쓰지 않으며 log나 미완료 파일만으로
성공을 입증할 수 없습니다.

소유권 검사와 사용 사이에 적대적 외부 writer가 경로를 바꾸는 상황의 원자적 보호나
crash rollback은 아닙니다. Windows 저장에는 같은 볼륨 hard-link 지원과 공유 native
resource 수명 계약이 필요하며 미지원 파일시스템은 명시적으로 실패합니다.
실제 플랫폼에서 native rename/replace/cleanup 성공을 측정해야 합니다.
Linux 통과·classifier·universal wheel은 Windows/macOS 수용을 인증하지 않습니다.

Adapter는 초기 데이터 projection·온도 clamp·경계 표본 보간·이력 downsample·
solver gate 변경을 하지 않습니다. 엔진 step 오류는 physics 이름이 붙은 adapter 오류의
chained cause에 시간 context를 보존하며 실패 시 부분 결과를 반환하지 않습니다.
Run 뒤 문서 값 변경은 거절하고 배열·metadata는 직렬화 전에 재검증하며 호출자의
동시 변경은 지원하지 않습니다.

전체 이력은 O(Nt*(N+M)) 메모리와 sparse factor·임시 메모리를 사용합니다.
Save·summary에는 추가 검증 복사본·압축 buffer가 필요합니다. 큰 요청은 할당에 실패할
수 있으며 숨은 restart·streaming 보장은 없습니다.

## 한계와 검증 단계

시간 의존 열유속·대류, 복사, 가변/영역별 k/c, 임의 메시/절점/수식 직렬화, adaptive time step,
Crank–Nicolson, 경계 layout의 열 Studio 렌더링, 자동 연성, restart는 추가하지 않습니다.
열→기계 문서 계약의 범위를 넓히지 않습니다.

경계 키의 사전 등록 기준(`tests/simcase/test_transient_boundary.py`): S1 문서 실행은 직접
`solve_transient_heat` 호출과 bit 단위로 같다. S2 경계 키가 없는 문서는 기본 식별자·배열·summary
키·값을 유지한다. S3 40×2 셀, dt = 1 s, 80 s까지의 대류 slab 문서(Fo = 0.44, Bi = 0.5)는 80 s에서
`refsol.transient_heat_robin` 급수와 100 K 상승 척도의 상대 L2 오차 <= 2e-3로 일치한다(2026-11-02
Linux 측정 2.0e-4; 제공 예제 [20,2]·4 step은 5.6e-3이며 예시일 뿐 기준이 아님; 형식 0.3으로 고친 시험은
2026-11-10 Linux에서 1.978e-4를 재현). S4 잘못된 키는 정상 계약의 코드와 경로로 거절되고 출력이 없다. S5 경계 layout은 step별 두 배열과 함께 meshio로 내보내지고
이전 layout은 변하지 않는다.

기존 [엔진 수치 gate](../galerkin/transient_heat_validation.md)는
불변입니다.
Schema 검증·source adapter 시험·독립 직렬화 해석/단위/이력/음성 대조·
격리 설치 consumer·정확한 sdist/wheel 내용과 byte·Studio 거부/stale-state 검사·
native 저장 회귀를 각각 기록하세요. 구현이나 정적 개수는 관측한 통과가
아닙니다. 최종 공개 API 수용에는 정확한 통합 source와 설치/CI 근거가 필요하며
릴리스에는 결과 main 커밋의 검사 성공도 필요합니다.
