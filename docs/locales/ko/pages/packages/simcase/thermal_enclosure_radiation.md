# 열 문서의 면 사이 복사 교환(`enclosure_radiation`)

`thermal.steady2d` 평면 영역 문서와 `thermal.steady3d` 문서는 `enclosure_radiation`을 받습니다. 나열한
경계는 형상의 빈 공간(공동, 두 물체 사이 틈)을 사이에 두고 서로 회색 확산 복사를 주고받고, 서로 보지 못하는
부분으로는 주변과 주고받습니다. 풀이는 galerkin의 [2D](../galerkin/enclosure_radiation.md) 또는
[3D](../galerkin/enclosure_radiation_3d.md) 면 사이 교환이며 시야 인자도 galerkin이 계산합니다. 물리 검증은
그 문서에 있습니다.

```json
"physics": {"heat": {
  "type": "thermal.steady2d",
  "prescribed_temperature": {"bottom": "1000 K", "top": "500 K"},
  "enclosure_radiation": {"outer": {"emissivity": 0.8, "ambient_temperature": "300 K"}}
}}
```

## 입력

- `enclosure_radiation`: `{경계 이름: {"emissivity": <[0, 1]의 수>, "ambient_temperature": "<K>"}}`,
  `radiation`과 같은 꼴입니다. 이름은 `radiation`이 받는 경계 이름입니다. 2D에서는 변, 경계 태그(빈 공간
  피처의 경계, 예: `outer`), 바깥 선택, 3D에서는 태그, 이름 있는 경계 선택, 출처 이름, 피처 id입니다. 나열한
  각 면은 자신이 보는 다른 모든 나열 면과 교환하고, 나머지 시야로는 자기 주변 온도의 주변과 교환합니다.
- 방사율은 맨 JSON 수입니다. [0, 1] 밖 방사율과 0 K 이하 주변 온도는 그 경로에서 거부합니다(`E-DOMAIN`). 빈
  객체는 키가 없는 것과 같습니다.
- 나열 여부와 상관없이 모든 바깥 면은 불투명합니다. 나열한 면에 `convection`, `natural_convection`,
  `inward_heat_flux`를 함께 줄 수 있지만 `radiation`은 안 됩니다. 한 경계는 복사 모형 하나를 받습니다. 두 이름이
  메시 변이나 면을 함께 갖는 곳도 같습니다.
- 교환은 고정점이 되지 않습니다. 문서에는 여전히 지정 온도나 온도를 붙잡는 `convection`,
  `natural_convection`, `radiation`이 있어야 합니다.

## 거부(풀이 전)

| 문서 | 거부 |
|---|---|
| 축대칭 구성 요소 | `physics.<n>.enclosure_radiation`의 `E-CONTRACT`(회전면 사이 시야 인자 없음) |
| `thermal.transient2d`, `thermal.transient3d` | `physics.<n>.enclosure_radiation`의 `E-CONTRACT`(과도 풀이는 받지 않음) |
| 사각형 문서 | `physics.<n>.enclosure_radiation`의 `E-CONTRACT` |
| 한 이름이 `radiation`과 `enclosure_radiation`에 함께 있음 | `physics.<n>.enclosure_radiation.<이름>`의 `E-CONTRACT` |
| 3D 문서가 나열한 메시 면이 3000개 초과 | `physics.<n>.enclosure_radiation`의 `E-DOMAIN`, 개수 포함(galerkin 한도; 시야 인자는 개수의 제곱으로 늘어남) |
| 모르는 이름 | `physics.<n>.enclosure_radiation.<이름>`의 `E-SELECTION-UNKNOWN` |
| 온도가 모두 지정된 면 위의 이름 | `radiation`과 같음 |

종류 거부 문장은 *physics.<n>.enclosure_radiation: radiation exchange between surfaces is read by
thermal.steady2d (planar region documents) and thermal.steady3d; <사유>*입니다. simcase의 3D 문서에는 열 접촉
키가 없어 그 조합은 생기지 않습니다.

## 결과

결과 형식, 배치, 저장 배열은 바뀌지 않습니다. 요약에 `enclosure_radiation` 입력과 바깥으로 나가는 교환
합계가 더해집니다: `outward_enclosure_radiative_heat_rate_per_depth`(W/m, 2D, 깊이 합계 W 포함) 또는
`outward_enclosure_radiative_heat_rate`(W, 3D), galerkin 절점 열률의 합(양수는 물체를 떠남).
`outward_heat_rate`와 열수지가 이를 셉니다. galerkin은 면이 아니라 절점마다 열률을 주므로 경계 이름별
합계는 보고하지 않습니다. 저장한 절점 배열에는 교환이 없으므로, 절점 열수지는 요약의 합계를 더해야
닫힙니다.

3D 실행은 galerkin이 `EnclosureBalanceWarning`을 내면 `physics.<n>.enclosure_radiation`에 진단
`W-ENCLOSURE-BALANCE`를 더합니다. 공동을 완전히 둘러싸거나 시야의 2 % 이하만 빼고 서로 닫힌 면들이, 서로 교환하는
열의 3 %를 넘는 열을 주변 온도와 주고받는 경우입니다. 완전히 둘러싸지 않으면 실제로 그만큼 작은 틈이 있는지 묻습니다.
그 밖에는 그 열이 시야 인자의 오차입니다. `result.doc`을 다시 실행하면 이 항목을 먼저 거둡니다
([규칙과 측정한 오차](../galerkin/enclosure_radiation_3d.md#닫힌-함체의-열수지)).

## Studio

Studio 화면에는 아직 교환 페이로드가 없습니다. 서버는 비어 있지 않은 `enclosure_radiation`을 작업을 시작하기
전에 이름으로 거부합니다. 2D 영역 경로(정상·과도)는 `path` `physics.<n>.enclosure_radiation`의
`invalid_document`, 3D 실행 경로는 그 경로의 400 `E-CONTRACT`이고, 빌더 검사가 이를 Run 아래에 보고합니다.
문장은 *physics.<n>.enclosure_radiation: Studio has no payload for radiation exchange between surfaces yet; run
the document with simcase*입니다. 화면은 바뀌지 않습니다.

## 검증(2026-12-15)

구현 전에 등록했습니다. `tests/simcase/test_enclosure_radiation_documents.py`,
`tests/simcase/test_studio_enclosure_radiation.py`. 문서: 10 mm 틈을 두고 마주 보는 폭 100 mm, 두께 2 mm
띠 두 개(2D)와 4 mm 공동이 있는 10 mm 정육면체(3D).

| 검사 | 결과 |
|---|---|
| E1: `run`과 시험이 만든 `enclosure_radiation` 인자로 엔진을 직접 부른 결과(같은 메시·다른 인자), 온도 SHA-256 | 같음, 2D·3D |
| E2: 모든 방사율 0과 키가 없는 문서 | 비트까지 같음, 2D·3D |
| E4: 위 거부 각각, 엔진 호출 없음; 3D 면 한도는 시험에서 10으로 낮춤 | 충족 |
| S1: Studio 거부 | 충족 |
| 요약의 경계별 바깥 열률(등록한 결과) | **등록했으나 미충족**: 합계만. galerkin 열률은 절점 값이고 한 절점이 나열 이름 둘에 걸칠 수 있음 |

기록(실행 전 기대 적음): R1, d/w = 0.1인 검은 띠 두 개(방사율 1, 주변 1 K, 각 면이 거의 등온이도록 k = 1e5
W/(m K)): F21 = (T2⁴ − q2/(w σ)) / T1⁴ = 0.904988, Hottel 교차선 값 √(1 + (d/w)²) − d/w = 0.904988과 상대 차
2.2e-9(기대 1 % 안). 사후(등록 안 함): 두 시험 문서의 열수지는 교환을 세어 상대 1e-12 이하로 닫히고, 닫힌
3D 공동의 알짜 바깥 교환은 −8.9e-9 W로, 닫힌 함체는 알짜 열을 주고받지 않습니다.

## 한계

- 정상 평면 2D와 정상 3D만. 축대칭, 과도, 줄 열·열탄성 문서, Studio에서는 쓰지 않습니다.
  다중물리 문서에서는 `thermal.steady3d` 항목이 받습니다.
- 문서 전체 합계 하나이며, 경계 이름별 값은 없습니다.
- 3D는 나열 면 3000개 이하. 2D는 galerkin 비용이 나열 변 수의 제곱으로 늘어납니다.
- 한 면이 다른 면의 일부를 가리는 닫힌 3D 함체는 시야 인자 오차만큼 주변 온도로 열을 잃습니다. 그 양이 크면
  `W-ENCLOSURE-BALANCE`가 알립니다(결과).
- 회색·확산·불투명 면만. 매질 참여 없음.
