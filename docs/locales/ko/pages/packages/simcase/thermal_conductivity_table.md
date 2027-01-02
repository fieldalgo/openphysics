# 열 문서의 온도 의존 열전도도(`temperature_table`)

재료의 `thermal_conductivity`는 값 하나 대신 온도에 대한 k 표로 줄 수 있습니다.
`thermal.steady2d`·`thermal.transient2d` 영역 문서(평면·축대칭)와 `thermal.steady3d`·`thermal.transient3d`
문서가 이를 읽고, 풀이는
galerkin의 [k(T) Newton 반복](../galerkin/thermal_nonlinear_conductivity.md)으로 진행합니다.

```json
"materials": {
  "steel": {"thermal_conductivity": {
    "model": "temperature_table",
    "temperature": {"unit": "K", "values": [250, 400, 900]},
    "values": {"unit": "W/(m K)", "values": [45, 42, 30]}}}
}
```

## physmat의 표

정상 열 문서(`thermal.steady2d` 영역 문서, `thermal.steady3d`)는 점을 쓰는 대신 physmat의
[온도 표](../physmat/overview.md#온도-표-출처-있음-선형-외삽-없음) 하나를 부를 수 있습니다:

```json
"shapes": [{"name": "spreader", "type": "rect", "x": 0, "y": 0, "w": 10, "h": 5,
            "material": "physmat:copper_vs_temperature"}]
```

읽기 단계가 표의 점을 SI로 그 재료의 `temperature_table` 기록으로 삼으므로, 아래의 검사·모형·거부·결과는
같은 점의 로컬 표와 같습니다(상대 1e-12 안, Linux에서 비트 동일). 요약은 출처를 밝힙니다:
*material physmat:copper_vs_temperature: thermal_conductivity temperature table, 31 points, 150
to 1357.6 K, linear, not extrapolated (physmat, relative uncertainty 4.0%; Ho, C.Y., Powell, R.W.
& Liley, P.E., …)*. 표 밖의 온도는 로컬 표처럼 거부하되, *extend the table* 대신
*"physmat:copper_vs_temperature" is physmat's sourced table and is not extended; give a local
temperature_table that covers these temperatures, with your own source*라고 씁니다. 과도 열, Joule,
역학, 다중물리 문서는 라이브러리 재료를 읽지 않으므로 이런 참조를 이름으로 거부합니다(`E-CONTRACT`).
어떤 종류도 표를 상수로 바꾸지 않습니다.

## 물성 하나를 physmat에서

로컬 기록은 물성 하나를 physmat 표에서 받고 나머지는 직접 줄 수 있습니다. 과도 열은 이렇게
physmat의 표를 씁니다. 체적 열용량을 숫자 하나로 주는 표가 없으므로 기록이 직접 적습니다.

```json
"materials": {
  "al": {"thermal_conductivity": "physmat:aluminum_vs_temperature",
         "volumetric_heat_capacity": "2.4e6 J/(m^3 K)"}
}
```

- **어디서.** 열 문서에서는 `thermal_conductivity`만(Joule 종류는 `electrical_conductivity`를 같은 방식으로
  받음: [Joule 가열](electric_joule.md)), 그 표를 읽는 곳에서: `thermal.steady2d`·`thermal.transient2d`
  영역 문서, `thermal.steady3d`·`thermal.transient3d`. 정상 문서에서는 기록 전체 참조와 뜻이 같습니다
  (결과 상대 1e-12 안). 다른 종류는 표를 읽는 종류의 목록과 함께 이름으로 거부합니다. 참조를 받지 않는
  물성(`volumetric_heat_capacity` 등)도 거부합니다.
- **무엇을.** 기록 자신의 인쇄 점을 SI로, 선형, 외삽 없이 씁니다. 기록 전체 참조와 같은 표입니다.
  요약은 기록을 밝힙니다. `thermal_conductivity_model`에 `record`, `relative_uncertainty`, `source`가
  붙고, 2D 영역 요약은 표 설명을 찍습니다.
- **이유와 함께 거부(`E-CONTRACT`).**
  - 그 물성을 상수 하나로 주는 기록(*"physmat:copper" gives thermal_conductivity as one constant
    (396.9 W/(m K) at 293.15 K), not a temperature table*).
  - 출처가 인쇄한 식으로 주는 기록(예: Inconel 718 기록). 식을 표로 샘플링하지 않습니다.
  - 그 물성이 없는 기록.
  - 없는 기록 이름은 `E-LIBRARY-UNKNOWN`이고 "did you mean" 제안이 붙습니다.
- **입력된 범위, 풀이 전.** 이름 붙은 표가 있으면 엔진을 부르기 전에 입력을 검사합니다: 표 영역
  절점의 초기 온도, 거기 지정 온도(2D는 연구 시각별 표본마다), 대류·복사의 상수 주변 온도 전부.
  표 밖이면 `materials.<m>.thermal_conductivity`에서 `E-DOMAIN`입니다: *the temperature table
  (physmat:aluminum_vs_temperature, as entered) covers 150 to 933.52 K and is not extrapolated; the
  ambient_temperature of convection on 'right' is 1200 K; …*.
- **풀이 중 범위.** 온도가 표를 벗어나면 아래처럼 거부합니다. 과도 문서에서는 시간 걸음도 밝힙니다:
  *… (the last accepted iterate is 300 to 933.52 K in region 'slab', …) during the time step from 0 s
  to 0.5 s; …*. 로컬 표의 거부도 같은 방식으로 걸음을 밝힙니다.
- 과도 문서의 기록 전체 참조는 그대로 거부합니다(*library properties for this physics are not
  supported*). 이제 그 말이 물성 단위 형식을 가리킵니다.

## 모형

- k는 점 사이에서 선형입니다(`numpy.interp`). dk/dT는 그 구간의 기울기입니다(점 위에서는 오른쪽
  구간, 마지막 점에서는 마지막 구간).
- 유효 범위는 첫 온도부터 마지막 온도까지입니다. **외삽하지 않습니다**: 범위 밖 온도는 잘라 쓰지
  않고 거부합니다(아래).
- 그 재료의 각 영역은 그 범위를 가진 `galerkin.thermal.ThermalConductivityModel` 하나를 받습니다.
  상수 값 하나인 재료는 그대로 상수를 넘깁니다.
- 상수 꼴(`"45 W/(m K)"`, 주석 달린 값)은 바뀌지 않으며, 표가 없는 문서의 결과는 이전과 비트까지
  같습니다.

## 입력 검사(풀이 전)

| 입력 | 거부 |
|---|---|
| 점 2개 미만 또는 200개 초과 | `materials.<m>.thermal_conductivity.temperature`의 `E-DOMAIN` |
| 온도가 엄격히 증가하지 않음 | `...temperature.values[i]`의 `E-DOMAIN` |
| `temperature`와 `values`의 길이가 다름 | `...values`의 `E-VALUE-FORM` |
| 0 K 미만 온도, k ≤ 0, 유한하지 않은 값 | 그 값에서 레지스트리 자체의 `E-DOMAIN` |

## 표를 읽는 곳

`thermal.steady2d`·`thermal.transient2d`(영역 문서)와 `thermal.steady3d`·`thermal.transient3d`가 읽습니다.
[열전 문서](thermoelectric3d.md#온도-표)도 읽으며, 표 밖의 온도를 자기 문구로 거부합니다(`E-OUTSIDE-VALID`).
다음은 풀이 전에 이름으로 거부합니다.

- `joule.*`, `mechanics.thermoelastic*` 등 `thermal_conductivity`를 읽는 다른 종류:
  `materials.<m>.thermal_conductivity`의 `E-CONTRACT`("a temperature table of thermal_conductivity is
  read by thermal.steady2d, thermal.steady3d, thermal.transient2d, thermal.transient3d,
  thermoelectric.steady3d and thermoelectric.transient3d (in 2D, region documents); give one constant value such as "2 W/(m K)").
- 사각형 문서의 `physics.<n>.thermal_conductivity`: 그 자리에서 표는 값이 아닙니다.
- 다중물리 문서: `materials.<m>.thermal_conductivity`의 `E-CONTRACT`.
- `simcase.shape_derivative.shape_problem`: `DocumentError`(움직이는 메시 풀이는 재료마다 상수 k를
  받음).
- Studio의 열 경로(아래).

## 풀이 중 거부

- **온도가 표 범위를 벗어남**(엔진의 재료 검사, Newton 중 또는 지정 온도라면 그 전):
  `materials.<m>.thermal_conductivity`의 `E-DOMAIN`. 예: *materials.steel.thermal_conductivity:
  the temperature table covers 290 to 305 K and is not extrapolated; the solve reached 300 to
  312.055 K in region 'slab'; extend the table*. 범위 밖 지정 온도는 도달 범위 대신 *a
  prescribed_temperature of 500 K lies*라고 말합니다.
- **반으로 줄여도 표 안에 머물지 않는 Newton 걸음**: 이때 galerkin은 모형 이름을 말하지 않으므로,
  마지막으로 받아들인 반복값이 범위 끝에 가장 가까운 표 재료를 그 `thermal_conductivity`의 `E-DOMAIN`으로
  밝힙니다: *…; a Newton step leaves it (the last accepted iterate is 300 to 302 K in region
  'background', the table region nearest to its range's end); extend the table*. 2D 과도 엔진은 걸음의
  오류를 자기 걸음 오류로 감싸므로, 거부는 그 원인을 읽습니다.
- **Newton 미수렴**: 복사·자연 대류가 이미 쓰는 비선형 열 거부, `physics.<n>`의 `E-DOMAIN`과 반복
  횟수. 이때 문장이 열전도도 표도 함께 말합니다. 그 거부와 일관되도록 코드를 유지합니다.

## 급히 바뀌는 표

몇 K 안에서 10배 넘게 바뀌는 열전도도는 해가 표 안에 있는데도 자주 *extend the table*(표를 넓히라)로 거부되었습니다. 이제 정상 종류는
[더 완만한 표를 거쳐 다시 풉니다](../galerkin/thermal_nonlinear_conductivity.md#풀이). 전에 풀리던 해는 비트까지 같습니다. 두 번째 시도도 실패하면
*the conductivity changes too steeply with the temperature for these elements*(이 요소에는 열전도도가 온도에 따라 너무 급히 바뀜)라고 거부합니다. 표를 넓히라는 말은 온도가
표의 끝에 닿을 때만 합니다. Newton 걸음이 표를 벗어났지만 정확한 해가 표의 끝에 닿을 수 없으면 대신 `physics.<이름>`에서 그렇게 거부합니다.
열원, 들어오는 열유속, 결합된 열원이 없으면 온도는 주어진 고정·주위(대류, 복사, 둘레 복사의 열린 곳)·초기 온도 사이에 머뭅니다. 그 온도들이
모든 표 안에(범위의 1 %만큼) 있으면 거부는 그 온도들을 밝히고 더 작은 요소나 덜 급한 표를 권합니다. 이 규칙은 다른 열을 넣지 않는다고 알려진
물리 키만 읽으며, 그 밖의 키나 공간에 따라 바뀌는 초기 온도가 있으면 한계를 말하지 않습니다. 표 밖의 고정 온도나 열원·열유속이 있는 문서는 *extend the table*을
그대로 씁니다.

요소에는 열전도도가 하나, 평균 온도의 값만 있습니다. 요소의 가장 낮은 온도와 가장 높은 온도 사이에서 표가 많이 바뀌면 풀이는 틀린 열량으로 수렴합니다. 2D의 한
사례에서 −64 %였습니다. **`W-CONDUCTIVITY-RESOLUTION`**이 `materials.<m>.thermal_conductivity`에서 이를 알립니다. 요소의 열전도도를 그 요소의 온도에 걸친 평균과 견주고
k |∇T|²로 무게를 주어, 0.25를 넘으면 경고합니다. 메시지는 가장 나쁜 요소의 영역과 온도를 줍니다. 그곳의 `element_size`를 줄이고 열량을 견주십시오. 결과는 그대로
돌려줍니다. 과도 문서(`thermal.transient2d` 영역 문서와 `thermal.transient3d`)는 필요한 걸음마다 두 번째 시도를 쓰고, 경고는 마지막
저장 시각에서 냅니다. 요소가 실행 도중에만 걸치는 급한 변화는 판단하지 않습니다. **과도 문서에서는 틀린 실행 다섯 중 하나쯤에
경고가 없습니다**: 아래 검증에서 5 % 넘게 틀린 58개 중 12개(95 % 구간 12–33 %).

기준은 코드 전에 등록했습니다(2026-12-24). 사례는 300 K와 400 K 사이의 10 mm 막대이고, 열전도도가 1–50 K 안에서 10–300배 바뀌며, 정확한 열량(표의 Kirchhoff 적분)과 견줍니다.
문턱 0.25는 그런 풀이 238개를 본 뒤에 골랐고, 새 사례 104개로 판정했습니다.

| 기준 | 측정 |
|---|---|
| 전에 풀리던 문서는 비트까지 같음 | 무작위 사례 34개 중 34개와 예제: 충족 |
| 해가 표 안에 있으면 표를 탓하는 거부가 없음 | 104개 중 0개(다른 68개: 전 13개, 지금 0개): 충족 |
| 90 % 이상 풀림 | 104개 중 70개: 등록했으나 미충족 |
| 30 K 이상에 걸친 변화는 가장 작은 요소에서 정확한 열량의 5 % 안 | 비 10–100에서 0.05 mm일 때 0.1 % 이하. 30 K 안의 비 100은 0.25 mm와 0.1 mm에서 풀리지 않음: 등록했으나 미충족 |
| 5 % 넘게 틀린 열량은 모두 경고 | 43개 중 43개: 충족 |
| 1 % 안으로 맞는 열량에는 경고 없음 | 13개 중 1개 경고: 등록했으나 미충족 |
| 두 번째 시도의 보정 200번 이하 | 200번까지 허용: 충족 |

- 풀리는 비율은 **등록했으나 미충족**입니다. 요소를 줄여도 나아지지 않았습니다. 2D의 24개 중 1, 0.5, 0.25 mm에서 4, 8, 16개가 거부되었습니다.
  유력한 까닭은 요소의 하나뿐인 열전도도가 보정마다 뛰는 것이며, 증명하지는 않았습니다.
  요소의 온도에 걸쳐 평균한 열전도도를 쓰면 이 뜀이 없어집니다. 모든 결과가 바뀌므로 여기서는 하지 않았습니다.
- 따로 뽑은 표본에서 두 가지를 더 놓쳤습니다. 거부 145개 중 13개는 해가 표 안에 있는데도 *extend the table*(표를 넓히라)이라고 했습니다.
  5 % 넘게 틀린 열량 166개 중 11개(많아야 9.4 %)에는 경고가 없었습니다. 온도의 한계(위)를 쓰면, 새 정상 표본 160개에서 거부 62개 중
  *extend the table*이라는 것이 전 1개에서 0개가 되었습니다. 풀리는 98개는 같습니다.
- 헛경고는 **등록했으나 미충족**입니다. 요소마다의 오차가 전체 열량에서 서로 지워질 수 있고, 이 값은 그것을 보지 못합니다. 큰 오차를 놓치지 않도록 문턱을 낮게 두었습니다.

과도 문서도 같은 방식으로, 판정 실행 전에 등록하고(2027-01-02) 판정했습니다. 같은 막대가 300 K에서 시작합니다. 2D는 첫 걸음부터 한 끝을
400 K로 두고, 3D는 한 면으로 열유속이 들어옵니다. 기준은 실행 자신의 시각에서 요소 1,600개로 푼 1D 해이며, 열량(2D)이나 가열면의 온도
상승(3D), 그리고 저장된 열을 견줍니다. 둘 중 하나가 5 % 넘게 틀리면 틀린 실행, 둘 다 1 % 안이면 맞는 실행입니다. 요소는 2D에서 1, 0.5,
0.25 mm(완만한 표는 0.125 mm도), 3D에서 2, 1 mm입니다. 실행 288개 중 144개는 정상 상태에서, 144개는 온도가 아직 움직일 때 끝나며, 정확한 해가 표를 벗어나는 실행 12개가 더 있습니다.

| 기준 | 측정 |
|---|---|
| 전에 풀리던 문서는 비트까지 같음 | 135개 중 135개: 충족 |
| 전에 거부되던 것 중 지금 풀리는 비율이 등록된 예비 실행의 하한 19.8 % 이상 | 153개 중 32개(20.9 %), 잃은 것 없음: 충족 |
| 정확한 해가 표 안에 있으면 *extend the table*이라는 거부가 없음 | 전 53개, 지금 7개(모두 열유속이 있는 3D): 등록했으나 미충족 |
| 정확한 해가 벗어나는 표는 여전히 *extend the table* | 12개 중 12개: 충족 |
| 틀린 실행 중 경고가 없는 것 5 % 이하 | 58개 중 12개(20.7 %, 95 % 구간 12.3–32.8 %): 등록했으나 미충족 |
| 맞는 실행 중 경고가 있는 것 10 % 이하 | 60개 중 1개(1.7 %): 충족 |
| 두 번째 시도로 풀린 실행은 보통의 잔차에서 멈춤 | 가장 큰 값 8.6e-15: 충족 |

- 경고 없는 틀린 실행은 **등록했으나 미충족**입니다. 경고는 마지막 저장 시각을 읽습니다. 정상 상태에서 끝난 틀린 실행 33개 중 5개, 아직
  움직이던 25개 중 7개에 경고가 없었습니다. 요소가 실행 도중에만 걸치는 급한 변화는 판단하지 않습니다. 모든 저장 시각에 걸쳐 읽으면
  등록된 예비 실행의 틀린 실행 51개 중 경고 없는 것이 6개에서 5개가 되며, 여기서는 하지 않았습니다. 판정 뒤에(사후) 찾은 것:
  움직이던 7개는 열전도도가 일정해도 그만큼 틀리므로, 그 오차는 이 경고가 재지 않는 메시나 시간 걸음의 오차입니다. 정상 상태의 5개는
  열유속으로 가열하고 가열면 온도로 판정한 3D 실행입니다(값 0.012–0.20, 오차 −48 %–+24 %). 문턱은 고정 온도 풀이의 열량으로 정했고,
  열유속이 주어지면 같은 오차가 온도로 가며 이 값은 그것을 다르게 잽니다(유력한 까닭, 증명하지 않음). 문턱을 낮추거나 저장 시각들의
  합을 읽어도 메워지지 않습니다. 문턱 0.10–0.25에서 58개 중 7–12개가 여전히 경고 없습니다.
  열유속으로 가열하는 문서의 온도 오차를 재는 값은 따로 등록해야 합니다.
- 시간 걸음을 줄이면 풀리던 것이 풀리지 않을 수 있습니다. 모든 걸음을 열로 나누자, 두 번째 시도로 풀린 첫 10개 중 3개(2D, 0.25와
  0.5 mm)가 거부되었습니다. 까닭은 모릅니다.
- 열유속이나 열원이 있는 문서는 온도에 한계가 없으므로, Newton 걸음이 표를 벗어나면 정확한 해가 표 안에 있어도 *extend the table*을 그대로 씁니다. 그런 문서의 한계는 따로 규칙이 필요하며 여기서는 하지 않았습니다.

## 결과

결과 형식·배치·배열 이름은 상수 k 문서와 같습니다. 요약에 `thermal_conductivity_model`(표가 있는
재료마다 `model`, `points`, `temperature_range`, 표의 최소·최대 k, 각각 `{value, unit}`)과
`newton_residuals`(반복마다 정규화한 자유 잔차, 첫 값은 초기장; 과도 종류는 구간마다 그런 목록 하나)가
더해집니다. 정상 종류에서 요약의 최소·최대 열전도도는 풀린 장의 값입니다. 요소 위 k의 galerkin 이력은
저장하지 않습니다.

`thermal.transient3d`는 구간마다 에너지 수지를 모든 자유 절점을 1 K 올리는 열률에 견주어 검사합니다. 그
척도는 상수 k를 받으므로, 표가 있는 영역은 표의 가장 작은 k를 씁니다(고정 절점으로의 전도가 가장 작아 가장
엄격한 검사).

## Studio

Studio 화면에는 아직 k(T) 페이로드가 없습니다. 서버는 표가 있는 재료를 작업을 시작하기 전에
이름으로 거부합니다.

- 2D 영역 경로(`/api/thermal/validate`, `/api/thermal/run`과 과도 경로): `path`
  `materials.<m>.thermal_conductivity`의 `invalid_document`;
- 3D 실행 경로(`/api/model3d/run`): 그 경로의 400 `E-CONTRACT`; 빌더 검사(`/api/model3d/check`)가 같은
  거부를 Run 아래에 보고합니다.

문장은 *materials.<m>.thermal_conductivity: Studio has no payload for a temperature table of
thermal_conductivity yet; give one constant value such as "2 W/(m K)", or run the document with
simcase*입니다. 화면은 바뀌지 않습니다.

## 검증(2026-12-15)

구현 전에 등록했습니다. `tests/simcase/test_thermal_conductivity_table.py`,
`tests/simcase/test_thermal_conductivity_table_transient.py`,
`tests/simcase/test_studio_thermal_conductivity_table.py`. 정상 종류:

| 검사 | 결과 |
|---|---|
| K1: `run`과 시험 자체 모형으로 엔진을 직접 부른 결과(같은 메시·인자), 온도의 SHA-256 | 같음: 2D 영역 예제, 3D 판 |
| K2: 같은 k 두 점 표와 상수 문서 | 상대 1e-10 이하(2D 영역 예제, 3D 판) |
| K3: 10 mm 판, 양끝 300 K·500 K, k = 10 (1 + 0.004 (T − 300)) W/(m K), Kirchhoff 닫힌 해와 비교 | h/2 오차 문턱 충족; 차수 문턱 **등록했으나 미충족**(아래) |
| K4: 위 거부 각각, 풀이 전 | 충족 |
| K5: 좁은 표(실제 입력) → 재료의 `E-DOMAIN`; 대역 Newton 실패 → `physics.<n>`의 비선형 거부 | 충족; 등록은 Newton 거부를 `E-CONTRACT`로 적었으나 일관성을 위해 기존 비선형 열 코드 `E-DOMAIN`을 유지(코드는 **등록했으나 미충족**) |
| S1: Studio 거부 | 충족 |

K3의 닫힌 해 T(x) = T0 + (√(1 + b (2 + b ΔT) ΔT x / L) − 1) / b는 비교 전에 엔진 없이 계산했습니다.
절점 최대 오차:

| | h = 1 mm | h = 0.5 mm | 차수 | 0.25 mm(사후) | 차수 0.5 → 0.25(사후) |
|---|---|---|---|---|---|
| 2D(절점 62 → 193 → 660) | 5.5188e-2 K | 2.6236e-2 K(1.31e-4 ΔT) | 1.073 | 7.7932e-3 K | 1.75 |
| 3D(절점 186 → 960 → 5985) | 9.2154e-2 K | 6.1142e-2 K(3.06e-4 ΔT) | 0.592 | 1.6096e-2 K | 1.93 |

등록한 문턱은 h/2에서 오차 ≤ 1e-3 ΔT(충족)와 h, h/2 사이 차수 ≥ 1.8(미충족: 1.07, 0.59)입니다.
가장 큰 오차는 차가운 끝 가까이에 있고, 차수는 0.5 mm 아래에서야 2에 가까워지므로(사후) 이 크기의
비정렬 메시는 아직 점근 영역 전입니다. K1은 문서가 엔진이 검증된 그 모형을 넘긴다는 것을 보입니다.

기록(단언 안 함): K1 문서의 Newton 반복은 잔차 2.1e-16(2D 영역 예제, 잔차 5개)과 1.3e-16(3D 판,
6개)까지 수렴했습니다.

과도 종류(K3은 정상 종류에만 등록):

| 검사 | 결과 |
|---|---|
| K1: `run`의 온도 이력과 시험 자체 모형으로 직접 부른 결과, SHA-256 | 같음: 표를 준 과도 영역 예제, 안쪽 열유속으로 데우는 3D 판 |
| K2: 같은 k 두 점 표와 상수 문서, 이력 전체 | 상대 1e-10 이하(둘 다) |
| K5: 풀이가 벗어나는 표(실제 입력: 2D 예제의 단열재 표를 302 K에서 끊음, 3D 판 표를 500 K에서 끊음) → 그 재료의 `E-DOMAIN`; 대역 Newton 실패(직접, 그리고 2D 걸음 오류 안에서) → `physics.<n>`의 `E-DOMAIN` | 충족; 코드는 정상 종류와 같음(**등록했으나 미충족**) |

기록: 2D 예제 구간 8개, 잔차 최대 6개, 마지막 잔차 ≤ 1.6e-16; 3D 판 구간 4개, 최대 7개, 마지막 잔차
≤ 1.3e-16.

사후(등록 안 함): 표를 벗어나는 Newton 걸음의 거부는 정상 종류에서도 재료를 밝힙니다. 실제 정상 풀이는 모형
이름이 있는 경로로 표를 벗어나므로, 그곳에서는 대역 엔진이 galerkin의 걸음 문장을 냅니다(2D·3D).

## 검증: 물성 하나를 physmat에서(2026-12-22)

구현 전에 등록했습니다. 수정 2는 첫 실행 전에, 수정 3은 2D 종류가 풀이 전에 열유속을 거부한 뒤 사후로
적었습니다. 시험은 `tests/simcase/test_physmat_property_reference.py`입니다.

| 검사 | 결과 |
|---|---|
| T1: mm·degC로 한 번 쓴 과도 2D·3D 평판, 참조와 같은 SI 점의 인라인 표, 저장한 모든 시각 | 상대 ≤ 1e-12(충족) |
| T2: 300 K에서 20 s까지의 10 mm 알루미늄 평판을 고정한 Kirchhoff 값과 비교, h = 0.5 mm에서 기준 0.3 K | 충족, 아래 표 |
| R1: 위의 거부, 입력으로 알 수 있으면 풀이 전(엔진 호출 없음), 과도 풀이 중에는 걸음을 밝힘 | 충족 |
| R1: 과도 열의 기록 전체 참조가 `E-PROPERTY-MISSING`이 됨 | **등록, 미충족**: 기존 시험을 바꾸지 않으려고 기존 `E-CONTRACT`를 유지하고 안내를 덧붙임 |
| R2: 요약이 기록, 점, 범위, 불확도, 출처를 밝힘 | 충족 |
| A6: 참조를 쓴 정상 2D·3D와 기록 전체 문서 | 상대 ≤ 1e-12(충족) |
| A7: 저장·읽기, 슬롯 표, Studio의 headless 검증 | 충족 |

T2의 정상 상태는 Kirchhoff 해 U(T(x)) = (x / L) U(600 K)입니다. 3D는 x = 0을 300 K로 잡고 x = L로
열유속 q = U(600 K) / L = 7111960 W/m²(자료만으로 계산)를 넣습니다. 2D는 t = 0에 양 끝을 300 K로 잡고,
그 뒤 모든 시각에 x = L을 600 K로 잡습니다. 체적 열용량은 2.4e6 J/(m³ K), 5 L² c / k_min = 5.77 s입니다.
20 s 장의 절점 최대 오차:

| | h = 1 mm | h = 0.5 mm | 마지막 걸음의 최대 변화 |
|---|---|---|---|
| 2D | 6.19e-3 K | 3.31e-3 K | 1.1e-4 K |
| 3D | 2.19e-2 K | 1.30e-2 K | 0.106 K |

3D의 20 s 오차(h = 1 mm에서 2.19e-2 K, 0.5 mm에서 1.30e-2 K)에는 뒤 Euler의 큰 마지막 걸음이 남긴
과도 성분이 들어 있어서 여기서 수렴 차수를 읽을 수 없습니다: 진단으로 80 s까지 돌리면 h = 1 mm 오차는
1.75e-2 K입니다. 기준(0.3 K)은 이것과 상관없습니다.

## 한계

- 축대칭 영역 문서도 표로 풀리지만(같은 엔진 호출, `coordinate_system="axisymmetric"`), 위 검사 중
  축대칭은 없습니다.
- 점 사이는 선형 보간입니다. k가 휘는 곳에는 점을 충분히 주세요.
- 외삽하지 않습니다. 표는 풀이가 닿는 모든 온도(중간 Newton 반복값 포함)를 덮어야 합니다.
- 다중물리 문서, 형상 미분, Studio, 사각형 문서의 물리 수준 k에서는 쓰지 않습니다.
- 과도 문서는 체적 열용량을 상수 하나로 받습니다. physmat의 c_p(T) 표는 읽지 않습니다.
- physmat 표를 이름으로 부르면 표 밖의 상수 주변 온도는 모두 풀이 전에 거부합니다. 풀린 온도가 표 안에
  머물렀을 경우에도 그렇습니다: 주변 온도가 표 밖인 차가운 하늘로의 복사나 뜨거운 기체로의 대류는 고체가 표
  안에 머물러도 거부됩니다. `linear_resistivity` 모델도 범위 밖의 주변 온도를 같은 방식으로 거부합니다.
