# 문서로 만드는 상태 공간 모델(`thermal.state_space3d`, `mechanics.state_space3d`)

[English](../../../../../packages/simcase/state_space3d.md) | **한국어**

[문서 홈](../../index.md)

이 유형의 문서는 온도장이나 변위장을 풀지 않습니다. 3D 메시에서 **입력과 출력에 이름이 있는 작은 모델**을 만듭니다. 온도나 변위 수천 개 대신 상태 몇 개만 남으므로,
제어나 시스템 도구가 어떤 이력이든 수 밀리초에 계산할 수 있습니다.

- `thermal.state_space3d`: 열전도. 엔진은 [`galerkin.state_space3d`](../galerkin/state_space3d.md).
- `mechanics.state_space3d`: 부품의 작은 진동. 엔진은 [`galerkin.structural_state_space3d`](../galerkin/structural_state_space3d.md).

방법과 정확도는 그 문서들에서 설명합니다.

## 열

예제 [`state_space_chip_plate.json`](../../../../../../examples/simcase/state_space_chip_plate.json)은 알루미늄 판 위의 실리콘 칩을 가열합니다.
입력은 발열량과 냉각수 온도이고, 출력은 칩의 평균 온도와 모서리 온도입니다.

```sh
python -m simcase run examples/simcase/state_space_chip_plate.json -o chip
```

```python
from galerkin.state_space_export import load_state_space

model = load_state_space("chip/state_space.npz")
answer = model.simulate(time=[0, 1, 10, 100], inputs={"power": 10.0, "coolant": 300.0})
answer.output                            # (time, output): the chip's mean and corner temperature in K
```

### 키

형상, 메시 경로, 경계 이름, 재료와 `prescribed_temperature`, `heat_source_density`, `inward_heat_flux`, `convection`은
[`thermal.transient3d`](thermal_transient3d.md)와 같고 모두 일정한 값입니다. 고정 온도는 초기 온도와 달라도 됩니다.

| 키 | 뜻 |
|---|---|
| `physics.<n>.inputs` | 필수: `{이름: {...}}`, 시간에 따라 변하는 입력 1–50개. 일정한 조건에 더해집니다 |
| `physics.<n>.outputs` | 필수: `{이름: {...}}`, 출력 1–200개 |
| `physics.<n>.time_range` | 필수: `[가장 짧은 시간, 가장 긴 시간]`. 입력이 변한 뒤 응답이 중요한 시간이며, 예를 들어 `["1 s", "10000 s"]` |
| `physics.<n>.initial_temperature` | 필수: 온도 하나 |
| `physics.<n>.relative_tolerance` | 축소 오차 추정의 허용값, 기본 0.01 |
| `physics.<n>.accept` | `{"W-NO-EFFECT": 이유}`: 닿는 절점이 모두 고정 온도라서 입력이 아무것도 바꾸지 못하거나 출력이 변할 수 없다는 경고를 인정함 |
| `results.model_files` | `"npz"`, `"mat"`, `"fmu"` 중에서 고름. 기본 `["npz"]`. `.npz` 파일은 언제나 씁니다 |

| 입력 `type` | 단위 | 함께 쓰는 키 |
|---|---|---|
| `heat_rate` | W | `boundary` 또는 `region`: 고르게 나눈 전체 열률 |
| `heat_flux` | W/m² | `boundary` |
| `heat_source` | W/m³ | `region`, 물체 전체이면 생략 |
| `ambient_temperature` | K | `boundary`, `heat_transfer_coefficient`, `start` |

`start`는 가져온 도구가 값을 주기 전에 FMU가 쓰는 온도입니다. 이 값이 없으면 0 K에서 시작하게 됩니다. 다른 입력은 0에서 시작합니다.

| 출력 `type` | 단위 | 함께 쓰는 키 |
|---|---|---|
| `temperature` | K | `position`: 물체 안의 점, 길이 세 개 |
| `mean_temperature` | K | `boundary` 또는 `region` |

## 진동하는 부품

예제 [`state_space_arm.json`](../../../../../../examples/simcase/state_space_arm.json)은 왼쪽 끝을 고정한 알루미늄 팔입니다. 오른쪽 끝은 강체 인터페이스 `tip`이며, 힘과 모멘트
6개가 들어가고 변위와 회전 6개가 나옵니다. 윗면의 표면 힘과 가운데의 변위도 입력과 출력입니다.

```python
from simcase import Document, run

result = run(Document.load("examples/simcase/state_space_arm.json"))
model = result.model
model.natural_frequency[:2]              # 417 and 1605 Hz
model.frequency_response(frequency=[100, 400])[model.output_names.index("tip.displacement_z"), model.input_names.index("tip.force_z")]
```

형상, 메시 경로, 경계 이름, 재료와 `supports`는 [`mechanics.harmonic3d`](mechanics_harmonic3d.md)와 같습니다.

| 키 | 뜻 |
|---|---|
| `physics.<n>.frequency_limit` | 필수: 필요한 가장 높은 진동수. 이를 만족하는 가장 적은 모드 수를 실행이 찾습니다(최대 200개). 모델이 실제로 쓸 수 있는 진동수는 요약에 있습니다 |
| `physics.<n>.supports` | `{경계: "fixed" \| "roller"}`. 지지가 없는 물체에는 인터페이스가 있어야 하며, 그러면 자유롭게 움직입니다 |
| `physics.<n>.interfaces` | `{이름: {"boundary": ..., "position": [...]}}`. 그 면이 하나의 강체로 움직이므로 **부품이 더 뻣뻣해집니다.** 단단한 플랜지나 볼트로 조인 블록이 있는 곳에 쓰십시오. `position`이 없으면 면의 중심이 기준점입니다. 입력은 `이름.force_x` ... `이름.moment_z`(N, N m), 출력은 `이름.displacement_x` ... `이름.rotation_z`(m, rad) |
| `physics.<n>.inputs` | `{이름: {...}}`: `traction`(Pa, `boundary`와 `direction`) 또는 `body_force`(N/m³, `direction`과 `region`, 물체 전체이면 `region` 생략) |
| `physics.<n>.outputs` | `{이름: {"type": "displacement", "position": [...], "direction": [...]}}`(m) |
| `physics.<n>.modal_damping_ratio` | 모든 모드에 쓰는 감쇠비 하나. 대신 `mass_proportional_damping_coefficient`와 `stiffness_proportional_damping_coefficient`를 줄 수 있습니다. 아무것도 없으면 감쇠가 없습니다 |
| `physics.<n>.element_order` | 2(기본) 또는 1. 1차 사면체는 굽힘에서 지나치게 뻣뻣합니다 |
| `physics.<n>.accept` | `{코드: 이유}`: 아래 표의 경고를 인정합니다 |

`direction`의 길이는 상관없습니다. 인터페이스는 다른 인터페이스나 지지와 변이나 점을 공유할 수 없습니다. 인터페이스가 있으면 입력과 출력은 없어도 됩니다.
인터페이스마다 6개씩인 입력과 출력도 50개와 200개의 한도에 들어갑니다.

| 경고 | 언제 |
|---|---|
| `W-P1-LOCKING` | 1차 사면체가 지나치게 뻣뻣함. 하중에서는 실제보다 작게 나오는 추정이 10 %에 이르면 그 양과 함께, 모드에서는 진동수가 약 12 % 높을 때부터 나옵니다. `element_order` 2를 쓰십시오 |
| `W-FREQUENCY-ROUNDING` | 아주 가늘고 긴 물체의 고유 진동수가 반올림으로 1 % 넘게 달라질 수 있음 |
| `W-MODEL-ERROR` | 입력과 출력의 한 쌍에서 오차 추정이 가장 큰 응답의 1 %를 넘음. 추정은 크기의 정도만 알려 줍니다. 아주 가늘고 긴 물체나 무른 지지 위의 단단한 물체에서는 비교 기준인 전체 해석이 틀린 것일 수 있습니다. 4 m × 40 mm × 1 mm의 띠에서는 추정이 32 %, 실제 오차가 0.7 %였습니다([표](../galerkin/structural_state_space3d.md#아주-가늘고-긴-물체)) |
| `W-NO-EFFECT` | 입력이 작용하는 모든 절점이나 출력의 점을 지지가 그 방향으로 잡고 있음. 그 항목은 아무 일도 하지 않으며 오차 추정은 0입니다 |

**감쇠가 없으면** 공진에서 응답에 상한이 없으므로 시험용 감쇠비 2 %로 오차를 추정합니다. 이때 요약에 `trial_damping_ratio`가 적히고 `W-MODEL-ERROR`의 문장도 그렇다고 알립니다. 감쇠가 있든 없든 추정이 10을 넘으면 거부합니다.

인정하지 않은 경고가 있으면 `python -m simcase run --strict`는 오류로 끝납니다.

## 두 유형의 이름

- **이름**은 입력, 출력, 인터페이스를 통틀어 한 번만 씁니다. 점을 넣을 수 없고 `time`은 쓸 수 없습니다.
- **면 하나에는 이름 하나를 씁니다.** 입력, 출력, 조건에 쓴 서로 다른 경계 이름은 면을 공유할 수 없습니다. 같은 이름은 여러 번 써도 됩니다.
- **영역 이름**은 피처나 층의 `region`이며, 없으면 재료 이름입니다.

## 결과

- `summary.json`: 모델 순서대로 적은 입력과 출력의 단위, 뜻, 시작값과 상태의 수, 입력과 출력의 쌍마다 오차 추정, 경고, 파일 목록.
- `state_space.npz`, `state_space.mat`, `state_space.fmu`: [상태 공간 모델의 파일](../galerkin/state_space_export.md)에서 설명하는 모델. `fields.npz`는 없고 ParaView로 볼 것도 없습니다.
- **실행에서 나온 모든 경고는 모델 파일에도 `notes`로 들어갑니다.** 문서가 경고를 인정했으면 그 이유도 함께 들어갑니다. FMU에서는 설명에 적힙니다. 파일만 받은 사람도 읽을 수 있습니다.

### 나중에 다른 형식으로 쓰기

```sh
python -m simcase state-space chip --format fmu --name chip_on_plate -o chip.fmu
```

결과 폴더의 모델을 메시를 다시 축소하지 않고 `npz`, `mat`, `fmu`로 다시 씁니다. FMU에는 시작값과 경고가 그대로 들어갑니다. `--name`이 없으면 문서의 이름을 씁니다.
`-o`가 없으면 폴더 안의 `state_space.<형식>`에 씁니다. 이미 있는 파일은 바꾸지 않습니다.

## 풀기 전에 거부하는 것

- 모르는 유형, 경계, 영역. 두 번 쓴 이름, 점이 있는 이름, `time`. 입력이나 출력이 없는 문서, 50개나 200개를 넘는 문서. 물체 밖의 점.
- 입력으로 쓴 고정 온도와, 출력으로 쓴 최고·최저 온도. 메시지가 다른 방법을 알려 줍니다.
- 온도에 따라 변하는 전도율, 복사, 자연 대류, `heat_source_window`. 모델은 선형이고 물성은 일정합니다.
- 정상 온도를 정하는 조건이 없는 물체. 고정 온도, 대류, `ambient_temperature` 입력 중 하나를 주십시오.
- 진동하는 부품: 아무것도 잡아 주지 않는 물체, 서로 닿는 인터페이스, 고정한 면이나 다른 이름의 지지와 겹치는 면의 표면 힘, 두 가지 감쇠를 함께 쓴 것, 일정한 하중.
- 열에서는 절점 50,000개, 부품에서는 변위 성분(변의 절점을 포함한 모든 절점의 3배) 50,000개를 넘는 메시(`E-MESH-COUNT`). 속이 찬 물체가 비용이 가장 큽니다.
  코어 하나에서 절점 46,656개의 정육면체는 6분과 1.7 GB, 변위 성분 46,875개의 2차 정육면체는 6분과 3.2 GB가 들었습니다.

두 가지 거부는 계산을 한 뒤에 나옵니다. 추정 오차가 10을 넘는 모델은 반올림이 지배하므로 축소한 뒤 거부합니다([언제인지](../galerkin/structural_state_space3d.md#아주-가늘고-긴-물체)). 또 모드 200개로도 `frequency_limit`에 이르지 못한다는 것은 그 모드들을 계산한 뒤에 알 수 있습니다. 메시지가 어디까지 이르는지 알려 줍니다.

## 검증

판정 기준은 코드를 쓰기 전에 등록했습니다. 시험은 `tests/simcase/test_thermal_state_space3d.py`와
`tests/simcase/test_mechanics_state_space3d.py`입니다.

열:

| 경우 | 판정 기준 | 측정 |
|---|---|---|
| E1. 예제와, 다른 모든 유형의 항목을 넣은 블록을 엔진을 직접 부른 결과와 비교 | 모든 배열이 비트까지 같음 | 같음 |
| E2. 미터로 쓰고 입력과 출력의 순서를 뒤집은 예제 | 이름으로 맞추어 1e-9 | 충족 |
| E3. 290 K와 330 K에서 시작해 10 W와 290 K 냉각수를 준 응답을 50, 99, 197단계의 `thermal.transient3d`와 비교 | 197단계에서 변화 범위의 1 % | 0.62 %와 0.70 % |
| E5. 저장한 파일과 FMU의 시작값 | 실행의 값과 같음 | 같음 |
| E5. 명령이 쓴 파일을 실행이 쓴 파일과 비교 | 값이 같고 FMU는 바이트까지 같음 | 같음 |
| E6. 위의 거부 | 코드와 경로, 행렬 분해 없음 | 모두 |

E3에서는 전체 해석의 단계를 반으로 줄이면 차이도 반이 되므로, 차이의 대부분은 그 단계의 오차입니다.
E3은 2 mm 요소를, 나머지는 예제의 1 mm 요소를 씁니다.

진동하는 부품:

| 경우 | 판정 기준 | 측정 |
|---|---|---|
| E1. 예제와, 인터페이스 둘과 체적력이 있는 자유로운 물체를 엔진을 직접 부른 결과와 비교 | 모든 배열이 비트까지 같음 | 같음 |
| E2. 미터로 쓰고 입력과 출력의 순서를 뒤집은 예제 | 가장 큰 응답의 1e-9 | 1.5e-10 |
| E4. 인터페이스 없는 1차 사면체의 정적 응답을 `mechanics.elasticity3d`와 비교 | 1e-6 | 충족 |
| E4. 같은 모델의 900 Hz까지의 응답(첫 공진 포함)을 `mechanics.harmonic3d`와 비교 | 가장 큰 응답의 1 % | 1.3e-9 |
| E5. 저장한 파일 | 실행의 값과 같음 | 같음 |
| E6. 위의 거부 | 코드와 경로, 행렬 분해 없음 | 모두 |
| E7. 앞의 세 경고, 인정한 것과 하지 않은 것 | 요약, 두 파일, FMU에 있음 | 모두 |
| E8. 100 Hz, 5 kHz, 30 kHz를 요구 | 만족하고, 모드가 하나 적으면 만족하지 않음 | 모드 1, 5, 32개 |

## 한계

- **가장 큰 응답보다 훨씬 작은 출력은 오차 추정이 작아도 틀릴 수 있습니다.** 추정은 그 쌍의 응답이 아니라 입력과 출력 각각의 가장 큰 응답에 대한 비율입니다. 예제의 팔에서 지지를 없애고
  왼쪽 끝에 인터페이스 `root`를 두고 한계를 1 kHz로 하면, 대칭 때문에 `middle`은 `tip.moment_x`에 거의 응답하지 않습니다. 이때 자기의 가장 큰 응답의 4 %(`root.moment_x`에는 1.8 %)만큼
  틀리는데 추정은 2e-8입니다. 기준은 모드 200개의 모델입니다. 열은 [엔진의 문서](../galerkin/state_space3d.md#한계)를 보십시오.
- FMU는 범위를 벗어나 써도 경고하지 않습니다.
- 메시의 오차는 모델에 들어 있지 않습니다. 요소 크기 둘을 비교하십시오.
- **거의 비압축성이거나 두꺼운 물체에서는 1차 사면체가 경고 없이 훨씬 더 뻣뻣할 수 있습니다.** 검토한 경우에서 최대 31 %였습니다. [엔진의 문서](../galerkin/structural_state_space3d.md#검증)를 보십시오.
- 구성 요소 하나만 씁니다. 열에는 1차 사면체를 씁니다. 진동하는 여러 부품의 모델은 Python에서 `join_state_space`로 결합합니다. 열 모델은 결합할 수 없습니다.
- [Studio](studio_3d.md#축소-모델)에서 두 유형을 만들고 실행하고 볼 수 있습니다. 모델로 사용자의 이력을 계산하지는 않습니다.
