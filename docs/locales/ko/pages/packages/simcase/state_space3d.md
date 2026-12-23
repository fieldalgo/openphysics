# 문서로 만드는 상태 공간 모델(`thermal.state_space3d`)

[English](../../../../../packages/simcase/state_space3d.md) | **한국어**

[문서 홈](../../index.md)

이 유형의 문서는 온도장을 풀지 않습니다. 3D 메시에서 **입력과 출력에 이름이 있는 작은 모델**을 만듭니다. 온도 수천 개 대신 상태 몇 개만 남으므로,
제어나 시스템 도구가 어떤 이력이든 수 밀리초에 계산할 수 있습니다. 엔진은 [`galerkin.state_space3d`](../galerkin/state_space3d.md)이며,
방법과 정확도는 그 문서에서 설명합니다.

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

## 키

형상, 메시 경로, 경계 이름, 재료와 `prescribed_temperature`, `heat_source_density`, `inward_heat_flux`, `convection`은
[`thermal.transient3d`](thermal_transient3d.md)와 같고 모두 일정한 값입니다. 고정 온도는 초기 온도와 달라도 됩니다.

| 키 | 뜻 |
|---|---|
| `physics.<n>.inputs` | 필수: `{이름: {...}}`, 시간에 따라 변하는 입력 1–50개. 일정한 조건에 더해집니다 |
| `physics.<n>.outputs` | 필수: `{이름: {...}}`, 출력 1–200개 |
| `physics.<n>.time_range` | 필수: `[가장 짧은 시간, 가장 긴 시간]`. 입력이 변한 뒤 응답이 중요한 시간이며, 예를 들어 `["1 s", "10000 s"]` |
| `physics.<n>.initial_temperature` | 필수: 온도 하나 |
| `physics.<n>.relative_tolerance` | 축소 오차 추정의 허용값, 기본 0.01 |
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

- **이름**은 입력과 출력을 통틀어 한 번만 씁니다. 점을 넣을 수 없고 `time`은 쓸 수 없습니다.
- **면 하나에는 이름 하나를 씁니다.** 입력, 출력, 조건에 쓴 서로 다른 경계 이름은 면을 공유할 수 없습니다. 같은 이름은 여러 번 써도 됩니다.
- **영역 이름**은 피처나 층의 `region`이며, 없으면 재료 이름입니다.

## 결과

- `summary.json`: 모델 순서대로 적은 입력과 출력의 단위, 뜻, 시작값과 상태의 수, 입력과 출력의 쌍마다 오차 추정, 경고, 파일 목록.
- `state_space.npz`, `state_space.mat`, `state_space.fmu`: [상태 공간 모델의 파일](../galerkin/state_space_export.md)에서 설명하는 모델. `fields.npz`는 없고 ParaView로 볼 것도 없습니다.
- **실행에서 나온 모든 경고는 모델 파일에도 `notes`로 들어갑니다.** 문서가 경고를 인정했으면 그 이유도 함께 들어갑니다. FMU에서는 설명에 적힙니다. 파일만 받은 사람도 읽을 수 있습니다.

## 풀기 전에 거부하는 것

- 모르는 유형, 경계, 영역. 두 번 쓴 이름, 점이 있는 이름, `time`. 입력이나 출력이 없는 문서, 50개나 200개를 넘는 문서. 물체 밖의 점.
- 입력으로 쓴 고정 온도와, 출력으로 쓴 최고·최저 온도. 메시지가 다른 방법을 알려 줍니다.
- 온도에 따라 변하는 전도율, 복사, 자연 대류, `heat_source_window`. 모델은 선형이고 물성은 일정합니다.
- 정상 온도를 정하는 조건이 없는 물체. 고정 온도, 대류, `ambient_temperature` 입력 중 하나를 주십시오.
- 절점이 50,000개를 넘는 메시(`E-MESH-COUNT`). 속이 찬 물체가 비용이 가장 큽니다. 절점 46,656개의 정육면체는 코어 하나로 6분과 1.7 GB가 들었습니다.

## 검증

판정 기준은 코드를 쓰기 전에 등록했습니다. 시험은 `tests/simcase/test_thermal_state_space3d.py`입니다.

| 경우 | 판정 기준 | 측정 |
|---|---|---|
| E1. 예제와, 다른 모든 유형의 항목을 넣은 블록을 엔진을 직접 부른 결과와 비교 | 모든 배열이 비트까지 같음 | 같음 |
| E2. 미터로 쓰고 입력과 출력의 순서를 뒤집은 예제 | 이름으로 맞추어 1e-9 | 충족 |
| E3. 290 K와 330 K에서 시작해 10 W와 290 K 냉각수를 준 응답을 50, 99, 197단계의 `thermal.transient3d`와 비교 | 197단계에서 변화 범위의 1 % | 0.62 %와 0.70 % |
| E5. 저장한 파일과 FMU의 시작값 | 실행의 값과 같음 | 같음 |
| E6. 위의 거부 | 코드와 경로, 행렬 분해 없음 | 모두 |

E3에서는 전체 해석의 단계를 반으로 줄이면 차이도 반이 되므로, 차이의 대부분은 그 단계의 오차입니다.
E3은 2 mm 요소를, 나머지는 예제의 1 mm 요소를 씁니다.

## 한계

- **가장 큰 응답보다 훨씬 작은 출력은 오차 추정이 작아도 틀릴 수 있습니다.** FMU는 시간 범위를 벗어나 써도 경고하지 않습니다. 둘 다 [엔진의 문서](../galerkin/state_space3d.md#한계)에서 설명합니다.
- 메시의 오차는 모델에 들어 있지 않습니다. 요소 크기 둘을 비교하십시오.
- 구성 요소 하나와 1차 사면체만 씁니다. 열 문제에서는 여러 물체의 모델을 결합할 수 없습니다.
- Studio는 아직 이 유형을 열지 않습니다.
