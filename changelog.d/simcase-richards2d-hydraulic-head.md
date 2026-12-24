# Added

## English

- `simcase`: **`flow.richards2d` saves `hydraulic_head`.** The nodal field `hydraulic_head` (m, the new registry name, a result) is `h + z`, with the elevation `z` measured along `−gravity_direction` from the document's coordinate origin, the level `water_level_elevation` counts from (not the water table or the ground). It has the shape and time axis of `pressure_head`; a hydrostatic body has one head to rounding, also under tilted gravity, and a saturated column under a downward flux loses `q L / K_s`. A steady document with only free drainage and no initial state now runs from the engine's new default guess. [Fields](docs/packages/simcase/richards2d.md#results).

## 한국어

- `simcase`: **`flow.richards2d`가 `hydraulic_head`를 저장합니다.** 절점 필드 `hydraulic_head`(m, 새 레지스트리 이름, 결과)는 `h + z`입니다. 표고 `z`는 문서의 좌표 원점에서 `−gravity_direction` 방향으로 재며, 이는 `water_level_elevation`이 재는 기준입니다(지하수면이나 지표면이 아님). 모양과 시간 축은 `pressure_head`와 같습니다. 정수압 상태의 몸체는 기운 중력에서도 반올림 범위에서 수두 하나를 갖고, 아래로 흐르는 유속 아래의 포화 기둥은 `q L / K_s`만큼 수두를 잃습니다. 자유 배수만 있고 초기 상태가 없는 정상 문서는 이제 엔진의 새 기본 추정값으로 풉니다. [필드](packages/simcase/richards2d.md#결과).
