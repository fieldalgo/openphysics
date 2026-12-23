# Changed

## English

- `simcase`: **`mechanics.random_vibration3d` and `mechanics.response_spectrum3d` report the largest stress of each component** (`largest_rms_stress_by_component`, `peak_stress_by_component`) in the summary and the log; it was in `fields.npz` only. The response spectrum's log also gives the base shear. A `modal_damping_ratio` of 1 or more is refused in `mechanics.random_vibration3d`, as the spectrum already did: `2` meant 200 %, not 2 %. The pages of the new kinds say how to draw a [topology design](docs/packages/simcase/mechanics_topology2d.md), load part of a side and choose the filter radius, how to get [engineering constants](docs/packages/simcase/homogenization.md) from the stiffness, and which examples need meshloom.

## 한국어

- `simcase`: **`mechanics.random_vibration3d`와 `mechanics.response_spectrum3d`가 성분마다 가장 큰 응력을 요약과 로그에 적습니다**(`largest_rms_stress_by_component`, `peak_stress_by_component`). 전에는 `fields.npz`에만 있었습니다. 응답 스펙트럼의 로그에는 밑면 전단력도 나옵니다. `mechanics.random_vibration3d`는 1 이상인 `modal_damping_ratio`를 거부합니다. 스펙트럼 쪽은 이미 그랬으며, `2`는 2 %가 아니라 200 %였습니다. 새 종류의 문서에 [위상 최적화 설계](packages/simcase/mechanics_topology2d.md)를 그리는 법, 변의 일부에 하중을 거는 법, 필터 반지름 고르기, 강성에서 [공학 상수](packages/simcase/homogenization.md)를 얻는 법, meshloom이 필요한 예제를 적었습니다.
