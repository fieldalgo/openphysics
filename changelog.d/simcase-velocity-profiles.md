# Added

## English

- `simcase`: **an inlet of a 2D flow document may have a velocity profile.** A name in `prescribed_velocity` takes `{"profile": "fully_developed", "mean_velocity": [...]}`, the developed laminar flow of a channel, a pipe or an annulus from its mean, or `{"profile": "table", "position": [...], "values": [...]}`, velocities at points of the boundary. Nine kinds read it: `flow.stokes2d`, `flow.navier_stokes2d`, `flow.transient_navier_stokes2d` (the mean may have a time table), `fsi.steady2d`, `fsi.transient2d`, and the flow of `thermal.conjugate2d`, `thermal.buoyant2d`, `thermal.transient_buoyant2d` (constant in time) and `species.transport2d`. Constants were the only inflow before, so the Turek–Hron benchmark FSI1 could not be written; as a document it is now within 1.4 % of the published values. A developed flow whose ends are not walls is refused. Documents without a profile give the same bytes. [Velocity profiles](docs/packages/simcase/flow2d.md#velocity-profiles).

## 한국어

- `simcase`: **2D 유동 문서의 입구가 속도 분포를 받습니다.** `prescribed_velocity`의 이름에 `{"profile": "fully_developed", "mean_velocity": [...]}`나 `{"profile": "table", "position": [...], "values": [...]}`를 적습니다. 앞의 것은 채널, 관, 고리의 다 발달한 층류를 평균값으로 주고, 뒤의 것은 경계 위 점의 속도를 줍니다. 아홉 종류가 읽습니다: `flow.stokes2d`, `flow.navier_stokes2d`, `flow.transient_navier_stokes2d`(평균은 시간표도 됨), `fsi.steady2d`, `fsi.transient2d`, 그리고 `thermal.conjugate2d`, `thermal.buoyant2d`, `thermal.transient_buoyant2d`(시간에 대해 일정), `species.transport2d`의 유동. 전에는 유입이 상수뿐이라 Turek–Hron 벤치마크 FSI1을 적을 수 없었고, 이제 문서로 푼 값이 공개값과 1.4 % 안에서 맞습니다. 끝이 벽이 아닌 발달한 분포는 거부합니다. 분포가 없는 문서의 결과는 비트까지 같습니다. [속도 분포](packages/simcase/flow2d.md#속도-분포).
