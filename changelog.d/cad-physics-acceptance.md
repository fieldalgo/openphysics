# Added

## English

- `simcase`: **Acceptance cases for CAD transient heat, electric conduction and Joule heating (stage 6a).** Eighteen cases, registered before the version 10 studies were written, fix what they must do: a slab warmed from one face against its Fourier series, lumped capacity, a semi-infinite solid, a cylinder with the mesh's own volume and area, a bar's resistance, current and Joule power, the steady Joule parabola, uniform Joule heating, a curved conductor, current across a bonded contact of two conductivities, a change of shape invalidating a result, and an independent P1 solver on the route's own mesh. A runner runs them through Studio's study runs: 16 pass and are wired with their measured values; TH1 and TH3 fail their registered bounds, as the independent reference found before implementation, and stay registered with their values unchanged. [CAD transient heat and Joule heating acceptance](docs/packages/simcase/cad_physics_acceptance.md).

## 한국어

- `simcase`: **CAD 과도 열, 전기 전도, 줄 발열(6a단계)의 수용 사례.** 버전 10 연구를 작성하기 전에 등록한 18개 사례가 해야 할 일을 정합니다: 한 면에서 데운 평판과 푸리에 급수, 집중 용량, 반무한 고체, 메시 자신의 부피와 넓이로 본 원통, 막대의 저항·전류·줄 전력, 정상 줄 포물선, 균일 줄 발열, 곡면 도체, 전도율이 다른 접합 접촉을 지나는 전류, 형상 변경에 따른 결과 무효화, 경로 자신의 메시에서 독립 P1 해석기. 실행기가 Studio의 연구 실행으로 이를 돌립니다: 16개가 통과해 측정값과 함께 연결되었고, TH1과 TH3은 구현 전 독립 참조가 찾은 대로 등록 한도를 넘어 값을 그대로 둔 채 등록으로 남습니다. [CAD 과도 열과 줄 발열 수용 기준](packages/simcase/cad_physics_acceptance.md).
