# Added

## English

- `simcase`: **Conduction and radiation in an absorbing, emitting and scattering medium is a document kind, `thermal.participating_radiation2d`.** It runs `galerkin.participating_radiation` (P1 or discrete ordinates) on material regions, with an emissivity per wall, symmetry lines, prescribed temperatures, fluxes, convection and heat sources, and gives the net radiation into each wall and both energy balances. Every exterior edge needs an emissivity or a place in `symmetry`; the engine's warnings reach the summary. Three examples: a gas layer, a furnace and fibrous insulation. Refractive index 1: not for glass. Headless (Python and the CLI). [Conduction and radiation in a medium](docs/packages/simcase/participating_radiation2d.md).

## 한국어

- `simcase`: **흡수·방출·산란하는 매질 속의 전도와 복사가 문서 종류 `thermal.participating_radiation2d`가 되었습니다.** 재료 영역 위에서 `galerkin.participating_radiation`(P1 또는 구분종좌표)을 실행하고, 벽마다의 방사율, 대칭선, 지정 온도, 열유속, 대류, 열원을 받으며, 벽마다 들어가는 순복사와 두 에너지 수지를 냅니다. 모든 바깥 변에 방사율이나 `symmetry` 자리가 있어야 하고, 엔진의 경고는 요약에 실립니다. 예제는 기체층, 노, 섬유 단열재 셋입니다. 굴절률이 1이므로 유리에는 쓸 수 없습니다. Python과 명령줄 전용입니다. [매질 속 전도와 복사](packages/simcase/participating_radiation2d.md).
