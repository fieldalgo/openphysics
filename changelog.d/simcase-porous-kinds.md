# Added

## English

- `simcase`: **2D porous-media documents.** `flow.darcy2d` (steady Darcy flow), `flow.darcy_transient2d` (with storage) and `mechanics.poroelasticity2d` (quasi-static Biot consolidation, plane strain) run `galerkin.porous_flow` and `galerkin.poroelasticity` from a JSON file, on a rectangle or a version 1 `2d` component with regions, impermeable holes and tagged parts of sides. Regions give isotropic or tensor permeability, viscosity, storage, Biot coefficient, E and ν; boundaries take pressures, fluxes, supports and tractions as constants or time tables. Results per instant, with per-tag flow rates, reactions and mean displacement (settlement) histories and the balances. Examples: Terzaghi's column, seepage under a sheet pile, a drained layer. Validated against criteria registered before the kinds were written: document = Python API to 1e-12, Terzaghi against the closed form, the sheet pile against Harr's flow (−3.0%, almost all of it the pile's thickness), the drained layer against the series, tables, refusals and determinism. [Porous media](docs/packages/simcase/porous2d.md#validation).

## 한국어

- `simcase`: **2D 다공성 매질 문서.** `flow.darcy2d`(정상 다르시 유동), `flow.darcy_transient2d`(저류 포함), `mechanics.poroelasticity2d`(평면 변형의 준정적 Biot 압밀)가 `galerkin.porous_flow`와 `galerkin.poroelasticity`를 JSON 파일에서 실행합니다. 형상은 직사각형, 또는 영역·불투수 구멍·변 일부 태그가 있는 버전 1 `2d` 구성 요소입니다. 영역은 등방·텐서 투수율, 점성, 저류, Biot 계수, E와 ν를 주고, 경계는 압력·유속·지지·표면력을 상수나 시간 표로 받습니다. 결과는 시각마다 나오며, 태그별 유량·반력·평균 변위(침하) 이력과 수지를 담습니다. 예제는 Terzaghi 기둥, 널말뚝 아래 침투, 배수층입니다. 종류를 쓰기 전에 등록한 기준으로 검증했습니다: 문서 = Python API(1e-12), Terzaghi 닫힌 해, 널말뚝 대 Harr 유량(−3.0%, 거의 전부 널말뚝 두께 때문), 배수층 대 급수, 시간 표, 거부, 결정성. [다공성 매질](packages/simcase/porous2d.md#검증).
