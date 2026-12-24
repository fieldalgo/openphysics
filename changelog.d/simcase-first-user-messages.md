# Changed

## English

- `simcase`: **a steady 2D heat run prints the heat that crosses the boundary**, `heat through the boundary: 13.8889 W/m in, 13.8889 W/m out`. The net rate printed before is zero whenever nothing is generated inside, and read as no heat flow. [The first 15 minutes](docs/getting-started/first-15-minutes.md#2-run-the-heat-model-from-the-command-line).
- `simcase`: refusals that a first user meets name the way on. A library name written in place of a material record says where it goes, when the physics reads that material from the library, and otherwise to write the values; a heat source on an unknown name lists the regions; an output point of a state-space document outside the body names the output and the body's extent; `--strict` names the open warnings, with `--quiet` too. The summary of a `flow.compressible2d` document gives the Mach number of the initial state and of each supersonic inflow, so that one changed alone is seen. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **정상 2D 열 해석이 경계를 지나는 열을 찍습니다**: `heat through the boundary: 13.8889 W/m in, 13.8889 W/m out`. 전에 찍던 순합은 안에서 생기는 열이 없으면 늘 0이라 열이 흐르지 않는 것처럼 읽혔습니다. [첫 15분](getting-started/first-15-minutes.md#2-명령줄에서-열전도-모델-실행).
- `simcase`: 처음 쓰는 사람이 만나는 거부가 고칠 길을 말합니다. 재료 기록 자리에 라이브러리 이름을 적으면, 물리가 그 재료를 라이브러리에서 읽을 때는 그 이름을 적을 곳을, 아닐 때는 값을 적으라고 알려 주고, 없는 이름의 열원은 영역 이름을 늘어놓으며, 상태 공간 문서의 출력 점이 몸 밖이면 그 출력과 몸의 범위를 댑니다. `--strict`는 `--quiet`에서도 남은 경고를 말합니다. `flow.compressible2d` 문서의 요약에는 처음 상태와 초음속 유입마다 마하수가 있어, 하나만 고친 것이 보입니다. [문서 형식](packages/simcase/document_format.md).
