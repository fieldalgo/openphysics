# Added

## English

- `simcase`: **Studio runs the steady heat at second order.** Beside **Run steady heat**, **Element order** chooses first order (the default) or second order; the run, its estimate and a recompute send it, and a study keeps its own. A model with air around a part gets a line recommending second order; at second order the line says what it does and does not do, never that it removes temperatures below the ambient. Studio reads a second-order record (every node's temperature, the vertices first), lists the run as *second order*, counts it current only at that order, and words the refusal of a second-order heat system that was not solved, in English and Korean. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **Studio가 정상 열해석을 2차로 실행합니다.** **정상 열해석 실행** 옆의 **요소 차수**에서 1차(기본값)나 2차를 고르며, 실행과 그 추정과 재계산이 이를 보내고 스터디는 자기 차수를 씁니다. 부품을 둘러싼 공기가 있는 모델에는 2차를 권하는 줄이 나오고, 2차에서는 그 줄이 2차가 하는 일과 하지 않는 일을 알리되 주변 온도보다 낮은 값을 없앤다고는 하지 않습니다. Studio는 2차 기록(모든 절점의 온도, 꼭짓점부터)을 읽고, 그 실행을 *2차*로 적고, 그 차수에서만 현재 결과로 보며, 풀지 못한 2차 열 방정식의 거부를 영어와 한국어로 알립니다. [작업 공간 안내](packages/simcase/workspace.md).
