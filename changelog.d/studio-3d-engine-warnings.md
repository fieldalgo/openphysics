# Fixed

## English

- Studio: **a 3D run shows the warnings that its solver raises, as `simcase run` reports them.** The 3D page solves on the mesh it already has, outside `simcase.run`, and lost every warning an engine raised as a Python warning: natural frequencies of a bar with one linear tetrahedron across it, far too high, stood on the page without `W-P1-LOCKING`. [Warnings of a run](docs/packages/simcase/workspace.md#warnings-of-a-run).
- `simcase.solve_with_warnings(solver, doc, …)` does this for a solve called from Python on a mesh of your own.
- `simcase.run`: runs in several threads at once keep their warnings apart. A run could lose its warnings, or a later one's could go to a document already finished, when the first to start ended first.

## 한국어

- Studio: **3D 실행이 풀이가 낸 경고를 `simcase run`이 알리는 대로 보여 줍니다.** 3D 화면은 이미 만든 메시로 `simcase.run` 밖에서 풀어, 엔진이 Python 경고로 낸 것을 모두 잃었습니다. 단면에 선형 사면체가 하나뿐인 막대의 고유진동수가 크게 높은데도 `W-P1-LOCKING` 없이 나왔습니다. [실행의 경고](packages/simcase/workspace.md#실행의-경고).
- `simcase.solve_with_warnings(solver, doc, …)`는 가진 메시로 Python에서 직접 푸는 때에도 같은 일을 합니다.
- `simcase.run`: 여러 스레드에서 함께 도는 실행이 경고를 섞지 않습니다. 먼저 시작한 실행이 먼저 끝나면 다른 실행이 경고를 잃거나, 나중 경고가 이미 끝난 문서로 갈 수 있었습니다.
