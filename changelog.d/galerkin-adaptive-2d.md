# Added

## English

- `galerkin`: adaptive 2D steady heat. `galerkin.adaptive.solve_steady_heat_adaptive` solves on P1 or P2 triangles, estimates each triangle's error with a residual estimator, marks the triangles that carry half the estimate (Dörfler) and asks the caller's mesher (for example meshine with `size_fn`) for a finer mesh there, until a relative tolerance or a node or iteration limit. Checked by patch tests, bitwise repeatability and stored scikit-fem 12.0.2 values of its adaptive example (same solution and estimator to 2.4e-15). [Usage and validation](docs/packages/galerkin/adaptive2d.md).

## 한국어

- `galerkin`: 2D 적응 정상 열. `galerkin.adaptive.solve_steady_heat_adaptive`는 P1·P2 삼각형에서 풀고, 잔차 추정기로 삼각형마다 오차를 추정해 추정의 절반을 지닌 삼각형을 표시(Dörfler)한 뒤 호출자의 메시 생성기(예: meshine의 `size_fn`)에 그곳을 더 촘촘히 한 메시를 받아, 상대 허용치나 노드·반복 한도까지 되풀이합니다. 패치 시험, 비트 단위 반복 재현, scikit-fem 12.0.2 적응 예제의 저장값(같은 해와 추정기, 2.4e-15)으로 확인했습니다. [사용법과 검증](packages/galerkin/adaptive2d.md).
