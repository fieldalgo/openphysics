# Fixed

## English

- `solve_tertiary_current_distribution` and the document `electrochemistry.tertiary2d` refuse a separate part of the electrolyte in which nothing sets a concentration or the potential, with its place and the names of the unknowns. Such a part kept its start value as if it were the answer. A species without any value beside one with a prescribed value is refused too; it could read -1e18 mol/m³. Answers of other models are bit-identical. [Limits](docs/packages/galerkin/electrochemistry.md#limits).
- A steady tertiary solve in which the flow washes a species out names it and says what to do. It ended in a `ZeroDivisionError` or in a convergence error without a cause.

## 한국어

- `solve_tertiary_current_distribution`과 문서 `electrochemistry.tertiary2d`가 농도나 전위를 정하는 것이 없는 전해질의 떨어진 부분을 자리와 정해지지 않은 값의 이름을 알려 주며 거부합니다. 그런 부분은 시작값을 답인 것처럼 돌려주었습니다. 다른 화학종에는 지정값이 있고 자신에게는 정하는 것이 없는 화학종도 거부합니다. 그 농도는 -1e18 mol/m³로 나올 수도 있었습니다. 다른 모델의 답은 비트까지 같습니다. [한계](packages/galerkin/electrochemistry.md#한계).
- 흐름이 어떤 화학종을 씻어 내는 정상 상태의 3차 풀이가 그 이름과 할 일을 알려 줍니다. 전에는 `ZeroDivisionError`나 까닭 없는 수렴 오류로 끝났습니다.
