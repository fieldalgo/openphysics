# Fixed

## English

- `solve_tertiary_current_distribution` and the document `electrochemistry.tertiary2d` refuse a separate part of the electrolyte in which nothing sets a concentration or the potential, with its place and the names of the unknowns. Such a part kept its start value as if it were the answer. Answers of other models are bit-identical. [Limits](docs/packages/galerkin/electrochemistry.md#limits).

## 한국어

- `solve_tertiary_current_distribution`과 문서 `electrochemistry.tertiary2d`가 농도나 전위를 정하는 것이 없는 전해질의 떨어진 부분을 자리와 정해지지 않은 값의 이름을 알려 주며 거부합니다. 그런 부분은 시작값을 답인 것처럼 돌려주었습니다. 다른 모델의 답은 비트까지 같습니다. [한계](packages/galerkin/electrochemistry.md#한계).
