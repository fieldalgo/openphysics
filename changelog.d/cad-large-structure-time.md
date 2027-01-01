# Changed

## English

- `simcase` Studio CAD: the expected time of a large first-order structure that is solved by iteration now allows for a second
  iteration, from 380,000 counted tetrahedra up to the element limit
  ([version 16 section 24](docs/packages/simcase/cad_document_v16.md#24-the-element-limit-by-kind-of-run)). NIST CTC-05 took 1.7 to
  2.4 times the earlier time there. A body that reaches far from its supports is factored at once and keeps its earlier time. Parts that
  iterate and converge at once are now given 2.3 to 5.2 times what they take, where it was 0.9 to 2.5. No run
  within the element limit is newly warned of or refused, and the results do not change.

## 한국어

- `simcase` Studio CAD: 반복으로 푸는 큰 1차 구조의 예상 시간에 둘째 반복의 몫을 더합니다. 센 사면체 380,000개부터 요소 한도까지입니다
  ([버전 16 24절](packages/simcase/cad_document_v16.md#24-실행의-종류에-따른-요소-한도)). NIST CTC-05는 거기서 전의 예상 시간의 1.7~2.4배가
  걸렸습니다. 지지면에서 멀리 뻗은 물체는 처음부터 분해하므로 전의 예상 시간 그대로입니다. 반복으로
  푸는데 곧 수렴하는 부품에는 걸리는 시간의 2.3~5.2배를 예상하며, 전에는 0.9~2.5배였습니다. 요소 한도 안에서 새로 경고하거나 거절하는 실행은 없으며
  결과는 바뀌지 않습니다.
