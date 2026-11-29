# Fixed

## English

- `tools`: the units-batch phase-3 identity check (P3-1, the manually dispatched `units-batch-equivalence` job) passes on main again: its corpus count is 90 (three examples were added after it was set at 87), and `phase3_rules.json` starts empty again, as its own rule requires, now that the galerkin step whose five entries it still held has landed. A new check on every pull request compares the corpus with the count without solving, so the next added example fails at pull request time. Measured: 90 documents compared, 90 equal, 0 different, 0 other problems. [Units-batch harness](tools/units_batch/README.md).

## 한국어

- `tools`: 단위 일괄 작업의 3단계 동일성 검사(P3-1, 수동 실행하는 `units-batch-equivalence` 작업)가 main에서 다시 통과합니다. 말뭉치 개수는 90입니다(87로 정한 뒤 예제 셋이 추가됨). 다섯 항목을 아직 담고 있던 galerkin 단계가 반영되었으므로 `phase3_rules.json`은 그 자체 규칙대로 다시 빈 목록에서 시작합니다. 모든 풀 리퀘스트에서 풀이 없이 말뭉치와 개수를 비교하는 새 검사가 다음에 추가되는 예제를 풀 리퀘스트 단계에서 잡습니다. 측정: 문서 90개 비교, 90개 같음, 0개 다름, 그 밖의 문제 0. [단위 일괄 작업 도구](../../../../tools/units_batch/README.md).
