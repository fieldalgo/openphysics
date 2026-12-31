# Added

## English

- `galerkin.kernels.modes_factor_count(graph, points, free=None)` counts, from the pattern of an elastic solid's free
  nodes and their free components and before any matrix is made, what `lowest_modes` will factor: the most numbers
  that the dense-front factor of the largest uncoupled part holds at once, in the nested-dissection order the engine
  factors by, and the path `solve_block` takes for it (`"dissection"`, `"superlu"` or `"dense"`), by the engine's own
  rule on the free components. It is for callers that refuse a frequency
  solve that would not fit in memory, such as Studio's server. No answer of the engine changes. `galerkin.kernels` is
  an internal module, not part of galerkin's public API.

## 한국어

- `galerkin.kernels.modes_factor_count(graph, points, free=None)`는 탄성체의 자유 노드 패턴과 그 자유 성분으로부터,
  행렬을 만들기 전에 `lowest_modes`가 분해할 것을 셉니다. 엔진이 분해하는 중첩 분할 순서에서 가장 큰 분리된 부분의
  dense front 인수가 한때에 가장 많이 담는 수와, `solve_block`이 그 부분에 쓰는 경로(`"dissection"`, `"superlu"`,
  `"dense"`)를 자유 성분에 대한 엔진 자신의 규칙으로 줍니다. Studio 서버처럼 메모리에 들지 않을 진동수 풀이를 거부하는 호출자를 위한 것입니다. 엔진의 답은 하나도 바뀌지
  않습니다. `galerkin.kernels`는 내부 모듈이며 galerkin 공개 API에 들지 않습니다.
