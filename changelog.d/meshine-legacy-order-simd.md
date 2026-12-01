# Changed

## English

- `meshine` documentation and the browser-runtime smoke check: **the default candidate order also depends on the CPU, not only on the platform.** With `generate(..., candidate_order="legacy")`, candidates of equal circumradius are taken in the order NumPy's quicksort returns, and NumPy sorts with the SIMD level the CPU offers: one 7,000-node domain meshed to 7,169, 7,166 and 7,167 nodes on the same machine with AVX-512, with AVX2 only and with neither, the last one bit for bit the Pyodide mesh. NumPy and SciPy versions, Qhull and the index type were ruled out; with `candidate_order="stable"` the native and Pyodide meshes of that domain were identical from 539 to 110,615 nodes. The overview says so and gives the `NPY_DISABLE_CPU_FEATURES` settings that show it. The smoke check's case now meshes with `candidate_order="stable"`; its 539-node mesh and every compared value are unchanged. No mesh produced by the packages changes. [meshine overview](docs/packages/meshine/overview.md).

## 한국어

- `meshine` 문서와 브라우저 런타임 스모크 검사: **기본 후보 순서는 플랫폼뿐 아니라 CPU에도 달려 있습니다.** `generate(..., candidate_order="legacy")`에서는 외접 반지름이 같은 후보를 NumPy quicksort가 돌려주는 순서로 처리하는데, NumPy는 CPU가 제공하는 SIMD 수준으로 정렬합니다. 노드 7천 개쯤인 한 영역은 같은 기계에서 AVX-512가 있을 때, AVX2만 있을 때, 둘 다 없을 때 노드 7,169개, 7,166개, 7,167개로 나뉘었고, 마지막 것은 Pyodide의 메시와 비트 단위로 같았습니다. NumPy·SciPy 버전, Qhull, 색인 형식은 원인이 아님을 확인했고, `candidate_order="stable"`에서는 그 영역의 네이티브와 Pyodide 메시가 노드 539개부터 110,615개까지 같았습니다. 개요가 이를 적고, 이를 보여 주는 `NPY_DISABLE_CPU_FEATURES` 설정을 줍니다. 스모크 검사의 사례는 이제 `candidate_order="stable"`로 메시를 만듭니다. 그 539 노드 메시와 비교하는 값은 모두 그대로입니다. 패키지가 만드는 메시는 바뀌지 않습니다. [meshine 개요](packages/meshine/overview.md).
