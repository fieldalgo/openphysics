# Fixed

## English

- `simcase` Studio: **an order 2 estimate's advice counts the AMG hierarchy.** Where PyAMG loads, an order 2 structure's iteration also holds its AMG hierarchy, and `memory_iterative_mb` left that out: accepted AMG runs used up to 1.31 times it. The advice (`memory_iterative_mb`, `memory_advice_mb`, and `memory_factor_mb` through its larger of the two) now takes 190 MB plus 36 MB per 1000 tetrahedra. Every accepted AMG run measured (27, straight and curved) is at most 0.90 of that. The refusing `memory_mb` is unchanged, so no run is refused for this. With the diagonal preconditioner nothing changes. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio: **2차 추정의 안내값이 AMG 계층을 셉니다.** PyAMG를 불러올 수 있으면 2차 구조의 반복은 AMG 계층도 메모리에 두는데, `memory_iterative_mb`는 그것을 빼 왔습니다. 받아들여진 AMG 실행은 그 값의 최대 1.31배를 썼습니다. 이제 안내값(`memory_iterative_mb`, `memory_advice_mb`, 그리고 둘 중 큰 값을 통해 `memory_factor_mb`)은 190 MB에 사면체 1000개당 36 MB를 더한 값을 씁니다. 잰 받아들여진 AMG 실행 모두(27개, 곧은 요소와 휘어진 요소)는 그 0.90 이하입니다. 거부하는 `memory_mb`는 그대로이므로 이 때문에 거부되는 실행은 없습니다. 대각 전처리에서는 바뀌는 것이 없습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
