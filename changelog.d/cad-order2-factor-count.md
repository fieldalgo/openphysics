# Changed

## English

- `simcase` Studio: **large second-order CAD structures are solved about three to five times faster where the memory limit is 12 GB or more.** The memory counted for their factorization was that of an older method and about twice what it now takes, so they were iterated instead. Seven public parts of 629,364 to 763,224 unknowns took 121 to 148 s instead of 344 to 716, with the same answers within 5e-13, and one that was not solved now is. A factored part uses 9 to 11 GB where its iteration used 3 to 4, within the limit. A model that no method solves can be refused later: one after up to 655 s, not 370. [CAD document version 16 section 32](docs/packages/simcase/cad_document_v16.md#32-the-memory-counted-for-a-second-order-structures-factorization).
- `galerkin`: `solve_elasticity_3d` and `solve_thermoelasticity_3d` on ten-node elements take `before_factorization`, asked before a factorization begins. The memory of a Cholesky factor that is refused is given back before the general factorization starts: on one large part that lowered its peak from 13.0 to 9.0 GB. The answers do not change.

## 한국어

- `simcase` Studio: **메모리 한도가 12 GB 이상이면 큰 2차 CAD 구조를 세 배에서 다섯 배쯤 빨리 풉니다.** 분해에 드는 메모리를 예전 방법의 것으로 세어 지금 드는 것의 두 배쯤으로 보았고, 그래서 반복으로 풀고 있었습니다. 미지수 629,364~763,224개의 공개 부품 일곱이 344~716초가 아니라 121~148초 걸렸고 답은 5e-13 안에서 같습니다. 풀리지 않던 부품 하나가 이제 풀립니다. 분해하는 부품은 반복이 3~4 GB를 쓰던 곳에서 9~11 GB를 쓰며, 한도 안입니다. 어떤 방법으로도 풀리지 않는 모델은 더 늦게 거부될 수 있습니다. 하나는 370초가 아니라 많게는 655초 뒤였습니다. [CAD 문서 버전 16 32절](packages/simcase/cad_document_v16.md#32-2차-구조의-분해에-드는-메모리의-셈).
- `galerkin`: 10절점 요소의 `solve_elasticity_3d`와 `solve_thermoelasticity_3d`가 분해가 시작하기 전에 묻는 `before_factorization`을 받습니다. 거부된 촐레스키 분해의 메모리는 일반 분해가 시작하기 전에 돌려줍니다. 큰 부품 하나에서 최대 메모리가 13.0에서 9.0 GB로 줄었습니다. 답은 바뀌지 않습니다.
