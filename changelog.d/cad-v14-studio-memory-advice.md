# Added

## English

- Studio: **the estimate's advisory memory** (version 14): when the estimate route's `memory_advice_mb` is above its `memory_mb` (a coupled run, or the direct solver's fill), the estimate's words add the memory the solve may use, as advice; for a sweep, the largest of its points. Only `memory_mb` refuses a run. [Workspace](docs/packages/simcase/workspace.md#temperature-tables-and-coupled-solves-version-14).

## 한국어

- Studio: **추정의 참고 메모리**(버전 14): 추정 경로의 `memory_advice_mb`가 `memory_mb`보다 크면(연성 실행, 또는 직접 풀이기의 채움) 추정 문장에 풀이가 쓸 수 있는 메모리를 참고로 덧붙입니다. 훑기는 점들 가운데 가장 큰 값입니다. 실행을 거부하는 것은 `memory_mb`뿐입니다. [작업 공간](packages/simcase/workspace.md#온도-표와-연성-해석버전-14).
