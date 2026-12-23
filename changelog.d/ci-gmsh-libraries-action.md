# Fixed

## English

- CI: **a slow package mirror no longer fails a run.** The Ubuntu jobs install Gmsh's system libraries from a cache of two small files instead of fetching 15 MB of package lists each, and without the cache they use the runner's own lists first and a second mirror last. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **느린 패키지 미러 때문에 실행이 실패하지 않습니다.** Ubuntu job들이 저마다 패키지 목록 15 MB를 받는 대신 작은 파일 둘을 캐시에서 설치합니다. 캐시가 없으면 러너에 있는 목록을 먼저 쓰고, 마지막에는 다른 미러를 씁니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
