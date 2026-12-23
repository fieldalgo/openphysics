# Changed

## English

- CI: **`main` fills the build caches as soon as a change lands.** A new workflow, `warm-caches.yml`, builds the CAD worker, its SolidCraft build and meshloom's kernel outside the queue of the full runs, so pull requests opened meanwhile no longer compile the worker (about 13 minutes) before their tests start. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **변경이 들어오면 `main`이 곧바로 빌드 캐시를 채웁니다.** 새 워크플로 `warm-caches.yml`이 CAD 작업기, 그 SolidCraft 빌드, meshloom 커널을 전체 실행의 대기열과 따로 빌드합니다. 그래서 그 사이에 연 pull request가 시험을 시작하기 전에 작업기를 컴파일하지 않습니다(약 13분). [CI가 돌리는 것](development.md#ci가-돌리는-것).
