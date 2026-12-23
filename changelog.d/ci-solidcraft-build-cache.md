# Changed

## English

- CI: **a change to the CAD worker no longer recompiles SolidCraft.** `cad-worker` keeps the pinned SolidCraft checkout with its build in a cache keyed by `tools/studio_cad/build.py`; compiling it took nearly all of the 12 to 14 minutes every test job of such a pull request waited for; with the cache the job takes 1.4 minutes instead of 14.8. The worker itself is still built and tested from its sources. [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **CAD 작업기를 고쳐도 SolidCraft를 다시 컴파일하지 않습니다.** `cad-worker`가 고정된 SolidCraft checkout과 그 빌드를 `tools/studio_cad/build.py`를 키로 하는 캐시에 둡니다. 그 컴파일이, 그런 pull request의 모든 시험 job이 기다리던 12~14분의 거의 전부였습니다. 캐시가 있으면 이 job은 14.8분 대신 1.4분 걸립니다. 작업기 자신은 전처럼 소스에서 빌드하고 시험합니다. [CI가 돌리는 것](development.md#ci가-돌리는-것).
