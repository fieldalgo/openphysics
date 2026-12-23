# Changed

## English

- CI: **a pull request's parts start their tests about 40 s sooner**: uv installs the same pinned environment. A change to `tools/studio_cad/build.py` that leaves its cargo command alone no longer compiles SolidCraft again (9 min). [What CI runs](docs/development.md#what-ci-runs).

## 한국어

- CI: **pull request의 부분들이 시험을 40초쯤 일찍 시작합니다.** 고정된 같은 환경을 uv로 설치합니다. `tools/studio_cad/build.py`를 바꿔도 cargo 명령이 그대로면 SolidCraft를 다시 컴파일하지 않습니다(9분). [CI가 돌리는 것](development.md#ci가-돌리는-것).
