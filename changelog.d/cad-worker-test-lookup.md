# Changed

## English

- `simcase` tests: **the CAD tests find the worker as Studio does.** About forty test files looked only at `OPENPHYSICS_CAD_WORKER` (some also at PATH), so with only the `openphysics-cad-worker` wheel installed they were skipped. They now call `tests/_support/cad_worker.py`, which repeats `cad_replay.worker_path()`'s order (the variable, then the installed wheel, then PATH) without importing the Studio server; a test checks that the two agree. Tests that start Studio's Node drivers pass the worker found there on to them as `OPENPHYSICS_CAD_WORKER` (`node_env()`), since the drivers read only the variable. No expected value changes. [Workspace](docs/packages/simcase/workspace.md).

## 한국어

- `simcase` 시험: **CAD 시험이 Studio와 같은 방법으로 작업자를 찾습니다.** 시험 파일 약 마흔 개가 `OPENPHYSICS_CAD_WORKER`만(일부는 PATH도) 보아서, `openphysics-cad-worker` 휠만 설치하면 건너뛰었습니다. 이제 `tests/_support/cad_worker.py`를 부릅니다. 이 모듈은 Studio 서버를 import하지 않고 `cad_replay.worker_path()`의 순서(변수, 설치된 휠, PATH)를 되풀이하며, 두 결과가 같은지 시험이 확인합니다. Studio의 Node 드라이버는 변수만 읽으므로, 그것을 띄우는 시험은 찾은 작업자를 `OPENPHYSICS_CAD_WORKER`로 넘깁니다(`node_env()`). 기대값은 바뀌지 않습니다. [작업 공간](packages/simcase/workspace.md).
