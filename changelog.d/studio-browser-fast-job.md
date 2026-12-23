# Added

## English

- CI: **a pull request that changes Studio runs its quickest browser checks.** The job `studio-browser-fast` runs `tools/studio_browser/run_checks.py --fast` (the vendored three.js, the geometry lab, the 3D view, the boundary-key gate and one 3D run, against one Studio, within 60 s) when a pull request changes `packages/simcase/src/simcase/studio` or `tools/studio_browser`. It is not a required check. `run_checks.py --all` runs every other browser check by hand. [Development guide](docs/development.md).

## 한국어

- CI: **Studio를 바꾸는 pull request가 가장 빠른 브라우저 검사를 돌립니다.** `packages/simcase/src/simcase/studio`나 `tools/studio_browser`를 바꾸는 pull request에서 job `studio-browser-fast`가 `tools/studio_browser/run_checks.py --fast`(내장 three.js, 기하 실습, 3D 보기, 경계 키 관문, 3D 실행 하나를 Studio 하나에 대고 60초 안에)를 돌립니다. 필수 검사가 아닙니다. 다른 브라우저 검사는 모두 `run_checks.py --all`로 손으로 돌립니다. [개발 안내](development.md).
