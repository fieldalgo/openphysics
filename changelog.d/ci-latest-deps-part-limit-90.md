# Changed

## English

- CI: **each part of the latest-dependencies canary stops at 90 minutes instead of 60**, like the Validate test parts since 2026-12-10. With `galerkin[amg]` installed, the PyAMG test files join the part assignment, and part 7 of the first such run, on an AMD EPYC 7763 runner, stopped at the 60-minute limit with 80 % of its tests done and none failed (run 50219538985); the green runs before took 25 to 56 minutes per part. A run cancelled at the limit is not reported, so it would have hidden the canary's result. Tests, parts and thresholds are unchanged. [Development guide](docs/development.md#latest-dependencies-canary).

## 한국어

- CI: **최신 의존성 카나리의 각 부분은 60분 대신 90분에 멈춥니다.** 2026-12-10부터의 Validate 시험 부분과 같습니다. `galerkin[amg]`를 설치하면 PyAMG 시험 파일이 부분 배정에 들어오는데, 그 첫 실행에서 AMD EPYC 7763 러너의 7번 부분이 시험의 80 %를 실패 없이 마친 채 60분 제한에 걸려 멈췄습니다(run 50219538985). 그 전 녹색 실행에서 부분마다 25~56분 걸렸습니다. 제한에 걸려 취소된 실행은 보고되지 않으므로 카나리 결과를 가렸을 것입니다. 시험, 부분, 문턱은 그대로입니다. [개발 안내](development.md#최신-의존성-카나리).
