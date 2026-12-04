# Changed

## English

- CI: **the `studio-3d-faces-browser` job also runs the Studio 3D browser recovery check.** `tools/studio_browser/model3d_recovery_browser.mjs` (a reload restores the 3D model and its runs without recomputing; a model without runs; a fresh tab writes and offers nothing; two tabs, the refused write and the reviewed replacement) runs after the heat check whatever its result, against its own Studio server on port 8768, in 22 to 23 s; the job's artifact keeps its folder. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **`studio-3d-faces-browser` job이 Studio 3D 브라우저 복구 검사도 돌립니다.** `tools/studio_browser/model3d_recovery_browser.mjs`(다시 불러오면 3D 모델과 실행을 다시 계산하지 않고 되살림, 실행 없는 모델, 새 탭은 아무것도 쓰거나 제안하지 않음, 두 탭에서 거부된 쓰기와 검토한 교체)가 열 검사 결과와 상관없이 그 뒤에 포트 8768의 자기 Studio 서버에 대고 22~23초 동안 돌며, job의 artifact에 그 폴더가 들어 있습니다. [개발 안내](development.md#ci가-돌리는-것).
