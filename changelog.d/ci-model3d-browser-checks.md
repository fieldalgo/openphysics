# Added

## English

- CI: **the Studio 3D model builder and heat browser checks run on every pull request.** The job `studio-3d-faces-browser` in `validate.yml` now also runs `tools/studio_browser/model3d_builder_browser.mjs` (15 checks) and `model3d_heat_browser.mjs` (11 checks and the recorded W14 times) in Chromium after the faces check, whatever its result. No job ran them before, and both failed on main after the server's answers changed until they were brought up to date. Each of the three steps starts its own Studio server on its own port, fails if that port already answers or the server exits, and stops its server when it ends; the artifact keeps the three output folders. They are required through the `tests` gate's existing entry for the job. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **Studio 3D 모델 빌더와 열 브라우저 검사가 모든 pull request에서 돕니다.** `validate.yml`의 job `studio-3d-faces-browser`가 이제 면 검사 뒤에, 그 결과와 상관없이 `tools/studio_browser/model3d_builder_browser.mjs`(검사 15개)와 `model3d_heat_browser.mjs`(검사 11개와 기록되는 W14 시간)도 Chromium에서 돌립니다. 전에는 어떤 job도 이 둘을 돌리지 않았고, 서버의 응답이 바뀐 뒤 두 스크립트를 고치기 전까지 main에서 둘 다 실패했습니다. 세 단계는 각각 자기 포트에 자기 Studio 서버를 띄우고, 그 포트가 이미 응답하거나 서버가 끝나면 실패하며, 끝날 때 자기 서버를 멈춥니다. artifact에는 출력 폴더 세 개가 들어 있습니다. `tests` gate가 이 job에 대해 이미 가진 항목으로 필수가 됩니다. [개발 안내](development.md#ci가-돌리는-것).
