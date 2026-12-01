# Added

## English

- CI: **the Studio 3D faces browser check runs on every pull request.** The new job `studio-3d-faces-browser` runs `tools/studio_browser/model3d_faces_browser.mjs` in Chromium against a Studio server it starts. It is the only guard of six call sites of the Studio 3D page: six mutations there pass every other check and fail only in this script, which no CI job ran before. Playwright is pinned in `tools/studio_browser/package-lock.json` (1.63.0, Apache-2.0; a CI tool, never part of a distribution). The required `tests` gate does not need the job until the pull request that adds it and the next five main pushes are green; it joins the gate in its own commit. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **Studio 3D 면 브라우저 검사가 모든 pull request에서 돕니다.** 새 job `studio-3d-faces-browser`가 `tools/studio_browser/model3d_faces_browser.mjs`를 Chromium에서, job이 띄운 Studio 서버에 대고 돌립니다. Studio 3D 페이지의 호출 지점 여섯 곳을 지키는 유일한 검사입니다. 그곳의 변이 여섯 개는 다른 검사를 모두 통과하고 이 스크립트에서만 실패하는데, 전에는 어떤 CI job도 이 스크립트를 돌리지 않았습니다. Playwright는 `tools/studio_browser/package-lock.json`에 고정됩니다(1.63.0, Apache-2.0; CI 도구이며 배포판에 들어가지 않음). 필수 `tests` gate는 이 job을 더하는 pull request와 그 뒤 main push 다섯 번이 green일 때까지 이 job을 요구하지 않으며, 그 뒤 자기 커밋에서 gate에 들어갑니다. [개발 안내](development.md#ci가-돌리는-것).
