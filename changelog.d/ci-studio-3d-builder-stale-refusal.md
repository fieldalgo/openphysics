# Fixed

## English

- CI: **the Studio 3D builder browser check reads each case's own refusal.** In `tools/studio_browser/model3d_builder_browser.mjs`, the W5, W5 before meshing and W5 curved cases opened a document and then waited for a refusal, and that wait could return at once on the previous case's refusal, still on screen until the new document's first render. The case then read the previous case's words, or, when the render came between the wait and the read, failed with `Cannot read properties of null (reading 'textContent')`, as on `main`. Each case now takes a handle on any refusal already shown before it opens a document, changes a field or adds a feature, and waits for that element to leave the page before it waits for its own. Expected words, marks and codes are unchanged. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **Studio 3D 빌더 브라우저 검사가 각 경우의 자기 거절을 읽습니다.** `tools/studio_browser/model3d_builder_browser.mjs`의 W5, W5 before meshing, W5 curved 경우는 문서를 연 다음 거절을 기다렸는데, 새 문서가 처음 그려질 때까지 화면에 남은 이전 경우의 거절에서 이 기다림이 곧바로 끝날 수 있었습니다. 그러면 이전 경우의 문장을 읽거나, 기다림과 읽기 사이에 다시 그려지면 `main`에서처럼 `Cannot read properties of null (reading 'textContent')`로 실패했습니다. 이제 각 경우는 문서를 열거나 칸을 바꾸거나 형상을 더하기 전에 이미 보이는 거절을 잡아 두고, 그 요소가 페이지에서 사라진 뒤에 자기 거절을 기다립니다. 기대하는 문장, 표시, 코드는 그대로입니다. [개발 안내](development.md#ci가-돌리는-것).
