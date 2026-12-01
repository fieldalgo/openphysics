# Fixed

## English

- CI: **the Studio 3D faces browser check waits for the opened file's own check.** After opening a file, `tools/studio_browser/model3d_faces_browser.mjs` waited for Messages to read "checked", which the previous document's state still satisfied before the opened file's check had started. A row could then read a fixed temperature's page while that check ran, when the page rightly shows only the temperature and the words to wait, and fail (`fixed-selection-forms` on a pull request run with an unchanged tree). The script now waits until the page has answered one more check than before the file was opened (the page's own count of answered checks), as its other rows already do; no check is changed. [Studio 3D view](docs/packages/simcase/studio_3d.md).

## 한국어

- CI: **Studio 3D 면 브라우저 검사가 연 파일 자체의 검사를 기다립니다.** `tools/studio_browser/model3d_faces_browser.mjs`는 파일을 연 뒤 Messages가 "checked"이기를 기다렸는데, 연 파일의 검사가 시작되기 전에는 이전 문서의 상태가 이 조건을 이미 채웠습니다. 그러면 한 행이 그 검사 중에 고정 온도 페이지를 읽을 수 있었고, 그때 페이지는 마땅히 온도와 기다리라는 말만 보여 주므로 행이 실패했습니다(트리가 같은 pull request 실행의 `fixed-selection-forms`). 이제 스크립트는 다른 행들처럼, 페이지가 파일을 열기 전보다 검사 하나를 더 답할 때까지(페이지 자체의 답한 검사 수) 기다립니다. 바뀐 검사는 없습니다. [Studio 3D 보기](packages/simcase/studio_3d.md).
