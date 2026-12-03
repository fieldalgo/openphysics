# Fixed

## English

- CI: **the Studio browser checks read a download only once the browser has written all of it.** `tools/studio_browser/studio_workspace_browser.mjs` read a session download the moment its name appeared, and on macOS it read the file before Chromium finished writing it (`Unexpected end of JSON input`); five other reads there waited a fixed 500 or 700 ms, and `studio_multiphysics_session_browser.mjs` went on with whatever it had read after 40 tries. All seven now call `readSettled` of the new `tools/studio_browser/download_wait.mjs`: it returns a file only when its size and modification time are the same at two polls 100 ms apart and its content is complete (JSON that parses, a PNG ending in IEND), and otherwise fails at each check's existing time limit, naming the file. `tools/tests/test_studio_browser_download_wait.py` writes files in pieces to show the race and the wait. [Development guide](docs/development.md#what-ci-runs).

## 한국어

- CI: **Studio 브라우저 검사가 내려받은 파일을 브라우저가 다 쓴 뒤에만 읽습니다.** `tools/studio_browser/studio_workspace_browser.mjs`는 세션 파일의 이름이 보이자마자 읽었고, macOS에서 Chromium이 파일을 다 쓰기 전에 읽어 실패했습니다(`Unexpected end of JSON input`). 같은 파일의 다른 읽기 다섯 곳은 정해진 500 또는 700 ms만 기다렸고, `studio_multiphysics_session_browser.mjs`는 40번 시도한 뒤 읽은 것을 그대로 썼습니다. 이제 일곱 곳 모두 새 `tools/studio_browser/download_wait.mjs`의 `readSettled`를 부릅니다. 이 함수는 100 ms 간격의 두 번 확인에서 크기와 수정 시각이 같고 내용이 완전할 때(구문 분석되는 JSON, IEND로 끝나는 PNG)만 파일을 돌려주고, 그렇지 않으면 각 검사의 기존 시간 제한에서 파일 이름을 밝히며 실패합니다. `tools/tests/test_studio_browser_download_wait.py`는 파일을 조각으로 써서 경쟁 상태와 기다림을 보여 줍니다. [개발 안내](development.md#ci가-돌리는-것).
