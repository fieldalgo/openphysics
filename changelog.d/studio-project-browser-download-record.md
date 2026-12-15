# Changed

## English

- Studio browser checks: **a download the browser does not complete is recorded with the browser's version and the time of each download event.** In the installed Windows consumers check, `studio_project_browser.mjs` twice failed at Save As `design-ab.json` with every byte received and the download then canceled while Chrome showed "Scanning for malware…", with no reason given. The report now keeps `Browser.getVersion` and, in the missing-download record, a millisecond time for each download event and for the moment the step gave up. The step's behavior is unchanged: the same single 30 s wait, no retry.

## 한국어

- Studio 브라우저 검사: **브라우저가 끝내지 못한 다운로드를 브라우저 버전과 다운로드 이벤트마다의 시각과 함께 기록합니다.** 설치본 Windows consumers 검사에서 `studio_project_browser.mjs`가 Save As `design-ab.json` 단계에서 두 번 실패했습니다. 바이트를 모두 받은 뒤 Chrome이 "Scanning for malware…"를 보이는 동안 이유 없이 다운로드가 취소됐습니다. 이제 보고서에 `Browser.getVersion`을 남기고, 빠진 다운로드 기록에 다운로드 이벤트마다와 단계가 멈춘 순간의 밀리초 시각을 남깁니다. 단계의 동작은 그대로입니다: 같은 30초 한 번 기다림, 재시도 없음.
