# Changed

## English

- Tooling: **The Studio project browser check records the browser's reason when a download it began does not complete.**
  - It reads the download's entry on `chrome://downloads` (state and reason text, such as "Failed - Download error") into the report, after the page state and screenshot.
  - The step, its wait and every check are unchanged; it fails as before.

## 한국어

- 도구: **Studio 프로젝트 브라우저 검사가 시작된 다운로드가 끝나지 않으면 브라우저가 밝힌 이유를 기록합니다.**
  - 페이지 상태와 화면 캡처 뒤에, `chrome://downloads`에 있는 그 다운로드의 항목(상태와 "Failed - Download error" 같은 이유 문구)을 보고서에 남깁니다.
  - 단계, 대기, 모든 검사는 그대로이며 전처럼 실패합니다.
