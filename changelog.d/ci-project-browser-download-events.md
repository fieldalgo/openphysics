# Changed

## English

- Tooling: **The Studio project browser check waits for each download through the browser's own download events.**
  - It sets the download folder with `Browser.setDownloadBehavior` (events on) instead of the deprecated `Page.setDownloadBehavior`, and takes the file Chrome reports as completed instead of polling the folder.
  - The file must still be in its downloads folder, new or rewritten, with the same names and contents checked; the wait (30 s) is unchanged.
  - A download that does not arrive now says whether the browser began none, canceled it or left it in progress, with its events in the report (Windows failures at R16 S5 in runs 45244585318, 46040238861 and 46194215735).

## 한국어

- 도구: **Studio 프로젝트 브라우저 검사가 다운로드마다 브라우저 자체의 다운로드 이벤트를 기다립니다.**
  - 다운로드 폴더를 더 이상 권장되지 않는 `Page.setDownloadBehavior` 대신 `Browser.setDownloadBehavior`(이벤트 켬)로 정하고, 폴더를 살피는 대신 Chrome이 완료했다고 알린 파일을 받습니다.
  - 파일은 여전히 다운로드 폴더 안의 새 파일이나 다시 쓴 파일이어야 하고, 이름과 내용 검사도 같습니다. 대기(30 s)도 그대로입니다.
  - 다운로드가 오지 않으면, 브라우저가 다운로드를 시작하지 않았는지, 취소했는지, 진행 중으로 남겼는지를 밝히고 이벤트를 보고서에 남깁니다(실행 45244585318, 46040238861, 46194215735의 Windows R16 S5 실패).
