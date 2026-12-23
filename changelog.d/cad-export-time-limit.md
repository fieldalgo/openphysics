# Fixed

## English

- CAD STEP export: **the export keeps to the request's time limit as a replay does.** A defeature's removal, an import's second read and a sampling again bound their work by the server's limit (60 s plus 3 s per MiB of file text). The export did not give them that limit, so after a long import a defeature's removal still took its own 58 s, and the server cut the request off with no reason given. The export now gives them the limit, so such a removal ends with its own `"complete": false`.

## 한국어

- CAD STEP 내보내기: **내보내기도 재생처럼 요청의 시간 한도를 지킵니다.** 형상 지우기의 제거, 가져오기의 두 번째 읽기, 다시 나누기는 서버의 한도(60 s에 파일 글 1 MiB마다 3 s)로 제 일을 제한합니다. 내보내기는 그 한도를 넘겨주지 않아, 오래 걸린 가져오기 뒤에도 형상 지우기의 제거가 자기 몫 58 s를 따로 썼고, 서버가 이유 없이 요청을 끊었습니다. 이제 내보내기가 한도를 넘겨주므로, 그런 제거는 제 답 `"complete": false`로 끝납니다.
