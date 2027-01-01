# Fixed

## English

- `simcase` Studio: **the explicit dynamics run's `history.csv` export has the same bytes on Windows as `simcase run` writes.** The solve child wrote the file in text mode, so Windows turned every line ending into CRLF and the export differed from the saved result's file. It is now written as bytes.

## 한국어

- `simcase` Studio: **양해법 동역학 실행의 `history.csv` 내보내기가 Windows에서도 `simcase run`이 쓰는 바이트와 같습니다.** 풀이 자식 프로세스가 파일을 텍스트 모드로 써서 Windows가 줄 끝을 모두 CRLF로 바꾸었고, 내보내기가 저장된 결과의 파일과 달랐습니다. 이제 바이트로 씁니다.
