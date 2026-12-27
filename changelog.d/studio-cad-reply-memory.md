# Changed

## English

- Studio reads a CAD model reply's display meshes as arrays, a few MiB of JSON
  at a time, and writes its own JSON replies piece by piece. The reply of 24
  placed instances of NIST CTC-02 (376 MiB) now takes at most 1,142 MiB of the
  server's memory to read and send on, from 3,076 MiB; the reply the page gets
  is the same to the byte, and a reply of any other form is read as before.

## 한국어

- Studio가 CAD 모델 응답의 화면용 메시를 JSON 몇 MiB씩 배열로 읽고, 자기 JSON
  응답을 조각씩 씁니다. NIST CTC-02를 24개 배치한 응답(376 MiB)을 읽어
  보내는 데 서버 메모리가 3,076 MiB에서 많아야 1,142 MiB로 줄었습니다. 화면이
  받는 응답은 바이트까지 같고, 다른 꼴의 응답은 전처럼 읽습니다.
