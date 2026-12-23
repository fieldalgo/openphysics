# Changed

## English

- CAD worker: the request-wide count of a file's solids (an earlier commit of this branch, so that an assembly's part
  definitions would read a file once) is taken out again. It made an assembly's contact areas differ in their last bits
  between replays with and without the import cache (NIST-like AS1: 221.46018366057 against 221.46018366066 mm²),
  and it did not change how the worker read that file.

## 한국어

- CAD 작업기: 요청 전체로 파일의 솔리드 수를 세던 것(이 브랜치의 앞 커밋, 조립체의 부품 정의들이 파일을 한 번만
  읽도록)을 다시 뺍니다. 그것은 가져오기 캐시가 있을 때와 없을 때의 replay에서 조립체의 접촉 넓이가 마지막 자리에서
  달라지게 했고(AS1: 221.46018366057 대 221.46018366066 mm²), 그 파일을 읽는 방식은 바꾸지 못했습니다.
