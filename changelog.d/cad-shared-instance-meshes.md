# Changed

## English

- An assembly's reply from the CAD worker holds each part definition body's
  display mesh once, with each instance's placement, instead of a moved copy per
  instance (reply protocol 11): 64 instances of a revolved part gave a reply of
  13.7 MB, now 0.36 MB, and the worker's peak memory went from 152 to 73 MiB.
  Studio moves each copy with the worker's own arithmetic, so the display, the
  picked faces, the face names and every analysis are the same to the bit. A server and a worker of different
  protocols refuse each other as before.
- The tests that read the worker's reply expect protocol 11, and the hash of
  main's part-document replies is taken with the protocol number as it was.

## 한국어

- CAD 작업기가 조립품에 주는 응답이 자리마다 옮긴 사본 대신, 부품 정의의 바디마다
  표시 메시를 한 번과 자리마다 배치를 담습니다(응답 규약 11). 회전체 부품 64개 자리의
  응답이 13.7 MB에서 0.36 MB로, 작업기의 최대 메모리가 152 MiB에서 73 MiB로
  줄었습니다. Studio가 작업기와 같은 산술로 사본을 옮기므로 표시, 집는 면, 면의 이름, 모든 해석이 비트까지 같습니다. 규약이 다른
  서버와 작업기는 전처럼 서로 거부합니다.
- 작업기의 응답을 읽는 시험은 규약 11을 기대하고, main의 부품 문서 응답의 해시는
  규약 번호를 전의 값으로 두고 잽니다.
