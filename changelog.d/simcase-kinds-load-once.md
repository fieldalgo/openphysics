# Fixed

## English

- After a cold start, a document read while another thread was still loading the physics types was refused as an unknown type, for example by Studio's first requests after an installation. The second thread now waits for the whole list.

## 한국어

- 처음 시작할 때, 다른 스레드가 물리 종류를 아직 불러오는 동안 읽은 문서가 모르는 종류라고 거부되었습니다. 설치한 뒤 Studio의 첫 요청들이 그런 예입니다. 이제 두 번째 스레드는 목록이 다 찰 때까지 기다립니다.
