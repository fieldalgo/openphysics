# Changed

## English

- `simcase` Studio CAD: the expected time of a first-order structural or natural-frequency study that lists some of the model's
  bodies now includes meshing the others ([version 16 section 18.5](docs/packages/simcase/cad_document_v16.md#185-records-and-the-estimate)).
  A cube in a box of air took 47 s where the time said 7; it now says 77. No run is newly warned of or refused, and the results
  do not change.

## 한국어

- `simcase` Studio CAD: 모델의 바디 가운데 일부만 지정한 1차 구조, 고유 진동수 스터디의 예상 시간에 이제 나머지 바디를 메시로 나누는 시간이
  들어갑니다([버전 16 18.5절](packages/simcase/cad_document_v16.md#185-기록과-추정)). 공기 상자 안의 정육면체는 7초를 예상하고 47초 걸렸으며, 이제
  77초를 예상합니다. 경고나 거절이 새로 생기는 실행은 없고 결과는 바뀌지 않습니다.
