# Changed

## English

- `simcase`: **the CAD runs' `versions` record worker protocol 10.** Run records stamp `cad_protocol` from the worker's model reply, which moved to protocol 10 with the contact patches of CAD stage 7c (protocols 8 and 9 before). The STEP requests keep protocol 8. Records saved earlier keep the protocol they were made with and are read as before; the sweep tests compare every other version as stored and the protocol with the current one. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **CAD 실행의 `versions`가 작업기 프로토콜 10을 적습니다.** 실행 기록은 `cad_protocol`을 작업기의 모델 응답에서 가져오며, 모델 응답은 CAD 7c단계의 접촉 패치와 함께 프로토콜 10이 되었습니다(이전에는 8과 9). STEP 요청은 프로토콜 8을 유지합니다. 이전에 저장한 기록은 만들어질 때의 프로토콜을 유지하고 전과 같이 읽힙니다. 훑기 시험은 나머지 버전을 저장된 그대로, 프로토콜은 현재 값과 비교합니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
