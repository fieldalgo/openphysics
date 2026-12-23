# Added

## English

- `simcase`: **named laminates, ply strengths and failure in plate and shell documents.** `materials.<m>.laminate` names a stack with a symmetric shorthand, `strength` gives a ply's strengths, and `failure` adds the reserve factor, governing ply, height and mode of every triangle by five criteria. On shells the study `ply_discount` follows the load from the first failed ply to collapse. Its ultimate load depends on the mesh, and every such run says so. Published first-ply loads of two laminates are met within 0.04 %. Three new examples. Studio refuses these documents by name for now. [Laminates](docs/packages/simcase/mechanics_laminate.md).

## 한국어

- `simcase`: **판과 쉘 문서의 이름 붙인 적층, 층 강도, 파손.** `materials.<m>.laminate`로 대칭 줄임 표기가 있는 적층에 이름을 붙이고, `strength`로 층의 강도를 주면, `failure`가 다섯 기준으로 삼각형마다 파손 여유 배수와 지배하는 층·높이·모드를 더합니다. 쉘에서는 `ply_discount` 스터디가 첫 층 파손부터 붕괴까지 하중을 따라갑니다. 최종 하중은 메시에 따라 달라지며, 실행할 때마다 이를 알립니다. 두 적층의 출판된 첫 층 파손 하중과 0.04 % 이내로 맞습니다. 새 예제 셋. Studio는 아직 이런 문서를 이름을 밝혀 거부합니다. [적층](packages/simcase/mechanics_laminate.md).
