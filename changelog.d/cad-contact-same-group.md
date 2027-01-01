# Changed

## English

- simcase: **A contact between two bodies already joined through bonded pairs is refused before meshing.** Two blocks each bonded to one plate and in contact with each other form one group of bonded bodies, which the contact solve cannot put in contact with itself: the run is refused with `CAD_STRUCTURE` `contact_same_group`, naming the pair, its two bodies and the bonded pairs that join them, instead of failing after meshing without a reason. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **붙은 짝으로 이미 이어진 두 바디 사이의 접촉을 메시 전에 거절합니다.** 한 판에 저마다 붙고 서로 접촉하는 두 블록은 붙은 바디의 한 덩어리이며, 접촉 풀이는 그것을 제 자신과 접촉시킬 수 없습니다: 실행은 메시 뒤에 까닭 없이 실패하는 대신 짝, 그 두 바디, 그것을 잇는 붙은 짝들을 담아 `CAD_STRUCTURE` `contact_same_group`으로 거절됩니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
