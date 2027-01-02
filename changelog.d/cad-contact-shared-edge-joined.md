# Fixed

## English

- simcase: **A contact joined through other listed bodies is refused with a reason.** Where blocks in a study listing its bodies stay joined along the edge each shares with a left-out body, and that puts both bodies of a pair in contact into one part of the mesh through another listed body, the run failed in the solver without a reason; it is now refused with `contact_shared_edge`, whose `joined` names the pairs of listed bodies joined that way. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **다른 지정된 바디를 건너 이어진 접촉을 까닭과 함께 거절합니다.** 바디를 지정하는 스터디에서 블록들이 저마다 뺀 바디와 공유하는 모서리로 이어진 채 남고, 그것이 다른 지정된 바디를 건너 접촉 짝의 두 바디를 메시의 한 덩어리로 묶으면, 실행은 까닭 없이 풀이기에서 실패했습니다. 이제 `contact_shared_edge`로 거절하며, 그 `joined`가 그렇게 이어진 지정된 바디의 짝들을 알려 줍니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
