# Changed

## English

- simcase: **A contact between two listed bodies joined through a left-out body is refused with a reason.** Where a study lists two bodies in contact that are each bonded to a body it leaves out, their meshes stay joined where they meet that body, and the solve failed with "self contact"; the run is now refused with `CAD_STRUCTURE` `contact_shared_edge`, naming the pair, its bodies and the left-out bodies to add. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **뺀 바디를 거쳐 이어진 두 지정 바디 사이의 접촉을 까닭과 함께 거절합니다.** 스터디가 저마다 뺀 바디에 붙은 두 접촉 바디를 지정하면 그 메시가 그 바디와 만나는 곳에서 이어진 채로 남아 풀이가 "self contact"로 실패했는데, 이제 짝, 그 바디, 넣어야 할 뺀 바디를 담아 `CAD_STRUCTURE` `contact_shared_edge`로 거절합니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
