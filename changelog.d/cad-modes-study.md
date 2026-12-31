# Added

## English

- simcase: **A version 17 CAD document can hold a `modes` study.** It names `count`, a whole number from 1 to 40, and may name `element_order`, `bodies` and `mesh`, in that order after `id`, `name` and `kind`. Studio and the CAD worker refuse a missing, fractional or misplaced `count` with `CAD_SCHEMA`, a count outside 1 to 40 with `CAD_RANGE`, and the kind in a version 16 document. A sweep may name a modes study. The readers only: the solve and its record come later. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **버전 17 CAD 문서는 `modes` 연구를 담을 수 있습니다.** 1부터 40까지의 정수 `count`를 적고, `element_order`, `bodies`, `mesh`를 `id`, `name`, `kind` 뒤에 이 순서로 적을 수 있습니다. Studio와 CAD 작업기는 없거나, 정수가 아니거나, 자리가 틀린 `count`를 `CAD_SCHEMA`로, 1부터 40 밖의 수를 `CAD_RANGE`로, 버전 16 문서의 이 종류를 거절합니다. 훑기는 modes 연구를 가리킬 수 있습니다. 읽기만 들어갑니다. 풀이와 기록은 나중에 옵니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
