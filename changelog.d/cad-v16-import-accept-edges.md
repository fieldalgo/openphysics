# Changed

## English

- `simcase`: **the CAD document version 16 draft of accepting a solid says how its edge cases go.** Section 4.9: a volume difference equal to the bound passes; the area, chord tolerance and volume come from one mesh, a solid of several shells counts all of them with voids negative, and a finer mesh rather than a larger factor is used where the display mesh is too coarse; `accept` on a solid that passes every test changes nothing; the key is decided solid by solid, and `accepted_bodies` is absent when no body was accepted. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16의 솔리드 받아들이기 초안이 경계 경우를 어떻게 다루는지 말합니다.** 4.9절: 부피 차이가 한계와 같으면 통과합니다. 넓이, 현 허용오차, 부피는 메시 하나에서 오고, 셸이 여럿인 솔리드는 빈 곳을 음수로 하여 모두 세며, 표시 메시가 너무 거칠면 배수를 키우지 않고 더 고운 메시를 씁니다. 모든 시험을 통과하는 솔리드의 `accept`는 아무것도 바꾸지 않습니다. 키는 솔리드마다 정해지며, 받아들인 바디가 없으면 `accepted_bodies`도 없습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
