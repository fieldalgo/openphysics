# Added

## English

- `simcase`: **a CAD structural record says when a body's largest stress sits in a near-flat element.** One almost flat tetrahedron could set the listed largest von Mises stress: on a public test part 23.7 MPa, where the sound elements reach 3.0 MPa. The record now has the optional key `flat_maxima`: the body, the element's shape, the number of near-flat elements and the largest stress without them. The listed value does not change, and the other one is not a corrected value: solve with a smaller mesh size to check. The summary, its CSV and a sweep's table gain the value at the end. A record without the key, and its CSV, stay as they were to the byte. Principal stresses, the nodal stress of curved elements and the VTU export are not covered. Studio reads the key and does not show it yet. [CAD document version 16, section 22](docs/packages/simcase/cad_document_v16.md#22-a-largest-stress-in-a-near-flat-element).

## 한국어

- `simcase`: **CAD 구조 기록이 바디의 최대 응력이 거의 납작한 요소에 있을 때 이를 말합니다.** 거의 납작한 사면체 하나가 표의 최대 폰 미제스 응력을 정할 수 있었습니다. 공개 시험 부품 하나에서 멀쩡한 요소의 최댓값은 3.0 MPa인데 23.7 MPa가 나왔습니다. 이제 기록에 선택 키 `flat_maxima`가 있고, 바디, 그 요소의 모양 값, 거의 납작한 요소 수, 그것들을 뺀 최대 응력을 담습니다. 원래 값은 바뀌지 않으며, 뺀 값은 바로잡은 값이 아닙니다. 확인하려면 메시 크기를 줄여 푸세요. 요약과 그 CSV, 스윕의 표에는 이 값이 끝에 붙습니다. 키가 없는 기록과 그 CSV는 바이트까지 전과 같습니다. 주응력, 휜 요소의 절점 응력, VTU 내보내기는 다루지 않습니다. Studio는 이 키를 읽지만 아직 보여 주지 않습니다. [CAD 문서 버전 16의 22절](packages/simcase/cad_document_v16.md#22-거의-납작한-요소에-있는-최대-응력).
