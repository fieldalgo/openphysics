# Added

## English

- simcase: **A structural record of a pair in contact draws the contact faces and warns as the contact rules say.** The record's surface gains `contact_faces`: per pair, the slave's contact face as triangles with each vertex's contact pressure and displacement, for a pressure map of faces that lie between two bodies and so are not on the surface. The solve takes the true normal of a cylinder, cone, sphere or torus contact face, fitted to the face (through the new `simcase.contact_surface_normals`); a pressing patch too coarse for its force or its largest pressure gives `W-CONTACT-COARSE` or `W-CONTACT-PRESSURE`, and a free-form face solved at order 1 gives `W-CONTACT-P1-CURVED`. The checks before the record is written are judged against the stiffness's own size too, so bodies pulled apart by a displacement with no load are no longer refused with `contact`, while forces out of balance still are; a `thermo_structural` study that leaves out a body of a pair passes heat through the pair as bonded. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **접촉 짝이 있는 구조 기록이 접촉면을 그리고 접촉 규칙대로 경고합니다.** 기록의 표면에 `contact_faces`가 더해집니다: 짝마다 슬레이브의 접촉면을 삼각형으로, 꼭짓점마다 접촉 압력과 변위와 함께 담아, 두 바디 사이에 있어 표면에 없는 면의 압력 지도를 그리게 합니다. 풀이는 원기둥, 원뿔, 구, 원환 접촉면의 참 법선을 면에 맞추어 씁니다(새 `simcase.contact_surface_normals`로). 힘이나 가장 큰 압력에 비해 거친 누르는 조각은 `W-CONTACT-COARSE`나 `W-CONTACT-PRESSURE`를, 1차로 푼 자유 곡면은 `W-CONTACT-P1-CURVED`를 줍니다. 기록을 쓰기 전의 검사는 강성 자체의 크기에 대해서도 판단하므로, 하중 없이 변위로 떼어 놓은 바디가 더는 `contact`로 거절되지 않고, 어긋난 힘은 여전히 거절됩니다. 짝의 한 바디를 뺀 `thermo_structural` 스터디는 그 짝으로 접합된 것처럼 열을 지나게 합니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
