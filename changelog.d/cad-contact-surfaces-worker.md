# Added

## English

- The CAD worker gives the exact surfaces of the faces of a pair in contact
  (reply protocol 12): for each pair of faces of such a contact, each face's
  cylinder, cone, sphere or torus with its values as the kernel holds them, in
  the bodies' place (an assembly's instance turned and moved), and whether the
  body lies outside or inside it; a plane or a free-form face gives its kind.
  The contact's points lie on these surfaces within 1e-14 mm, so Studio can
  take the surface instead of fitting one to the points. Every other reply is
  the same to the byte but for the protocol number, and a server and a worker
  of different protocols refuse each other.
- The tests that read the worker's reply expect protocol 12.
- A document with pairs in contact keeps its meshing reply in the worker's cache
  again, under a key that adds those pairs, and takes it back to the byte; a
  document that differs only in a pair's state uses its own entry, and every
  other document's key is the same.

## 한국어

- CAD 작업기가 접촉 상태인 짝의 면이 놓인 정확한 곡면을 줍니다(응답 규약 12).
  그런 접촉의 면 짝마다 각 면의 원통, 원뿔, 구, 토러스를 커널이 가진 값 그대로,
  바디가 놓인 자리에서(조립품 인스턴스는 돌리고 옮긴 뒤) 주며, 바디가 곡면의
  바깥에 있는지 안에 있는지도 적습니다. 평면과 자유 곡면은 종류만 줍니다. 접촉의
  점은 이 곡면에서 1e-14 mm 안에 있으므로 Studio는 점에 곡면을 맞추는 대신 이 곡면을
  쓸 수 있습니다. 다른 응답은 규약 번호 말고는 바이트까지 같고, 규약이 다른 서버와
  작업기는 서로 거부합니다.
- 작업기의 응답을 읽는 시험은 규약 12를 기대합니다.
- 접촉 짝이 있는 문서도 다시 메시 입력 응답을 작업기의 저장에 두고, 그 짝들을 더한
  열쇠로 바이트까지 같게 다시 씁니다. 짝의 상태만 다른 문서는 제 저장을 쓰고, 다른
  문서의 열쇠는 그대로입니다.
