# Changed

## English

- `simcase`: **A structural record's surface gives each body its own stress at a bonded contact.** Where several bodies' exposed faces share a node, the surface has one vertex per body there, each with its own body's stress, so the colours no longer mix two materials. Only records whose surface does split a node carry `analysis_adapter` 3; every other record keeps 2, and readers accept both. The version 16 contract names this as the one exception to its promise that runs using no new feature give version 15's records bit for bit.

## 한국어

- `simcase`: **구조 기록의 표면은 접합된 접촉에서 바디마다 제 응력을 줍니다.** 여러 바디의 드러난 면이 절점을 함께 쓰는 곳에서 표면은 바디마다 정점 하나를 가지며, 각각 제 바디의 응력을 가지므로 색이 두 재료를 섞지 않습니다. 표면이 실제로 절점을 나눈 기록만 `analysis_adapter` 3을 가지고, 다른 기록은 2를 지키며, 읽는 쪽은 둘 다 받습니다. 버전 16 계약은 이것을, 새 형상을 쓰지 않는 실행이 버전 15의 기록을 비트까지 같게 준다는 약속의 유일한 예외로 적습니다.
