# Changed

## English

- CAD worker: **the meshing replay takes a whole contact's faces from the contact instead of asking the neighbour.** For a neighbour whose contact is whole, a point lies on the neighbour's boundary exactly where its face is one the contact names, so the neighbour's point classification is skipped. A flip-chip package whose bumps sit whole in an underfill's holes no longer classifies every bump's points against the underfill. Replies are byte for byte the same.

## 한국어

- CAD 작업기: **메시를 위한 재생이 온전한 접촉의 면을 이웃에게 묻지 않고 접촉에서 가져옵니다.** 접촉이 온전한 이웃에서는 점의 면이 접촉이 부르는 면일 때 정확히 이웃의 경계 위에 있으므로, 이웃의 점 분류를 건너뜁니다. 범프가 언더필의 구멍에 온전히 들어앉은 플립칩 패키지는 더 이상 범프마다 점을 언더필에 대고 분류하지 않습니다. 응답은 바이트까지 같습니다.
