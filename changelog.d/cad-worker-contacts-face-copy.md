# Changed

## English

- CAD worker: **the contact pass asks a body of many faces for each face's normal on that face alone.** A kernel query copies the whole body it asks, so on a body of 400 faces or more (an underfill round hundreds of bumps) the search for each face's interior point asks a one-face copy of the face, as the meshing's sampling already does. On a made-up package of 400 bumps in an underfill with a hole round each, a replay took 18.1 s instead of 22.0 s. Replies are byte for byte the same.

## 한국어

- CAD 작업기: **접촉 찾기가 면이 많은 바디에서 각 면의 법선을 그 면만 따로 물어봅니다.** 커널 질의는 묻는 바디 전체를 복사하므로, 면이 400개 이상인 바디(범프 수백 개를 두른 언더필)에서는 각 면의 안쪽 점을 찾을 때 메시의 표본화가 이미 하듯 그 면 하나만 복사한 바디에 묻습니다. 범프마다 구멍이 난 언더필에 범프 400개가 든 만든 패키지에서 재생이 22.0초 대신 18.1초 걸렸습니다. 응답은 바이트까지 같습니다.
