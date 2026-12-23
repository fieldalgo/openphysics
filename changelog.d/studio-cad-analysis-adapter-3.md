# Added

## English

- Studio: **structural records with a surface split per body are read and saved.** A record whose surface gives each body its own vertex and stress at a bonded contact carries `analysis_adapter` 3; Studio's reader takes it (with at least two bodies and its maps), keeps it through Save and Open, and still refuses any other adapter. A record without its maps is written as 2.

## 한국어

- Studio: **표면을 바디마다 나눈 구조 기록을 읽고 저장합니다.** 접합된 접촉에서 표면이 바디마다 제 정점과 응력을 주는 기록은 `analysis_adapter` 3이며, Studio 판독기는 이를 받고(바디 둘 이상, 지도 있음) 저장과 열기에서 지키며, 다른 어댑터는 여전히 거부합니다. 지도를 뺀 기록은 2로 씁니다.
