# Changed

## English

- CAD meshing: **the sampler keeps each side's distance from its curve or surface once found.** Each refinement pass asked again how far every side lies from the geometry it samples, changed or not; on the public NIST CTC-05 rd at h 7 that was 457,878 questions in one sampling of 2.4 s, 1.1 s of it. A side keeps its two points and its curve or face until it is split away, so the answer is kept for the sampling and forgotten where points move. Every boundary is byte for byte the one before; a sampling of CTC-05 rd takes 1.3 s instead of 2.1 to 2.9 at h 7, and 3.8 s instead of 5.7 at h 2.5.

## 한국어

- CAD 메시: **표본기가 각 변이 곡선이나 곡면에서 떨어진 거리를 한 번 구하면 지닙니다.** 정련할 때마다 모든 변이 표본하는 형상에서 얼마나 떨어져 있는지를 바뀌었든 아니든 다시 물었습니다; 공개 NIST CTC-05 rd(h 7)에서는 2.4 s 표본 하나에 457,878번, 그중 1.1 s였습니다. 변은 나뉘어 사라질 때까지 두 점과 곡선이나 면이 그대로이므로, 답을 그 표본 동안 지니고 점이 움직이는 곳에서 잊습니다. 모든 경계는 전과 바이트까지 같습니다; CTC-05 rd의 표본 하나가 h 7에서 2.1~2.9 s 대신 1.3 s, h 2.5에서 5.7 s 대신 3.8 s 걸립니다.
