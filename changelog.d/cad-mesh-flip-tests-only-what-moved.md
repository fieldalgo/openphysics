# Changed

## English

- CAD meshing: **the sampler's flips test again only the triangles a flip has reached.** Each round of flips tested every triangle, though after the first round only those around the flips of the round before could give another answer. A triangle tested already is now passed over while no flip has touched its points or the points across its sides; the flips made, and their order, are those of before, so every boundary is byte for byte the same. A sampling of the public NIST CTC-05 rd takes 1.16 s instead of 1.32 at h 7 and 3.42 s instead of 3.86 at h 2.5.

## 한국어

- CAD 메시: **표본기의 뒤집기는 뒤집기가 닿은 삼각형만 다시 시험합니다.** 뒤집기의 각 회차가 모든 삼각형을 시험했지만, 첫 회차 뒤에는 그 전 회차의 뒤집기 둘레만 다른 답을 낼 수 있었습니다. 이제 이미 시험한 삼각형은 어떤 뒤집기도 그 점들과 변 건너편 점들에 닿지 않은 동안 건너뜁니다; 하는 뒤집기와 그 순서는 전과 같아 모든 경계가 바이트까지 같습니다. 공개 NIST CTC-05 rd의 표본 하나가 h 7에서 1.32 s 대신 1.16 s, h 2.5에서 3.86 s 대신 3.42 s 걸립니다.
