# Added

## English

- The 3D heat mesh check of `thermal.steady3d` compares each region's highest and lowest temperature as well, from the quadratic solve it already makes, against the value's rise (at least 10 % of the span). Where given temperatures fix both ends of the model, the ends are right on any mesh while a region inside can be more than 5 % off; now one W-HEAT-RESOLUTION names such regions, or a warning of the whole model names them after its own end. Judged on 58 documents as a reader might write them: 3 (95 % interval 1.1 to 14.4 %) had such a region with no warning before, and none is missed now; of 30 such regions in documents of the blind spot, 1 is missed. No document within 1 % everywhere is warned. Results are unchanged, bit for bit.

## 한국어

- `thermal.steady3d`의 3D 열 메시 검사는 이미 푸는 이차 풀이로 영역마다 가장 높고 낮은 온도도 그 값의 상승(적어도 폭의 10 %)에 견줍니다. 주어진 온도가 모델의 양 끝을 정하는 곳에서는 양 끝이 어느 메시에서나 맞지만 안쪽 영역은 5 % 넘게 틀릴 수 있습니다. 이제 W-HEAT-RESOLUTION 하나가 그런 영역을 적거나, 모델 전체의 경고가 자기 끝 뒤에 적습니다. 읽는 사람이 쓸 만한 문서 58건에서 3건(95 % 구간 1.1–14.4 %)에 전에는 경고 없는 그런 영역이 있었고 이제 놓치는 것이 없습니다. 사각지대 꼴 문서의 그런 영역 30개 중 1개는 놓칩니다. 어디서나 1 % 안인 문서에는 경고하지 않습니다. 결과는 비트까지 같습니다.
