# Changed

## English

- The CAD worker finds touching bodies about twice as fast on large parts: the overlap check and the two imprints of a pair run at once, each contact piece's faces come from one distance query, and the normal found with a piece's point is not asked for again. The replies are byte for byte those of the previous worker.

## 한국어

- CAD 작업기가 큰 부품에서 맞닿은 바디를 약 두 배 빨리 찾습니다. 한 쌍의 겹침 검사와 두 각인을 동시에 돌리고, 접촉 조각마다의 면을 한 번의 거리 질의로 얻으며, 조각의 점과 함께 찾은 법선을 다시 묻지 않습니다. 응답은 이전 작업기의 것과 바이트까지 같습니다.
