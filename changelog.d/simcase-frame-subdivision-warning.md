# Added

## English

- `simcase`: **a frame says when its members have too few parts for the frequencies or load factors asked for.** `mechanics.frame_modes3d` and `mechanics.frame_buckling3d` raise `W-FRAME-SUBDIVISION` when a value falls by more than 2 % on members split in two again, name the modes and give a `subdivision_count` that is enough. Before, a cantilever in 2 parts gave its fourth bending frequency 80 % too high without a word. Results are unchanged; the frame documents take `accept`.

## 한국어

- `simcase`: **부재의 분할이 청한 진동수나 하중 배수에 모자라면 골조가 알립니다.** `mechanics.frame_modes3d`와 `mechanics.frame_buckling3d`는 부재를 둘로 더 나누었을 때 2 % 넘게 낮아지는 값이 있으면 `W-FRAME-SUBDIVISION`을 내고, 어느 모드인지와 충분한 `subdivision_count`를 말합니다. 전에는 두 조각으로 나눈 외팔보의 네 번째 휨 진동수가 말없이 80 % 높았습니다. 결과는 그대로이고, 골조 문서가 `accept`를 받습니다.
