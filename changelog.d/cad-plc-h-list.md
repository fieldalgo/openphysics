# Added

## English

- CAD worker: **`--plc --h-list=<h>,<h>,...` answers several mesh sizes from one replay.** The worker replays the document once and then samples it at each size in turn, writing one reply line per size in the list's order. Each line is byte for byte the reply of `--plc --h-mm=<h>` asked alone with the same other options: a planar boundary, a refusal of that size's sampling, or a refusal before the sampling, which then stands on every size's line. With the import cache, a size whose reply is kept comes from the cache and only the other sizes are sampled. Each size after the first has the time left that it would have had asked alone, so a sampling again that lifts a refusal begins as it would then. The list takes at most 16 positive sizes and takes the place of `--h-mm`; a curve tolerance must be at most every size. On the NIST FTC-11 import, five sizes took 1.1 s in one request against 2.6 s asked one by one.

## 한국어

- CAD 작업기: **`--plc --h-list=<h>,<h>,...`가 한 번의 재생으로 여러 메시 크기에 답합니다.** 작업기는 문서를 한 번 재생한 뒤 크기마다 차례로 표본을 뽑고, 목록 순서대로 크기마다 답 한 줄을 씁니다. 각 줄은 같은 다른 옵션으로 `--plc --h-mm=<h>`를 하나만 물었을 때의 답과 바이트까지 같습니다. 평면 경계이거나, 그 크기의 표본 거부이거나, 표본 전의 거부입니다. 표본 전의 거부는 모든 크기의 줄에 똑같이 섭니다. 가져오기 캐시가 있으면 답이 보관된 크기는 캐시에서 오고, 나머지 크기만 표본을 뽑습니다. 첫 크기 다음의 크기는 저마다 하나만 물었을 때 남았을 시간을 가지므로, 거부를 푸는 재표본도 그때처럼 시작됩니다. 목록은 양수 크기를 16개까지 받고 `--h-mm` 대신 씁니다. 곡선 허용오차는 모든 크기 이하여야 합니다. NIST FTC-11 가져오기에서 다섯 크기가 한 요청으로 1.1초, 하나씩 물으면 2.6초 걸렸습니다.
