# Added

## English

- `galerkin`, `simcase`: **A steady fluid–structure run tells when its mesh is too coarse.** `W-FSI-SOLID-CELLS` tells of a solid with too few cells: thin, nearly incompressible ones came out up to 18 % too stiff in silence. `W-FSI-FLUID-CELLS` tells of a fluid mesh too coarse for a fast flow, where the drag was up to 36 % off. Both read the jumps of the solution between cells, without another solve, and the results are unchanged. On 200 documents they told of all 4 that were more than 20 % off and of 5 of the 6 above 10 %. Two registered criteria are narrowly not met. [The mesh check](docs/packages/simcase/fsi2d.md#the-mesh-check).

## 한국어

- `galerkin`, `simcase`: **정상 유체–구조 실행이 메시가 너무 거칠면 알립니다.** `W-FSI-SOLID-CELLS`는 칸이 모자란 고체를 알립니다. 얇고 거의 비압축인 고체는 말없이 18 %까지 뻣뻣하게 나왔습니다. `W-FSI-FLUID-CELLS`는 빠른 흐름에 비해 거친 유체 메시를 알립니다. 이때 항력이 36 %까지 틀렸습니다. 둘 다 다시 풀지 않고 해가 칸 사이에서 뛰는 정도를 읽으며, 결과는 바뀌지 않습니다. 문서 200개에서 20 % 넘게 틀린 4개를 모두, 10 % 넘게 틀린 6개 가운데 5개를 알렸습니다. 등록한 기준 둘은 근소하게 미충족입니다. [메시 점검](packages/simcase/fsi2d.md#메시-점검).
