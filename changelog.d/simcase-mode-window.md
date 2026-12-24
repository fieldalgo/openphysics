# Added

## English

- `simcase`: **`em.modes2d` says when its box is small, when its mesh is coarse and when it may have lost a mode.** Nothing said any of it: of 385 random fibres and slabs 24 had a normalized index off by more than 0.05, up to 0.16, and 10 returned fewer guided modes than there are, mostly because the walls pressed on the mode. A run now estimates both errors from the field and reports `W-MODE-WINDOW` with the distance to move each wall, or `W-WAVELENGTH-MESH` with an element size; when it finds fewer modes than asked, or none, it says whether the walls may be the cause. The side walls of a rib count although its slab goes through them, and a scalar mode pressed below its substrate is told. No index changes. [The window and the mesh](docs/packages/simcase/waveguide_tutorial.md#what-the-run-estimates).

## 한국어

- `simcase`: **`em.modes2d`가 상자가 작을 때, 메시가 거칠 때, 모드를 잃었을 수 있을 때 말합니다.** 지금까지는 아무 말이 없었습니다. 난수 섬유와 판 385개 중 24개는 정규화 지수가 0.05 넘게, 많게는 0.16까지 틀렸고 10개는 실제보다 적은 모드를 돌려주었습니다. 대부분 벽이 모드를 눌러서입니다. 이제 실행이 장에서 두 오차를 셈해, 벽마다 옮길 거리와 함께 `W-MODE-WINDOW`를, 또는 요소의 크기와 함께 `W-WAVELENGTH-MESH`를 알립니다. 모드를 요청보다 적게 찾거나 하나도 찾지 못하면 벽 탓일 수 있는지 말합니다. rib의 옆벽은 slab이 닿아 있어도 세고, 기판 아래로 눌린 스칼라 모드도 알립니다. 굴절률은 바뀌지 않습니다. [창과 메시](packages/simcase/waveguide_tutorial.md#실행이-셈하는-것).
