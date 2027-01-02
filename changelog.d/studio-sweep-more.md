# Added

## English

- `simcase` Studio: **the sweep page draws the distributions of each point, goes on with a sweep that was ended, and solves several points at once.** Temperature, stress and other quantities are drawn for every solved point with the same colors at all of them; a sweep that was stopped, or whose Studio was closed, goes on with its other points, and its files are those of a sweep in one go; the page starts as many points at once as you choose and the memory holds. Whether the distributions stay on the disk can be chosen. The workspace's tools have a link to the parameter fit. [Solve at several values in Studio](docs/packages/simcase/studio_sweep.md).
- `simcase`: `multiphysics.run(doc, outdir=..., resume=True)` solves the points that a multiphysics sweep which was ended left in its folder ([Python](docs/packages/simcase/multiphysics_document.md#python)); `simcase.available_bytes()` is the memory that this process can still take, or None where it cannot be read.

## 한국어

- `simcase` Studio: **sweep 페이지가 점마다 분포를 그리고, 중간에 끝난 것을 이어서 풀고, 여러 점을 동시에 풉니다.** 온도와 응력 같은 양을 푼 점마다 모두 같은 색 눈금으로 그립니다. 멈췄거나 Studio가 꺼져 끊긴 것은 남은 점만 이어서 풀며, 파일은 한 번에 푼 것과 같습니다. 고른 수만큼, 메모리에 들어가는 대로 여러 점을 함께 풉니다. 분포를 디스크에 남길지 고를 수 있습니다. 작업 화면의 도구 목록에 매개변수 맞춤으로 가는 링크가 생겼습니다. [Studio에서 값을 바꿔 여러 번 풀기](packages/simcase/studio_sweep.md).
- `simcase`: `multiphysics.run(doc, outdir=..., resume=True)`는 중간에 끝난 다중물리 sweep이 폴더에 남긴 점들을 풉니다([Python](packages/simcase/multiphysics_document.md#python)). `simcase.available_bytes()`는 이 프로세스가 더 쓸 수 있는 메모리이고, 읽을 수 없는 곳에서는 None입니다.
