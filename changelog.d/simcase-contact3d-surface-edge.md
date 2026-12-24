# Added

## English

- `simcase`: **`mechanics.contact3d` warns when a slave leaves its rigid surface.** After the solve, a slave node outside the footprint of its rigid plane's or sphere cap's facets and on or behind the surface's continuation, at some row, gives `W-CONTACT-SURFACE-EDGE` at its pair, naming the rows and the node counts. With large sliding the force there is missing and the pair's force is not reliable in those rows; with small sliding the result is that of a surface without an edge. Every array of every other document is unchanged. [Contact documents](docs/packages/simcase/mechanics_contact3d.md#a-slave-beside-its-rigid-surface).

## 한국어

- `simcase`: **`mechanics.contact3d`가 종속 면이 강체 면을 벗어나면 경고합니다.** 풀이 뒤 어떤 행에서 종속 절점이 강체 평면이나 구 덮개 조각의 발자국 밖이면서 면이 이어졌다면 그 위나 뒤에 있으면 그 짝에 `W-CONTACT-SURFACE-EDGE`를 내며 행과 절점 수를 밝힙니다. 대미끄러짐이면 그곳의 힘이 빠지고 그 행들에서 짝의 힘을 믿을 수 없으며, 미소 미끄럼이면 결과는 가장자리 없는 면의 것입니다. 다른 문서의 모든 배열은 그대로입니다. [접촉 문서](packages/simcase/mechanics_contact3d.md#강체-면-옆의-종속-면).
