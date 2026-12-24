# Fixed

## English

- CAD meshing: **points crowded at one spot no longer make needles.** Two ways the sampler could gather points within a micrometre of one another are closed. The kernel's triangles of a face could hold dozens of points at one spot; the edges of a face's triangles no longer than a thousandth of the size, between points inside the face (on no edge), are now folded one at a time, shortest first: one end goes onto the other, and a triangle two of whose points so become one is left out. A fold that would leave the face's triangles less closed or turn one of them is not made, and the other edges are still folded. And a flat quad was split about its centre again and again, each time at a quarter of the size, converging on one spot; a quad smaller than a thousandth of the size is now left as it is. Both happened on the public NIST FTC-07 rd at curve tolerances of 0.2 and 0.15 mm, where the mesh's flat tetrahedra all lay at three such spots. Both limits were set before they were measured.

## 한국어

- CAD 메시: **한 자리에 몰린 점이 더는 바늘을 만들지 않습니다.** 표본기가 점들을 1 µm 안에 모을 수 있던 두 길을 막았습니다. 면의 커널 삼각형은 한 자리에 점 수십 개를 둘 수 있었습니다; 이제 면 안(어느 모서리에도 없는) 점 사이의 삼각형 변 가운데 크기의 1000분의 1보다 짧은 것을 짧은 것부터 하나씩 접습니다. 한 끝을 다른 끝에 옮기고, 그로써 두 점이 하나가 되는 삼각형은 뺍니다. 면의 삼각형을 덜 닫히게 하거나 하나라도 뒤집는 접기는 하지 않고, 나머지 변은 그대로 접습니다. 또 평평한 사각형이 크기의 4분의 1씩 줄며 한 자리로 수렴하도록 그 가운데에서 되풀이해 나뉘었습니다; 이제 크기의 1000분의 1보다 작은 사각형은 그대로 둡니다. 두 경우 모두 곡선 허용 오차 0.2와 0.15 mm의 공개 NIST FTC-07 rd에서 일어났고, 메시의 납작한 사면체가 모두 그런 세 자리에 있었습니다. 두 한계는 재기 전에 정했습니다.
