# Changed

## English

- meshloom: **segment recovery finds a piece's split candidates among the points near its diametral ball when the ends' stars are big**, from a grid of all points, instead of walking those stars to the end. The star walk stops after 512 vertices; only then are the candidates taken from the grid, and only the neighbours of the walked ends that lie in the open ball count, so the candidates and the output are unchanged. At a fan's rim vertex the star has thousands of vertices of which two or three lie in the ball. On the readiness inputs (one thread, three alternating runs each) fan 300k went from 74.2 to 66.3 s and mixed 300k from 77.6 to 70.7 s; no input became slower than 1.05 times before.

## 한국어

- meshloom: **조각 끝점들의 star가 크면 선분 복원이 조각을 나눌 후보를 조각의 지름 구 근처 점들에서 찾습니다.** 모든 점의 격자를 쓰며, 그동안은 그 star를 끝까지 걸었습니다. star는 꼭짓점 512개까지 걷고, 넘을 때만 격자에서 후보를 찾습니다. 걷는 끝점의 이웃 가운데 열린 구 안에 있는 점만 후보가 되므로 후보와 출력은 그대로입니다. fan의 테두리 꼭짓점은 star에 꼭짓점이 수천 개이지만 구 안에 드는 것은 두세 개입니다. 사전 점검 입력(스레드 하나, 번갈아 3회씩)에서 fan 300k는 74.2초에서 66.3초로, mixed 300k는 77.6초에서 70.7초로 줄었고, 이전보다 1.05배 넘게 느려진 입력은 없습니다.
