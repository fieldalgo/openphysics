# Fixed

## English

- `simcase`: **Studio's estimate before CAD meshing no longer takes gigabytes of memory.** To find thin walls it compared samples of the surface, and kept every pair within reach at once; with many small triangles the pairs grow with the square of their number. A quarter package with 64 round bumps of 16 pieces each took 7.7 GB in the Studio server before the mesher started. The pairs are now compared in blocks, and samples on one face or on faces at right angles are left out of the search. The same model takes 278 MB, and the estimate is the same to the last bit.

## 한국어

- `simcase`: **Studio가 CAD 메시 전에 하는 어림 계산이 더는 메모리를 수 GB씩 쓰지 않습니다.** 얇은 벽을 찾으려고 표면의 표본을 서로 견주면서, 닿는 거리 안의 쌍을 모두 한꺼번에 담아 두었습니다. 작은 삼각형이 많으면 쌍의 수가 삼각형 수의 제곱으로 늘어납니다. 16조각짜리 둥근 범프 64개가 있는 1/4 패키지는 메셔가 시작하기도 전에 Studio 서버에서 7.7 GB를 썼습니다. 이제 쌍을 묶음으로 나눠 견주고, 한 면 위나 직각인 면 사이의 표본은 찾지 않습니다. 같은 모델이 278 MB를 쓰며, 어림 값은 마지막 비트까지 같습니다.
