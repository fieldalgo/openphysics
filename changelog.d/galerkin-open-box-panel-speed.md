# Changed

## English

- `galerkin`: **the open-box panel solve (`solve_open_rectangle`) runs about 1.6–2 times faster, with the same formula and bit-identical results.** The far-pair Gauss product rule of the free-space matrix runs on cache-sized blocks and sums each lower block from the upper block's stored terms in its own node order (target and source points of one panel and node are the same numbers); the near-pair closed forms, which do not depend on the quadrature order, are computed once for the order-6 and order-8 matrices; and the Neumann image sum evaluates each image's exponential and the two cosines once instead of per wall term. Measured on Linux with one thread at 64 panels per edge on seven unbacked and conformal-coated unbacked coplanar inputs: 1.03–2.74 s before, 0.60–1.38 s after; every result array and diagnostic is bit-identical, and new tests pin the blocked matrix and the image sum against the plain loops bit for bit. Not checked: bit identity on macOS or Windows. [Open-box panels](docs/packages/galerkin/open-box.md).

## 한국어

- `galerkin`: **open-box 패널 풀이(`solve_open_rectangle`)가 같은 수식, 비트 동일한 결과로 약 1.6–2배 빨라졌습니다.** 자유 공간 행렬의 원거리 Gauss 곱 규칙을 캐시 크기 블록으로 계산하고, 아래쪽 블록은 위쪽 블록에서 저장한 항을 자기 노드 순서로 더합니다(한 패널·노드의 표적점과 원천점은 같은 수). 구적 차수와 무관한 근거리 닫힌식은 차수 6·8 행렬에 한 번만 계산하고, Neumann 영상 합은 영상마다 지수와 두 코사인을 벽 항마다가 아니라 한 번만 계산합니다. Linux 1스레드, 변당 64패널, unbacked·conformal 코팅 unbacked coplanar 입력 7개에서 1.03–2.74 s가 0.60–1.38 s가 되었고, 모든 결과 배열과 진단값이 비트 동일합니다. 새 시험이 블록 행렬과 영상 합을 단순 루프와 비트 단위로 비교합니다. 미검증: macOS·Windows에서의 비트 동일성. [Open-box 패널](packages/galerkin/open-box.md).
