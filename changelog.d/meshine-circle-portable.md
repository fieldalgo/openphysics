# Fixed

## English

- `meshine`: **a `Circle` gives the same vertices and projections on every platform.** Its sines, cosines and the distance of a projection came from libm's `sin`, `cos` and `hypot`, which differ in the last bit between C libraries. On Windows, `sin` of the vertex angle nearest pi/4 was one ulp above Linux's (`0x1.6a09e667f3bcdp-1` against `…bccp-1`). For a plane with a 32-gon hole, the native mesh differed from Linux's and the WebAssembly one from the twenty-first node on, with the same node and triangle counts. Circle now computes them with integer arithmetic and rounds once, correctly, to binary64; the vertices stay at the angles of `np.linspace`. On Linux x86-64 (glibc) the vertices are unchanged for every n up to 38 and for 64 and 128. For other n where glibc was not correctly rounded, and for about 0.6 % of projections, a value moves by one ulp. The public API is unchanged.

## 한국어

- `meshine`: **`Circle`이 모든 플랫폼에서 같은 꼭짓점과 투영을 줍니다.** 사인, 코사인과 투영 거리를 libm의 `sin`, `cos`, `hypot`에서 가져왔는데, 이 함수들은 C 라이브러리마다 마지막 비트가 다릅니다. Windows에서는 pi/4에 가장 가까운 꼭짓점 각의 `sin`이 Linux보다 1 ulp 컸습니다(`0x1.6a09e667f3bcdp-1` 대 `…bccp-1`). 32각형 구멍이 있는 평면에서 네이티브 메시는 절점·삼각형 수는 같지만 스물한 번째 절점부터 Linux와 WebAssembly 메시와 달랐습니다. 이제 `Circle`은 정수 연산으로 구한 뒤 binary64로 한 번, 정확하게 반올림하며, 꼭짓점은 여전히 `np.linspace`의 각에 놓입니다. Linux x86-64(glibc)에서는 n이 38 이하일 때와 64, 128일 때 꼭짓점이 바뀌지 않습니다. glibc가 정확히 반올림하지 않던 다른 n과 투영의 약 0.6 %에서는 값이 1 ulp 움직입니다. 공개 API는 바뀌지 않습니다.
