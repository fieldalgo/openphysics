# Changed

## English

- `galerkin`: **the static solve of large laminated plates is about four times faster and takes a third less memory.** A [0/90] plate with 20,808 triangles takes 19 s on one thread instead of 80 s, and 2.3 GB instead of 3.4; a Mindlin plate of the same mesh 10 s instead of 14 s, with 7 % more memory. The equations and their refinement are unchanged, and the answers agree to the last digits of double precision. [Method](docs/packages/galerkin/mindlin_plate.md#method).

## 한국어

- `galerkin`: **큰 적층 판의 정적 풀이가 네 배쯤 빨라지고 메모리는 3분의 1 덜 씁니다.** 삼각형 20,808개인 [0/90] 판이 스레드 하나에서 80초가 아니라 19초, 3.4 GB가 아니라 2.3 GB로 끝납니다. 같은 메시의 Mindlin 판은 14초가 10초로 줄고 메모리는 7 % 더 씁니다. 푸는 식과 반복 개선은 그대로이고, 답은 배정밀도의 마지막 자리까지 같습니다. [방법](packages/galerkin/mindlin_plate.md#방법).
