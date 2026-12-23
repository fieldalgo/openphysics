# Changed

## English

- `galerkin`: **the static solve of large shells is about nine times faster and takes half the memory.** A roof with 20,808 triangles takes 20 s on one thread instead of 177 s, and 3.0 GB instead of 7.2. Laminated shells and the prestress of a shell buckling solve gain too. The equations and their refinement are unchanged, and the answers agree to the last digits of double precision. [Speed](docs/packages/galerkin/shell.md#speed).

## 한국어

- `galerkin`: **큰 쉘의 정적 풀이가 아홉 배쯤 빨라지고 메모리는 절반만 씁니다.** 삼각형 20,808개인 지붕이 스레드 하나에서 177초가 아니라 20초, 7.2 GB가 아니라 3.0 GB로 끝납니다. 적층 쉘과 쉘 좌굴의 초기 응력 풀이도 함께 빨라집니다. 푸는 식과 반복 개선은 그대로이고, 답은 배정밀도의 마지막 자리까지 같습니다. [속도](packages/galerkin/shell.md#속도).
