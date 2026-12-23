# Changed

## English

- `galerkin`: **buckling of fine shell meshes is about ten times faster and takes half the memory.** One mode of a long cylinder with 20,864 triangles takes 2 min 41 s on one thread instead of about 29 minutes, and 4.3 GB instead of 9.2. The solver works beside the lowest load factor, and counts the factors from the pivots so that none is missed. Frequencies of plates and shells gain from the same order of factorization. Answers change in the last digits, by at most 1e-9, and a mode's sign may flip where its largest value occurs with both signs. [Speed](docs/packages/galerkin/plate_shell_buckling.md#speed).

## 한국어

- `galerkin`: **고운 메시의 쉘 좌굴이 열 배쯤 빨라지고 메모리는 절반만 씁니다.** 삼각형 20,864개인 긴 원통의 모드 하나가 스레드 하나에서 약 29분이 아니라 2분 41초, 9.2 GB가 아니라 4.3 GB로 끝납니다. 가장 낮은 하중 계수 옆에서 풀고, 빠진 것이 없도록 피벗으로 계수의 수를 셉니다. 판과 쉘의 고유진동수도 같은 분해 순서로 빨라집니다. 답은 마지막 자리만 바뀌며 1e-9를 넘지 않습니다. 가장 큰 값이 양쪽 부호로 나오는 모드는 부호가 뒤집힐 수 있습니다. [속도](packages/galerkin/plate_shell_buckling.md#속도).
