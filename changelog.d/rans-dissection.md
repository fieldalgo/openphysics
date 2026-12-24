# Changed

## English

- `galerkin`: **The RANS flow solver factors its Newton systems almost four times faster on larger meshes.** `solve_rans_spalart_allmaras_2d` eliminates the unknowns of systems of at least 12,000 unknowns (7,000 after the first step) by nested dissection with diagonal pivots and refines the step once. In the compared cases the number of steps stayed the same, and the velocity and the working variable changed by at most 3e-13, the pressure by 4e-11 of the largest value, about as much as they already differed between processors. Smaller systems keep the previous factor and the same bits. [RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **RANS 유동 풀이가 큰 메시에서 Newton 계를 거의 네 배 빨리 분해합니다.** `solve_rans_spalart_allmaras_2d`는 이제 미지수가 12,000개 이상인 계(첫 단계 뒤에는 7,000개)를 중첩 분할 순서와 대각 피벗으로 소거하고 한 번 정제합니다. 견준 경우에서 단계 수는 같고, 속도와 작업 변수는 최댓값의 3e-13 이하, 압력은 4e-11 이하로 바뀌었습니다. 이전에도 프로세서에 따라 다르던 만큼입니다. 더 작은 계는 이전 분해와 비트를 그대로 둡니다. [RANS](packages/galerkin/rans.md).
