# Fixed

## English

- `galerkin`: **`solve_acoustic_modes_3d` gives the same bits for the same input.** Its ARPACK search took its start vector from operating-system entropy, so repeated runs differed in the last bits: on a rigid 1 × 0.3 × 0.2 box (6 × 2 × 2) and an 8 × 3 × 2 one, 10 of 10 processes gave different frequency and shape hashes (nonzero modes within 1.9e-15 relative, shapes within 1.2e-9 of a 4e3 peak). It now starts from a fixed seeded vector with a seeded restart generator, as the cavity solver does; the same 10 processes give one hash each. Results stay within round-off of the earlier ones.

## 한국어

- `galerkin`: **`solve_acoustic_modes_3d`가 같은 입력에 같은 비트를 줍니다.** ARPACK 탐색이 시작 벡터를 운영체제 엔트로피에서 가져와, 반복 실행마다 마지막 비트가 달랐습니다. 강체 1 × 0.3 × 0.2 상자(6 × 2 × 2)와 8 × 3 × 2 상자에서 10개 프로세스 모두 주파수와 모드 형상 해시가 달랐습니다(0이 아닌 모드는 상대 1.9e-15 안, 형상은 최댓값 4e3에 대해 1.2e-9 안). 이제 공진기 풀이처럼 고정된 시드 벡터에서 시작하고 재시작 생성기도 시드를 고정합니다. 같은 10개 프로세스가 각각 해시 하나를 줍니다. 결과는 이전 값과 반올림 오차 안에서 같습니다.
