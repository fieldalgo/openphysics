# Changed

## English

- `galerkin`: **a 0 Hz eddy-current solve factors its magnetostatic block once instead of three times.** `solve_eddy_current` at 0 Hz solved the same block for the impedance and for the real and imaginary parts of the field, factoring it each time. The factor is now kept for the call (core `KeptFactor`), reused only for the bitwise-identical block, and released before any frequency above 0 Hz is factored. Every returned array is bit for bit the same: a coaxial line with 167,937 nodes gives equal sha256 for all results, 3 → 1 factorizations and 61.1 → 48.3 s (medians of three), at the same peak memory. A new test compares a solve with the kept factor against one that never keeps it. [Eddy currents](docs/packages/galerkin/eddy_current.md#formulation).

## 한국어

- `galerkin`: **0 Hz 와전류 풀이가 정자기 블록을 세 번이 아니라 한 번 분해합니다.** 0 Hz의 `solve_eddy_current`는 임피던스와 장의 실수부·허수부를 위해 같은 블록을 풀면서 매번 분해했습니다. 이제 그 분해를 호출 동안 남겨 두고(core `KeptFactor`), 비트까지 같은 블록에만 다시 쓰며, 0 Hz보다 높은 주파수를 분해하기 전에 놓습니다. 돌려주는 배열이 모두 비트까지 같습니다. 절점 167,937개의 동축 선로에서 모든 결과의 sha256이 같고, 분해 3 → 1회, 61.1 → 48.3 s(세 번의 중앙값), 최대 메모리는 같습니다. 남겨 둔 분해로 푼 결과를 남기지 않는 풀이와 비교하는 시험을 더했습니다. [와전류](packages/galerkin/eddy_current.md#정식화).
