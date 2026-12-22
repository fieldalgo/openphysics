# Changed

## English

- `galerkin` tests: **two repeated `n = 16` solves of the 3D Stokes tests are gone.** `test_size_and_memory_reported` and the `mu = 1` case of `test_d2_manufactured_converges_to_n16` now read one solve, run alone in a child process, so the reported peak memory no longer includes the tests before it. `test_iterations_against_h` takes the `n = 16` count from the solve of `test_large_agreement` when that has run, and solves it itself otherwise. Test names, cases and thresholds are unchanged. [3D Stokes flow](docs/packages/galerkin/stokes3d.md).

## 한국어

- `galerkin` 시험: **3D 스토크스 시험에서 되풀이하던 `n = 16` 풀이 둘을 없앴습니다.** `test_size_and_memory_reported`와 `test_d2_manufactured_converges_to_n16`의 `mu = 1` 사례가 자식 프로세스에서 따로 돌린 풀이 하나를 함께 읽습니다. 그래서 기록하는 최대 메모리에 앞선 시험의 메모리가 들어가지 않습니다. `test_iterations_against_h`는 `test_large_agreement`가 먼저 돌았으면 그 풀이의 `n = 16` 반복 횟수를 쓰고, 아니면 직접 풉니다. 시험 이름, 사례, 임계값은 그대로입니다. [3D 스토크스 유동](packages/galerkin/stokes3d.md).
