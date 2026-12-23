# Changed

## English

- Tests: **about 50 test files no longer solve the same problem once per test.** Tests of one file that ran the same document, mesh or reference solution now share it, the exact geometry oracles are vectorized, and on Linux the example smoke test forks each example from one interpreter that has already imported NumPy, SciPy and Matplotlib. No criterion, threshold or case changes, and no product code changes.

## 한국어

- 시험: **시험 파일 약 50개가 같은 문제를 시험마다 다시 풀지 않습니다.** 한 파일의 시험들이 되풀이하던 같은 문서·격자·기준 해를 함께 쓰고, 정확한 형상 기준 계산을 벡터화했으며, Linux에서는 예제 시험이 NumPy·SciPy·Matplotlib을 미리 불러온 해석기 하나에서 예제마다 프로세스를 갈라 실행합니다. 기준·문턱·사례와 제품 코드는 바뀌지 않습니다.
