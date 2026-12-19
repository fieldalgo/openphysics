# Fixed

## English

- `galerkin`: **the symmetric-mode factor of 3D Maxwell and radiation falls back to partial pivoting.** The second-order system of `solve_time_harmonic_electric_field_3d` and the systems with a perfectly matched layer (`maxwell3d`, `radiation3d`) are factored in SuperLU's symmetric mode, which prefers diagonal pivots. A matrix can then meet an exact zero pivot under one platform's floating-point order and not another's, and the system would then be refused as a resonance. Now, when that factor meets a zero pivot, has a pivot at rounding level of the largest, or a check solve has a backward error above 1e-10 (measured 8e-16 to 6e-15), the matrix is factored again with partial pivoting; a true resonance is still refused. Without such a failure the results are unchanged bit for bit. The fallback is tested by injection; it has not been observed on Linux. [Driven 3D time-harmonic electric field](docs/packages/galerkin/maxwell3d.md).

## 한국어

- `galerkin`: **3D 맥스웰과 복사의 대칭 모드 분해가 부분 피벗으로 물러납니다.** `solve_time_harmonic_electric_field_3d`의 2차 시스템과 완전 정합층이 있는 시스템(`maxwell3d`, `radiation3d`)은 대각 피벗을 우선하는 SuperLU 대칭 모드로 분해합니다. 그러면 한 플랫폼의 부동소수점 순서에서만 정확한 0 피벗을 만날 수 있고, 그러면 시스템이 공진으로 거부됩니다. 이제 그 분해가 0 피벗을 만나거나, 가장 큰 피벗의 반올림 수준인 피벗이 있거나, 확인 풀이의 후방 오차가 1e-10을 넘으면(측정 8e-16–6e-15) 부분 피벗으로 다시 분해합니다. 실제 공진은 여전히 거부합니다. 그런 실패가 없으면 결과는 비트 단위로 같습니다. 대체 경로는 주입으로 시험하며 Linux에서는 관찰되지 않았습니다. [구동 3D 시간 조화 전기장](packages/galerkin/maxwell3d.md).
