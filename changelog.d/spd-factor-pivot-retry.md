# Fixed

## English

- `galerkin`: **a symmetric positive definite factor that SuperLU reports exactly singular without pivoting is made again with SciPy's default ordering and partial pivoting.** The supported elastic free block, the steady 3D heat direct solves and the transient 3D heat step matrix without thermal contact, factored with a symmetric ordering and no pivoting since the previous change, met an exactly zero pivot on macOS arm64 for a conductance of 1e300 over 1e-9 s (a matrix singular to working precision), so `simcase` refused at `physics.heat` instead of returning the documented lost rise, or refusing at `study.time` over 0.5 s. Such a factor is now retried with the earlier options (`galerkin.core.solve.spd_factor`); other factors are unchanged. [Factor ordering](docs/packages/galerkin/elasticity3d.md#factor-ordering).

## 한국어

- `galerkin`: **SuperLU가 피벗 없이 정확히 특이하다고 하는 대칭 양의 정부호 분해를 SciPy 기본 순서와 부분 피벗으로 다시 분해합니다.** 앞 변경부터 대칭 순서에 피벗 없이 분해하던 지지된 탄성 자유 블록, 정상 3D 열 직접 풀이, 열접촉 없는 과도 3D 열의 구간 행렬이 macOS arm64에서 1e-9 s 동안의 전도도 1e300(작업 정밀도에서 특이한 행렬)에 대해 정확히 0인 피벗을 만났습니다. 그래서 `simcase`가 문서에 적힌 대로 잃은 상승을 돌려주거나 0.5 s에서 `study.time`으로 거부하는 대신 `physics.heat`로 거부했습니다. 이런 분해는 이제 전 옵션으로 다시 분해합니다(`galerkin.core.solve.spd_factor`). 다른 분해는 그대로입니다. [분해 순서](packages/galerkin/elasticity3d.md#분해-순서).
