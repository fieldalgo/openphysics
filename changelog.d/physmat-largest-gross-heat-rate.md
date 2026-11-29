# Added

## English

- `physmat`: **the output quantity `largest_gross_heat_rate` (W).** It is the run-level denominator of `thermal.transient3d`'s `relative_conservation_residual`: per interval, the sum over nodes of the magnitudes of the storage, source, reaction and boundary heat rates, maximised over the intervals. It is output only (places `result`), with domain min 0. It is a base name of its own, not the statistic word `maximum_` applied to another quantity. It replaces the unreleased `conservation_scale` (J). [Units](docs/packages/physmat/units.md).

## 한국어

- `physmat`: **출력 물리량 `largest_gross_heat_rate`(W).** `thermal.transient3d`의 `relative_conservation_residual`이 쓰는 실행 단위의 분모입니다. 구간마다 저장, 열원, 반력, 경계 열률의 크기를 절점마다 더한 합을 구하고, 그 최댓값을 구간들에서 취합니다. 출력 전용(쓰이는 곳 `result`)이고 정의역 하한은 0입니다. 다른 물리량에 통계 낱말 `maximum_`을 붙인 것이 아니라 그 자체로 기반 이름입니다. 공개되지 않은 `conservation_scale`(J)을 대신합니다. [단위](packages/physmat/units.md).
