# Fixed

## English

- galerkin: **a short output interval in a long transient species run is no longer skipped.** `solve_species_transport` ended an output interval when what was left fell below 1e-14 of the run's span, so with `time = [0, 1e-3, 1, 1e12]` the first interval was never stepped and the solve stopped with an `UnboundLocalError` (a later short interval would have repeated the previous output). An interval now ends within 4 units in the last place of its output time, the step-size floor is the same, and a step that reaches an output time lands on it exactly. Runs whose intervals were all stepped before give bitwise the same results. The 3D engine shares the loop. [Page](docs/packages/galerkin/species_transport.md).

## 한국어

- galerkin: **긴 과도 화학종 계산의 짧은 출력 구간을 더 이상 건너뛰지 않습니다.** `solve_species_transport`는 남은 시간이 계산 전체 길이의 1e-14보다 작으면 출력 구간을 끝냈으므로, `time = [0, 1e-3, 1, 1e12]`에서는 첫 구간을 한 번도 진행하지 않고 `UnboundLocalError`로 멈췄습니다(뒤쪽의 짧은 구간이었다면 앞 출력을 되풀이했을 것입니다). 이제 구간은 출력 시각의 마지막 자리 4단위 안에서 끝나고, 스텝 크기 하한도 같으며, 출력 시각에 닿는 스텝은 그 시각에 정확히 놓입니다. 전에 모든 구간을 진행하던 계산은 비트 단위로 같은 결과를 냅니다. 3D 엔진도 같은 반복을 씁니다. [문서](packages/galerkin/species_transport.md).
