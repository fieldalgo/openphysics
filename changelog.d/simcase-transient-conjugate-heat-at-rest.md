# Fixed

## English

- `simcase`: **a transient conjugate heat run at rest at its inlet's temperature no longer warns of the inlet.** A run without a source that relaxes to its inlet's temperature ends where every heat rate is round-off, and its last step's scale was round-off too: the inlet's round-off share of it gave `W-INLET-CONDUCTION` in 5 of 15 such runs. A step whose scale is at most 1e-6 of the run's is no longer judged against it. Such a run is not told `I-INLET-UNSETTLED` either. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **입구 온도로 쉬는 과도 공액 열전달 실행이 더 이상 입구를 경고하지 않습니다.** 열원 없이 입구 온도로 가라앉는 실행은 모든 열 율이 반올림인 곳에서 끝나고, 마지막 단계의 척도도 반올림이어서, 그에 대한 입구의 반올림 몫이 그런 실행 15개 중 5개에서 `W-INLET-CONDUCTION`을 냈습니다. 척도가 실행 척도의 1e-6 이하인 단계는 이제 그것에 대어 판정하지 않습니다. 그런 실행에는 `I-INLET-UNSETTLED`도 붙이지 않습니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
