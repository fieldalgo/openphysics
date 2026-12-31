# Added

## English

- `simcase`: **a transient conjugate heat run that ends before it settles says that its inlet was not judged.** Outputs are judged against their own step's scale only where that step has settled; a run whose last step is still more than 5 % storage was judged only against the run's largest rate, which the heating or cooling from the start fills, and an inlet 54 % to 2441 % off at such an end was silent in 17 of 18 runs. The new info `I-INLET-UNSETTLED`, at the inlet's prescribed temperature, gives the time and the storage share and asks for a later end time. The temperatures, the warnings and the summary are unchanged. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **자리 잡기 전에 끝나는 과도 공액 열전달 실행이 입구를 판정하지 않았다고 알립니다.** 출력은 그 단계가 자리 잡은 경우만 자기 단계의 척도에 대어 판정하므로, 마지막 단계가 아직 5 % 넘게 저장인 실행은 처음의 데우기나 식히기가 채우는 실행의 가장 큰 율에만 대어졌고, 그런 끝에서 54~2441 % 틀린 입구가 18개 실행 중 17개에서 조용했습니다. 새 정보 `I-INLET-UNSETTLED`가 입구의 지정 온도에 시각과 저장 몫을 적고 더 늦은 끝 시각을 권합니다. 온도, 경고, 요약은 그대로입니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
