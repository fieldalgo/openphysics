# Fixed

## English

- `simcase`: **a start away from the inlet's temperature no longer hides a transient conjugate heat inlet.** The inlet warnings measured an inlet's heat against the run's largest rate, which the first steps' heating or cooling can fill: a liquid-metal inlet 25 % off at the end warned from 310 K and was silent from 311 K up. Each output is now also judged against the scale of the step that ends there where that step has settled (its storage at most 5 % of that scale); `W-INLET-CONDUCTION` and `W-INLET-TEMPERATURE` say which scale their share is of. The temperatures and the summary are unchanged. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **입구 온도와 다른 초기 온도가 더 이상 과도 공액 열전달 입구를 가리지 않습니다.** 입구 경고는 입구의 열을 실행에서 가장 큰 율에 대었는데, 처음 단계들의 데우기나 식히기가 그것을 채울 수 있어서, 끝에서 25 % 틀린 액체 금속 입구가 310 K에서는 경고하고 311 K부터는 조용했습니다. 이제 각 출력을 그 출력에서 끝나는 단계가 자리 잡은 경우(저장이 그 척도의 5 % 이하) 그 단계의 척도에도 대어 판정하고, `W-INLET-CONDUCTION`과 `W-INLET-TEMPERATURE`가 몫이 어느 척도의 것인지 말합니다. 온도와 요약은 그대로입니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
