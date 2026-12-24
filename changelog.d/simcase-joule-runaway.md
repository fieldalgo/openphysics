# Fixed

## English

- `simcase`: **a steady Joule answer at a voltage that has no steady state is told.** Where the resistivity falls with temperature, the temperature runs away above some voltage, but a coarse mesh still returned an ordinary answer there. `joule.temperature2d` and `joule.steady3d` now warn with the new code `W-THERMAL-RUNAWAY`, also within about 0.5 % below that voltage, and with a given current density. The results are unchanged. [No steady state](docs/packages/simcase/electric_joule.md#no-steady-state-thermal-runaway).

## 한국어

- `simcase`: **정상 상태가 없는 전압에 준 정상 Joule 답을 알립니다.** 저항이 온도에 따라 줄면 어느 전압 위에서 온도가 폭주하는데, 거친 메시는 그 위에서도 평범한 답을 주었습니다. 이제 `joule.temperature2d`와 `joule.steady3d`가 새 코드 `W-THERMAL-RUNAWAY`로 경고합니다. 그 전압의 약 0.5 % 아래까지와, 전류 밀도를 준 문서에서도 그렇습니다. 결과는 그대로입니다. [정상 상태가 없는 경우](packages/simcase/electric_joule.md#정상-상태가-없는-경우-열폭주).
