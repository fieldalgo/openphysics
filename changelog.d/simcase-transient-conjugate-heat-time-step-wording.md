# Fixed

## English

- `simcase`: **`W-TIME-STEP` of a fixed-step transient conjugate heat run no longer says outputs are off by more than 2.5 %.** The sum of the steps' error estimates can overstate the error (4.45 % of the range for a true 2.08 % at 160 steps), so the message now says some outputs may be off by up to about that much. [Transient conjugate heat documents](docs/packages/simcase/transient_conjugate_heat.md#warnings).

## 한국어

- `simcase`: **고정 단계 과도 공액 열전달 실행의 `W-TIME-STEP`이 더 이상 출력이 2.5 %보다 더 틀렸다고 말하지 않습니다.** 단계 오차 어림의 합은 오차를 부풀릴 수 있어서(160 단계에서 실제 2.08 %에 폭의 4.45 %), 이제 메시지는 몇몇 출력이 그 정도까지 틀릴 수 있다고 말합니다. [과도 공액 열전달 문서](packages/simcase/transient_conjugate_heat.md#경고).
