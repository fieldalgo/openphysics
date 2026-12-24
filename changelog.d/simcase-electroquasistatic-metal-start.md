# Changed

## English

- `simcase`: **electroquasistatics runs in time say which first values mean nothing where there is metal.** `W-METAL-START` names the loss and the conduction currents before the metal's charge has moved. They no longer hide errors from `W-CHARGE-TIME-STEP` and `W-FIELD-RESOLUTION`: a current 16 % off had passed in silence. At a frequency, conductors at one potential count as one terminal of `two_terminal`, `two_terminal_note` says why there is none, and tan δ is no longer −0. [2D electroquasistatics documents](docs/packages/simcase/em_electroquasistatic2d.md).

## 한국어

- `simcase`: **준정전 시간 실행이 금속이 있을 때 뜻이 없는 첫 값들을 알립니다.** `W-METAL-START`는 금속의 전하가 움직이기 전의 손실과 전도 전류를 이름을 대어 말합니다. 그 값들은 이제 `W-CHARGE-TIME-STEP`과 `W-FIELD-RESOLUTION`에서 오차를 가리지 않습니다. 16 % 틀린 전류가 말없이 지나가던 일이 있었습니다. 주파수 종류에서는 전위가 같은 도체들을 `two_terminal`의 한 단자로 묶고, `two_terminal_note`가 없는 까닭을 말하며, tan δ가 −0으로 나오지 않습니다. [2D 준정전 문서](packages/simcase/em_electroquasistatic2d.md).
