# Fixed

## English

- `simcase`: **an almost closed cylinder or sphere in `mechanics.shell3d` was solved as a slit one without a word.** Its circumference is a decimal number, and with too few digits the seam stayed open: a clamped tube with R = 1 m written as ±3.14159265 m deflected 75 times as much as the closed one.
  - A gap below 1/1000 of the circumference is now refused, and the message gives the numbers that close the seam.
  - A sphere that stops just short of a pole kept a hole there, and with one below about 1e-8 R rounding swamped the answer (up to 730 times the right deflection). A hole of radius below 1/1000 of the circumference is refused, with the number that reaches the pole.
  - An end within 1 pm of ±πR, or off only by rounding to twelve digits, is ±πR, so small tubes can be closed too. Before, a tube of radius 1 mm and length 2 mm could not be closed at all. An arc that ends there can change in its last digits.
  - The summary says `mesh.closed: true` when the seam was joined; other summaries are unchanged.

  [Plates and shells](docs/packages/simcase/mechanics_shell.md).

## 한국어

- `simcase`: **`mechanics.shell3d`가 거의 닫힌 원통이나 구면을 아무 말 없이 갈라진 것으로 풀던 문제를 고쳤습니다.** 둘레는 소수로 적는데, 자릿수가 모자라면 이음매가 열린 채 남았습니다. R = 1 m인 관을 ±3.14159265 m로 적으면 닫힌 관보다 75배 크게 변형했습니다.
  - 이제 둘레의 1/1000보다 작은 틈은 거부하고, 이음매를 붙이는 수를 메시지에서 알려 줍니다.
  - 극에 조금 못 미친 구면에는 구멍이 남았고, 1e-8 R쯤보다 작은 구멍에서는 답이 반올림에 묻혔습니다(맞는 처짐의 730배까지). 이제 반지름이 둘레의 1/1000보다 작은 구멍은 거부하고, 극에 닿는 수를 알려 줍니다.
  - ±πR에서 1 pm 안에 있거나 열두 자리로 반올림한 만큼만 어긋난 끝은 ±πR로 보므로 작은 관도 닫을 수 있습니다. 전에는 반지름 1 mm, 길이 2 mm인 관은 아예 닫을 수 없었습니다. 거기서 끝나는 호는 결과의 마지막 자리가 바뀔 수 있습니다.
  - 이음매가 붙으면 요약에 `mesh.closed: true`가 나옵니다. 다른 요약은 그대로입니다.

  [판과 쉘](packages/simcase/mechanics_shell.md).
