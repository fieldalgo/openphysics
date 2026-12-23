# Changed

## English

- `simcase`: **a shell document may leave a small hole at the pole of a sphere on purpose, down to a radius of R/1000.** The first refusal of tiny holes also stopped those below 1/1000 of the circumference, which solve well. The new limit keeps a hundred times the distance at which rounding was measured to spoil an answer or stop the eigensolver. A range that runs past a pole is now refused at `xmin` or `xmax`, with the number to write there. [Plates and shells](docs/packages/simcase/mechanics_shell.md).

## 한국어

- `simcase`: **쉘 문서에서 구면의 극에 일부러 작은 구멍을 둘 수 있습니다. 반지름 R/1000까지 됩니다.** 처음의 거부는 둘레의 1/1000보다 작은 구멍도 막았는데, 그 가운데 맞게 풀리는 것이 많았습니다. 새 한계는 반올림이 답을 망치거나 고유값 풀이를 멈추는 것으로 잰 곳에서 100배 여유를 둔 것입니다. 극을 지나친 범위는 이제 `xmin`이나 `xmax`에서 거부하고 거기에 적을 수를 알려 줍니다. [판과 쉘](packages/simcase/mechanics_shell.md).
