# Changed

## English

- `simcase`: **a clean-up preview no longer reads as no change when the change is below 4 significant digits.** The body's volume and area before and after keep 4 digits, and when those read the same while the values differ they get the digits that tell them apart and the relative change (*14638600 → 14638500 mm³ (−0.00075 %)*), where a 1 mm fillet removal on NIST CTC-01 read *14640000 → 14640000 mm³*. [Workspace guide](docs/packages/simcase/workspace.md).

## 한국어

- `simcase`: **정리 미리보기에서 바뀐 양이 유효숫자 4자리보다 작아도 바뀌지 않은 것처럼 읽히지 않습니다.** 바디의 부피와 넓이의 전후는 4자리를 유지하고, 그렇게 같아 보이지만 값이 다르면 구별되는 자릿수와 상대 변화를 함께 보입니다(*14638600 → 14638500 mm³ (−0.00075 %)*). 전에는 NIST CTC-01에서 1 mm 필렛 지우기가 *14640000 → 14640000 mm³*로 보였습니다. [작업 공간 안내](packages/simcase/workspace.md).
