# Changed

## English

- `simcase`: `optimize` refuses two variables that name one value of the model, such as `physics.heat.prescribed_temperature.left` twice, before any run and in the words of `fit` and `uncertainty`. Until now it ran such a spec: only the later variable was written into the model, and the value reported for the earlier one meant nothing. Keep one of the two. See [optimization](docs/packages/simcase/optimization.md).

## 한국어

- `simcase`: `optimize`가 모델의 같은 값을 가리키는 두 변수(`physics.heat.prescribed_temperature.left`를 두 번 적은 것 등)를 실행 전에 `fit`, `uncertainty`와 같은 말로 거부합니다. 지금까지는 그대로 실행했고, 뒤에 적은 변수만 모델에 들어가 앞 변수의 답은 뜻이 없었습니다. 둘 중 하나만 남기십시오. [최적화](packages/simcase/optimization.md)를 보십시오.
