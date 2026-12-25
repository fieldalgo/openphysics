# Added

## English

- `simcase`: a heat solve of solids that answers above 4000 K says so in a note, `I-VERY-HOT`, with the temperature and the sources of heat that the document gives. A voltage written in V for mV heats a bar to 1e8 K, and until now nothing was said. The note is given for steady and transient heat, Joule heating, thermoelectric, induction-heating and thermoelastic documents, not where the document gives such a temperature itself, and not for the types with a fluid or for a multiphysics document. Results do not change, and `--strict` does not stop on it. [Diagnostics](docs/packages/simcase/document_format.md#diagnostics).

## 한국어

- `simcase`: 고체의 열 해석이 4000 K를 넘는 답을 내면 `I-VERY-HOT` 안내로 그 온도와 문서에 적힌 열의 원천을 알립니다. mV를 V로 잘못 적으면 막대가 1e8 K가 되는데, 지금까지는 아무 말이 없었습니다. 정상·과도 열전도, 줄 발열, 열전, 유도 가열, 열탄성 문서에서 알리며, 문서가 스스로 그런 온도를 주거나 유체가 있는 종류이거나 다중물리 문서이면 알리지 않습니다. 결과는 바뀌지 않고 `--strict`도 멈추지 않습니다. [진단](packages/simcase/document_format.md#진단).
